"""Limits of detection per exon: what a negative result rules out.

Where ``ifcnv.call`` calls nothing, this module says what it could have
missed, in every sample and every exon (a run of consecutive targets with the
same gene and exon; each target alone when its name gives no exon):

- ``power_del`` and ``power_dup``: the probability that a heterozygous
  deletion or duplication of the exon alone (copy number P - 1 or P + 1, P
  being the normal copy number) is called, through either route of the calls:
  the single-target test of one of its targets, or a breakpoint of the
  segmentation on each side of it followed by the test of its level against
  the baseline of the sample;
- ``lod_del`` and ``lod_dup``: the limit of detection, the copy number (mosaic
  or not) called with probability ``lod_level`` (95 % by default): the highest
  below P for deletions, the lowest above P for duplications;
- ``log10_lr_del`` and ``log10_lr_dup``: the likelihood ratio, in log10, of the
  observed level of the exon against the baseline of the sample, normal copy
  number against deletion and against duplication (positive values favour the
  normal copy number).

Nothing is refitted: the probabilities use the noise model, the correlations
and gene offsets of the segmentation, its penalty, and the thresholds of the
tests (Bonferroni, degrees of freedom, neutral band) of the run. They are
approximations: each route is counted alone, and the breakpoints follow a
noncentral chi-squared distribution with one degree of freedom per breakpoint.
The rationale is in ``docs/design.md``, section 12. Germline profile only.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import special, stats

from ifcnv.call import (
    MAX_DF,
    CallResult,
    Contraster,
    Ranges,
    RunSums,
    merge_ranges,
    neutral_band,
    normal_copy_number,
    piece_terms,
    run_model,
    subtract_ranges,
)
from ifcnv.config import ALPHA_PARTS, CallConfig, TargetConfig
from ifcnv.errors import InputError
from ifcnv.noise import NoiseModel
from ifcnv.pon import PonResult
from ifcnv.segment import SegmentResult
from ifcnv.targets import exon_of, is_sex_chromosome

log = logging.getLogger(__name__)

#: log2 ratio at which the loss of the only copy (normal copy number 1) is
#: evaluated, instead of minus infinity: what remains of a target without
#: template (its pseudocount of 0.5 and a few mismapped reads) is 1/8 of the
#: expected depth or less from an expected depth of 4 reads.
DEL_FLOOR = -3.0

#: Likelihood ratio (log10) beyond which the observed level favours one
#: hypothesis: an exon is ``negative`` for a change only when the normal copy
#: number is favoured at least 10 to 1, and ``suggestive`` when the change is.
MIN_LOG10_LR = 1.0

#: Nodes of the quadrature over the estimated variance (chi-squared).
NODES = 32

#: Steps of the bisection of a limit of detection, on the log2 scale.
BISECTIONS = 30

LOD_COLUMNS = (
    "sample",
    "gene",
    "exon",
    "chrom",
    "start",
    "end",
    "first_target",
    "last_target",
    "targets",
    "normal_copies",
    "call",
    "power_del",
    "power_dup",
    "lod_del",
    "lod_dup",
    "limit_del",
    "limit_dup",
    "log2_ratio",
    "se",
    "log10_lr_del",
    "log10_lr_dup",
    "status_del",
    "status_dup",
    "flags",
)

#: Columns added to the sample table: exons evaluated, exons negative for a
#: deletion and for a duplication, and exons whose level suggests a change.
SUMMARY_COLUMNS = ("lod_units", "negative_del", "negative_dup", "suggestive")


# --- exons ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Units:
    """Exons of a run (or targets): positions of their first and last targets
    in the target table, gene and exon."""

    first: np.ndarray
    last: np.ndarray
    gene: np.ndarray
    exon: np.ndarray

    def __len__(self) -> int:
        return len(self.first)

    def of_targets(self) -> np.ndarray:
        """The exon of each target."""
        return np.repeat(np.arange(len(self.first)), self.last - self.first + 1)


def exon_units(targets: pd.DataFrame, blocks: np.ndarray, config: TargetConfig) -> Units:
    """Runs of consecutive targets with the same chromosome, gene (region) and
    exon, within one block; each target alone when its name gives no exon."""
    n = len(targets)
    if n == 0:
        empty = np.zeros(0, dtype=np.intp)
        return Units(empty, empty, np.zeros(0, dtype=object), np.zeros(0, dtype=object))
    names = targets["name"].astype(str).tolist()
    exons = np.array(
        [None if config.exon_field is None else exon_of(name, config) for name in names],
        dtype=object,
    )
    known = np.array([exon is not None for exon in exons], dtype=bool)
    chrom = targets["chrom"].astype(str).to_numpy()
    regions = targets["region"].astype(str).to_numpy()
    blocks = np.asarray(blocks)
    same = (
        known[1:]
        & known[:-1]
        & (exons[1:] == exons[:-1])
        & (regions[1:] == regions[:-1])
        & (chrom[1:] == chrom[:-1])
        & (blocks[1:] == blocks[:-1])
    )
    first = np.flatnonzero(np.concatenate([[True], ~same]))
    last = np.append(first[1:] - 1, n - 1)
    exon = np.array(["" if exons[i] is None else str(exons[i]) for i in first], dtype=object)
    return Units(first, last, regions[first].astype(object), exon)


# --- probabilities -------------------------------------------------------------------


def chi_nodes(df: np.ndarray) -> np.ndarray:
    """sqrt(V / df) at NODES nodes of V ~ chi-squared(df), the midpoints of
    classes of equal probability (rows), one column per value of ``df``; 1 for
    df >= MAX_DF (the variance is then taken as known)."""
    df = np.asarray(df, dtype=float).reshape(-1)
    out = np.ones((NODES, len(df)))
    finite = df < MAX_DF
    if finite.any():
        unique, inverse = np.unique(df[finite], return_inverse=True)
        grid = ((np.arange(NODES) + 0.5) / NODES)[:, np.newaxis]
        out[:, finite] = np.sqrt(stats.chi2.ppf(grid, unique) / unique)[:, inverse.reshape(-1)]
    return out


def student_quantiles(q: float, df: np.ndarray) -> np.ndarray:
    """Quantile ``q`` of Student's t for each value of ``df`` (normal from MAX_DF)."""
    df = np.asarray(df, dtype=float)
    return np.where(df >= MAX_DF, stats.norm.ppf(q), stats.t.ppf(q, np.minimum(df, MAX_DF)))


def detection_probability(
    mean: np.ndarray,
    se: np.ndarray,
    quantile: np.ndarray,
    threshold: np.ndarray,
    nodes: np.ndarray,
) -> np.ndarray:
    """Probability that an estimate ~ N(mean, se^2) exceeds both ``threshold``
    and ``quantile`` times its estimated standard error, se x ``nodes``
    (:func:`chi_nodes`): a significant test whose state is not neutral, in the
    positive direction."""
    bound = np.maximum(quantile * se * nodes, threshold)
    with np.errstate(divide="ignore", invalid="ignore"):
        return special.ndtr((mean - bound) / se).mean(axis=0)


def breakpoint_probability(
    k: np.ndarray, threshold: np.ndarray, noncentrality: np.ndarray
) -> np.ndarray:
    """Probability that k breakpoints are worth their penalty, ``threshold``:
    the gain of -2 log likelihood follows a noncentral chi-squared with k
    degrees of freedom. 1 when no breakpoint is needed (k = 0), 0 when no
    segment holds the exon (k < 0)."""
    k = np.asarray(k)
    out = np.where(k == 0, 1.0, 0.0)
    split = k > 0
    if split.any():
        df = k[split].astype(float)
        nc = np.maximum(np.asarray(noncentrality, dtype=float)[split], 0.0)
        x = np.asarray(threshold, dtype=float)[split]
        central = nc <= 0
        values = np.empty(len(df))
        values[central] = stats.chi2.sf(x[central], df[central])
        if (~central).any():
            values[~central] = stats.ncx2.sf(x[~central], df[~central], nc[~central])
        out[split] = values
    return out


# --- the terms of each route --------------------------------------------------------


def single_target_terms(
    sums: RunSums, column: int, pieces: Ranges, exon_of_target: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Single-target tests of a sample when a whole exon is shifted.

    The test of target i estimates its shift from the other targets of its
    piece, e_i' M x / e_i' M e_i (:func:`ifcnv.call.piece_terms`). When every
    target of its exon E is shifted by d, the estimate has mean d g_i, with
    g_i = e_i' M 1_E / e_i' M e_i: the other targets of E, shifted too and
    correlated with i, absorb part of the shift. Q being tridiagonal,
    (Q 1_E)_i only involves the neighbours of i in E.

    Returns:
        The targets tested, their exons, g and the standard error of the
        estimate.
    """
    terms = piece_terms(sums, column, pieces)
    if not len(terms.rows):
        empty = np.zeros(0)
        return np.zeros(0, dtype=np.intp), np.zeros(0, dtype=np.intp), empty, empty
    exon = exon_of_target[terms.rows]
    d, low = terms.diagonal, terms.lower
    with_next = ~terms.tail & (np.roll(exon, -1) == exon)
    with_previous = ~terms.head & (np.roll(exon, 1) == exon)
    own = (
        d**2
        + low**2
        + np.where(with_next, low * np.roll(d, -1), 0.0)
        + np.where(with_previous, np.roll(low, 1) * d, 0.0)
    )
    start = terms.head | (np.roll(exon, 1) != exon)
    start[0] = True
    starts = np.flatnonzero(start)
    in_exon = np.add.reduceat(terms.projection, starts)[np.cumsum(start) - 1]
    numerator = own - terms.projection * in_exon / terms.total
    with np.errstate(divide="ignore", invalid="ignore"):
        gain = numerator / terms.information
        se = 1 / np.sqrt(terms.information)
    keep = terms.usable
    return terms.rows[keep], exon[keep], gain[keep], se[keep]


def breakpoint_terms(
    sums: RunSums,
    tau2: np.ndarray,
    column: int,
    units: Units,
    segment_first: np.ndarray,
    segment_last: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Breakpoints that make each exon a segment of its own, in one sample.

    The segment [S, T] of the sample that holds the exon [a, b] is split into
    [S, a - 1], [a, b] and [b + 1, T]: k = 0, 1 or 2 breakpoints, each with
    its cut cost (``Chain.cut_cost``). On the profile of a unit shift of the
    exon alone, without noise, the costs of the three segments are 0 (the
    chain is cut before each segment), so the gain of -2 log likelihood is the
    cost of [S, T] on that profile: the residual sum of squares of the part of
    [S, T] in the block of the exon (the exon against its neighbours, offset
    cancelled) plus, when [S, T] spans other blocks, the weighted squared mean
    of that part against theirs (``Chain._part_stats``). A shift d multiplies
    it by d^2: it is the noncentrality of the gain.

    Returns:
        k (-1 when no segment holds the exon), the sum of the cut costs and
        the noncentrality per unit shift, one value per exon.
    """
    n_units = len(units)
    a, b = units.first, units.last
    k = np.full(n_units, -1)
    cuts = np.zeros(n_units)
    gain = np.zeros(n_units)
    if not len(segment_first) or not n_units:
        return k, cuts, gain
    i0 = np.minimum(np.searchsorted(segment_last, a), len(segment_last) - 1)
    i1 = np.maximum(np.searchsorted(segment_first, b, side="right") - 1, 0)
    first, last = segment_first[i0], segment_last[i1]
    found = (first <= a) & (last >= b)
    left = found & (a > first)
    right = found & (b < last)
    k = np.where(found, left.astype(int) + right.astype(int), -1)
    n = sums.shape[0]
    if n < 2:
        return k, cuts, gain
    block = sums.block
    same = block[1:] == block[:-1]
    rho = sums.rho[:, column]
    cut = np.concatenate([[0.0], np.where(same, -np.log1p(-(rho**2)), 0.0)])
    after = np.minimum(b + 1, n - 1)
    cuts = np.where(left, cut[a], 0.0) + np.where(right, cut[after], 0.0)

    s = sums.inverse[:, column]
    c = sums.c[:, column]
    scale = sums.scale[:, column]
    own = block[a]
    p = np.maximum(first, sums.block_first[own])
    q = np.minimum(last, sums.block_last[own])
    head = a == p
    before = np.maximum(a - 1, 0)
    pair = np.minimum(b, n - 2)
    inside = b < q
    with np.errstate(divide="ignore", invalid="ignore"):
        w0 = np.where(head, s[a], s[a] / scale[before])
        c0 = np.where(head, s[a], c[a])
        w1 = np.where(inside, -rho[pair] * s[b] / scale[pair], 0.0)
        c1 = np.where(inside, c[after], 0.0)
        middle = sums.cum_cc[b, column] - sums.cum_cc[a, column]
        ww = w0**2 + middle + w1**2
        cw = c0 * w0 + middle + c1 * w1
        _, cc = sums.sums(p, q, column)
        cc = cc[:, 0]
        gain = ww - cw**2 / cc
        multi = found & ((first < sums.block_first[own]) | (last > sums.block_last[own]))
        if multi.any():
            weight = _part_weights(sums, tau2, column)
            bs, bt = block[first[multi]], block[last[multi]]
            _, cs = sums.sums(first[multi], np.minimum(last[multi], sums.block_last[bs]), column)
            _, ct = sums.sums(np.maximum(first[multi], sums.block_first[bt]), last[multi], column)
            ws = cs[:, 0] / (1 + tau2[first[multi], column] * cs[:, 0])
            wt = ct[:, 0] / (1 + tau2[last[multi], column] * ct[:, 0])
            between = np.maximum(weight[bt] - weight[bs + 1], 0.0)
            total = ws + wt + between
            w_own = cc[multi] / (1 + tau2[a[multi], column] * cc[multi])
            mean = cw[multi] / cc[multi]
            gain[multi] += w_own * mean**2 * (1 - w_own / total)
    gain = np.where(found & np.isfinite(gain), np.maximum(gain, 0.0), 0.0)
    return k, cuts, gain


def _part_weights(sums: RunSums, tau2: np.ndarray, column: int) -> np.ndarray:
    """Cumulative weights of whole blocks, cc / (1 + tau2 cc), from 0: the
    weights of the blocks i..j - 1 sum to out[j] - out[i]."""
    _, cc = sums.sums(sums.block_first, sums.block_last, column)
    cc = cc[:, 0]
    weight = cc / (1 + tau2[sums.block_first, column] * cc)
    return np.concatenate([[0.0], np.cumsum(np.nan_to_num(weight))])


# --- the run ---------------------------------------------------------------------------


@dataclass
class _Route:
    """Everything the probability of a call of each exon of one sample
    depends on, but the shift."""

    exon_rows: np.ndarray  # exon of each target tested alone
    gain: np.ndarray
    se_single: np.ndarray
    q_single: np.ndarray
    nodes_single: np.ndarray
    k: np.ndarray
    penalty: np.ndarray  # k x beta + cut costs
    noncentrality: np.ndarray  # per unit shift
    se_level: np.ndarray
    q_level: np.ndarray
    nodes_level: np.ndarray

    def probabilities(
        self, shift: np.ndarray, threshold: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Probabilities of a call of each exon shifted by ``shift`` (log2,
        positive or negative): by a single-target test of one of its targets
        (the most likely), of the breakpoints around it, and of the test of
        its level. ``threshold`` is the bound of the neutral band on the side
        of the shift (log2, positive or negative)."""
        sign = np.sign(shift)
        n_units = len(shift)
        single = np.zeros(n_units)
        if len(self.exon_rows):
            rows = detection_probability(
                sign[self.exon_rows] * shift[self.exon_rows] * self.gain,
                self.se_single,
                self.q_single,
                sign[self.exon_rows] * threshold[self.exon_rows],
                self.nodes_single,
            )
            np.maximum.at(single, self.exon_rows, np.nan_to_num(rows))
        breakpoints = breakpoint_probability(self.k, self.penalty, shift**2 * self.noncentrality)
        level = np.nan_to_num(
            detection_probability(
                sign * shift, self.se_level, self.q_level, sign * threshold, self.nodes_level
            )
        )
        return single, breakpoints, level

    def power(self, shift: np.ndarray, threshold: np.ndarray) -> np.ndarray:
        """Probability of a call of each exon shifted by ``shift``: the more
        likely of the two routes (a lower bound of their union)."""
        single, breakpoints, level = self.probabilities(shift, threshold)
        return np.maximum(single, breakpoints * level)


def lod_run(
    ratio: pd.DataFrame,
    targets: pd.DataFrame,
    pon: PonResult,
    noise: NoiseModel,
    segmentation: SegmentResult,
    result: CallResult,
    config: CallConfig | None = None,
    *,
    target_config: TargetConfig | None = None,
) -> pd.DataFrame:
    """Limits of detection of every exon in every sample of a run.

    Args:
        ratio: log2 ratios against the PoN (:attr:`PonResult.log2_ratio`).
        targets: Target table of the rows, in genomic order.
        pon: The panel of normals.
        noise: The noise model.
        segmentation: The segments, from :func:`ifcnv.segment.segment_run`.
        result: The calls, from :func:`ifcnv.call.call_run` with ``config``.
        config: Parameters of the calls (germline profile).
        target_config: How target names give exons.

    Returns:
        One row per sample and exon, with the columns of ``LOD_COLUMNS``.
    """
    config = config or CallConfig()
    target_config = target_config or TargetConfig()
    if config.profile != "germline":
        raise InputError("limits of detection are computed for the germline profile only")
    samples = list(ratio.columns)
    sums, contraster, sd_df = run_model(ratio, pon, noise, segmentation, config)
    units = exon_units(targets, segmentation.blocks, target_config)
    if not len(units) or not samples:
        return pd.DataFrame(columns=list(LOD_COLUMNS))
    exon_of_target = units.of_targets()
    chrom = targets["chrom"].astype(str).to_numpy()
    names = targets["name"].astype(str).to_numpy()
    sex = np.array([is_sex_chromosome(c) for c in chrom[units.first]], dtype=bool)
    x_groups = pon.samples.loc[samples, "x_group"].astype(str).to_numpy()
    hypervariable = np.zeros(len(targets), dtype=bool)
    flagged = noise.targets.loc[noise.targets["hypervariable"].astype(bool), "target"]
    hypervariable[flagged.to_numpy(dtype=np.intp)] = True
    unit_hypervariable = np.add.reduceat(hypervariable.astype(int), units.first) > 0
    base = pd.DataFrame(
        {
            "gene": units.gene,
            "exon": units.exon,
            "chrom": chrom[units.first],
            "start": targets["start"].to_numpy()[units.first],
            "end": targets["end"].to_numpy()[units.last],
            "first_target": names[units.first],
            "last_target": names[units.last],
            "targets": units.last - units.first + 1,
        }
    )

    segments = result.segments
    segment_sample = segments["sample"].to_numpy()
    significant = segments["significant"].to_numpy(dtype=bool)
    call_sample = result.calls["sample"].to_numpy() if len(result.calls) else np.zeros(0)
    call_type = result.calls["type"].to_numpy() if len(result.calls) else np.zeros(0)
    tables = []
    for column, name in enumerate(samples):
        rows = np.flatnonzero(segment_sample == name)
        if not len(rows) or name not in result.baselines:
            log.debug("No limit of detection for %s: it has no segment", name)
            continue
        ploidy = np.array([normal_copy_number(bool(s), x_groups[column]) for s in sex])
        table = _sample_lod(
            sums,
            contraster,
            sd_df,
            segmentation,
            units,
            exon_of_target,
            column,
            bounds=segmentation.bounds[rows],
            significant=significant[rows],
            baseline=result.baselines[name],
            ploidy=ploidy,
            config=config,
        )
        mine = call_sample == name
        table["call"] = _overlapping_calls(
            units, result.bounds[mine] if mine.any() else np.zeros((0, 2)), call_type[mine]
        )
        flags = [
            [*(["hypervariable"] if h else []), *f]
            for h, f in zip(unit_hypervariable, table.pop("flag_list"), strict=True)
        ]
        table["flags"] = [",".join(f) for f in flags]
        _set_status(table, config.lod_level)
        table.insert(0, "sample", name)
        tables.append(pd.concat([base, table], axis=1))
    if not tables:
        return pd.DataFrame(columns=list(LOD_COLUMNS))
    lod = pd.concat(tables, ignore_index=True)[list(LOD_COLUMNS)]
    log.info(
        "Limits of detection of %d exons in %d samples: %.0f %% negative for a deletion, "
        "%.0f %% for a duplication (calls at %.0f %%)",
        len(units),
        len(tables),
        100 * float((lod["status_del"] == "negative").mean()),
        100 * float((lod["status_dup"] == "negative").mean()),
        100 * config.lod_level,
    )
    return lod


def _sample_lod(
    sums: RunSums,
    contraster: Contraster,
    sd_df: np.ndarray,
    segmentation: SegmentResult,
    units: Units,
    exon_of_target: np.ndarray,
    column: int,
    *,
    bounds: np.ndarray,
    significant: np.ndarray,
    baseline: Ranges,
    ploidy: np.ndarray,
    config: CallConfig,
) -> pd.DataFrame:
    """The columns of ``LOD_COLUMNS`` computed for one sample (and a list of
    flags per exon)."""
    n_units = len(units)
    alpha = config.alpha
    order = np.argsort(bounds[:, 0], kind="stable")
    bounds = bounds[order]
    significant = significant[order]
    n_segments = len(bounds)

    # Route 1: single targets, within the runs of targets of one block outside
    # significant segments, with Bonferroni over the targets tested.
    quiet = merge_ranges(
        [tuple(pair) for pair, s in zip(bounds, significant, strict=True) if not s]
    )
    a, b = sums.block_runs(quiet)
    pieces = list(zip(a.tolist(), b.tolist(), strict=True))
    rows, exon_rows, gain, se_single = single_target_terms(sums, column, pieces, exon_of_target)
    df_single = sd_df[rows, column]
    tests = max(len(rows), 1)
    q_single = np.maximum(
        student_quantiles(1 - alpha / (2 * ALPHA_PARTS * tests), df_single),
        student_quantiles(0.975, df_single),
    )

    # Route 2: breakpoints around the exon, then the test of its level against
    # the baseline, with Bonferroni over the segments of the sample.
    k, cuts, noncentrality = breakpoint_terms(
        sums, segmentation.sample_tau2, column, units, bounds[:, 0], bounds[:, 1]
    )
    level = np.full(n_units, np.nan)
    se_level = np.full(n_units, np.nan)
    df_level = np.full(n_units, MAX_DF)
    flag_list: list[list[str]] = [[] for _ in range(n_units)]
    first, last = units.first, units.last
    gap = (sums.cum_bad[last, column] - sums.cum_bad[first, column] + sums.bad[first, column]) > 0
    for u in np.flatnonzero(gap):
        flag_list[u].append("missing")
    complete = np.flatnonzero(~gap)
    contrasts = contraster.unit_contrasts(column, first[complete], last[complete], baseline)
    if contrasts is not None:
        level[complete] = contrasts.level
        se_level[complete] = contrasts.se
        df_level[complete] = contrasts.df
        for u in complete[contrasts.uncentred]:
            flag_list[u].append("uncentred")
    else:
        # A missing value in the baseline: one contrast at a time.
        for u in complete:
            a, b = int(first[u]), int(last[u])
            contrast = contraster.contrast(column, [(a, b)], subtract_ranges(baseline, [(a, b)]))
            level[u], se_level[u], df_level[u] = contrast.level, contrast.se, contrast.df
            if contrast.uncentred:
                flag_list[u].append("uncentred")
    missing = ~np.isfinite(se_level)
    k = np.where(missing, -1, k)
    tests_level = n_segments + np.maximum(k, 0)
    q_level = np.maximum(
        student_quantiles(1 - alpha / (2 * ALPHA_PARTS * tests_level), df_level),
        student_quantiles(0.975, df_level),
    )
    route = _Route(
        exon_rows=exon_rows,
        gain=gain,
        se_single=se_single,
        q_single=q_single,
        nodes_single=chi_nodes(df_single),
        k=k,
        penalty=np.maximum(k, 0) * segmentation.penalty + cuts,
        noncentrality=noncentrality,
        se_level=np.where(missing, np.inf, se_level),
        q_level=q_level,
        nodes_level=chi_nodes(df_level),
    )

    bands = np.array([neutral_band(int(p), config) for p in ploidy]).reshape(-1, 2)
    out: dict[str, object] = {"normal_copies": ploidy}
    for kind, sign, copies, bound in (
        ("del", -1.0, ploidy - 1.0, bands[:, 0]),
        ("dup", 1.0, ploidy + 1.0, bands[:, 1]),
    ):
        shift = np.where(copies > 0, np.log2(np.maximum(copies, 1e-300) / ploidy), DEL_FLOOR)
        single, breakpoints, tested = route.probabilities(shift, bound)
        power = np.maximum(single, breakpoints * tested)
        limit = np.where(
            power <= 0,
            "none",
            np.where(
                single >= breakpoints * tested,
                "target",
                np.where(breakpoints < tested, "breakpoint", "level"),
            ),
        )
        extreme = np.full(n_units, DEL_FLOOR) if sign < 0 else np.log2(config.max_copies / ploidy)
        lod = _limit_of_detection(route, extreme, bound, config.lod_level)
        out[f"power_{kind}"] = np.where(missing, np.nan, power)
        out[f"lod_{kind}"] = np.where(missing, np.nan, ploidy * np.exp2(lod))
        out[f"limit_{kind}"] = np.where(missing, "", limit)
        out[f"log10_lr_{kind}"] = _log10_lr(level, se_level, df_level, shift)
    out["log2_ratio"] = level
    out["se"] = se_level
    table = pd.DataFrame(out)
    table["flag_list"] = flag_list
    return table


def _limit_of_detection(
    route: _Route, extreme: np.ndarray, threshold: np.ndarray, level: float
) -> np.ndarray:
    """Smallest shift (in absolute value, with the sign of ``extreme``) called
    with probability ``level``, by bisection; NaN where even ``extreme`` is
    not. The probability grows with the shift along each route."""
    reached = route.power(extreme, threshold) >= level
    low = np.zeros(len(extreme))
    high = np.abs(extreme)
    sign = np.sign(extreme)
    for _ in range(BISECTIONS):
        middle = (low + high) / 2
        enough = route.power(sign * middle, threshold) >= level
        high = np.where(enough, middle, high)
        low = np.where(enough, low, middle)
    return np.where(reached, sign * high, np.nan)


def _log10_lr(level: np.ndarray, se: np.ndarray, df: np.ndarray, shift: np.ndarray) -> np.ndarray:
    """log10 of the likelihood of the observed level under the normal copy
    number over its likelihood under a change of ``shift`` (Student's t)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        z0 = level / se
        z1 = (level - shift) / se
        normal = df >= MAX_DF
        t_df = np.minimum(df, MAX_DF)
        log0 = np.where(normal, stats.norm.logpdf(z0), stats.t.logpdf(z0, t_df))
        log1 = np.where(normal, stats.norm.logpdf(z1), stats.t.logpdf(z1, t_df))
    return (log0 - log1) / math.log(10)


def _overlapping_calls(units: Units, bounds: np.ndarray, types: np.ndarray) -> list[str]:
    """Types of the calls of a sample that overlap each exon ("DEL", "DUP")."""
    out = [""] * len(units)
    if not len(bounds):
        return out
    for (first, last), kind in zip(np.asarray(bounds, dtype=np.intp), types, strict=True):
        hit = np.flatnonzero((units.first <= last) & (units.last >= first))
        for u in hit:
            if kind not in out[u].split(","):
                out[u] = kind if not out[u] else f"{out[u]},{kind}"
    return out


def _set_status(table: pd.DataFrame, level: float) -> None:
    """Status of each exon for each change, the first that applies: ``call``
    (a call overlaps it), ``suggestive`` (its level favours the change at least
    10 to 1), ``low_power`` (the change would be called with a probability
    below ``level``), ``ambiguous`` (the normal copy number is not favoured 10
    to 1) or ``negative``; empty when the exon has no value in the sample."""
    for kind in ("del", "dup"):
        lr = table[f"log10_lr_{kind}"].to_numpy(dtype=float)
        power = table[f"power_{kind}"].to_numpy(dtype=float)
        status = np.select(
            [
                table["call"].to_numpy(dtype=object) != "",
                ~np.isfinite(lr) | ~np.isfinite(power),
                lr < -MIN_LOG10_LR,
                power < level,
                lr < MIN_LOG10_LR,
            ],
            ["call", "", "suggestive", "low_power", "ambiguous"],
            default="negative",
        )
        table[f"status_{kind}"] = status


def lod_summary(lod: pd.DataFrame, samples: list[str]) -> pd.DataFrame:
    """Columns of ``SUMMARY_COLUMNS`` for each sample."""
    grouped = lod.assign(
        evaluated=np.isfinite(lod["power_del"].to_numpy(dtype=float)),
        negative_del=lod["status_del"] == "negative",
        negative_dup=lod["status_dup"] == "negative",
        suggestive=(lod["status_del"] == "suggestive") | (lod["status_dup"] == "suggestive"),
    ).groupby("sample")
    summary = pd.DataFrame(
        {
            "lod_units": grouped["evaluated"].sum(),
            "negative_del": grouped["negative_del"].sum(),
            "negative_dup": grouped["negative_dup"].sum(),
            "suggestive": grouped["suggestive"].sum(),
        }
    )
    return summary.reindex(samples).fillna(0).astype(int)[list(SUMMARY_COLUMNS)]
