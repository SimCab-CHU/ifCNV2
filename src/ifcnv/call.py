"""Calls: which genes, pieces of genes, chromosome arms and single targets of a
sample are copy-number changes.

The error rate ``alpha`` of each sample is split in equal parts (Bonferroni):
the breakpoints of the segmentation within genes (``ifcnv.segment``), the
levels of units, those of single targets and, when the panel covers chromosome
arms, those of arms (:func:`alpha_parts`: F = 3 or 4). In a sample without CNV,
the segmentation finds no breakpoint with probability 1 - alpha / F; its units
are then its genes, fixed in advance, and each family of tests below makes a
false call with probability alpha / F at most.

- Units. The units of a sample are the segments of its segmentation: whole
  genes, or pieces of the genes with a breakpoint. Each unit is compared with
  the baseline of its sample: the generalised least squares level of its
  neutral autosomal units, those neither significant nor on a significant arm,
  found by iteration. (The median-of-ratios normalisation centres a sample on
  its median target, which large CNVs move.) The variance of the difference is
  the noise of the model plus the variance of the gene offsets, measured on the
  same contrast in the PoN members: it then carries the correlation between
  gene offsets that the normalisation creates, which the offset model ignores.
  The difference is tested with Student's t and Bonferroni over the units of
  the sample; its degrees of freedom (Satterthwaite) combine those of the
  offset variance and those of the noise variance, estimated from the PoN
  members (section 8).
- Arms. The level of a covered arm (``ifcnv.arms``) is that of its units that
  are not significant, when they come from two genes or more, against the
  baseline without the arm; Bonferroni runs over the arms tested in the
  sample. An arm gathers the evidence of genes too weakly changed to be called
  one by one; focal changes, significant on their own, stay out of its level.
- Single targets. Within a run of neutral targets of one block, each target is
  compared with the others: the generalised least squares estimate of a shift
  of that target alone, in which the offset of the block cancels, tested
  with Student's t on the degrees of freedom of the target's standard
  deviation. Bonferroni runs over the targets tested in the sample.

A significant change is called when it is not neutral: an integer copy number
other than the normal one (germline profile), or a class other than neutral,
from log2 thresholds after an optional purity correction (somatic profile, as
CNVkit's ``call``). Adjacent units in the same state are merged, as are the two
arms of a chromosome; the calls of genes stay beside the call of their arm. The
rationale is in ``docs/design.md``, section 10.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ifcnv._textio import open_text
from ifcnv.arms import ARM_COLUMNS, Arms, target_arms
from ifcnv.config import ALPHA_PARTS, CallConfig, TargetConfig
from ifcnv.errors import InputError
from ifcnv.noise import NoiseModel
from ifcnv.normalize import autosomal_mask
from ifcnv.pon import PonResult
from ifcnv.segment import CHI2_1_MEDIAN, OUTLIER_CHI2, SegmentResult, block_starts, pair_matrix
from ifcnv.targets import exon_of, is_sex_chromosome

log = logging.getLogger(__name__)

#: Degrees of freedom above which Student's t is taken as normal.
MAX_DF = 1e6

#: Somatic classes, from the lowest log2 ratio to the highest.
CLASSES = ("deep_deletion", "loss", "neutral", "gain", "amplification")

#: Flags that put a call in doubt; they are the filters of the VCF files.
FILTER_FLAGS = ("noisy", "hypervariable", "recurrent", "baseline", "unstable", "uncentred")

#: Most names of annotation features listed for one call.
MAX_ANNOTATION_NAMES = 20

CALL_COLUMNS = (
    "sample",
    "chrom",
    "start",
    "end",
    "first_target",
    "last_target",
    "targets",
    "genes",
    "arm",
    "exons",
    "annotation",
    "source",
    "segments",
    "log2_ratio",
    "se",
    "t",
    "df",
    "p_adjusted",
    "type",
    "copy_number",
    "copy_number_low",
    "copy_number_high",
    "cn",
    "cn_probability",
    "class",
    "flags",
)

#: Columns added to the segment table: the test of each segment's level
#: against the baseline of its sample.
TEST_COLUMNS = (
    "log2_recentred",
    "se_recentred",
    "t_recentred",
    "df_recentred",
    "offset_members",
    "p_adjusted",
    "significant",
)

SAMPLE_COLUMNS = (
    "in_pon",
    "noise_factor",
    "purity",
    "segments",
    "significant",
    "iterations",
    "converged",
    "baseline",
    "baseline_se",
    "neutral_share",
    "single_tests",
    "calls",
    "flags",
)

GENE_COLUMNS = (
    "sample",
    "gene",
    "chrom",
    "start",
    "end",
    "targets",
    "log2_ratio",
    "se",
    "t",
    "df",
    "copy_number",
    "flags",
)

#: Columns of the table of arms: the test of each covered arm in each sample,
#: on its ``targets`` in ``blocks`` genes (its units that are not significant).
ARM_TEST_COLUMNS = (
    "sample",
    "arm",
    "chrom",
    "start",
    "end",
    "coverage",
    "units",
    "significant_units",
    "targets",
    "blocks",
    "log2_ratio",
    "se",
    "t",
    "df",
    "p_adjusted",
    "significant",
)

Ranges = list[tuple[int, int]]


# --- sets of targets as ranges of rows ----------------------------------------------


def merge_ranges(ranges: Sequence[tuple[int, int]]) -> Ranges:
    """Sorted union of ranges of rows [first, last], adjacent ones joined."""
    merged: Ranges = []
    for first, last in sorted((int(a), int(b)) for a, b in ranges):
        if merged and first <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], last))
        else:
            merged.append((first, last))
    return merged


def subtract_ranges(ranges: Ranges, removed: Sequence[tuple[int, int]]) -> Ranges:
    """The rows of ``ranges`` (sorted, disjoint) outside ``removed``, in one
    pass over both."""
    cuts = merge_ranges(removed)
    if not cuts:
        return [(int(a), int(b)) for a, b in ranges]
    result: Ranges = []
    k = 0
    for a, b in ranges:
        a, b = int(a), int(b)
        while k < len(cuts) and cuts[k][1] < a:
            k += 1
        start = a
        j = k
        while j < len(cuts) and cuts[j][0] <= b:
            if cuts[j][0] > start:
                result.append((start, cuts[j][0] - 1))
            start = max(start, cuts[j][1] + 1)
            j += 1
        if start <= b:
            result.append((start, b))
    return result


def mask_ranges(mask: np.ndarray) -> Ranges:
    """Runs of True in a boolean mask, as ranges of rows."""
    mask = np.asarray(mask, dtype=bool)
    if not mask.any():
        return []
    edges = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1) - 1
    return list(zip(starts.tolist(), ends.tolist(), strict=True))


# --- generalised least squares sums of runs of targets ------------------------------


@dataclass(frozen=True)
class Parts:
    """Sums of a set of targets in each of its blocks (blocks in rows,
    samples in columns): ``cw`` = 1' S^-1 x and ``cc`` = 1' S^-1 1, where S is
    the covariance of the noise of the set's targets in the block, and ``qd``
    = sum over the targets t of (S^-1 1)_t^2 / df_t, df_t being the degrees of
    freedom of the variance of target t (:meth:`RunSums.squares`). ``first``
    is the first target of the set in each block; when ``column`` is set, the
    sums are for that sample only (one column)."""

    blocks: np.ndarray
    first: np.ndarray
    cw: np.ndarray
    cc: np.ndarray
    qd: np.ndarray
    column: int | None = None

    def of(self, column: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``cw``, ``cc`` and ``qd`` of one sample."""
        if self.column is None:
            return self.cw[:, column], self.cc[:, column], self.qd[:, column]
        if column != self.column:
            raise ValueError(f"these sums are for sample {self.column}, not {column}")
        return self.cw[:, 0], self.cc[:, 0], self.qd[:, 0]


class RunSums:
    """Generalised least squares sums of runs of consecutive targets.

    The noise follows the model of the segmentation: within a block, a
    Gauss-Markov chain of standard deviations ``sigma`` with correlations
    ``rho`` between neighbours (one per pair, or one per pair and sample);
    blocks are independent (``rho`` is 0 between them). In whitened form, as
    in :class:`ifcnv.segment.Chain`, the first
    target a of a run contributes its marginal term and each next target t its
    conditional term given t - 1, so that the sums over any run come from
    cumulative sums. A run with a missing ratio or standard deviation gives NaN
    in that sample.

    ``df`` gives the degrees of freedom of the variance of each target, or of
    each target in each sample (taken as known when None), from which those
    of the noise variance of a mean come (:meth:`squares`).
    """

    def __init__(
        self,
        x: np.ndarray,
        sigma: np.ndarray,
        rho: np.ndarray,
        blocks: np.ndarray,
        df: np.ndarray | None = None,
    ) -> None:
        x = np.asarray(x, dtype=float)
        sigma = np.broadcast_to(np.asarray(sigma, dtype=float), x.shape)
        rho = pair_matrix(rho, len(x), x.shape[1])
        if df is None:
            inverse_df = np.zeros(x.shape)
        else:
            df = np.asarray(df, dtype=float)
            if df.ndim <= 1:
                df = df.reshape(-1)
                if len(df) != len(x):
                    raise ValueError("df needs one value per target")
                df = np.broadcast_to(df[:, np.newaxis], x.shape)
            elif df.shape != x.shape:
                raise ValueError("df needs one value per target and sample")
            if not (df > 0).all():
                raise ValueError("df needs positive values")
            inverse_df = 1 / df
        bad = ~(np.isfinite(x) & np.isfinite(sigma) & (sigma > 0))
        inverse = np.where(bad, 0.0, 1 / np.where(bad, 1.0, sigma))
        u = np.where(bad, 0.0, x) * inverse
        r = rho
        scale = np.sqrt(1 - r**2)
        c = np.zeros_like(x)
        w = np.zeros_like(x)
        c[1:] = (inverse[1:] - r * inverse[:-1]) / scale
        w[1:] = (u[1:] - r * u[:-1]) / scale
        self.shape = x.shape
        self.rho = rho
        self.bad = bad
        self.inverse = inverse
        self.u = u
        self.c = c
        self.w = w
        self.cum_cw = np.cumsum(c * w, axis=0)
        self.cum_cc = np.cumsum(c * c, axis=0)
        self.cum_bad = np.cumsum(bad, axis=0)
        # (S^-1 1)_t of a target inside a run (not at either end): with the
        # whitening W, S^-1 1 = W'(W 1), and column t of W has two terms.
        self.scale = scale
        self.inverse_df = inverse_df
        inside = np.zeros_like(x)
        if len(x) >= 3:
            inside[1:-1] = inverse[1:-1] * (c[1:-1] / scale[:-1] - r[1:] * c[2:] / scale[1:])
        self.cum_qd = np.cumsum(inside**2 * self.inverse_df, axis=0)
        labels = np.asarray(blocks)
        if len(labels) != len(x):
            raise ValueError("blocks needs one label per target")
        first = block_starts(labels)
        sizes = np.diff(np.append(first, len(labels)))
        self.block = np.repeat(np.arange(len(first)), sizes)
        self.block_first = first
        self.block_last = first + sizes - 1

    def sums(
        self, a: np.ndarray, b: np.ndarray, column: int | None = None
    ) -> tuple[np.ndarray, np.ndarray]:
        """1' S^-1 x and 1' S^-1 1 of the runs [a, b] (each within one block),
        runs in rows and samples in columns (only ``column`` when given)."""
        a = np.asarray(a, dtype=np.intp)
        b = np.asarray(b, dtype=np.intp)
        j = slice(None) if column is None else slice(column, column + 1)
        cw = self.inverse[a, j] * self.u[a, j] + self.cum_cw[b, j] - self.cum_cw[a, j]
        cc = self.inverse[a, j] ** 2 + self.cum_cc[b, j] - self.cum_cc[a, j]
        missing = (self.cum_bad[b, j] - self.cum_bad[a, j] + self.bad[a, j]) > 0
        cw[missing] = np.nan
        cc[missing] = np.nan
        return cw, cc

    def squares(self, a: np.ndarray, b: np.ndarray, column: int | None = None) -> np.ndarray:
        """Sum over the targets t of each run [a, b] (within one block) of
        (S^-1 1)_t^2 / df_t, runs in rows and samples in columns.

        The generalised least squares mean of the run weighs target t by
        c_t = (S^-1 1)_t / cc, and its noise variance 1 / cc moves with the
        variance of target t by c_t / cc per unit of relative change
        (envelope theorem). With variances estimated on df_t degrees of
        freedom, independently, the noise variance has df = cc^2 / qd
        (Satterthwaite), df_t for a run of one target.
        """
        a = np.asarray(a, dtype=np.intp)
        b = np.asarray(b, dtype=np.intp)
        j = slice(None) if column is None else slice(column, column + 1)
        alone = self.inverse[a, j] ** 4 * self.inverse_df[a, j]
        if self.shape[0] < 2:
            squares = alone
        else:
            # Runs of two targets or more; the values of the others are unused.
            pair_a = np.minimum(a, self.shape[0] - 2)
            pair_b = np.maximum(b - 1, 0)
            after = np.minimum(a + 1, self.shape[0] - 1)
            first = self.inverse[a, j] * (
                self.inverse[a, j] - self.rho[pair_a, j] * self.c[after, j] / self.scale[pair_a, j]
            )
            last = self.inverse[b, j] * self.c[b, j] / self.scale[pair_b, j]
            inside = self.cum_qd[pair_b, j] - self.cum_qd[a, j]
            squares = np.where(
                (a == b)[:, np.newaxis],
                alone,
                first**2 * self.inverse_df[a, j] + last**2 * self.inverse_df[b, j] + inside,
            )
        missing = (self.cum_bad[b, j] - self.cum_bad[a, j] + self.bad[a, j]) > 0
        squares[missing] = np.nan
        return squares

    def block_runs(self, ranges: Ranges) -> tuple[np.ndarray, np.ndarray]:
        """Ranges of rows cut at the boundaries of blocks."""
        firsts: list[int] = []
        lasts: list[int] = []
        for first, last in ranges:
            k0, k1 = int(self.block[first]), int(self.block[last])
            if k0 == k1:
                firsts.append(first)
                lasts.append(last)
                continue
            blocks = np.arange(k0, k1 + 1)
            firsts += np.maximum(self.block_first[blocks], first).tolist()
            lasts += np.minimum(self.block_last[blocks], last).tolist()
        return np.asarray(firsts, dtype=np.intp), np.asarray(lasts, dtype=np.intp)

    def parts(self, ranges: Ranges, column: int | None = None) -> Parts | None:
        """Sums of the targets of ``ranges`` in each block, for every sample
        or, when ``column`` is given, for that sample only (in a matrix that
        keeps its column number); None for an empty set."""
        if not ranges:
            return None
        a, b = self.block_runs(merge_ranges(ranges))
        cw, cc = self.sums(a, b, column)
        qd = self.squares(a, b, column)
        blocks = self.block[a]
        starts = np.flatnonzero(np.concatenate([[True], blocks[1:] != blocks[:-1]]))
        return Parts(
            blocks=blocks[starts],
            first=a[starts],
            cw=np.add.reduceat(cw, starts, axis=0),
            cc=np.add.reduceat(cc, starts, axis=0),
            qd=np.add.reduceat(qd, starts, axis=0),
            column=column,
        )


# --- contrasts against the baseline --------------------------------------------------


class Level(NamedTuple):
    """Generalised least squares level of a set of targets in one sample.

    Attributes:
        level: The level, in log2.
        noise: Variance of its noise.
        weights: Weight of each block of the set (summing to 1).
        variance: Variance of the level, offsets of the model included.
        noise_squares: Half the sampling variance of ``noise``, from the
            degrees of freedom of the variances of the targets.
    """

    level: float
    noise: float
    weights: np.ndarray
    variance: float
    noise_squares: float


@dataclass(frozen=True)
class Contrast:
    """Level of a set of targets minus the baseline of a sample.

    Attributes:
        level: The difference, in log2.
        se: Its standard error.
        df: Degrees of freedom of the variance (``MAX_DF``: taken as known).
        members: PoN members whose contrast gave the variance of the offsets
            (0: the offset model gave it).
        uncentred: No baseline: the level is against 0, the centre of the
            normalisation.
    """

    level: float
    se: float
    df: float
    members: int
    uncentred: bool = False

    @property
    def t(self) -> float:
        return self.level / self.se if self.se > 0 else math.nan

    @property
    def p(self) -> float:
        t = self.t
        if not math.isfinite(t):
            return math.nan
        if self.df >= MAX_DF:
            return float(2 * stats.norm.sf(abs(t)))
        return float(2 * stats.t.sf(abs(t), self.df))


def _student_quantile(q: float, df: float) -> float:
    return float(stats.norm.ppf(q) if df >= MAX_DF else stats.t.ppf(q, df))


def satterthwaite_df(variance: float, noise_squares: float, information: float) -> float:
    """Degrees of freedom of a variance made of the noise of the model and of
    the offsets (Satterthwaite): ``noise_squares`` is half the sampling
    variance of the noise part (the sum of V_b^2 / df_b over its terms) and
    ``information`` the Fisher information of the offset part, whose sampling
    variance is its inverse. Between 1 and MAX_DF."""
    spread = noise_squares + (0.5 / information if information > 0 else math.inf)
    if not spread > 0:
        return MAX_DF
    return min(MAX_DF, max(1.0, variance**2 / spread))


def _ml_variance(values: np.ndarray, noise: np.ndarray) -> float:
    """Maximum likelihood v >= 0 for values ~ N(0, noise + v)."""
    squares = values**2

    def score(v: float) -> float:
        return float(np.sum((squares - noise - v) / (noise + v) ** 2))

    if score(0.0) <= 0:
        return 0.0
    return float(optimize.brentq(score, 0.0, float(squares.max()), xtol=1e-12))


def offset_variance(
    values: np.ndarray, noise: np.ndarray, min_members: int, start: float = 0.0
) -> tuple[float, float, int] | None:
    """Variance of the gene offsets of a contrast, from its values in PoN members.

    The value of the contrast in member i is taken as normal with variance
    ``noise[i] + v``: the noise of the model plus the variance v of the
    offsets. v is estimated by maximum likelihood, leaving out the members
    beyond the 99.9 % quantile of their distribution under a starting value of
    v (a CNV in that member): the larger of a robust estimate (from the median
    of the squared values) and ``start``, the value of the offset model. The
    members are left out in one pass: trimming again with the new estimate,
    from a start that is low by chance, drops legitimate values and biases v
    down (``docs/design.md``, section 10).

    Returns:
        v, its Fisher information and the number of members kept; None with
        fewer than ``min_members`` members, before or after the trimming.
    """
    usable = np.isfinite(values) & np.isfinite(noise) & (noise > 0)
    values = values[usable]
    noise = noise[usable]
    if len(values) < min_members:
        return None
    robust = float(np.median(values**2) / CHI2_1_MEDIAN - np.median(noise))
    first = max(0.0, robust, start)
    kept = values**2 <= OUTLIER_CHI2 * (noise + first)
    if kept.sum() < min_members:
        return None
    v = _ml_variance(values[kept], noise[kept])
    information = 0.5 * float(np.sum((noise[kept] + v) ** -2.0))
    return v, information, int(kept.sum())


def offset_variances(
    values: np.ndarray, noise: np.ndarray, min_members: int, start: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """:func:`offset_variance` of many contrasts at once: one contrast per row
    of ``values`` and ``noise``, the PoN members in columns, and its value of
    the offset model in ``start``.

    The maximum likelihood equation is solved by bisection on the bracket of
    :func:`offset_variance`, [0, largest square kept], to machine precision.

    Returns:
        v, its Fisher information and the number of members kept, one value
        per row; NaN, 0 and 0 for the rows with fewer than ``min_members``
        members, before or after the trimming.
    """
    values = np.asarray(values, dtype=float)
    noise = np.asarray(noise, dtype=float)
    n_rows = values.shape[0]
    start = np.broadcast_to(np.asarray(start, dtype=float), (n_rows,))
    v = np.full(n_rows, np.nan)
    information = np.zeros(n_rows)
    count = np.zeros(n_rows, dtype=int)
    usable = np.isfinite(values) & np.isfinite(noise) & (noise > 0)
    rows = np.flatnonzero(usable.sum(axis=1) >= min_members)
    if not len(rows):
        return v, information, count
    usable = usable[rows]
    squares = np.where(usable, values[rows], np.nan) ** 2
    variances = np.where(usable, noise[rows], np.nan)
    robust = np.nanmedian(squares, axis=1) / CHI2_1_MEDIAN - np.nanmedian(variances, axis=1)
    first = np.maximum(np.maximum(robust, 0.0), start[rows])
    with np.errstate(invalid="ignore"):
        kept = usable & (squares <= OUTLIER_CHI2 * (variances + first[:, np.newaxis]))
    enough = kept.sum(axis=1) >= min_members
    rows, kept = rows[enough], kept[enough]
    if not len(rows):
        return v, information, count
    squares = np.where(kept, squares[enough], 0.0)
    variances = np.where(kept, variances[enough], 1.0)

    def score(x: np.ndarray) -> np.ndarray:
        total = variances + x[:, np.newaxis]
        return np.where(kept, (squares - total) / total**2, 0.0).sum(axis=1)

    low = np.zeros(len(rows))
    high = squares.max(axis=1)
    positive = score(low) > 0
    for _ in range(200):
        middle = 0.5 * (low + high)
        if not ((middle > low) & (middle < high) & positive).any():
            break
        up = score(middle) > 0
        low = np.where(up, middle, low)
        high = np.where(up, high, middle)
    root = np.where(positive, 0.5 * (low + high), 0.0)
    v[rows] = root
    information[rows] = 0.5 * np.where(kept, (variances + root[:, np.newaxis]) ** -2.0, 0.0).sum(
        axis=1
    )
    count[rows] = kept.sum(axis=1)
    return v, information, count


def satterthwaite_dfs(
    variance: np.ndarray, noise_squares: np.ndarray, information: np.ndarray
) -> np.ndarray:
    """:func:`satterthwaite_df` of many variances at once."""
    with np.errstate(divide="ignore", invalid="ignore"):
        spread = noise_squares + np.where(information > 0, 0.5 / information, np.inf)
        df = np.clip(variance**2 / spread, 1.0, MAX_DF)
    return np.where(spread > 0, df, MAX_DF)


class UnitContrasts(NamedTuple):
    """Contrasts of many runs of targets against the baseline of a sample
    (:meth:`Contraster.unit_contrasts`), one value per run, as the fields of
    :class:`Contrast`."""

    level: np.ndarray
    se: np.ndarray
    df: np.ndarray
    members: np.ndarray
    uncentred: np.ndarray


class Contraster:
    """Contrasts of sets of targets against the baseline, in one run.

    The level of a set in a sample is the generalised least squares mean of
    its parts in each block, weighted as in the segmentation (offsets of
    blocks included). The difference between two sets is then their true
    difference, plus d' o, plus noise: o are the offsets of the blocks and d
    the differences between the weights of each block in the two sets. The
    noise has the variance of the model. The variance of d' o is measured on
    the PoN members: applied to their means over whole blocks, whose noise is
    small, the same weights give d' o_i plus a little noise
    (:func:`offset_variance`). Measured this way, it keeps the correlation
    between the offsets of blocks that the normalisation creates (centring a
    sample on its median target pulls the offset of a large gene towards 0 and
    the other genes the opposite way), which the variances of the offset model
    leave out.
    """

    def __init__(
        self, sums: RunSums, tau2: np.ndarray, members: np.ndarray, min_members: int
    ) -> None:
        self.sums = sums
        self.tau2 = np.broadcast_to(np.asarray(tau2, dtype=float), sums.shape)
        self.members = np.flatnonzero(np.asarray(members, dtype=bool))
        self.min_members = min_members
        self.n_blocks = len(sums.block_first)
        whole = sums.parts([(0, sums.shape[0] - 1)]) if sums.shape[0] else None
        if whole is None:
            self.block_mean = np.zeros((0, sums.shape[1]))
            self.block_noise = np.zeros((0, sums.shape[1]))
        else:
            with np.errstate(invalid="ignore", divide="ignore"):
                self.block_mean = whole.cw / whole.cc
                self.block_noise = 1 / whole.cc

    def level(self, parts: Parts, column: int) -> Level:
        """Generalised least squares level of a set in sample ``column``."""
        cw, cc, qd = parts.of(column)
        omega = 1 / (1 / cc + self.tau2[parts.first, column])
        weights = omega / omega.sum()
        # The noise of block b, V_b = w_b^2 / cc_b, has df_b = cc_b^2 / qd_b.
        return Level(
            level=float(weights @ (cw / cc)),
            noise=float((weights**2) @ (1 / cc)),
            weights=weights,
            variance=float(1 / omega.sum()),
            noise_squares=float((weights**4) @ (qd / cc**4)),
        )

    def offset_variance(
        self, column: int, blocks: np.ndarray, weights: np.ndarray
    ) -> tuple[float, float, int]:
        """Variance of d' o for the weights ``d`` of ``blocks``, its Fisher
        information and the PoN members it comes from; with too few members,
        the offset model gives it (information infinite, 0 members)."""
        d = np.bincount(blocks, weights=weights, minlength=self.n_blocks)
        used = np.flatnonzero(d)
        model = float(np.sum(d[used] ** 2 * self.tau2[self.sums.block_first[used], column]))
        others = self.members[self.members != column]
        values = d[used] @ self.block_mean[np.ix_(used, others)]
        noise = (d[used] ** 2) @ self.block_noise[np.ix_(used, others)]
        estimate = offset_variance(values, noise, self.min_members, start=model)
        if estimate is None:
            return model, math.inf, 0
        return estimate

    def contrast(self, column: int, ranges: Ranges, baseline: Ranges) -> Contrast:
        """Level of ``ranges`` minus that of ``baseline`` (disjoint sets) in
        sample ``column``."""
        own = self.sums.parts(ranges, column)
        if own is None:
            raise ValueError("a contrast needs targets")
        base = self.sums.parts(baseline, column)
        level_own = self.level(own, column)
        if base is None:
            # The offsets of the model are taken as known.
            df = satterthwaite_df(level_own.variance, level_own.noise_squares, math.inf)
            return Contrast(level_own.level, math.sqrt(level_own.variance), df, 0, uncentred=True)
        level_base = self.level(base, column)
        v, information, kept = self.offset_variance(
            column,
            np.concatenate([own.blocks, base.blocks]),
            np.concatenate([level_own.weights, -level_base.weights]),
        )
        variance = level_own.noise + level_base.noise + v
        df = satterthwaite_df(
            variance, level_own.noise_squares + level_base.noise_squares, information
        )
        return Contrast(level_own.level - level_base.level, math.sqrt(variance), df, kept)

    def unit_contrasts(
        self, column: int, first: np.ndarray, last: np.ndarray, baseline: Ranges
    ) -> UnitContrasts | None:
        """:meth:`contrast` of each run [first, last] against ``baseline``
        without that run, in sample ``column``, for many runs at once.

        Each run lies within one block and has no missing value. Removing it
        from the baseline only changes the part of the baseline in its block,
        so the sums over the other blocks are computed once. None when a block
        of the baseline has a missing value (use :meth:`contrast`).
        """
        sums = self.sums
        first = np.asarray(first, dtype=np.intp)
        last = np.asarray(last, dtype=np.intp)
        n = len(first)
        own_cw, own_cc = (values[:, 0] for values in sums.sums(first, last, column))
        own_qd = sums.squares(first, last, column)[:, 0]
        own_level = own_cw / own_cc
        own_noise = 1 / own_cc
        own_squares = own_qd / own_cc**4
        run_first, run_last = sums.block_runs(merge_ranges(baseline))
        if not len(run_first):
            # No baseline: the offsets of the model are taken as known.
            variance = own_noise + self.tau2[first, column]
            return UnitContrasts(
                level=own_level,
                se=np.sqrt(variance),
                df=satterthwaite_dfs(variance, own_squares, np.full(n, np.inf)),
                members=np.zeros(n, dtype=int),
                uncentred=np.ones(n, dtype=bool),
            )
        run_cw, run_cc = (values[:, 0] for values in sums.sums(run_first, run_last, column))
        run_qd = sums.squares(run_first, run_last, column)[:, 0]
        if not (np.isfinite(run_cw).all() and np.isfinite(run_qd).all()):
            return None
        run_block = sums.block[run_first]
        starts = np.flatnonzero(np.concatenate([[True], run_block[1:] != run_block[:-1]]))
        blocks = run_block[starts]
        runs_per_block = np.diff(np.append(starts, len(run_first)))
        cw = np.add.reduceat(run_cw, starts)
        cc = np.add.reduceat(run_cc, starts)
        qd = np.add.reduceat(run_qd, starts)
        tau2 = self.tau2[sums.block_first[blocks], column]
        omega = 1 / (1 / cc + tau2)
        totals = np.array(
            [
                omega.sum(),
                omega @ (cw / cc),
                (omega**2) @ (1 / cc),
                (omega**4) @ (qd / cc**4),
            ]
        )
        others = self.members[self.members != column]
        block_mean = self.block_mean[np.ix_(blocks, others)]
        block_noise = self.block_noise[np.ix_(blocks, others)]
        mean_total = omega @ block_mean
        noise_total = (omega**2) @ block_noise
        model_total = (omega**2) @ tau2

        # The block of each run, and its place among the blocks of the baseline.
        block = sums.block[first]
        place = np.minimum(np.searchsorted(blocks, block), len(blocks) - 1)
        in_base = blocks[place] == block
        old_omega = np.where(in_base, omega[place], 0.0)
        old_terms = np.where(
            in_base,
            [
                old_omega,
                old_omega * cw[place] / cc[place],
                old_omega**2 / cc[place],
                old_omega**4 * qd[place] / cc[place] ** 4,
            ],
            0.0,
        )
        # The runs of the baseline that each run overlaps, lo to hi - 1, all
        # in its block; what is left of them on either side.
        lo = np.searchsorted(run_last, first, side="left")
        hi = np.searchsorted(run_first, last, side="right")
        overlap = lo < hi
        cumulative = [np.concatenate([[0.0], np.cumsum(v)]) for v in (run_cw, run_cc, run_qd)]
        new_cw, new_cc, new_qd = (np.where(in_base, total[place], 0.0) for total in (cw, cc, qd))
        for k, values in enumerate((new_cw, new_cc, new_qd)):
            values -= np.where(overlap, cumulative[k][hi] - cumulative[k][lo], 0.0)
        left = overlap & (run_first[np.minimum(lo, len(run_first) - 1)] < first)
        right = overlap & (run_last[np.maximum(hi - 1, 0)] > last)
        for side, a, b in (
            (left, run_first[np.minimum(lo, len(run_first) - 1)], first - 1),
            (right, last + 1, run_last[np.maximum(hi - 1, 0)]),
        ):
            rows = np.flatnonzero(side)
            if len(rows):
                piece_cw, piece_cc = (v[:, 0] for v in sums.sums(a[rows], b[rows], column))
                new_cw[rows] += piece_cw
                new_cc[rows] += piece_cc
                new_qd[rows] += sums.squares(a[rows], b[rows], column)[:, 0]
        removed_runs = np.where(overlap, hi - lo, 0)
        emptied = in_base & overlap & ~left & ~right & (removed_runs == runs_per_block[place])
        kept_block = in_base & ~emptied
        with np.errstate(divide="ignore", invalid="ignore"):
            new_omega = np.where(kept_block, 1 / (1 / new_cc + tau2[place]), 0.0)
            new_terms = np.where(
                kept_block,
                [
                    new_omega,
                    new_omega * new_cw / new_cc,
                    new_omega**2 / new_cc,
                    new_omega**4 * new_qd / new_cc**4,
                ],
                0.0,
            )
        total, level_sum, noise_sum, squares_sum = totals[:, np.newaxis] - old_terms + new_terms
        uncentred = ~(total > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            base_level = level_sum / total
            base_noise = noise_sum / total**2
            base_squares = squares_sum / total**4
            # Weights d of the contrast: 1 - w_b on the block of the run, -w_k
            # on the other blocks of the baseline.
            own_block_mean = self.block_mean[np.ix_(block, others)]
            own_block_noise = self.block_noise[np.ix_(block, others)]
            d_own = 1 - new_omega / total
            values = (
                d_own[:, np.newaxis] * own_block_mean
                - (mean_total - old_omega[:, np.newaxis] * own_block_mean) / total[:, np.newaxis]
            )
            noise = (d_own**2)[:, np.newaxis] * own_block_noise + (
                noise_total - (old_omega**2)[:, np.newaxis] * own_block_noise
            ) / (total**2)[:, np.newaxis]
            own_tau2 = self.tau2[sums.block_first[block], column]
            model = d_own**2 * own_tau2 + (model_total - old_omega**2 * own_tau2) / total**2
        v, information, members = offset_variances(values, noise, self.min_members, model)
        fallback = ~np.isfinite(v)
        v = np.where(fallback, model, v)
        information = np.where(fallback, np.inf, information)
        variance = own_noise + base_noise + v
        df = satterthwaite_dfs(variance, own_squares + base_squares, information)
        level = own_level - base_level
        se = np.sqrt(variance)
        if uncentred.any():
            alone = own_noise[uncentred] + self.tau2[first[uncentred], column]
            level[uncentred] = own_level[uncentred]
            se[uncentred] = np.sqrt(alone)
            df[uncentred] = satterthwaite_dfs(
                alone, own_squares[uncentred], np.full(int(uncentred.sum()), np.inf)
            )
            members[uncentred] = 0
        return UnitContrasts(level, se, df, members, uncentred)


def run_model(
    ratio: pd.DataFrame,
    pon: PonResult,
    noise: NoiseModel,
    segmentation: SegmentResult,
    config: CallConfig,
) -> tuple[RunSums, Contraster, np.ndarray]:
    """The sums and contrasts of a run under the model of the segmentation,
    and the degrees of freedom of the standard deviation of each ratio
    (targets in rows, samples in columns)."""
    sd_df = noise_df(noise)
    sums = RunSums(
        ratio.to_numpy(dtype=float),
        segmentation.sigma,
        segmentation.sample_rho,
        segmentation.blocks,
        sd_df,
    )
    in_pon = pon.samples.loc[list(ratio.columns), "in_pon"].to_numpy(dtype=bool)
    contraster = Contraster(sums, segmentation.sample_tau2, in_pon, config.min_contrast_members)
    return sums, contraster, sd_df


# --- single targets -----------------------------------------------------------------


def noise_df(noise: NoiseModel) -> np.ndarray:
    """Degrees of freedom of the standard deviation of each ratio (targets in
    rows, samples in columns): those of the variance of its target, plus the
    prior's when it is moderated (empirical Bayes, section 8), the members
    other than itself for a PoN member; between 1 and MAX_DF (MAX_DF where
    undefined)."""
    df = noise.df.to_numpy(dtype=float)
    return np.clip(np.where(np.isnan(df), MAX_DF, df), 1.0, MAX_DF)


class PieceTerms(NamedTuple):
    """Terms of the shift of each target from the other targets of its piece
    (:func:`deletion_residuals`), in one sample.

    Each piece is a run of targets of one block, with inverse covariance Q =
    W' W (W, the whitening of the chain, has two non-zero terms per column).
    For target i of a piece: ``diagonal`` = W[i, i]; ``lower`` = W[i + 1, i]
    (0 for the last target of a piece); ``projection`` = (Q 1)_i; ``total`` =
    1' Q 1 of its piece; ``information`` = e_i' M e_i and ``numerator`` =
    e_i' M x, with M = Q - Q 1 1' Q / 1' Q 1. ``head`` and ``tail`` mark the
    first and last targets of the pieces, ``usable`` the targets whose shift
    is estimable. The limits of detection (``ifcnv.lod``) use the same terms.
    """

    rows: np.ndarray
    head: np.ndarray
    tail: np.ndarray
    diagonal: np.ndarray
    lower: np.ndarray
    projection: np.ndarray
    total: np.ndarray
    information: np.ndarray
    numerator: np.ndarray
    usable: np.ndarray


def piece_terms(sums: RunSums, column: int, pieces: Ranges) -> PieceTerms:
    """Terms of the targets of the pieces of two targets or more without a
    missing value, in sample ``column`` (:class:`PieceTerms`)."""
    rows_list = []
    piece_list = []
    for k, (first, last) in enumerate(pieces):
        if last > first and not sums.bad[first : last + 1, column].any():
            rows_list.append(np.arange(first, last + 1))
            piece_list.append(np.full(last - first + 1, k))
    if not rows_list:
        empty = np.zeros(0)
        flags = np.zeros(0, dtype=bool)
        rows = np.zeros(0, dtype=np.intp)
        return PieceTerms(rows, flags, flags, empty, empty, empty, empty, empty, empty, flags)
    rows = np.concatenate(rows_list)
    piece = np.concatenate(piece_list)
    head = np.concatenate([[True], piece[1:] != piece[:-1]])
    tail = np.concatenate([piece[1:] != piece[:-1], [True]])
    inverse = sums.inverse[rows, column]
    w = np.where(head, sums.u[rows, column], sums.w[rows, column])
    c = np.where(head, inverse, sums.c[rows, column])
    starts = np.flatnonzero(head)
    total_cw = np.add.reduceat(c * w, starts)
    total_cc = np.add.reduceat(c * c, starts)
    index = np.cumsum(head) - 1
    residual = w - c * (total_cw / total_cc)[index]
    # W[i, i]: the coefficient of x_i in its own whitened term; W[i + 1, i]: in
    # the next one.
    rho_before = np.where(head, 0.0, sums.rho[np.maximum(rows - 1, 0), column])
    rho_after = np.where(tail, 0.0, sums.rho[np.minimum(rows, len(sums.rho) - 1), column])
    diagonal = inverse / np.sqrt(1 - rho_before**2)
    lower = -rho_after * inverse / np.sqrt(1 - rho_after**2)
    residual_next = np.where(tail, 0.0, np.roll(residual, -1))
    c_next = np.where(tail, 0.0, np.roll(c, -1))
    numerator = diagonal * residual + lower * residual_next
    projection = diagonal * c + lower * c_next
    total = total_cc[index]
    information = diagonal**2 + lower**2 - projection**2 / total
    usable = information > 1e-12 * (diagonal**2 + lower**2)
    return PieceTerms(
        rows, head, tail, diagonal, lower, projection, total, information, numerator, usable
    )


def deletion_residuals(
    sums: RunSums, column: int, pieces: Ranges
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Shift of each target from the other targets of its piece.

    Each piece is a run of targets of one block. For target i, x = mu 1 +
    delta e_i + noise (the chain of the noise model); the generalised least
    squares estimate of delta, with mu free, is e_i' M x / e_i' M e_i, with
    M = Q - Q 1 1' Q / 1' Q 1 and Q the inverse covariance of the piece, and
    its variance 1 / e_i' M e_i. The whitening W (Q = W' W) has two non-zero
    terms per column, so that the statistics of all targets cost O(n)
    (:func:`piece_terms`).

    Returns:
        The rows tested (in pieces of two targets or more, without a missing
        value), delta and its standard error.
    """
    terms = piece_terms(sums, column, pieces)
    with np.errstate(divide="ignore", invalid="ignore"):
        delta = terms.numerator / terms.information
        se = 1 / np.sqrt(terms.information)
    usable = terms.usable
    return terms.rows[usable], delta[usable], se[usable]


# --- copy-number states ----------------------------------------------------------------


@dataclass(frozen=True)
class State:
    """Copy-number state of a change of ``level`` (log2, against the baseline)."""

    copy_number: float
    copy_number_low: float
    copy_number_high: float
    cn: float
    cn_probability: float
    label: str
    neutral: bool
    intermediate: bool


def normal_copy_number(sex_chromosome: bool, x_group: str) -> int:
    """Normal copy number of a target in a sample: 1 on the sex chromosomes of
    a sample of the low X dosage group, 2 otherwise."""
    return 1 if sex_chromosome and x_group == "low" else 2


def neutral_band(ploidy: int, config: CallConfig) -> tuple[float, float]:
    """Germline profile: the log2 levels that :func:`germline_state` calls
    neutral, [low, high], within ``intermediate_copies`` of the normal copy
    number ``ploidy``, once their 95 % confidence interval excludes 0 (always
    the case for a significant test when alpha / (6 K) < 0.025, K being the
    number of tests)."""
    margin = config.intermediate_copies
    return math.log2((ploidy - margin) / ploidy), math.log2((ploidy + margin) / ploidy)


def germline_state(level: float, se: float, df: float, ploidy: int, config: CallConfig) -> State:
    """Integer copy number nearest to ploidy x 2^level, the probability that
    the true copy number rounds to it (flat prior on the log2 level), and
    whether the change is intermediate. ``max_copies`` stands for that many
    copies or more: above it, no change is intermediate."""
    q = _student_quantile(0.975, df)
    copy_number = ploidy * 2.0**level
    low, high = ploidy * 2.0 ** (level - q * se), ploidy * 2.0 ** (level + q * se)
    cn = 0 if copy_number < 0.5 else min(int(math.floor(copy_number + 0.5)), config.max_copies)
    lower = -math.inf if cn == 0 else math.log2((cn - 0.5) / ploidy)
    upper = math.inf if cn == config.max_copies else math.log2((cn + 0.5) / ploidy)
    if df >= MAX_DF:
        cdf = stats.norm.cdf
        probability = float(cdf((upper - level) / se) - cdf((lower - level) / se))
    else:
        probability = float(
            stats.t.cdf((upper - level) / se, df) - stats.t.cdf((lower - level) / se, df)
        )
    expected = math.log2(cn / ploidy) if cn > 0 else -math.inf
    intermediate = (
        cn > 0
        and copy_number < config.max_copies
        and abs(copy_number - cn) > config.intermediate_copies
        and not level - q * se <= expected <= level + q * se
    )
    neutral = cn == ploidy and not intermediate
    if cn == 0:
        label = "deep_deletion"
    elif cn < ploidy or (cn == ploidy and intermediate and copy_number < ploidy):
        label = "loss"
    elif cn == ploidy and not intermediate:
        label = "neutral"
    elif cn < 2 * ploidy:
        label = "gain"
    else:
        label = "amplification"
    return State(copy_number, low, high, float(cn), probability, label, neutral, intermediate)


def somatic_class(log2: float, thresholds: Sequence[float]) -> str:
    """Class of a log2 ratio: up to the first threshold a deep deletion, up to
    the second a loss... above the last one an amplification (CNVkit)."""
    for label, bound in zip(CLASSES, thresholds, strict=False):
        if log2 <= bound:
            return label
    return CLASSES[-1]


def purity_corrected(level: float, purity: float) -> float:
    """Ratio of the tumour cells alone: the observed ratio 2^level mixes a
    fraction ``purity`` of tumour cells with normal cells of ratio 1."""
    return (2.0**level - (1 - purity)) / purity


def somatic_state(
    level: float, se: float, df: float, ploidy: int, purity: float, config: CallConfig
) -> State:
    """Class of a change from its log2 ratio, corrected for purity."""
    q = _student_quantile(0.975, df)
    ratio = purity_corrected(level, purity)
    corrected = math.log2(ratio) if ratio > 0 else -math.inf
    label = somatic_class(corrected, config.thresholds)
    low = ploidy * max(purity_corrected(level - q * se, purity), 0.0)
    high = ploidy * max(purity_corrected(level + q * se, purity), 0.0)
    copy_number = ploidy * max(ratio, 0.0)
    return State(copy_number, low, high, math.nan, math.nan, label, label == "neutral", False)


# --- inputs -------------------------------------------------------------------------


def read_purity(path: str | Path) -> pd.Series:
    """Purity of samples, from a tab-separated file with the columns ``sample``
    and ``purity`` (a fraction in (0, 1])."""
    path = Path(path)
    try:
        with open_text(path) as handle:
            table = pd.read_csv(handle, sep="\t", dtype={"sample": str})
    except OSError as exc:
        raise InputError(f"cannot read {path}: {exc.strerror or exc}") from None
    except (pd.errors.ParserError, UnicodeDecodeError, ValueError) as exc:
        raise InputError(f"cannot parse {path}: {exc}") from None
    missing = {"sample", "purity"} - set(table.columns)
    if missing:
        raise InputError(f"{path} lacks the columns {', '.join(sorted(missing))}")
    if table["sample"].duplicated().any():
        raise InputError(f"{path} lists a sample twice")
    purity = pd.to_numeric(table["purity"], errors="coerce")
    invalid = ~((purity > 0) & (purity <= 1))
    if invalid.any():
        row = table[invalid].iloc[0]
        raise InputError(
            f"{path}: the purity of {row['sample']} must be in (0, 1], got {row['purity']!r}"
        )
    return pd.Series(purity.to_numpy(dtype=float), index=table["sample"], name="purity")


def read_annotation(path: str | Path) -> pd.DataFrame:
    """Features to report (BED: chrom, start, end, name), overlaps and
    duplicates allowed."""
    path = Path(path)
    rows = []
    try:
        with open_text(path) as handle:
            for number, line in enumerate(handle, start=1):
                line = line.rstrip("\r\n")
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.split("\t")
                if len(fields) < 4:
                    raise InputError(
                        f"{path}, line {number}: expected 4 tab-separated columns "
                        "(chrom, start, end, name)"
                    )
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError:
                    if not rows:
                        continue
                    raise InputError(
                        f"{path}, line {number}: start and end must be integers"
                    ) from None
                rows.append((fields[0].strip(), start, end, fields[3].strip()))
    except OSError as exc:
        raise InputError(f"cannot read {path}: {exc.strerror or exc}") from None
    except UnicodeDecodeError:
        raise InputError(f"{path} is not a text BED file") from None
    if not rows:
        raise InputError(f"{path} contains no feature")
    table = pd.DataFrame(rows, columns=["chrom", "start", "end", "name"])
    return table.sort_values(["chrom", "start", "end"], kind="stable").reset_index(drop=True)


def overlapping_names(annotation: pd.DataFrame, chrom: str, start: int, end: int) -> str:
    """Names of the features that overlap [start, end), in genomic order,
    each once; a long list is shortened to its first and last names."""
    on = annotation[annotation["chrom"] == chrom]
    hits = on[(on["start"] < end) & (on["end"] > start)]
    names = list(dict.fromkeys(hits["name"]))
    if len(names) > MAX_ANNOTATION_NAMES:
        return f"{names[0]},...,{names[-1]} ({len(names)} features)"
    return ",".join(names)


# --- the run ------------------------------------------------------------------------


@dataclass(frozen=True)
class CallResult:
    """Calls of a run.

    Attributes:
        calls: One row per call, with the columns of ``CALL_COLUMNS``.
        segments: The segment table, with the columns of ``TEST_COLUMNS``:
            the level of each segment against the baseline of its sample,
            its standard error, t, degrees of freedom, PoN members that gave
            the variance of the offsets, the p-value adjusted by Bonferroni
            (over the segments of the sample, x the parts of alpha) and
            whether it is significant.
        samples: One row per sample, with the columns of ``SAMPLE_COLUMNS``.
        genes: One row per sample and gene (region of the target names): the
            level of the gene against the baseline, without a correction for
            multiple tests.
        arms: One row per sample and covered arm, with the columns of
            ``ARM_TEST_COLUMNS``: the test of its level (empty when it was not
            tested in that sample).
        bounds: Positions, in the target table, of the first and last targets
            of each call (one row per row of ``calls``).
        baselines: Targets of the baseline of each sample (its neutral
            autosomal targets), as ranges of positions in the target table.
        alpha_parts: Parts of alpha (Bonferroni): 3, or 4 with arms.
    """

    calls: pd.DataFrame
    segments: pd.DataFrame
    samples: pd.DataFrame
    genes: pd.DataFrame
    bounds: np.ndarray
    baselines: Mapping[str, Ranges] = field(default_factory=dict)
    arms: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=ARM_TEST_COLUMNS))
    alpha_parts: int = ALPHA_PARTS


def run_arms(targets: pd.DataFrame, config: CallConfig, blocks: np.ndarray) -> Arms | None:
    """The chromosome arms of a run (``ifcnv.arms``), or None without a genome
    build."""
    if config.genome is None:
        return None
    return target_arms(targets, config.genome, blocks, config.min_arm_coverage)


def alpha_parts(arms: Arms | None) -> int:
    """Parts of alpha (Bonferroni): the breakpoints within genes, the levels
    of genes and segments, single targets, and the levels of arms when the
    panel covers at least one."""
    covered = arms is not None and bool(arms.table["covered"].any())
    return ALPHA_PARTS + int(covered)


def _p_values(level: np.ndarray, se: np.ndarray, df: np.ndarray) -> np.ndarray:
    """Two-sided p-values of level / se against Student's t with ``df``
    degrees of freedom (normal from ``MAX_DF``), as :attr:`Contrast.p`."""
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(se > 0, np.abs(level / se), np.nan)
    df = np.asarray(df, dtype=float)
    p = np.where(df >= MAX_DF, 2 * stats.norm.sf(t), 2 * stats.t.sf(t, np.clip(df, 1.0, MAX_DF)))
    return np.where(np.isfinite(t), p, np.nan)


def _unit_contrasts(
    contraster: Contraster, column: int, first: np.ndarray, last: np.ndarray, baseline: Ranges
) -> UnitContrasts:
    """:meth:`Contraster.unit_contrasts`, or one contrast at a time when a
    block of the baseline has a missing value."""
    tests = contraster.unit_contrasts(column, first, last, baseline)
    if tests is not None:
        return tests
    contrasts = [
        contraster.contrast(column, [(int(a), int(b))], subtract_ranges(baseline, [(a, b)]))
        for a, b in zip(first, last, strict=True)
    ]
    return UnitContrasts(
        level=np.array([c.level for c in contrasts]),
        se=np.array([c.se for c in contrasts]),
        df=np.array([c.df for c in contrasts]),
        members=np.array([c.members for c in contrasts], dtype=int),
        uncentred=np.array([c.uncentred for c in contrasts], dtype=bool),
    )


class _LevelTests(NamedTuple):
    """The tests of a sample once its baseline is set (:func:`_test_levels`)."""

    neutral: Ranges
    units: UnitContrasts
    p_units: np.ndarray
    arms: list[Contrast | None]
    arm_members: list[Ranges]
    p_arms: np.ndarray
    iterations: int
    converged: bool


def _test_levels(
    contraster: Contraster,
    column: int,
    first: np.ndarray,
    last: np.ndarray,
    autosomal: np.ndarray,
    unit_arm: np.ndarray,
    arm_bounds: Sequence[tuple[int, int]],
    initial: np.ndarray,
    config: CallConfig,
    parts: int,
) -> _LevelTests:
    """Test every unit (gene or segment) and covered arm of a sample against
    its baseline, re-estimating the baseline without the significant ones
    until they no longer change.

    The baseline is made of the autosomal units that are neither significant
    nor in a significant arm. An arm is tested on its units that are not
    significant, when they come from at least two blocks. The first baseline
    leaves out the units in ``initial``, unless no autosomal unit would be
    left.
    """
    k = len(first)
    unit_block = contraster.sums.block[first]
    significant = np.asarray(initial, dtype=bool).copy()
    if not (autosomal & ~significant).any():
        significant[:] = False
    arm_significant = np.zeros(len(arm_bounds), dtype=bool)

    def in_arms(selected: np.ndarray) -> np.ndarray:
        if not len(selected):
            return np.zeros(k, dtype=bool)
        return (unit_arm >= 0) & selected[np.maximum(unit_arm, 0)]

    converged = False
    iterations = 0
    while True:
        iterations += 1
        kept = autosomal & ~significant & ~in_arms(arm_significant)
        neutral = merge_ranges([(int(first[i]), int(last[i])) for i in np.flatnonzero(kept)])
        units = _unit_contrasts(contraster, column, first, last, neutral)
        p = _p_values(units.level, units.se, units.df)
        p_units = np.minimum(1.0, parts * k * np.nan_to_num(p, nan=1.0))
        arms: list[Contrast | None] = []
        arm_members: list[Ranges] = []
        for a, bounds in enumerate(arm_bounds):
            members = np.flatnonzero((unit_arm == a) & ~significant)
            if len(np.unique(unit_block[members])) < 2:
                arms.append(None)
                arm_members.append([])
                continue
            ranges = [(int(first[i]), int(last[i])) for i in members]
            arms.append(contraster.contrast(column, ranges, subtract_ranges(neutral, [bounds])))
            arm_members.append(ranges)
        tested = np.array([test is not None for test in arms], dtype=bool)
        p_arm = np.array([math.nan if test is None else test.p for test in arms], dtype=float)
        p_arms = np.where(
            tested,
            np.minimum(1.0, parts * int(tested.sum()) * np.nan_to_num(p_arm, nan=1.0)),
            np.nan,
        )
        new = p_units < config.alpha
        new_arms = np.nan_to_num(p_arms, nan=1.0) < config.alpha
        if (new == significant).all() and (new_arms == arm_significant).all():
            converged = True
            break
        if iterations >= config.max_iterations:
            break
        if not (autosomal & ~new & ~in_arms(new_arms)).any():
            break
        significant, arm_significant = new, new_arms
    return _LevelTests(neutral, units, p_units, arms, arm_members, p_arms, iterations, converged)


def _region_ranges(targets: pd.DataFrame) -> list[tuple[str, str, Ranges]]:
    """Genes (region, chromosome) and the ranges of their targets; targets
    without a gene are left out."""
    keys = pd.MultiIndex.from_arrays([targets["region"].astype(str), targets["chrom"]])
    result = []
    for (region, chrom), positions in pd.Series(np.arange(len(targets)), index=keys).groupby(
        level=[0, 1], sort=False
    ):
        if region == "":
            continue
        mask = np.zeros(len(targets), dtype=bool)
        mask[positions.to_numpy()] = True
        result.append((str(region), str(chrom), mask_ranges(mask)))
    return result


def _join_exons(names: Sequence[str], regions: Sequence[str], config: TargetConfig) -> str:
    """First and last exons of each gene of a call, in genomic order."""
    if config.exon_field is None:
        return ""
    by_gene: dict[str, list[str]] = {}
    for name, region in zip(names, regions, strict=True):
        if region == "":
            continue
        exon = exon_of(name, config)
        if exon is not None:
            by_gene.setdefault(region, []).append(exon)
    parts = []
    for exons in by_gene.values():
        parts.append(exons[0] if exons[0] == exons[-1] else f"{exons[0]}-{exons[-1]}")
    return ",".join(parts)


def call_run(
    ratio: pd.DataFrame,
    targets: pd.DataFrame,
    pon: PonResult,
    noise: NoiseModel,
    segmentation: SegmentResult,
    config: CallConfig | None = None,
    *,
    target_config: TargetConfig | None = None,
    purity: Mapping[str, float] | None = None,
    annotation: pd.DataFrame | None = None,
) -> CallResult:
    """Call the copy-number changes of every sample of a run.

    Args:
        ratio: log2 ratios against the PoN (:attr:`PonResult.log2_ratio`).
        targets: Target table of the rows, in genomic order.
        pon: The panel of normals.
        noise: The noise model.
        segmentation: The segments, from :func:`ifcnv.segment.segment_run`
            with alpha / :func:`alpha_parts` (``CallConfig.segment_config``).
        config: Parameters of the calls.
        target_config: How target names give exons.
        purity: Somatic profile: purity of samples (1 for those missing).
        annotation: Features to report for each call (:func:`read_annotation`).
    """
    config = config or CallConfig()
    target_config = target_config or TargetConfig()
    if purity and config.profile != "somatic":
        raise InputError("a purity applies to the somatic profile only")
    purity = dict(purity or {})
    samples = list(ratio.columns)
    unknown = sorted(set(purity) - set(samples))
    if unknown:
        log.warning("Purity given for samples not in the run: %s", ", ".join(unknown))

    arms = run_arms(targets, config, segmentation.blocks)
    parts = alpha_parts(arms)
    if not math.isclose(segmentation.alpha, config.alpha / parts, rel_tol=1e-9):
        log.warning(
            "The breakpoints were calibrated at alpha = %g, not alpha / %d = %g: the error "
            "rate of a sample is not %g",
            segmentation.alpha,
            parts,
            config.alpha / parts,
            config.alpha,
        )
    covered = (
        arms.table[arms.table["covered"]].reset_index(drop=True)
        if arms is not None
        else pd.DataFrame(columns=list(ARM_COLUMNS))
    )
    arm_bounds = [(int(a), int(b)) for a, b in zip(covered["first"], covered["last"], strict=True)]
    if arms is not None:
        log.info(
            "Chromosome arms (%s): %d of %d with targets covered (%s)",
            config.genome,
            len(covered),
            len(arms.table),
            ", ".join(covered["arm"]) if len(covered) else "none",
        )
    # Arm of each target, as a row of ``covered`` (-1: none, or not covered).
    target_arm = np.full(len(targets), -1, dtype=np.intp)
    for a, (arm_first, arm_last) in enumerate(arm_bounds):
        target_arm[arm_first : arm_last + 1] = a

    sums, contraster, sd_df = run_model(ratio, pon, noise, segmentation, config)
    in_pon = pon.samples.loc[samples, "in_pon"].to_numpy(dtype=bool)
    factors = noise.factors.reindex(samples).to_numpy(dtype=float)
    x_groups = pon.samples.loc[samples, "x_group"].astype(str).to_numpy()
    chrom = targets["chrom"].to_numpy()
    starts = targets["start"].to_numpy()
    ends = targets["end"].to_numpy()
    regions = targets["region"].astype(str).to_numpy()
    sex = np.array([is_sex_chromosome(c) for c in chrom], dtype=bool)
    autosomal_targets = autosomal_mask(targets)
    hypervariable = np.zeros(len(targets), dtype=bool)
    flagged = noise.targets.loc[noise.targets["hypervariable"].astype(bool), "target"]
    hypervariable[flagged.to_numpy(dtype=np.intp)] = True
    blocks = segmentation.blocks
    block_first = sums.block_first[sums.block]
    block_last = sums.block_last[sums.block]

    segments = segmentation.segments
    sample_of_segment = segments["sample"].to_numpy()
    test_values = {column: np.full(len(segments), np.nan) for column in TEST_COLUMNS}
    test_values["significant"] = np.zeros(len(segments), dtype=bool)
    test_values["offset_members"] = np.zeros(len(segments), dtype=int)

    def ploidy(row: int, column: int) -> int:
        return normal_copy_number(bool(sex[row]), x_groups[column])

    def state(level: float, se: float, df: float, row: int, column: int) -> State:
        if config.profile == "germline":
            return germline_state(level, se, df, ploidy(row, column), config)
        return somatic_state(
            level, se, df, ploidy(row, column), purity.get(samples[column], 1.0), config
        )

    call_rows: list[dict] = []
    sample_rows: list[dict] = []
    gene_rows: list[dict] = []
    arm_rows: list[dict] = []
    baselines: dict[str, Ranges] = {}
    alpha = config.alpha
    genes = _region_ranges(targets)
    for column, name in enumerate(samples):
        rows = np.flatnonzero(sample_of_segment == name)
        bounds = segmentation.bounds[rows]
        sample_flags = []
        if factors[column] > config.max_noise_factor:
            sample_flags.append("noisy")
        if in_pon[column]:
            sample_flags.append("pon_member")
        if not len(rows):
            sample_rows.append(
                {
                    "sample": name,
                    "in_pon": bool(in_pon[column]),
                    "noise_factor": factors[column],
                    "purity": purity.get(name, math.nan),
                    "segments": 0,
                    "significant": 0,
                    "iterations": 0,
                    "converged": False,
                    "baseline": math.nan,
                    "baseline_se": math.nan,
                    "neutral_share": math.nan,
                    "single_tests": 0,
                    "calls": 0,
                    "flags": ",".join(sample_flags),
                }
            )
            continue
        first, last = bounds[:, 0], bounds[:, 1]
        autosomal = autosomal_targets[first]
        # First baseline: without the units significant against 0, the centre
        # of the median-of-ratios normalisation (robust to a minority of
        # changed targets).
        t0 = segments["t"].to_numpy(dtype=float)[rows]
        p0 = 2 * stats.norm.sf(np.abs(np.nan_to_num(t0, nan=0.0)))
        initial = parts * len(rows) * p0 < alpha
        tests = _test_levels(
            contraster,
            column,
            first,
            last,
            autosomal,
            target_arm[first],
            arm_bounds,
            initial,
            config,
            parts,
        )
        neutral = tests.neutral
        units = tests.units
        significant = tests.p_units < alpha
        baselines[name] = neutral
        if not tests.converged:
            sample_flags.append("unstable")
        autosomal_count = int(np.sum((last - first + 1)[autosomal]))
        neutral_count = sum(b - a + 1 for a, b in neutral)
        neutral_share = neutral_count / autosomal_count if autosomal_count else math.nan
        if not neutral_share >= config.min_neutral_share:
            sample_flags.append("baseline")
        baseline_level, baseline_se = math.nan, math.nan
        neutral_parts = sums.parts(neutral, column)
        if neutral_parts is not None:
            baseline = contraster.level(neutral_parts, column)
            baseline_level, baseline_se = baseline.level, math.sqrt(baseline.variance)

        with np.errstate(divide="ignore", invalid="ignore"):
            test_values["log2_recentred"][rows] = units.level
            test_values["se_recentred"][rows] = units.se
            test_values["t_recentred"][rows] = units.level / units.se
            test_values["df_recentred"][rows] = units.df
        test_values["offset_members"][rows] = units.members
        test_values["p_adjusted"][rows] = tests.p_units
        test_values["significant"][rows] = significant

        # Calls from units (genes and segments of genes): significant and not
        # neutral; adjacent ones in the same state are merged.
        whole_gene = (
            (first == block_first[first]) & (last == block_last[first]) & (regions[first] != "")
        )
        events: list[dict] = []
        for i in np.flatnonzero(significant):
            current = state(
                float(units.level[i]), float(units.se[i]), float(units.df[i]), int(first[i]), column
            )
            if current.neutral:
                continue
            copies = current.cn if config.profile == "germline" else 0.0
            key = (chrom[first[i]], current.label, copies, units.level[i] < 0)
            if events and events[-1]["key"] == key and events[-1]["index"][-1] == i - 1:
                events[-1]["index"].append(int(i))
            else:
                events.append({"key": key, "index": [int(i)]})
        for event in events:
            index = event["index"]
            ranges = [(int(first[i]), int(last[i])) for i in index]
            a, b = ranges[0][0], ranges[-1][1]
            if len(index) == 1:
                i = index[0]
                test = Contrast(
                    float(units.level[i]),
                    float(units.se[i]),
                    float(units.df[i]),
                    int(units.members[i]),
                    bool(units.uncentred[i]),
                )
            else:
                test = contraster.contrast(column, ranges, subtract_ranges(neutral, ranges))
            current = state(test.level, test.se, test.df, a, column)
            flags = list(sample_flags)
            if test.uncentred:
                flags.append("uncentred")
            source = "gene" if whole_gene[index].all() else "segment"
            call_rows.append(
                _call_record(
                    name,
                    a,
                    b,
                    source,
                    len(index),
                    test.level,
                    test.se,
                    test.df,
                    float(max(tests.p_units[i] for i in index)),
                    current,
                    flags,
                )
            )

        # Calls from arms: significant and not neutral; the two arms of a
        # chromosome in the same state are merged.
        arm_events: list[dict] = []
        for a, test in enumerate(tests.arms):
            p_adjusted = tests.p_arms[a]
            significant_arm = test is not None and p_adjusted < alpha
            on_arm = target_arm[first] == a
            members = tests.arm_members[a]
            arm_rows.append(
                {
                    "sample": name,
                    "arm": covered.loc[a, "arm"],
                    "chrom": covered.loc[a, "chrom"],
                    "start": int(starts[arm_bounds[a][0]]),
                    "end": int(ends[arm_bounds[a][1]]),
                    "coverage": float(covered.loc[a, "coverage"]),
                    "units": int(on_arm.sum()),
                    "significant_units": int((on_arm & significant).sum()),
                    "targets": sum(last_row - first_row + 1 for first_row, last_row in members),
                    "blocks": len({int(blocks[first_row]) for first_row, _ in members}),
                    "log2_ratio": math.nan if test is None else test.level,
                    "se": math.nan if test is None else test.se,
                    "t": math.nan if test is None else test.t,
                    "df": math.nan if test is None else test.df,
                    "p_adjusted": p_adjusted,
                    "significant": bool(significant_arm),
                }
            )
            if not significant_arm:
                continue
            current = state(test.level, test.se, test.df, arm_bounds[a][0], column)
            if current.neutral:
                continue
            copies = current.cn if config.profile == "germline" else 0.0
            key = (covered.loc[a, "chrom"], current.label, copies, test.level < 0)
            if arm_events and arm_events[-1]["key"] == key and arm_events[-1]["index"][-1] == a - 1:
                arm_events[-1]["index"].append(a)
            else:
                arm_events.append({"key": key, "index": [a]})
        for event in arm_events:
            index = event["index"]
            a, b = arm_bounds[index[0]][0], arm_bounds[index[-1]][1]
            if len(index) == 1:
                test = tests.arms[index[0]]
            else:
                ranges = [r for i in index for r in tests.arm_members[i]]
                removed = [arm_bounds[i] for i in index]
                test = contraster.contrast(column, ranges, subtract_ranges(neutral, removed))
            current = state(test.level, test.se, test.df, a, column)
            flags = list(sample_flags)
            if test.uncentred:
                flags.append("uncentred")
            call_rows.append(
                _call_record(
                    name,
                    a,
                    b,
                    "arm",
                    sum(len(tests.arm_members[i]) for i in index),
                    test.level,
                    test.se,
                    test.df,
                    float(max(tests.p_arms[i] for i in index)),
                    current,
                    flags,
                )
            )

        # Single targets: within runs of neutral targets of one block, outside
        # significant units.
        quiet = merge_ranges([(int(first[i]), int(last[i])) for i in np.flatnonzero(~significant)])
        run_first, run_last = sums.block_runs(quiet)
        pieces = list(zip(run_first.tolist(), run_last.tolist(), strict=True))
        tested, delta, se = deletion_residuals(sums, column, pieces)
        n_tests = len(tested)
        if n_tests:
            # Student's t with the degrees of freedom of the target's standard
            # deviation, which Bonferroni over hundreds of targets takes far in
            # the tail.
            z = delta / se
            df_single = sd_df[tested, column]
            p_single = np.minimum(1.0, parts * n_tests * 2 * stats.t.sf(np.abs(z), df_single))
            for k in np.flatnonzero(p_single < alpha):
                row = int(tested[k])
                df_row = float(df_single[k])
                current = state(float(delta[k]), float(se[k]), df_row, row, column)
                if current.neutral:
                    continue
                call_rows.append(
                    _call_record(
                        name,
                        row,
                        row,
                        "target",
                        0,
                        float(delta[k]),
                        float(se[k]),
                        df_row,
                        float(p_single[k]),
                        current,
                        list(sample_flags),
                    )
                )

        gene_rows += _gene_levels(
            contraster, sums, column, name, genes, neutral, starts, ends, state
        )

        sample_rows.append(
            {
                "sample": name,
                "in_pon": bool(in_pon[column]),
                "noise_factor": factors[column],
                "purity": purity.get(name, math.nan),
                "segments": len(rows),
                "significant": int(significant.sum()),
                "iterations": tests.iterations,
                "converged": tests.converged,
                "baseline": baseline_level,
                "baseline_se": baseline_se,
                "neutral_share": neutral_share,
                "single_tests": n_tests,
                "calls": 0,
                "flags": ",".join(sample_flags),
            }
        )

    calls = pd.DataFrame(call_rows)
    if calls.empty:
        calls = pd.DataFrame(columns=list(CALL_COLUMNS))
        call_bounds = np.empty((0, 2), dtype=np.intp)
    else:
        arm_label = np.full(len(targets), "", dtype=object) if arms is None else arms.label
        _annotate(calls, targets, target_config, hypervariable, annotation, arm_label)
        _flag_recurrent(calls, config.recurrent_samples)
        calls = calls.sort_values(["sample", "first", "source"], kind="stable").reset_index(
            drop=True
        )
        call_bounds = calls[["first", "last"]].to_numpy(dtype=np.intp)
        calls = calls[list(CALL_COLUMNS)]
    sample_table = pd.DataFrame(sample_rows).set_index("sample")
    counts = calls["sample"].value_counts() if len(calls) else pd.Series(dtype=int)
    sample_table["calls"] = counts.reindex(sample_table.index).fillna(0).astype(int)
    sample_table = sample_table[list(SAMPLE_COLUMNS)]
    segment_table = segments.assign(**test_values)
    gene_table = pd.DataFrame(gene_rows, columns=list(GENE_COLUMNS))
    arm_table = pd.DataFrame(arm_rows, columns=list(ARM_TEST_COLUMNS))
    log.info(
        "Calls: %d in %d of %d samples (%d from single targets, %d from arms); PoN members "
        "with a call: %d",
        len(calls),
        int((sample_table["calls"] > 0).sum()),
        len(sample_table),
        int((calls["source"] == "target").sum()) if len(calls) else 0,
        int((calls["source"] == "arm").sum()) if len(calls) else 0,
        int(((sample_table["calls"] > 0) & sample_table["in_pon"]).sum()),
    )
    return CallResult(
        calls=calls,
        segments=segment_table,
        samples=sample_table,
        genes=gene_table,
        bounds=call_bounds,
        baselines=baselines,
        arms=arm_table,
        alpha_parts=parts,
    )


def _gene_levels(
    contraster: Contraster,
    sums: RunSums,
    column: int,
    name: str,
    genes: list[tuple[str, str, Ranges]],
    neutral: Ranges,
    starts: np.ndarray,
    ends: np.ndarray,
    state,
) -> list[dict]:
    """The level of every gene of one sample against its final baseline: the
    genes that are one block without a missing value at once, the others one
    at a time."""
    covered_genes = []
    for region, gene_chrom, ranges in genes:
        covered = [(a, b) for a, b in ranges if not sums.bad[a : b + 1, column].any()]
        if covered:
            covered_genes.append((region, gene_chrom, covered))
    single = [
        g
        for g, (_, _, covered) in enumerate(covered_genes)
        if len(covered) == 1 and sums.block[covered[0][0]] == sums.block[covered[0][1]]
    ]
    levels: dict[int, Contrast] = {}
    if single:
        first = np.array([covered_genes[g][2][0][0] for g in single], dtype=np.intp)
        last = np.array([covered_genes[g][2][0][1] for g in single], dtype=np.intp)
        tests = _unit_contrasts(contraster, column, first, last, neutral)
        for k, g in enumerate(single):
            levels[g] = Contrast(
                float(tests.level[k]),
                float(tests.se[k]),
                float(tests.df[k]),
                int(tests.members[k]),
                bool(tests.uncentred[k]),
            )
    rows = []
    for g, (region, gene_chrom, covered) in enumerate(covered_genes):
        test = levels.get(g)
        if test is None:
            test = contraster.contrast(column, covered, subtract_ranges(neutral, covered))
        first = covered[0][0]
        current = state(test.level, test.se, test.df, first, column)
        rows.append(
            {
                "sample": name,
                "gene": region,
                "chrom": gene_chrom,
                "start": int(starts[first]),
                "end": int(ends[covered[-1][1]]),
                "targets": sum(b - a + 1 for a, b in covered),
                "log2_ratio": test.level,
                "se": test.se,
                "t": test.t,
                "df": test.df,
                "copy_number": current.copy_number,
                "flags": "uncentred" if test.uncentred else "",
            }
        )
    return rows


def _call_record(
    sample: str,
    first: int,
    last: int,
    source: str,
    segments: int,
    level: float,
    se: float,
    df: float,
    p_adjusted: float,
    state: State,
    flags: list[str],
) -> dict:
    if state.intermediate:
        flags = [*flags, "intermediate"]
    return {
        "sample": sample,
        "first": first,
        "last": last,
        "source": source,
        "segments": segments,
        "log2_ratio": level,
        "se": se,
        "t": level / se,
        "df": df,
        "p_adjusted": p_adjusted,
        "type": "DEL" if level < 0 else "DUP",
        "copy_number": state.copy_number,
        "copy_number_low": state.copy_number_low,
        "copy_number_high": state.copy_number_high,
        "cn": state.cn,
        "cn_probability": state.cn_probability,
        "class": state.label,
        "flags": flags,
    }


def _annotate(
    calls: pd.DataFrame,
    targets: pd.DataFrame,
    target_config: TargetConfig,
    hypervariable: np.ndarray,
    annotation: pd.DataFrame | None,
    arm_label: np.ndarray,
) -> None:
    """Add the coordinates, genes, arms, exons and annotation of each call, and
    the ``hypervariable`` and ``single_target`` flags."""
    chrom = targets["chrom"].to_numpy()
    names = targets["name"].astype(str).to_numpy()
    regions = targets["region"].astype(str).to_numpy()
    first = calls["first"].to_numpy(dtype=np.intp)
    last = calls["last"].to_numpy(dtype=np.intp)
    calls["chrom"] = chrom[first]
    calls["start"] = targets["start"].to_numpy()[first]
    calls["end"] = targets["end"].to_numpy()[last]
    calls["first_target"] = names[first]
    calls["last_target"] = names[last]
    calls["targets"] = last - first + 1
    genes, arms, exons, features, flags = [], [], [], [], []
    for a, b, source, call_flags, c, s, e in zip(
        first,
        last,
        calls["source"],
        calls["flags"],
        calls["chrom"],
        calls["start"],
        calls["end"],
        strict=True,
    ):
        span = slice(a, b + 1)
        genes.append(",".join(g for g in dict.fromkeys(regions[span]) if g))
        arms.append(",".join(arm for arm in dict.fromkeys(arm_label[span]) if arm))
        # The call of an arm covers whole genes: no exons.
        exons.append(
            "" if source == "arm" else _join_exons(names[span], regions[span], target_config)
        )
        features.append("" if annotation is None else overlapping_names(annotation, c, s, e))
        extra = []
        if b == a:
            extra.append("single_target")
        if hypervariable[span].mean() > 0.5:
            extra.append("hypervariable")
        flags.append([*call_flags, *extra])
    calls["genes"] = genes
    calls["arm"] = arms
    calls["exons"] = exons
    calls["annotation"] = features
    calls["flags"] = flags


def _flag_recurrent(calls: pd.DataFrame, min_samples: int) -> None:
    """Flag the calls matched by calls of the same type in at least
    ``min_samples`` samples, their own included; then join the flags. Two calls
    match when they share at least half of the targets of each (50 %
    reciprocal overlap)."""
    recurrent = np.zeros(len(calls), dtype=bool)
    first = calls["first"].to_numpy()
    last = calls["last"].to_numpy()
    size = last - first + 1
    kind = calls["type"].to_numpy()
    sample = calls["sample"].to_numpy()
    for i in range(len(calls)):
        shared = np.minimum(last, last[i]) - np.maximum(first, first[i]) + 1
        match = (kind == kind[i]) & (2 * shared >= size) & (2 * shared >= size[i])
        recurrent[i] = len(set(sample[match])) >= min_samples
    calls["flags"] = [
        ",".join(dict.fromkeys([*flags, *(["recurrent"] if r else [])]))
        for flags, r in zip(calls["flags"], recurrent, strict=True)
    ]
