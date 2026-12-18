"""Intra-run panel of normals (PoN), selected by Isolation Forest.

Each sample is compared with the median of the PoN (at first, all samples).
Three features of its log2 ratios describe how far it is from a normal profile:
its noise, the strongest run of consecutive deviating targets (segment score)
and the lag-1 autocorrelation. An Isolation Forest scores the samples on these
features; the samples whose score is above the threshold are left out of the
PoN, and the comparison is repeated against the new PoN until it no longer
changes. The rationale, and the simulations behind the defaults, are in
``docs/design.md``, section 7.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

import numpy as np
import pandas as pd

from ifcnv.config import PonConfig
from ifcnv.errors import InputError
from ifcnv.normalize import autosomal_mask
from ifcnv.targets import is_sex_chromosome, is_x_chromosome

log = logging.getLogger(__name__)

FEATURES = ("noise", "segment_score", "autocorrelation")

#: Scale factor making the median absolute deviation a consistent estimator of
#: the standard deviation of normal data.
MAD_SCALE = 1.4826

#: Floor of the noise estimate, which divides the ratios.
MIN_NOISE = 1e-9

#: Gap in median X log2 ratio that splits a run into two X dosage groups: half of
#: the log2 ratio between one and two copies.
X_GROUP_GAP = 0.5

#: Fewest X targets needed to compare X dosage between samples.
MIN_X_TARGETS = 3


@dataclass(frozen=True)
class PonResult:
    """Panel of normals of one run and the log2 ratios it gives.

    Attributes:
        samples: One row per sample: the features of the last pass,
            ``anomaly_score``, ``in_pon``, ``x_log2`` (median log2 ratio of X
            targets to the run) and ``x_group`` (``high``, ``low`` or ``all``).
        log2_ratio: log2 depth minus the PoN reference, targets in rows and
            samples in columns. A PoN member is compared with the other members
            only. X and Y targets are compared within the X dosage group.
        passes: Number of selection passes.
    """

    samples: pd.DataFrame
    log2_ratio: pd.DataFrame
    passes: int

    @property
    def members(self) -> list[str]:
        return self.samples.index[self.samples["in_pon"].to_numpy(dtype=bool)].tolist()


def leave_one_out_median(values: np.ndarray, members: np.ndarray) -> np.ndarray:
    """Reference of every column: the row median over the member columns.

    A member column is compared with the other members only, so that its own
    deviations do not pull its reference. Columns with no member to compare
    with get NaN.

    Each row is sorted once: leaving out the value of rank r shifts the ranks
    above r down by one, so every leave-one-out median is read from the sorted
    row, in O(m log m) per row for m members instead of O(m^2 log m).

    Args:
        values: Targets in rows, samples in columns.
        members: Boolean mask of the member columns.
    """
    values = np.asarray(values, dtype=float)
    members = np.asarray(members, dtype=bool)
    reference = np.full(values.shape, np.nan)
    m = int(members.sum())
    if m == 0:
        return reference
    member_values = values[:, members]
    reference[:, ~members] = np.median(member_values, axis=1, keepdims=True)
    if m == 1:
        return reference
    order = np.argsort(member_values, axis=1, kind="stable")
    ordered = np.take_along_axis(member_values, order, axis=1)
    rank = np.empty_like(order)
    np.put_along_axis(rank, order, np.broadcast_to(np.arange(m), order.shape), axis=1)

    def kth_without_self(k: int) -> np.ndarray:
        # k-th smallest (from 0) of each row once the column's own value is left out.
        return np.take_along_axis(ordered, np.where(k < rank, k, k + 1), axis=1)

    half = (m - 1) // 2
    if m % 2 == 0:  # an odd number of values is left: one middle value
        loo = kth_without_self(half)
    else:  # an even number is left: mean of the two middle values
        loo = (kth_without_self(half - 1) + kth_without_self(half)) / 2
    reference[:, members] = loo
    return reference


def chromosome_blocks(chrom: np.ndarray) -> list[slice]:
    """Slices of consecutive rows on the same chromosome."""
    chrom = np.asarray(chrom)
    if len(chrom) == 0:
        return []
    breaks = np.flatnonzero(chrom[1:] != chrom[:-1]) + 1
    bounds = [0, *breaks.tolist(), len(chrom)]
    return [slice(a, b) for a, b in zip(bounds[:-1], bounds[1:], strict=True)]


def segment_scores(z: np.ndarray, chrom: np.ndarray, max_length: int = 50) -> np.ndarray:
    """Largest |sum of z| / sqrt(length) over runs of consecutive targets.

    Runs stay within a chromosome and span at most ``max_length`` targets. For
    one target the score is |z|; for a run of L targets shifted by d noise
    units, it grows as d sqrt(L).

    Args:
        z: z-scores, targets in genomic order in rows, samples in columns (or
            one sample as a vector).
        chrom: Chromosome of each row.
        max_length: Longest run considered.

    Returns:
        One score per column.
    """
    z = np.asarray(z, dtype=float)
    if z.ndim == 1:
        z = z[:, np.newaxis]
    best = np.zeros(z.shape[1])
    for block in chromosome_blocks(chrom):
        cumulative = np.cumsum(z[block], axis=0)
        cumulative = np.vstack([np.zeros((1, z.shape[1])), cumulative])
        for length in range(1, min(max_length, len(cumulative) - 1) + 1):
            sums = cumulative[length:] - cumulative[:-length]
            best = np.maximum(best, np.abs(sums).max(axis=0) / math.sqrt(length))
    return best


def paired_correlation(before: np.ndarray, after: np.ndarray) -> np.ndarray:
    """Pearson correlation of each column of ``before`` with the same column of
    ``after``; 0 when there are fewer than 3 pairs or a column is constant."""
    result = np.zeros(before.shape[1])
    if before.shape[0] < 3:
        return result
    a = before - before.mean(axis=0)
    b = after - after.mean(axis=0)
    scale = np.sqrt((a * a).sum(axis=0) * (b * b).sum(axis=0))
    defined = scale > 0
    result[defined] = (a * b).sum(axis=0)[defined] / scale[defined]
    return result


def sample_features(ratio: np.ndarray, chrom: np.ndarray, max_length: int = 50) -> pd.DataFrame:
    """Noise, segment score and lag-1 autocorrelation of each sample.

    Args:
        ratio: log2 ratios, targets in genomic order in rows, samples in columns.
        chrom: Chromosome of each row.
        max_length: Longest run in the segment score.

    The noise is estimated from differences between consecutive targets of a
    chromosome, 1.4826 x median |difference| / sqrt(2): a CNV shifts both
    targets of a pair and leaves the difference unchanged, except at its ends.
    With no two targets on the same chromosome, it falls back to the scaled
    median absolute deviation. z-scores are the ratios minus their median,
    divided by this noise; the autocorrelation is that of consecutive z-scores
    on the same chromosome.
    """
    ratio = np.asarray(ratio, dtype=float)
    chrom = np.asarray(chrom)
    adjacent = chrom[1:] == chrom[:-1]
    centred = ratio - np.median(ratio, axis=0)
    if adjacent.any():
        steps = np.abs(np.diff(ratio, axis=0)[adjacent])
        noise = MAD_SCALE * np.median(steps, axis=0) / math.sqrt(2)
    else:
        noise = MAD_SCALE * np.median(np.abs(centred), axis=0)
    noise = np.maximum(noise, MIN_NOISE)
    z = centred / noise
    return pd.DataFrame(
        {
            "noise": noise,
            "segment_score": segment_scores(z, chrom, max_length),
            "autocorrelation": paired_correlation(z[:-1][adjacent], z[1:][adjacent]),
        },
        columns=list(FEATURES),
    )


def anomaly_scores(
    features: pd.DataFrame, *, seed: int = 0, n_trees: int = 500, clip_quantile: float = 0.75
) -> np.ndarray:
    """Isolation Forest anomaly scores, between 0 and 1 (Liu et al. 2008).

    Noise and segment score are log-transformed: their values span orders of
    magnitude, and an Isolation Forest splits each feature uniformly between
    its extremes. Every feature is then raised to its ``clip_quantile``
    quantile over the run, so that a sample cannot look anomalous for being
    better than most (less noisy, flatter).
    """
    from sklearn.ensemble import IsolationForest

    table = pd.DataFrame(
        {
            "noise": np.log(np.maximum(features["noise"].to_numpy(dtype=float), MIN_NOISE)),
            "segment_score": np.log(
                np.maximum(features["segment_score"].to_numpy(dtype=float), MIN_NOISE)
            ),
            "autocorrelation": features["autocorrelation"].to_numpy(dtype=float),
        }
    )
    table = table.clip(lower=table.quantile(clip_quantile), axis=1)
    values = table.to_numpy()
    forest = IsolationForest(n_estimators=n_trees, random_state=seed).fit(values)
    # score_samples returns the opposite of the score defined by Liu et al.
    return -forest.score_samples(values)


def x_dosage_groups(depth: pd.DataFrame, targets: pd.DataFrame) -> pd.DataFrame:
    """Group samples by X dosage, from their X targets.

    The X log2 of a sample is the median, over X targets, of its log2 depth
    minus the target's median over the run. When the largest gap between the
    sorted values reaches 0.5 (half the log2 ratio between one and two
    copies), samples above the gap form the ``high`` group and those below the
    ``low`` group; otherwise all samples form one group, ``all``.
    """
    on_x = targets["chrom"].map(is_x_chromosome).to_numpy(dtype=bool)
    result = pd.DataFrame({"x_log2": np.nan, "x_group": "all"}, index=depth.columns)
    if not on_x.any():
        return result
    values = depth.to_numpy(dtype=float)[on_x]
    x_log2 = np.median(values - np.median(values, axis=1, keepdims=True), axis=0)
    result["x_log2"] = x_log2
    if on_x.sum() < MIN_X_TARGETS or len(x_log2) < 2:
        return result
    ordered = np.sort(x_log2)
    gaps = np.diff(ordered)
    k = int(np.argmax(gaps))
    if gaps[k] >= X_GROUP_GAP:
        cut = (ordered[k] + ordered[k + 1]) / 2
        result["x_group"] = np.where(x_log2 > cut, "high", "low")
    return result


@dataclass(frozen=True)
class Comparison:
    """Targets compared with the same reference samples.

    Attributes:
        rows: Positions of the targets.
        columns: Positions of the samples compared.
        reference: Mask over ``columns``: the samples whose median is the
            reference (each of them is compared with the others only).
        group: ``all`` for targets outside X and Y, otherwise the X dosage group.
    """

    rows: np.ndarray
    columns: np.ndarray
    reference: np.ndarray
    group: str


def comparisons(targets: pd.DataFrame, in_pon: np.ndarray, groups: np.ndarray) -> list[Comparison]:
    """How targets and samples are compared.

    Targets outside X and Y are compared with all PoN members. X and Y targets
    are compared within each X dosage group: with the group's PoN members or,
    when it has fewer than two of them, with every sample of the group.
    """
    in_pon = np.asarray(in_pon, dtype=bool)
    groups = np.asarray(groups)
    sex = targets["chrom"].map(is_sex_chromosome).to_numpy(dtype=bool)
    result = []
    if (~sex).any():
        result.append(Comparison(np.flatnonzero(~sex), np.arange(len(in_pon)), in_pon, "all"))
    if sex.any():
        for group in pd.unique(groups):
            columns = np.flatnonzero(groups == group)
            reference = in_pon[columns]
            if reference.sum() < 2:
                reference = np.ones(len(columns), dtype=bool)
            result.append(Comparison(np.flatnonzero(sex), columns, reference, str(group)))
    return result


def log2_ratios(
    depth: pd.DataFrame, targets: pd.DataFrame, in_pon: np.ndarray, groups: np.ndarray
) -> pd.DataFrame:
    """log2 depth minus the PoN reference of each target and sample.

    See :func:`comparisons` for the reference of each target and sample.
    Members of the reference are compared with the other members only.
    """
    values = depth.to_numpy(dtype=float)
    ratio = np.full(values.shape, np.nan)
    for comparison in comparisons(targets, in_pon, groups):
        block = np.ix_(comparison.rows, comparison.columns)
        ratio[block] = values[block] - leave_one_out_median(values[block], comparison.reference)
    sex = targets["chrom"].map(is_sex_chromosome).to_numpy(dtype=bool)
    if sex.any():
        alone = depth.columns[np.isnan(ratio[sex]).all(axis=0)].tolist()
        if alone:
            log.warning(
                "No other sample with the same X dosage: X and Y ratios not computed for %s",
                ", ".join(map(str, alone)),
            )
    return pd.DataFrame(ratio, index=depth.index, columns=depth.columns)


def minimum_pon_size(n_samples: int) -> int:
    """At least half of the samples, and at least 3."""
    return max(3, math.ceil(n_samples / 2))


def select_pon(
    depth: pd.DataFrame, targets: pd.DataFrame, config: PonConfig | None = None
) -> PonResult:
    """Select the panel of normals of a run and compute log2 ratios against it.

    Args:
        depth: Normalised log2 depths (see :func:`ifcnv.normalize.normalize`),
            targets in genomic order in rows, samples in columns.
        targets: Target table of the rows of ``depth``.
        config: Selection parameters.

    Raises:
        InputError: With fewer than 3 samples or fewer than 2 autosomal targets.
    """
    config = config or PonConfig()
    n_samples = depth.shape[1]
    if n_samples < 3:
        raise InputError(
            f"a panel of normals needs at least 3 samples passing quality control, got {n_samples}"
        )
    if n_samples < 10:
        log.warning(
            "Only %d samples: the reference of each target is the median of a few samples "
            "and adds noise to every ratio",
            n_samples,
        )
    autosomal = autosomal_mask(targets)
    if autosomal.sum() < 2:
        raise InputError("the panel of normals needs at least 2 autosomal targets")
    values = depth.to_numpy(dtype=float)[autosomal]
    chrom = targets["chrom"].to_numpy()[autosomal]
    minimum = minimum_pon_size(n_samples)

    members = np.ones(n_samples, dtype=bool)
    passes = 0
    converged = False
    while not converged and passes < config.max_iterations:
        passes += 1
        ratio = values - leave_one_out_median(values, members)
        features = sample_features(ratio, chrom, config.max_segment_length)
        scores = anomaly_scores(
            features, seed=config.seed, n_trees=config.n_trees, clip_quantile=config.clip_quantile
        )
        selected = scores <= config.threshold
        if selected.sum() < minimum:
            selected = np.zeros(n_samples, dtype=bool)
            selected[np.argsort(scores, kind="stable")[:minimum]] = True
        converged = bool((selected == members).all())
        members = selected
    if not converged:
        log.info("The panel of normals still changed at the last pass (%d passes)", passes)

    groups = x_dosage_groups(depth, targets)
    if groups["x_group"].nunique() > 1:
        log.info(
            "X dosage groups: %s",
            ", ".join(f"{g} {n}" for g, n in groups["x_group"].value_counts().items()),
        )
    samples = (
        features.set_axis(depth.columns)
        .assign(
            anomaly_score=scores,
            in_pon=members,
            x_log2=groups["x_log2"],
            x_group=groups["x_group"],
        )
        .rename_axis("sample")
    )
    ratio = log2_ratios(depth, targets, members, groups["x_group"].to_numpy())
    left_out = samples.index[~members].tolist()
    log.info(
        "Panel of normals: %d of %d samples (%d passes); left out: %s",
        members.sum(),
        n_samples,
        passes,
        ", ".join(f"{s} ({samples.loc[s, 'anomaly_score']:.2f})" for s in left_out) or "none",
    )
    return PonResult(samples, ratio, passes)
