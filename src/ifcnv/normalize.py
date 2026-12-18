"""Normalisation: from counts to log2 depths comparable across samples.

1. Size factors by the median of ratios (DESeq), computed on autosomal targets.
2. ``log2((count + pseudocount) / size factor)``.
3. Optionally, removal of each sample's GC trend, measured relative to the
   other samples of the run.

The rationale and the references are in ``docs/design.md``, section 6.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
import pandas as pd

from ifcnv.config import NormalizeConfig
from ifcnv.counts import RunCounts
from ifcnv.errors import InputError
from ifcnv.targets import is_mitochondrial, is_sex_chromosome

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class Normalized:
    """Normalised log2 depths of one run.

    Attributes:
        log2_depth: ``log2((count + pseudocount) / size factor)``, minus the GC
            trend when it was removed; targets in rows, samples in columns.
        size_factors: One per sample.
        gc_trend: The GC trend removed from each sample (same shape as
            ``log2_depth``), or None when no GC correction was made.
    """

    log2_depth: pd.DataFrame
    size_factors: pd.Series
    gc_trend: pd.DataFrame | None


def autosomal_mask(targets: pd.DataFrame) -> np.ndarray:
    """True for targets outside the sex chromosomes and the mitochondrial genome."""
    chrom = targets["chrom"]
    other = chrom.map(is_sex_chromosome) | chrom.map(is_mitochondrial)
    return ~other.to_numpy(dtype=bool)


def size_factors(counts: pd.DataFrame, use: np.ndarray | None = None) -> pd.Series:
    """Median-of-ratios size factors (Anders and Huber 2010, equation 5).

    The factor of a sample is the median, over targets, of its count divided
    by the geometric mean of the target's counts in all samples. Targets with
    a zero count in any sample are left out, their geometric mean being zero.
    Unlike a total count, the median ignores targets with a CNV as long as they
    are fewer than half of the targets used.

    Args:
        counts: Targets in rows, samples in columns.
        use: Boolean mask of the targets to use (e.g. autosomal targets).
    """
    values = counts.to_numpy(dtype=float)
    if use is not None:
        values = values[np.asarray(use, dtype=bool)]
    positive = (values > 0).all(axis=1)
    if not positive.any():
        raise InputError(
            "no target has a non-zero count in every sample, so size factors cannot be estimated"
        )
    logs = np.log(values[positive])
    factors = np.exp(np.median(logs - logs.mean(axis=1, keepdims=True), axis=0))
    return pd.Series(factors, index=counts.columns, name="size_factor")


def log2_depth(counts: pd.DataFrame, factors: pd.Series, pseudocount: float = 0.5) -> pd.DataFrame:
    """``log2((count + pseudocount) / size factor)``, sample by sample."""
    return np.log2((counts + pseudocount).div(factors, axis="columns"))


def gc_trend(
    depth: pd.DataFrame,
    gc: pd.Series,
    fit: np.ndarray,
    *,
    window: float = 0.1,
    min_window: int = 15,
) -> pd.DataFrame | None:
    """GC trend of each sample relative to the run, by a rolling median.

    The residual of a target in a sample is its log2 depth minus the target's
    median over the run. Residuals of the ``fit`` targets that have a GC value
    are ordered by GC content and smoothed by a rolling median; the curve is
    interpolated at every target with a GC value and centred so that its median
    over the fitted targets is zero, which leaves the size factor unchanged.

    Measuring the trend against the run removes what all samples share (the
    capture or amplification efficiency of each target, part of which depends
    on GC) and keeps what differs between samples.

    Args:
        depth: log2 depths, targets in rows and samples in columns.
        gc: GC fraction of each target (NaN when unknown).
        fit: Boolean mask of the targets used to fit the trend.
        window: Width of the rolling window, as a fraction of the fitted targets.
        min_window: Narrowest window; with fewer fitted targets, None is returned.

    Returns:
        The trend (zero for targets without a GC value), or None when there are
        too few targets to estimate it.
    """
    gc_values = gc.to_numpy(dtype=float)
    has_gc = ~np.isnan(gc_values)
    used = has_gc & np.asarray(fit, dtype=bool)
    n_used = int(used.sum())
    if n_used < min_window:
        log.warning(
            "GC correction skipped: %d targets with a GC content, %d needed", n_used, min_window
        )
        return None
    size = min(n_used, max(min_window, round(window * n_used)))
    order = np.argsort(gc_values[used], kind="stable")
    gc_sorted = gc_values[used][order]
    levels, level_of = np.unique(gc_sorted, return_inverse=True)

    values = depth.to_numpy(dtype=float)
    residuals = values - np.median(values, axis=1, keepdims=True)
    trend = np.zeros_like(values)
    for j in range(values.shape[1]):
        smooth = (
            pd.Series(residuals[used, j][order])
            .rolling(size, center=True, min_periods=1)
            .median()
            .to_numpy()
        )
        # Targets with the same GC content get the mean of their smoothed values.
        per_level = np.bincount(level_of, weights=smooth) / np.bincount(level_of)
        curve = np.interp(gc_values[has_gc], levels, per_level)
        centre = np.median(per_level[level_of])
        trend[has_gc, j] = curve - centre
    return pd.DataFrame(trend, index=depth.index, columns=depth.columns)


def normalize(run: RunCounts, config: NormalizeConfig | None = None) -> Normalized:
    """Size factors, log2 depths and, if possible and requested, GC correction.

    Size factors and the GC trend are estimated on autosomal targets only: the
    copy number of the sex chromosomes differs between samples by design, and
    that of the mitochondrial genome varies widely.
    """
    config = config or NormalizeConfig()
    autosomal = autosomal_mask(run.targets)
    if not autosomal.any():
        raise InputError(
            "size factors need targets outside the sex chromosomes and the mitochondrial genome"
        )
    factors = size_factors(run.counts, use=autosomal)
    depth = log2_depth(run.counts, factors, config.pseudocount)
    trend = None
    if config.gc_correction and "gc" in run.targets.columns:
        trend = gc_trend(
            depth,
            run.targets["gc"],
            autosomal,
            window=config.gc_window,
            min_window=config.gc_min_window,
        )
        if trend is not None:
            depth = depth - trend
            largest = float(np.abs(trend.to_numpy()).max())
            log.info("GC trend removed (largest correction: %.2f in log2)", largest)
    return Normalized(depth, factors, trend)
