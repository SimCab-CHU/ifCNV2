"""Noise model: the standard deviation of every log2 ratio, and z-scores.

The log2 ratio of target t in sample j is taken as normal with standard
deviation ``sd_t x k_j``, a target term times a sample term, as in limma's
array weights (Ritchie et al. 2006):

- ``sd_t`` is the noise of the target in a typical PoN member. The variance of
  the PoN members' ratios at the target (each divided by its factor k) is
  moderated by empirical Bayes (Smyth 2004) towards a prior that follows the
  depth of the target, as in limma-trend (Law et al. 2014). A target whose
  variance is significantly above the prior keeps its own, after Phipson et
  al. (2016).
- ``k_j`` is the noise of the sample relative to the PoN, estimated from
  differences between neighbouring targets, which a CNV leaves unchanged
  except at its two ends.

``z = log2 ratio / (sd_t k_j)``. A PoN member's own ratios are left out of the
variance it is tested against (leave-one-out, as its reference already is):
otherwise a CNV of the member inflates that variance and masks itself. The
rationale is in ``docs/design.md``, section 8.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ifcnv.config import NoiseConfig
from ifcnv.normalize import autosomal_mask
from ifcnv.pon import MAD_SCALE, Comparison, PonResult, comparisons, paired_correlation
from ifcnv.smoothing import running_median, window_size

log = logging.getLogger(__name__)

TARGET_COLUMNS = (
    "target",
    "group",
    "members",
    "depth",
    "sd_raw",
    "df",
    "outliers",
    "sd_prior",
    "p_variance",
    "q_variance",
    "own_variance",
    "hypervariable",
    "sd",
)

#: Range searched for the prior degrees of freedom. Above it, the prior is
#: taken as exact (infinite degrees of freedom).
PRIOR_DF_RANGE = (0.5, 1e6)

#: Floor of every variance, which divides the ratios.
MIN_VARIANCE = 1e-12


@dataclass(frozen=True)
class NoiseModel:
    """Noise of every log2 ratio of a run.

    Attributes:
        targets: One row per target and comparison (X and Y targets have one
            row per X dosage group), with the columns of ``TARGET_COLUMNS``:
            ``target`` (position in the target table), ``group``, ``members``
            (samples whose ratios estimate the variance), ``depth`` (their
            median log2 depth), ``sd_raw`` and ``df`` (standard deviation of
            their ratios after trimming, and its degrees of freedom),
            ``outliers`` (members trimmed), ``sd_prior`` (prior standard
            deviation at this depth), ``p_variance`` and ``q_variance`` (test
            of a variance above the prior), ``own_variance`` (the target keeps
            ``sd_raw``), ``hypervariable`` (q below the threshold) and ``sd``
            (the standard deviation used, for a sample of factor 1 outside
            the PoN).
        factors: Noise factor of each sample; its median over the PoN is 1.
        sd: Standard deviation of each log2 ratio, targets in rows and samples
            in columns. For a PoN member, the variance of the target is that
            of the other members (:func:`leave_one_out_variance`), moderated
            and tested in the same way.
        df: Degrees of freedom of each standard deviation of ``sd``: those of
            the variance, plus the prior's when it is moderated (infinite with
            an exact prior); NaN where ``sd`` is undefined.
        z: log2 ratio divided by ``sd``.
        prior_df: Degrees of freedom of the prior: infinite when the variances
            vary around the depth trend no more than sampling explains, 0 when
            there were too few targets to moderate them.
        autocorrelation: Correlation of the z-scores of PoN members between
            neighbouring autosomal targets.
    """

    targets: pd.DataFrame
    factors: pd.Series
    sd: pd.DataFrame
    df: pd.DataFrame
    z: pd.DataFrame
    prior_df: float
    autocorrelation: float


def trimmed_variance(
    values: np.ndarray, trim: float = 5.0
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Variance of each row, leaving out the values far from the row median.

    Values more than ``trim`` robust standard deviations (1.4826 x MAD) from
    the row median are left out; when the MAD is zero, none is.

    Returns:
        For each row: the variance (NaN with fewer than 2 values left), its
        degrees of freedom (values left - 1, at least 0) and the number of
        values left out.
    """
    values = np.asarray(values, dtype=float)
    n_rows, n_columns = values.shape
    if n_columns == 0:
        return np.full(n_rows, np.nan), np.zeros(n_rows), np.zeros(n_rows, dtype=int)
    keep = trim_mask(values, trim)
    n = keep.sum(axis=1)
    mean = np.where(keep, values, 0.0).sum(axis=1) / np.maximum(n, 1)
    squares = np.where(keep, (values - mean[:, np.newaxis]) ** 2, 0.0).sum(axis=1)
    variance = np.full(n_rows, np.nan)
    enough = n >= 2
    variance[enough] = squares[enough] / (n[enough] - 1)
    return variance, np.maximum(n - 1, 0).astype(float), n_columns - n


def trim_mask(values: np.ndarray, trim: float) -> np.ndarray:
    """Values within ``trim`` robust standard deviations (1.4826 x MAD) of
    their row median; all of them when the MAD is zero."""
    distance = np.abs(values - np.median(values, axis=1, keepdims=True))
    scale = MAD_SCALE * np.median(distance, axis=1, keepdims=True)
    return (distance <= trim * scale) | (scale == 0)


def leave_one_out_variance(values: np.ndarray, trim: float = 5.0) -> tuple[np.ndarray, np.ndarray]:
    """Variance of each row without each of its values, trimmed as in
    :func:`trimmed_variance`.

    The trimming is decided once on the whole row (its median and MAD hardly
    move when one value is left out). Leaving out a kept value x of a row of
    n kept values of mean m takes n / (n - 1) (x - m)^2 from their sum of
    squares and one degree of freedom; leaving out a trimmed value changes
    nothing.

    Returns:
        For each value: the variance of the others (NaN with fewer than 2 of
        them kept) and its degrees of freedom, in arrays of the shape of
        ``values``.
    """
    values = np.asarray(values, dtype=float)
    if values.size == 0:
        return np.full(values.shape, np.nan), np.zeros(values.shape)
    keep = trim_mask(values, trim)
    n = keep.sum(axis=1, keepdims=True).astype(float)
    mean = np.where(keep, values, 0.0).sum(axis=1, keepdims=True) / np.maximum(n, 1)
    squares = (values - mean) ** 2
    total = np.where(keep, squares, 0.0).sum(axis=1, keepdims=True)
    left = total - np.where(keep, n / np.maximum(n - 1, 1) * squares, 0.0)
    df = np.maximum(np.where(keep, n - 2, n - 1), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        variance = np.where(df >= 1, np.maximum(left, 0.0) / df, np.nan)
    return variance, df


def variance_ratio_distribution(d: float, d0: float) -> stats.rv_continuous:
    """Distribution of s² / s0² under the prior of Smyth (2004): F(d, d0), or
    chi²(d) / d when d0 is infinite."""
    if math.isinf(d0):
        return stats.chi2(d, scale=1 / d)
    return stats.f(d, d0)


def log_ratio_mad(d: float, d0: float) -> float:
    """Median absolute deviation of log(s² / s0²) when s² / s0² ~ F(d, d0)."""
    distribution = variance_ratio_distribution(d, d0)
    centre = math.log(distribution.median())

    def coverage(c: float) -> float:
        inside = distribution.cdf(math.exp(centre + c)) - distribution.cdf(math.exp(centre - c))
        return float(inside) - 0.5

    return float(optimize.brentq(coverage, 1e-12, 200.0))


def prior_df_from_mad(mad: float, d: float) -> float:
    """Prior degrees of freedom d0 for which log F(d, d0) has the given MAD.

    The MAD decreases as d0 grows, down to that of log(chi²(d) / d): a spread
    at or below the value for the upper end of ``PRIOR_DF_RANGE`` gives an
    infinite d0, a spread above the value for its lower end gives that end.
    """
    low, high = PRIOR_DF_RANGE
    if mad <= log_ratio_mad(d, high):
        return math.inf
    if mad >= log_ratio_mad(d, low):
        return low
    root = optimize.brentq(
        lambda t: log_ratio_mad(d, math.exp(t)) - mad, math.log(low), math.log(high)
    )
    return math.exp(root)


@dataclass(frozen=True)
class VariancePrior:
    """Prior variance of each row, and its degrees of freedom."""

    variance: np.ndarray
    df: float


def depth_prior(
    depth: np.ndarray,
    variance: np.ndarray,
    df: np.ndarray,
    fit: np.ndarray,
    *,
    window: float = 0.1,
    min_window: int = 15,
) -> VariancePrior | None:
    """Prior of each row's variance, from the trend of log variance along depth.

    Under the model of Smyth (2004), s² / s0² ~ F(d, d0): log s² is
    log s0² plus log F(d, d0). A running median of log s² along depth gives
    log s0² plus the median of log F; d0 is chosen so that the MAD of log F
    matches that of the residuals around the running median. This robust
    variant of the moment estimates of Smyth (2004) lets a few hypervariable
    targets neither raise the prior nor lower d0.

    Args:
        depth: Covariate of each row (median log2 depth).
        variance: Sample variance of each row (NaN when undefined).
        df: Its degrees of freedom.
        fit: Rows that may be used to fit the prior (autosomal targets).
        window: Width of the running median, as a fraction of the rows fitted.
        min_window: Narrowest window, and fewest rows to fit.

    Returns:
        None when fewer than ``min_window`` rows can be fitted.
    """
    fit = np.asarray(fit, dtype=bool) & (df >= 1) & (variance > 0)
    n_fit = int(fit.sum())
    if n_fit < min_window:
        return None
    log_variance = np.log(variance[fit])
    size = window_size(n_fit, window, min_window)
    levels, curve = running_median(depth[fit], log_variance, size)
    trend = np.interp(depth, levels, curve)
    residuals = log_variance - trend[fit]
    mad = float(np.median(np.abs(residuals - np.median(residuals))))
    d = float(np.median(df[fit]))
    d0 = prior_df_from_mad(mad, d)
    return VariancePrior(np.exp(trend) / variance_ratio_distribution(d, d0).median(), d0)


def variance_p_values(
    variance: np.ndarray, prior: np.ndarray, df: np.ndarray, d0: float
) -> np.ndarray:
    """Upper-tail p-value of each variance under the prior (NaN when df < 1)."""
    p = np.full(len(variance), np.nan)
    tested = (df >= 1) & np.isfinite(variance)
    ratio = variance[tested] / prior[tested]
    if math.isinf(d0):
        p[tested] = stats.chi2.sf(ratio * df[tested], df[tested])
    else:
        p[tested] = stats.f.sf(ratio, df[tested], d0)
    return p


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values; NaN stays NaN."""
    q = np.full(len(p), np.nan)
    tested = np.flatnonzero(np.isfinite(p))
    if len(tested) == 0:
        return q
    order = tested[np.argsort(p[tested], kind="stable")]
    adjusted = p[order] * len(order) / np.arange(1, len(order) + 1)
    q[order] = np.minimum(np.minimum.accumulate(adjusted[::-1])[::-1], 1.0)
    return q


def noise_factors(unit: np.ndarray, chrom: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Noise of each sample, relative to the median of the reference samples.

    Args:
        unit: log2 ratios divided by the standard deviation of their target,
            autosomal targets in genomic order in rows, samples in columns.
        chrom: Chromosome of each row.
        reference: Mask of the samples whose median factor is 1 (the PoN).

    The noise is 1.4826 x median |difference between neighbouring targets|
    / sqrt(2), as for the PoN; with no two targets on the same chromosome, the
    scaled MAD.
    """
    chrom = np.asarray(chrom)
    adjacent = chrom[1:] == chrom[:-1]
    if adjacent.any():
        steps = np.abs(np.diff(unit, axis=0)[adjacent])
        spread = MAD_SCALE * np.median(steps, axis=0) / math.sqrt(2)
    else:
        spread = MAD_SCALE * np.median(np.abs(unit - np.median(unit, axis=0)), axis=0)
    spread = np.maximum(spread, math.sqrt(MIN_VARIANCE))
    return spread / float(np.median(spread[np.asarray(reference, dtype=bool)]))


def _per_ratio(per_row: np.ndarray, blocks: list[Comparison], shape: tuple[int, int]) -> np.ndarray:
    """Spread one value per row of the target table over the ratios it describes."""
    result = np.full(shape, np.nan)
    start = 0
    for block in blocks:
        stop = start + len(block.rows)
        result[np.ix_(block.rows, block.columns)] = per_row[start:stop, np.newaxis]
        start = stop
    return result


def moderate(
    variance: np.ndarray,
    df: np.ndarray,
    prior_variance: np.ndarray,
    prior_df: float,
    own_p: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Variance used for each value of ``variance`` (with ``df`` degrees of
    freedom and the prior ``prior_variance``): the posterior mean under the
    prior (Smyth 2004), or its own variance when it exceeds the prior with an
    upper-tail p-value below ``own_p``. With ``prior_df`` 0 (no prior), each
    keeps its own variance, ``prior_variance`` where it is undefined.

    Returns:
        The variance used, whether it is the value's own, the p-value of the
        test (NaN without a prior) and the degrees of freedom of the variance
        used (the prior's added when it is moderated).
    """
    defined = df >= 1
    if prior_df == 0:
        p = np.full(len(variance), np.nan)
        own = defined
        final = np.where(defined, variance, prior_variance)
        total = df.astype(float)
    else:
        p = variance_p_values(variance, prior_variance, df, prior_df)
        own = p < own_p
        if math.isinf(prior_df):
            moderated = prior_variance
        else:
            weighted = df * np.where(defined, variance, 0.0)
            moderated = (prior_df * prior_variance + weighted) / (prior_df + df)
        final = np.where(own, variance, moderated)
        total = np.where(own, df, prior_df + df)
    return final, own, p, total


class _TargetNoise(NamedTuple):
    """Noise of the targets: the target table, the prior degrees of freedom,
    the degrees of freedom of each row's ``sd`` and, with leave-one-out, the
    standard deviation (factor 1) and degrees of freedom of each PoN member's
    ratios, block by block."""

    table: pd.DataFrame
    prior_df: float
    total_df: np.ndarray
    members: list[tuple[Comparison, np.ndarray, np.ndarray, np.ndarray]]


def _target_noise(
    values: np.ndarray,
    depth: np.ndarray,
    blocks: list[Comparison],
    factors: np.ndarray,
    autosomal: np.ndarray,
    config: NoiseConfig,
    leave_one_out: bool = False,
) -> _TargetNoise:
    """Noise of the targets for given sample factors."""
    parts = []
    for block in blocks:
        members = block.columns[block.reference]
        cells = np.ix_(block.rows, members)
        variance, df, outliers = trimmed_variance(values[cells] / factors[members], config.trim)
        parts.append(
            pd.DataFrame(
                {
                    "target": block.rows,
                    "group": block.group,
                    "members": len(members),
                    "depth": np.median(depth[cells], axis=1),
                    "variance": variance,
                    "df": df,
                    "outliers": outliers,
                }
            )
        )
    table = pd.concat(parts, ignore_index=True)
    variance = table["variance"].to_numpy()
    df = table["df"].to_numpy()
    fit = autosomal[table["target"].to_numpy()]
    prior = depth_prior(
        table["depth"].to_numpy(),
        variance,
        df,
        fit,
        window=config.trend_window,
        min_window=config.trend_min_window,
    )
    if prior is None:
        # Too few targets to fit a prior: every target keeps its own variance.
        defined = df >= 1
        prior_variance = np.full(len(table), np.median(variance[defined & fit]))
        prior_df = 0.0
    else:
        prior_variance, prior_df = prior.variance, prior.df
    final, own, p, total = moderate(variance, df, prior_variance, prior_df, config.own_variance_p)
    q = benjamini_hochberg(p)
    table = table.assign(
        sd_raw=np.sqrt(variance),
        sd_prior=np.sqrt(prior_variance),
        p_variance=p,
        q_variance=q,
        own_variance=own,
        hypervariable=q < config.hypervariable_q,
        sd=np.sqrt(np.maximum(final, MIN_VARIANCE)),
    )

    member_noise = []
    if leave_one_out:
        start = 0
        for block in blocks:
            stop = start + len(block.rows)
            members = block.columns[block.reference]
            cells = np.ix_(block.rows, members)
            loo, loo_df = leave_one_out_variance(values[cells] / factors[members], config.trim)
            row_prior = np.broadcast_to(prior_variance[start:stop, np.newaxis], loo.shape)
            used, _, _, used_df = moderate(
                loo.ravel(), loo_df.ravel(), row_prior.ravel(), prior_df, config.own_variance_p
            )
            member_noise.append(
                (
                    block,
                    members,
                    np.sqrt(np.maximum(used, MIN_VARIANCE)).reshape(loo.shape),
                    used_df.reshape(loo.shape),
                )
            )
            start = stop
    return _TargetNoise(table[list(TARGET_COLUMNS)], prior_df, total, member_noise)


def fit_noise(
    ratio: pd.DataFrame,
    depth: pd.DataFrame,
    targets: pd.DataFrame,
    pon: PonResult,
    config: NoiseConfig | None = None,
) -> NoiseModel:
    """Fit the noise model of a run.

    Target variances and sample factors depend on each other: they are
    estimated in turn, starting from factors of 1.

    Args:
        ratio: log2 ratios against the PoN (:attr:`PonResult.log2_ratio`).
        depth: Normalised log2 depths, for the depth trend of the variance.
        targets: Target table of the rows, in genomic order.
        pon: The panel of normals of the run.
        config: Parameters of the model.
    """
    config = config or NoiseConfig()
    values = ratio.to_numpy(dtype=float)
    depth_values = depth.to_numpy(dtype=float)
    in_pon = pon.samples["in_pon"].to_numpy(dtype=bool)
    blocks = comparisons(targets, in_pon, pon.samples["x_group"].to_numpy())
    autosomal = autosomal_mask(targets)
    chrom = targets["chrom"].to_numpy()[autosomal]

    factors = np.ones(values.shape[1])
    for _ in range(config.iterations):
        table = _target_noise(values, depth_values, blocks, factors, autosomal, config).table
        unit_sd = _per_ratio(table["sd"].to_numpy(), blocks, values.shape)
        factors = noise_factors(values[autosomal] / unit_sd[autosomal], chrom, in_pon)
    fitted = _target_noise(
        values, depth_values, blocks, factors, autosomal, config, leave_one_out=True
    )
    table, prior_df = fitted.table, fitted.prior_df
    unit = _per_ratio(table["sd"].to_numpy(), blocks, values.shape)
    df = _per_ratio(fitted.total_df, blocks, values.shape)
    # A member is tested against the variance of the other members.
    for block, members, member_sd, member_df in fitted.members:
        cells = np.ix_(block.rows, members)
        unit[cells] = member_sd
        df[cells] = member_df
    sd = unit * factors
    z = values / sd

    member_z = z[autosomal][:, in_pon]
    adjacent = chrom[1:] == chrom[:-1]
    before = member_z[:-1][adjacent].reshape(-1, 1)
    after = member_z[1:][adjacent].reshape(-1, 1)
    autocorrelation = float(paired_correlation(before, after)[0])

    if prior_df == 0:
        log.warning(
            "Too few autosomal targets to fit a prior to the target variances (%d needed): "
            "each target keeps its own variance",
            config.trend_min_window,
        )
    else:
        log.info(
            "Noise model: prior with %s degrees of freedom; %d of %d targets keep their own "
            "variance, %d hypervariable (q < %g)",
            "infinite" if math.isinf(prior_df) else f"{prior_df:.1f}",
            int(table["own_variance"].sum()),
            len(table),
            int(table["hypervariable"].sum()),
            config.hypervariable_q,
        )
    log.info(
        "z-scores of PoN members correlate at %.2f between neighbouring targets", autocorrelation
    )
    return NoiseModel(
        targets=table,
        factors=pd.Series(factors, index=ratio.columns, name="noise_factor"),
        sd=pd.DataFrame(sd, index=ratio.index, columns=ratio.columns),
        df=pd.DataFrame(df, index=ratio.index, columns=ratio.columns),
        z=pd.DataFrame(z, index=ratio.index, columns=ratio.columns),
        prior_df=prior_df,
        autocorrelation=autocorrelation,
    )
