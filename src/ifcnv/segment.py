"""Segmentation: runs of consecutive targets that share one log2 ratio.

Each chromosome of each sample is cut into segments by optimal partitioning of
a penalised Gaussian likelihood (Jackson et al. 2005). The likelihood uses the
noise model (``ifcnv.noise``) and the correlation between neighbouring
targets:

- Along a chromosome, the noise of the log2 ratios is a Gauss-Markov chain: two
  neighbouring targets correlate at rho, and targets further apart at the
  product of the rho between them. rho is estimated for every pair of
  neighbours from the z-scores of the PoN members, shrunk towards the mean of
  the pairs at a similar distance (empirical Bayes on Fisher's z). The
  precision matrix of such a chain is tridiagonal, so the generalised least
  squares statistics of any segment come from cumulative sums.
- Beyond a few targets, each gene of each sample carries an offset (the
  ``block`` offset, standard deviation tau). It does not move breakpoints
  inside a gene, but it adds to the uncertainty of a segment's level: the
  ``se`` and ``t`` of each segment include it.
- The penalty of a breakpoint is calibrated by simulation, so that a sample
  without CNV whose noise follows the model gets at least one breakpoint with
  probability ``alpha``.

The rationale and the simulations behind the defaults are in
``docs/design.md``, section 9.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ifcnv.config import SegmentConfig
from ifcnv.noise import NoiseModel
from ifcnv.normalize import autosomal_mask
from ifcnv.pon import PonResult, chromosome_blocks

log = logging.getLogger(__name__)

SEGMENT_COLUMNS = (
    "sample",
    "chrom",
    "start",
    "end",
    "first_target",
    "last_target",
    "targets",
    "n_eff",
    "log2_ratio",
    "se",
    "t",
)

PAIR_COLUMNS = ("chrom", "first", "second", "gap", "distance", "members_r", "rho")

CLASS_COLUMNS = ("distance", "pairs", "correlation", "spread", "weight")

#: Median of the chi-squared distribution with one degree of freedom.
CHI2_1_MEDIAN = float(stats.chi2.median(1))


# --- correlation between neighbouring targets ----------------------------------


def neighbour_gaps(targets: pd.DataFrame) -> np.ndarray:
    """Bases between each target and the next one (negative when they overlap);
    NaN when the next target is on another chromosome."""
    chrom = targets["chrom"].to_numpy()
    start = targets["start"].to_numpy(dtype=float)
    end = targets["end"].to_numpy(dtype=float)
    return np.where(chrom[1:] == chrom[:-1], start[1:] - end[:-1], np.nan)


def distance_label(low: float, high: float) -> str:
    """Name of a range of gaps, in bases: ``overlap``, ``0-200``, ``>=100000``..."""
    if high <= 0:
        return "overlap"
    low_text = "overlap" if low == -math.inf else f"{low:.0f}"
    if high == math.inf:
        return f">={low_text}" if low > -math.inf else "all"
    return f"{low_text}-{high:.0f}"


def distance_classes(
    gaps: np.ndarray, breaks: tuple[int, ...], used: np.ndarray, min_pairs: int
) -> tuple[np.ndarray, list[tuple[float, float]]]:
    """Group the pairs of neighbours by gap, merging groups with too few pairs.

    The gaps are cut at ``breaks`` (a gap below the first break, 0 by default,
    means overlapping targets). Going from the shortest gaps up, consecutive
    classes are merged until each group has at least ``min_pairs`` pairs among
    ``used`` (the autosomal pairs); a last group that is too small joins the
    one before.

    Returns:
        The group of each pair (-1 for pairs across chromosomes), and the range
        of gaps ``(low, high)`` of each group.
    """
    bounds = [-math.inf, *map(float, breaks), math.inf]
    defined = np.isfinite(gaps)
    index = np.full(len(gaps), -1)
    index[defined] = np.searchsorted(np.asarray(breaks, dtype=float), gaps[defined], side="right")
    counts = np.bincount(index[defined & used], minlength=len(bounds) - 1)
    groups: list[list[int]] = []
    current: list[int] = []
    for k in range(len(bounds) - 1):
        current.append(k)
        if counts[current].sum() >= min_pairs:
            groups.append(current)
            current = []
    if current:
        if groups:
            groups[-1].extend(current)
        else:
            groups.append(current)
    group_of = np.empty(len(bounds) - 1, dtype=int)
    ranges = []
    for g, members in enumerate(groups):
        group_of[members] = g
        ranges.append((bounds[members[0]], bounds[members[-1] + 1]))
    result = np.full(len(gaps), -1)
    result[defined] = group_of[index[defined]]
    return result, ranges


def pair_correlations(z: np.ndarray, clip: float) -> np.ndarray:
    """Pearson correlation of each row of ``z`` with the next row, over the
    columns, after clipping z at +-``clip``; NaN when undefined."""
    z = np.clip(np.asarray(z, dtype=float), -clip, clip)
    a = z[:-1] - z[:-1].mean(axis=1, keepdims=True)
    b = z[1:] - z[1:].mean(axis=1, keepdims=True)
    scale = np.sqrt((a * a).sum(axis=1) * (b * b).sum(axis=1))
    r = np.full(len(a), np.nan)
    defined = scale > 0
    r[defined] = (a * b).sum(axis=1)[defined] / scale[defined]
    return r


@dataclass(frozen=True)
class CorrelationModel:
    """Correlation between neighbouring targets.

    Attributes:
        rho: Correlation between each target and the next one (0 when the next
            target is on another chromosome).
        pairs: One row per pair of neighbours on the same chromosome:
            ``chrom``, ``first`` and ``second`` (target positions), ``gap``
            (bases), ``distance`` (group of gaps), ``members_r`` (correlation of
            the PoN members' z-scores at the pair) and ``rho`` (the value used).
        classes: One row per group of gaps: ``distance``, ``pairs`` (autosomal
            pairs), ``correlation`` (pooled over its pairs), ``spread`` (standard
            deviation of the true correlations between its pairs, on Fisher's z
            scale) and ``weight`` (of a pair's own estimate against the pooled
            one).
    """

    rho: np.ndarray
    pairs: pd.DataFrame
    classes: pd.DataFrame


def fit_correlation(
    z: np.ndarray, targets: pd.DataFrame, in_pon: np.ndarray, config: SegmentConfig
) -> CorrelationModel:
    """Correlation of every pair of neighbouring targets, from the PoN members.

    For each pair, the Pearson correlation r of the members' z-scores (clipped
    at +-``config.clip``) is moved towards the pooled correlation of its
    distance group, on Fisher's z scale (atanh r), by empirical Bayes: with m
    members, atanh r has a sampling variance of 1/(m - 3), and the spread of
    the true values between pairs is what the observed spread exceeds it by.
    Pairs whose estimate is unreliable (fewer than ``config.min_pair_members``
    members) get the pooled value. Correlations are kept in [0, max_rho].
    """
    z = np.asarray(z, dtype=float)
    in_pon = np.asarray(in_pon, dtype=bool)
    n = len(targets)
    gaps = neighbour_gaps(targets)
    autosomal = autosomal_mask(targets)
    autosomal_pair = np.isfinite(gaps) & autosomal[:-1] & autosomal[1:]
    groups, ranges = distance_classes(
        gaps, config.correlation_gaps, autosomal_pair, config.min_class_pairs
    )
    members = z[:, in_pon]
    m = members.shape[1]
    raw = pair_correlations(members, config.clip) if n > 1 else np.zeros(0)
    sampling = 1 / (m - 3) if m >= config.min_pair_members else math.inf
    clipped = np.clip(members, -config.clip, config.clip)

    rho = np.zeros(max(n - 1, 0))
    rows = []
    for g, (low, high) in enumerate(ranges):
        in_group = groups == g
        fitted = in_group & autosomal_pair
        if not fitted.any():
            continue
        a = clipped[:-1][fitted].ravel()
        b = clipped[1:][fitted].ravel()
        pooled = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else 0.0
        centre = math.atanh(float(np.clip(pooled, -0.999, 0.999)))
        own = np.arctanh(np.clip(raw[in_group], -0.999, 0.999))
        fitted_own = np.arctanh(np.clip(raw[fitted], -0.999, 0.999))
        fitted_own = fitted_own[np.isfinite(fitted_own)]
        spread2 = 0.0
        if math.isfinite(sampling) and len(fitted_own) > 1:
            spread2 = max(float(np.var(fitted_own, ddof=1)) - sampling, 0.0)
        weight = spread2 / (spread2 + sampling) if math.isfinite(sampling) else 0.0
        shrunk = np.where(np.isfinite(own), centre + weight * (own - centre), centre)
        rho[in_group] = np.tanh(shrunk)
        rows.append(
            {
                "distance": distance_label(low, high),
                "pairs": int(fitted.sum()),
                "correlation": pooled,
                "spread": math.sqrt(spread2),
                "weight": weight,
            }
        )
    rho = np.clip(rho, 0.0, config.max_rho)
    rho[~np.isfinite(gaps)] = 0.0

    labels = np.array([distance_label(*r) for r in ranges], dtype=object)
    same = np.flatnonzero(np.isfinite(gaps))
    pairs = pd.DataFrame(
        {
            "chrom": targets["chrom"].to_numpy()[same],
            "first": same,
            "second": same + 1,
            "gap": gaps[same].astype(np.int64),
            "distance": labels[groups[same]],
            "members_r": raw[same],
            "rho": rho[same],
        },
        columns=list(PAIR_COLUMNS),
    )
    classes = pd.DataFrame(rows, columns=list(CLASS_COLUMNS))
    return CorrelationModel(rho=rho, pairs=pairs, classes=classes)


def effective_targets(rho: np.ndarray) -> float:
    """Number of independent targets that a run of targets is worth, given the
    correlations between its neighbours: 1 + sum (1 - rho) / (1 + rho), which
    is 1' C^-1 1 for the Markov chain of unit variance."""
    rho = np.asarray(rho, dtype=float)
    return float(1 + np.sum((1 - rho) / (1 + rho)))


# --- statistics of segments along one chromosome --------------------------------


class Chain:
    """Generalised least squares statistics of the segments of one chromosome.

    The noise of ``x`` (targets in rows, profiles in columns) is a Gauss-Markov
    chain with standard deviations ``sigma`` and correlations ``rho`` between
    neighbours. The likelihood of a segment [s, e] with level d factorises
    into the marginal term of its first target and one conditional term per
    following target. In whitened form, with u = x / sigma,

        w_t = (u_t - rho u_{t-1}) / sqrt(1 - rho^2),
        c_t = (1/sigma_t - rho / sigma_{t-1}) / sqrt(1 - rho^2),

    -2 log L = sum (w_t - c_t d)^2 + log det, where the first target uses
    u_s and 1/sigma_s. The sums of c w, c^2 and w^2 over any segment come from
    cumulative sums: ``sums(s, e)`` returns 1' S^-1 x, 1' S^-1 1 and
    x' S^-1 x for the covariance S of the segment.
    """

    def __init__(self, x: np.ndarray, sigma: np.ndarray, rho: np.ndarray) -> None:
        x = np.asarray(x, dtype=float)
        if x.ndim == 1:
            x = x[:, np.newaxis]
        sigma = np.broadcast_to(np.asarray(sigma, dtype=float).reshape(len(x), -1), x.shape)
        rho = np.asarray(rho, dtype=float).reshape(-1)
        if len(rho) != max(len(x) - 1, 0):
            raise ValueError("rho needs one value per pair of neighbouring targets")
        inverse = 1 / sigma
        u = x * inverse
        r = rho[:, np.newaxis]
        scale = np.sqrt(1 - r**2)
        c = np.zeros_like(x)
        w = np.zeros_like(x)
        c[1:] = (inverse[1:] - r * inverse[:-1]) / scale
        w[1:] = (u[1:] - r * u[:-1]) / scale
        self.shape = x.shape
        self.inverse = inverse
        self.u = u
        self.c = c
        self.w = w
        self.start_cw = inverse * u
        self.start_cc = inverse**2
        self.start_ww = u**2
        self.cum_cw = np.cumsum(c * w, axis=0)
        self.cum_cc = np.cumsum(c * c, axis=0)
        self.cum_ww = np.cumsum(w * w, axis=0)
        #: Cost of a breakpoint just before each target: the log-determinant of
        #: the covariance rises by -log(1 - rho^2) when the chain is cut there.
        self.cut_cost = np.concatenate([[0.0], -np.log1p(-(rho**2))])

    def sums(self, s: int, e: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Sums of c w, c^2 and w^2 over the segment [s, e], one value per column."""
        cw = self.start_cw[s] + self.cum_cw[e] - self.cum_cw[s]
        cc = self.start_cc[s] + self.cum_cc[e] - self.cum_cc[s]
        ww = self.start_ww[s] + self.cum_ww[e] - self.cum_ww[s]
        return cw, cc, ww

    def costs_ending_at(self, e: int) -> np.ndarray:
        """Residual sums of squares of the segments [s, e], s = 0..e (rows)."""
        cw = self.start_cw[: e + 1] + self.cum_cw[e] - self.cum_cw[: e + 1]
        cc = self.start_cc[: e + 1] + self.cum_cc[e] - self.cum_cc[: e + 1]
        ww = self.start_ww[: e + 1] + self.cum_ww[e] - self.cum_ww[: e + 1]
        return ww - cw**2 / cc

    def costs_starting_at(self, s: int) -> np.ndarray:
        """Residual sums of squares of the segments [s, e], e = s..n-1 (rows)."""
        cw = self.start_cw[s] + self.cum_cw[s:] - self.cum_cw[s]
        cc = self.start_cc[s] + self.cum_cc[s:] - self.cum_cc[s]
        ww = self.start_ww[s] + self.cum_ww[s:] - self.cum_ww[s]
        return ww - cw**2 / cc


def optimal_partition(chain: Chain, penalty: float) -> list[list[tuple[int, int]]]:
    """Exact optimal partition of every column (Jackson et al. 2005).

    Minimises the sum, over segments, of their residual sum of squares (each
    segment has its own level), plus ``penalty`` and the cut cost of the chain
    at each breakpoint. Segments are independent given the breakpoints. The
    cost is O(n^2) per chromosome; PELT's pruning (Killick et al. 2012) does
    not apply, because cutting the chain changes the likelihood of the target
    after the cut.

    Returns:
        For each column, its segments as (first, last) row positions.
    """
    n, m = chain.shape
    best = np.empty((n + 1, m))
    best[0] = -penalty
    last = np.zeros((n + 1, m), dtype=np.intp)
    columns = np.arange(m)
    for k in range(1, n + 1):
        total = best[:k] + chain.costs_ending_at(k - 1) + chain.cut_cost[:k, np.newaxis] + penalty
        choice = np.argmin(total, axis=0)
        best[k] = total[choice, columns]
        last[k] = choice
    result = []
    for column in range(m):
        segments = []
        k = n
        while k > 0:
            s = int(last[k, column])
            segments.append((s, k - 1))
            k = s
        result.append(segments[::-1])
    return result


def critical_penalties(chain: Chain) -> np.ndarray:
    """For each column, the largest gain per breakpoint of cutting one segment
    out of the chain: with a penalty above it, a partition with one or two
    breakpoints no longer beats the whole chain."""
    n, m = chain.shape
    best = np.full(m, -math.inf)
    if n < 2:
        return best
    prefix = chain.costs_starting_at(0)  # [0, e]
    suffix = chain.costs_ending_at(n - 1) + chain.cut_cost[:, np.newaxis]  # [s, n-1], cut before s
    whole = prefix[n - 1]
    for s in range(n):
        split = chain.costs_starting_at(s)  # [s, e] for e = s..n-1
        breakpoints = np.zeros(n - s)
        if s > 0:
            split = split + prefix[s - 1] + chain.cut_cost[s]
            breakpoints += 1
        split[:-1] += suffix[s + 1 :]
        breakpoints[:-1] += 1
        valid = breakpoints > 0
        if valid.any():
            gain = (whole - split[valid]) / breakpoints[valid, np.newaxis]
            best = np.maximum(best, gain.max(axis=0))
    return best


def null_profiles(
    sigma: np.ndarray, rho: np.ndarray, n_profiles: int, rng: np.random.Generator
) -> np.ndarray:
    """Profiles without CNV: Gauss-Markov chains of standard deviation
    ``sigma`` and neighbour correlations ``rho`` (targets in rows)."""
    sigma = np.asarray(sigma, dtype=float)
    rho = np.asarray(rho, dtype=float)
    noise = rng.standard_normal((len(sigma), n_profiles))
    unit = np.empty_like(noise)
    unit[0] = noise[0]
    scale = np.sqrt(1 - rho**2)
    for t in range(1, len(sigma)):
        unit[t] = rho[t - 1] * unit[t - 1] + scale[t - 1] * noise[t]
    return unit * sigma[:, np.newaxis]


def calibrate_penalty(
    sigma: np.ndarray,
    rho: np.ndarray,
    chains: list[slice],
    *,
    alpha: float,
    simulations: int,
    seed: int,
) -> float:
    """Penalty with which a profile without CNV gets a breakpoint with
    probability ``alpha``, estimated on simulated profiles.

    A profile gets a breakpoint when its critical penalty (the largest of its
    chromosomes') exceeds the penalty; the penalty is the 1 - alpha quantile of
    the critical penalties of ``simulations`` profiles.
    """
    rng = np.random.default_rng(seed)
    critical = np.full(simulations, -math.inf)
    for chain_rows in chains:
        if chain_rows.stop - chain_rows.start < 2:
            continue
        sd = sigma[chain_rows]
        r = rho[chain_rows.start : chain_rows.stop - 1]
        profiles = null_profiles(sd, r, simulations, rng)
        critical = np.maximum(critical, critical_penalties(Chain(profiles, sd, r)))
    if not np.isfinite(critical).any():
        return 0.0
    return max(float(np.quantile(critical, 1 - alpha)), 0.0)


# --- offsets of genes -------------------------------------------------------------


def target_blocks(targets: pd.DataFrame, gap: int) -> np.ndarray:
    """Block of each target: runs of targets on one chromosome, each less than
    ``gap`` bases from the previous one (roughly, genes)."""
    gaps = neighbour_gaps(targets)
    new = ~np.isfinite(gaps) | (np.nan_to_num(gaps, nan=0.0) >= gap)
    return np.concatenate([[0], np.cumsum(new)]) if len(targets) else np.zeros(0, dtype=int)


def offset_variance(
    ratio: np.ndarray,
    sd: np.ndarray,
    rho: np.ndarray,
    blocks: np.ndarray,
    columns: np.ndarray,
    usable: np.ndarray,
    min_targets: int,
) -> float:
    """Variance tau^2 of the offset that each block (gene) carries in each sample.

    For every block of at least ``min_targets`` usable targets and every
    column, the generalised least squares mean of the block, m, has variance
    v under the Markov model and v + tau^2 with the offset. tau^2 is the value
    at which the median of m^2 / (v + tau^2) equals the median of chi-squared
    with one degree of freedom, so that a few blocks carrying a CNV do not
    inflate it. 0 when the blocks vary no more than the model explains.
    """
    means, variances = [], []
    for block in np.unique(blocks):
        rows = np.flatnonzero((blocks == block) & usable)
        if len(rows) < min_targets or not (np.diff(rows) == 1).all():
            continue
        chain = Chain(
            ratio[np.ix_(rows, columns)], sd[np.ix_(rows, columns)], rho[rows[0] : rows[-1]]
        )
        cw, cc, _ = chain.sums(0, len(rows) - 1)
        means.append(cw / cc)
        variances.append(1 / cc)
    if not means:
        return 0.0
    m = np.concatenate(means)
    v = np.concatenate(variances)
    ok = np.isfinite(m) & np.isfinite(v)
    m, v = m[ok], v[ok]
    if len(m) == 0:
        return 0.0

    def excess(tau2: float) -> float:
        return float(np.median(m**2 / (v + tau2))) - CHI2_1_MEDIAN

    if excess(0.0) <= 0:
        return 0.0
    high = float(np.median(m**2))
    while excess(high) > 0:
        high *= 4
    return float(optimize.brentq(excess, 0.0, high))


# --- the run ------------------------------------------------------------------------


@dataclass(frozen=True)
class SegmentResult:
    """Segments of every sample of a run.

    Attributes:
        segments: One row per segment, with the columns of ``SEGMENT_COLUMNS``:
            ``start`` and ``end`` of its first and last targets, ``targets``,
            ``n_eff`` (independent targets it is worth, given the correlations),
            ``log2_ratio`` (generalised least squares level), ``se`` (its
            standard error, gene offsets included) and ``t`` (log2_ratio / se).
        samples: One row per sample: ``breakpoints`` and
            ``residual_autocorrelation`` (correlation between the whitened
            residuals of neighbouring targets; near 0 when the correlation
            model fits the sample).
        correlation: The correlation model.
        penalty: Penalty of a breakpoint (on the scale of -2 log likelihood).
        offset_sd: Standard deviation tau of the block offsets (log2).
    """

    segments: pd.DataFrame
    samples: pd.DataFrame
    correlation: CorrelationModel
    penalty: float
    offset_sd: float


def segment_run(
    ratio: pd.DataFrame,
    noise: NoiseModel,
    targets: pd.DataFrame,
    pon: PonResult,
    config: SegmentConfig | None = None,
) -> SegmentResult:
    """Segment every sample of a run.

    Args:
        ratio: log2 ratios against the PoN (:attr:`PonResult.log2_ratio`).
        noise: The noise model of the run (standard deviations and z-scores).
        targets: Target table of the rows, in genomic order.
        pon: The panel of normals.
        config: Parameters of the segmentation.
    """
    config = config or SegmentConfig()
    values = ratio.to_numpy(dtype=float)
    sd = noise.sd.to_numpy(dtype=float)
    in_pon = pon.samples["in_pon"].to_numpy(dtype=bool)
    factors = noise.factors.to_numpy(dtype=float)
    chrom = targets["chrom"].to_numpy()
    names = targets["name"].to_numpy()
    starts = targets["start"].to_numpy()
    ends = targets["end"].to_numpy()
    autosomal = autosomal_mask(targets)

    correlation = fit_correlation(noise.z.to_numpy(dtype=float), targets, in_pon, config)
    rho = correlation.rho
    for row in correlation.classes.itertuples():
        log.info(
            "Neighbour correlation, gap %s bp: %.2f over %d pairs (spread %.2f, weight %.2f)",
            row.distance,
            row.correlation,
            row.pairs,
            row.spread,
            row.weight,
        )

    blocks = target_blocks(targets, config.block_gap)
    tau2 = offset_variance(
        values, sd, rho, blocks, np.flatnonzero(in_pon), autosomal, config.min_block_targets
    )
    log.info("Gene offsets: standard deviation %.3f (log2)", math.sqrt(tau2))

    chains = chromosome_blocks(chrom)
    # Standard deviations of a typical sample (factor 1): the penalty does not
    # depend on a sample's factor, which scales all its standard deviations.
    typical = np.median(sd[:, in_pon] / factors[in_pon], axis=1)
    undefined = ~np.isfinite(typical)
    if undefined.any():
        typical[undefined] = np.max(typical[~undefined]) if (~undefined).any() else 1.0
    penalty = calibrate_penalty(
        typical,
        rho,
        chains,
        alpha=config.alpha,
        simulations=config.simulations,
        seed=config.seed,
    )
    log.info(
        "Breakpoint penalty %.1f (alpha %g, %d simulated profiles)",
        penalty,
        config.alpha,
        config.simulations,
    )

    samples = ratio.columns
    rows = []
    breakpoints = np.zeros(len(samples), dtype=int)
    residual_pairs: list[list[tuple[np.ndarray, np.ndarray]]] = [[] for _ in samples]
    for chain_rows in chains:
        x = values[chain_rows]
        s = sd[chain_rows]
        r = rho[chain_rows.start : chain_rows.stop - 1]
        usable = np.flatnonzero(np.isfinite(x).all(axis=0) & np.isfinite(s).all(axis=0))
        if len(usable) == 0:
            continue
        chain = Chain(x[:, usable], s[:, usable], r)
        chain_blocks = blocks[chain_rows]
        partitions = optimal_partition(chain, penalty)
        for k, column in enumerate(usable):
            segments = partitions[k]
            breakpoints[column] += len(segments) - 1
            for first, last in segments:
                record, residuals = _segment_record(chain, k, first, last, r, chain_blocks, tau2)
                offset = chain_rows.start
                record.update(
                    sample=samples[column],
                    chrom=chrom[offset + first],
                    start=starts[offset + first],
                    end=ends[offset + last],
                    first_target=names[offset + first],
                    last_target=names[offset + last],
                )
                rows.append(record)
                if len(residuals) > 1:
                    residual_pairs[column].append((residuals[:-1], residuals[1:]))

    segments = pd.DataFrame(rows, columns=list(SEGMENT_COLUMNS))
    autocorrelation = np.array(
        [_pooled_correlation(pairs, config.clip) for pairs in residual_pairs]
    )
    sample_table = pd.DataFrame(
        {"breakpoints": breakpoints, "residual_autocorrelation": autocorrelation},
        index=samples,
    ).rename_axis("sample")
    with_breakpoints = int((breakpoints[in_pon] > 0).sum())
    log.info(
        "Segments: %d breakpoints in %d of %d samples; PoN members with a breakpoint: %d of %d",
        int(breakpoints.sum()),
        int((breakpoints > 0).sum()),
        len(samples),
        with_breakpoints,
        int(in_pon.sum()),
    )
    return SegmentResult(
        segments=segments,
        samples=sample_table,
        correlation=correlation,
        penalty=penalty,
        offset_sd=math.sqrt(tau2),
    )


def _segment_record(
    chain: Chain,
    column: int,
    first: int,
    last: int,
    rho: np.ndarray,
    blocks: np.ndarray,
    tau2: float,
) -> tuple[dict, np.ndarray]:
    """Statistics of one segment of one column of a chain, and its whitened
    residuals."""
    cw, cc, _ = chain.sums(first, last)
    level = float(cw[column] / cc[column])
    precision = float(cc[column])
    # Share of the segment's precision in each block it covers, the chain being
    # cut at block boundaries: the offsets of distinct blocks are independent.
    edges = np.flatnonzero(np.diff(blocks[first : last + 1])) + first + 1
    bounds = [first, *edges.tolist(), last + 1]
    pieces = np.array(
        [chain.sums(a, b - 1)[1][column] for a, b in zip(bounds[:-1], bounds[1:], strict=True)]
    )
    shares = pieces / pieces.sum()
    se = math.sqrt(1 / precision + tau2 * float(np.sum(shares**2)))
    residuals = np.concatenate(
        [
            [chain.u[first, column] - level * chain.inverse[first, column]],
            chain.w[first + 1 : last + 1, column] - level * chain.c[first + 1 : last + 1, column],
        ]
    )
    record = {
        "targets": last - first + 1,
        "n_eff": effective_targets(rho[first:last]),
        "log2_ratio": level,
        "se": se,
        "t": level / se,
    }
    return record, residuals


def _pooled_correlation(pairs: list[tuple[np.ndarray, np.ndarray]], clip: float) -> float:
    """Correlation of the pooled pairs, after clipping at +-clip; NaN with fewer
    than 3 pairs."""
    if not pairs:
        return math.nan
    a = np.clip(np.concatenate([p[0] for p in pairs]), -clip, clip)
    b = np.clip(np.concatenate([p[1] for p in pairs]), -clip, clip)
    if len(a) < 3 or a.std() == 0 or b.std() == 0:
        return math.nan
    return float(np.corrcoef(a, b)[0, 1])
