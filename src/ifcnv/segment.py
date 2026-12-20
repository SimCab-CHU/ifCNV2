"""Segmentation: runs of consecutive targets of one gene that share one log2 ratio.

The targets are grouped in blocks: genes (runs of consecutive targets with the
same region, read from the target names), and, for targets without a gene,
runs of targets less than ``block_gap`` bases apart. Each block of each sample
is cut into segments by optimal partitioning of a penalised Gaussian
likelihood (Jackson et al. 2005): breakpoints are searched within genes only,
and a segment never spans two genes. The likelihood uses the noise model
(``ifcnv.noise``), the correlation between neighbouring targets and the
offsets of genes:

- The log2 ratio of a sample is its level, plus an offset shared by all the
  targets of a block, of standard deviation tau, plus noise. Within a block,
  the noise is a Gauss-Markov chain: two neighbouring targets correlate at
  rho, and targets further apart at the product of the rho between them;
  blocks are independent. The precision matrix of such a chain is
  tridiagonal, so the generalised least squares statistics of any segment
  come from cumulative sums.
- A segment absorbs the offset of its block in its level.
- rho is estimated for every pair of neighbours from the z-scores of the PoN
  members, shrunk towards the mean of the pairs at a similar distance
  (empirical Bayes on Fisher's z). The z-scores include the offsets, which
  are taken out, together with the estimate of tau.
- The penalty of a breakpoint is calibrated by simulation, so that a sample
  without CNV whose noise follows the model gets at least one breakpoint
  within a gene with probability ``alpha``.

The rationale and the simulations behind the defaults are in
``docs/design.md``, section 9.
"""

from __future__ import annotations

import itertools
import logging
import math
import warnings
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd
from scipy import interpolate, optimize, special, stats

from ifcnv.config import SegmentConfig
from ifcnv.noise import NoiseModel
from ifcnv.normalize import autosomal_mask
from ifcnv.pon import PonResult

log = logging.getLogger(__name__)

SEGMENT_COLUMNS = (
    "sample",
    "chrom",
    "start",
    "end",
    "first_target",
    "last_target",
    "gene",
    "targets",
    "n_eff",
    "log2_ratio",
    "se",
    "t",
)

PAIR_COLUMNS = ("chrom", "first", "second", "gap", "distance", "members_r", "shrunk", "rho")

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


def leave_one_out_pair_correlations(z: np.ndarray, clip: float) -> np.ndarray:
    """For each pair of neighbouring rows and each column, the correlation of
    :func:`pair_correlations` over the other columns (pairs in rows, columns
    in columns); NaN when undefined."""
    z = np.clip(np.asarray(z, dtype=float), -clip, clip)
    m = z.shape[1]
    out = np.full((max(len(z) - 1, 0), m), np.nan)
    if m < 3 or len(z) < 2:
        return out
    # Centred on the means of all columns: the correlation does not move, and
    # the sums keep their precision.
    a = z[:-1] - z[:-1].mean(axis=1, keepdims=True)
    b = z[1:] - z[1:].mean(axis=1, keepdims=True)
    n = m - 1
    sa = a.sum(axis=1, keepdims=True) - a
    sb = b.sum(axis=1, keepdims=True) - b
    saa = (a * a).sum(axis=1, keepdims=True) - a * a
    sbb = (b * b).sum(axis=1, keepdims=True) - b * b
    sab = (a * b).sum(axis=1, keepdims=True) - a * b
    var_a = saa - sa**2 / n
    var_b = sbb - sb**2 / n
    # When the other columns of a row are (nearly) constant, its variance is
    # lost in the rounding of the difference: undefined.
    defined = (var_a > 1e-10 * saa) & (var_b > 1e-10 * sbb)
    scale = np.sqrt(np.where(defined, var_a * var_b, 1.0))
    out = np.where(defined, (sab - sa * sb / n) / scale, np.nan)
    return np.clip(out, -1.0, 1.0)


@dataclass(frozen=True)
class CorrelationModel:
    """Correlation between neighbouring targets.

    Attributes:
        rho: Correlation between the z-scores of each target and the next one,
            shrunk towards its group (0 when the next target is on another
            chromosome). It includes the offsets of blocks.
        pairs: One row per pair of neighbours on the same chromosome:
            ``chrom``, ``first`` and ``second`` (target positions), ``gap``
            (bases), ``distance`` (group of gaps), ``members_r`` (correlation of
            the PoN members' z-scores at the pair), ``shrunk`` (the same, shrunk
            towards its group) and ``rho`` (the correlation of the noise within
            blocks, once the offsets are taken out; 0 between blocks).
        classes: One row per group of gaps: ``distance``, ``pairs`` (autosomal
            pairs), ``correlation`` (pooled over its pairs), ``spread`` (standard
            deviation of the true correlations between its pairs, on Fisher's z
            scale) and ``weight`` (of a pair's own estimate against the pooled
            one).
        sample_rho: ``rho`` for each sample (pairs in rows, samples in
            columns): a PoN member's leaves out its own z-scores, with the
            pooled correlations and spreads of the run.
    """

    rho: np.ndarray
    pairs: pd.DataFrame
    classes: pd.DataFrame
    sample_rho: np.ndarray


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

    A PoN member is tested against correlations estimated without it: its
    own r of each pair leaves out its z-scores (m - 1 members), and is moved
    towards the same pooled correlation, with the same spread
    (``sample_rho``). Otherwise a CNV of the member, which moves its z-scores
    together at the CNV and apart at its ends, would shift the correlations
    of its own pairs.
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
    member_raw = leave_one_out_pair_correlations(members, config.clip)
    member_sampling = 1 / (m - 4) if m - 1 >= config.min_pair_members else math.inf

    rho = np.zeros(max(n - 1, 0))
    member_rho = np.zeros((max(n - 1, 0), m))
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
        member_weight = (
            spread2 / (spread2 + member_sampling) if math.isfinite(member_sampling) else 0.0
        )
        member_own = np.arctanh(np.clip(member_raw[in_group], -0.999, 0.999))
        member_rho[in_group] = np.tanh(
            np.where(
                np.isfinite(member_own), centre + member_weight * (member_own - centre), centre
            )
        )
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
    member_rho = np.clip(member_rho, 0.0, config.max_rho)
    member_rho[~np.isfinite(gaps)] = 0.0
    sample_rho = np.repeat(rho[:, np.newaxis], z.shape[1], axis=1)
    sample_rho[:, in_pon] = member_rho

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
            "shrunk": rho[same],
            "rho": rho[same],
        },
        columns=list(PAIR_COLUMNS),
    )
    classes = pd.DataFrame(rows, columns=list(CLASS_COLUMNS))
    return CorrelationModel(rho=rho, pairs=pairs, classes=classes, sample_rho=sample_rho)


def effective_targets(rho: np.ndarray) -> float:
    """Number of independent targets that a run of targets is worth, given the
    correlations between its neighbours: 1 + sum (1 - rho) / (1 + rho), which
    is 1' C^-1 1 for the Markov chain of unit variance."""
    rho = np.asarray(rho, dtype=float)
    return float(1 + np.sum((1 - rho) / (1 + rho)))


# --- statistics of segments along a run of targets ------------------------------


def pair_matrix(rho: np.ndarray, n: int, columns: int) -> np.ndarray:
    """Correlations of the n - 1 pairs of neighbours of n targets, one per
    pair (shared by the columns) or one per pair and column, as a matrix
    (pairs in rows)."""
    rho = np.asarray(rho, dtype=float)
    pairs = max(n - 1, 0)
    if rho.ndim <= 1:
        rho = rho.reshape(-1)
        if len(rho) != pairs:
            raise ValueError("rho needs one value per pair of neighbouring targets")
        return np.broadcast_to(rho[:, np.newaxis], (pairs, columns))
    if rho.shape != (pairs, columns):
        raise ValueError("rho needs one value per pair of neighbouring targets and column")
    return rho


class Chain:
    """Generalised least squares statistics of the segments of a run of targets.

    The noise of ``x`` (targets in rows, profiles in columns) is a Gauss-Markov
    chain with standard deviations ``sigma`` and correlations ``rho`` between
    neighbours (one per pair, or one per pair and column). The likelihood of a
    segment [s, e] with level d factorises
    into the marginal term of its first target and one conditional term per
    following target. In whitened form, with u = x / sigma,

        w_t = (u_t - rho u_{t-1}) / sqrt(1 - rho^2),
        c_t = (1/sigma_t - rho / sigma_{t-1}) / sqrt(1 - rho^2),

    -2 log L = sum (w_t - c_t d)^2 + log det, where the first target uses
    u_s and 1/sigma_s. The sums of c w, c^2 and w^2 over any segment come from
    cumulative sums: ``sums(s, e)`` returns 1' S^-1 x, 1' S^-1 1 and
    x' S^-1 x for the covariance S of the segment.

    With ``blocks`` (one label per target, constant over runs of targets), the
    chain is cut between blocks, and each block carries an offset of variance
    ``tau2`` (a scalar, one value per target, constant within blocks, or one
    per target and column). The cost of a segment is then the least, over its
    level d, of (x - d)' V^-1 (x - d), where V adds tau2 11' to the covariance
    of each of its parts (its runs of targets in one block). For a segment
    within one block, that is its residual sum of squares, whatever tau2.
    """

    def __init__(
        self,
        x: np.ndarray,
        sigma: np.ndarray,
        rho: np.ndarray,
        blocks: np.ndarray | None = None,
        tau2: np.ndarray | float = 0.0,
    ) -> None:
        x = np.asarray(x, dtype=float)
        if x.ndim == 1:
            x = x[:, np.newaxis]
        n = len(x)
        sigma = np.broadcast_to(np.asarray(sigma, dtype=float).reshape(n, -1), x.shape)
        rho = pair_matrix(rho, n, x.shape[1])
        if blocks is None:
            block = np.zeros(n, dtype=np.intp)
        else:
            labels = np.asarray(blocks)
            if len(labels) != n:
                raise ValueError("blocks needs one label per target")
            same = labels[1:] == labels[:-1]
            rho = np.where(same[:, np.newaxis], rho, 0.0)
            block = np.concatenate([[0], np.cumsum(~same)]).astype(np.intp)
        inverse = 1 / sigma
        u = x * inverse
        r = rho
        scale = np.sqrt(1 - r**2)
        c = np.zeros_like(x)
        w = np.zeros_like(x)
        c[1:] = (inverse[1:] - r * inverse[:-1]) / scale
        w[1:] = (u[1:] - r * u[:-1]) / scale
        self.shape = x.shape
        self.rho = rho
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
        #: Cost of a breakpoint just before each target (rows) in each column:
        #: the log-determinant of the covariance rises by -log(1 - rho^2) when
        #: the chain is cut there.
        self.cut_cost = np.concatenate([np.zeros((1, x.shape[1])), -np.log1p(-(rho**2))])
        tau2 = np.asarray(tau2, dtype=float)
        self.tau2 = np.broadcast_to(tau2.reshape(n, -1) if tau2.ndim else tau2, x.shape)
        self.block = block
        first = np.flatnonzero(np.concatenate([[True], block[1:] != block[:-1]]))
        last = np.concatenate([first[1:] - 1, [n - 1]]) if n else first
        self.block_first = first
        self.block_last = last
        if len(first) > 1:
            # Statistics of the parts [first target of its block, t] (head) and
            # [t, last target of its block] (tail), and the cumulative sums of
            # those of whole blocks.
            positions = np.arange(n)
            self.head = self._part_stats(first[block], positions)
            self.tail = self._part_stats(positions, last[block])
            whole = self.tail[:, first]
            self.prefix = np.concatenate(
                [np.zeros((4, 1, x.shape[1])), np.cumsum(whole, axis=1)], axis=1
            )

    def sums(self, s: int, e: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Sums of c w, c^2 and w^2 over the segment [s, e], one value per column
        (the chain being cut before s only)."""
        cw = self.start_cw[s] + self.cum_cw[e] - self.cum_cw[s]
        cc = self.start_cc[s] + self.cum_cc[e] - self.cum_cc[s]
        ww = self.start_ww[s] + self.cum_ww[e] - self.cum_ww[s]
        return cw, cc, ww

    def _part_stats(self, s: np.ndarray, e: np.ndarray) -> np.ndarray:
        """Residual sum of squares, weight, weight x mean and weight x mean^2 of
        the parts [s, e] (arrays of positions within one block each), stacked
        on the first axis: the weight of a part is its precision with the
        offset, 1 / (1 / 1'S^-1 1 + tau2)."""
        cw = self.start_cw[s] + self.cum_cw[e] - self.cum_cw[s]
        cc = self.start_cc[s] + self.cum_cc[e] - self.cum_cc[s]
        ww = self.start_ww[s] + self.cum_ww[e] - self.cum_ww[s]
        mean = cw / cc
        weight = cc / (1 + self.tau2[s] * cc)
        return np.stack([ww - cw * mean, weight, weight * mean, weight * mean**2])

    def costs_ending_at(self, e: int) -> np.ndarray:
        """Costs of the segments [s, e], s = 0..e (rows)."""
        a = int(self.block_first[self.block[e]])
        out = np.empty((e + 1, self.shape[1]))
        cw = self.start_cw[a : e + 1] + self.cum_cw[e] - self.cum_cw[a : e + 1]
        cc = self.start_cc[a : e + 1] + self.cum_cc[e] - self.cum_cc[a : e + 1]
        ww = self.start_ww[a : e + 1] + self.cum_ww[e] - self.cum_ww[a : e + 1]
        out[a:] = ww - cw**2 / cc
        if a > 0:
            starts = np.arange(a)
            between = (
                self.prefix[:, self.block[e]][:, np.newaxis]
                - self.prefix[:, self.block[starts] + 1]
            )
            out[:a] = _combined_cost(self.tail[:, :a] + between + self.head[:, e, np.newaxis])
        return out

    def costs_starting_at(self, s: int) -> np.ndarray:
        """Costs of the segments [s, e], e = s..n-1 (rows)."""
        n = self.shape[0]
        z = int(self.block_last[self.block[s]])
        out = np.empty((n - s, self.shape[1]))
        cw = self.start_cw[s] + self.cum_cw[s : z + 1] - self.cum_cw[s]
        cc = self.start_cc[s] + self.cum_cc[s : z + 1] - self.cum_cc[s]
        ww = self.start_ww[s] + self.cum_ww[s : z + 1] - self.cum_ww[s]
        out[: z - s + 1] = ww - cw**2 / cc
        if z < n - 1:
            ends = np.arange(z + 1, n)
            between = (
                self.prefix[:, self.block[ends]] - self.prefix[:, self.block[s] + 1][:, np.newaxis]
            )
            out[z - s + 1 :] = _combined_cost(
                self.tail[:, s, np.newaxis] + between + self.head[:, z + 1 :]
            )
        return out

    def level(self, s: int, e: int) -> tuple[np.ndarray, np.ndarray]:
        """Generalised least squares level of the segment [s, e] and its
        variance, offsets included, one value per column."""
        if self.block[s] == self.block[e]:
            cw, cc, _ = self.sums(s, e)
            return cw / cc, 1 / cc + self.tau2[s]
        between = self.prefix[:, self.block[e]] - self.prefix[:, self.block[s] + 1]
        parts = self.tail[:, s] + between + self.head[:, e]
        return parts[2] / parts[1], 1 / parts[1]

    def part_means(self, s: int, e: int) -> np.ndarray:
        """Mean of each target's part in the segment [s, e] (targets in rows):
        the generalised least squares mean of its run of targets in one block."""
        means = np.empty((e - s + 1, self.shape[1]))
        bounds = np.flatnonzero(np.diff(self.block[s : e + 1])) + s + 1
        for a, b in itertools.pairwise([s, *bounds.tolist(), e + 1]):
            cw, cc, _ = self.sums(a, b - 1)
            means[a - s : b - s] = cw / cc
        return means


def _combined_cost(parts: np.ndarray) -> np.ndarray:
    """Cost of segments made of parts in several blocks, from the sums over
    their parts of the statistics of ``Chain._part_stats``."""
    return parts[0] + parts[3] - parts[2] ** 2 / parts[1]


def optimal_partition(chain: Chain, penalty: float) -> list[list[tuple[int, int]]]:
    """Exact optimal partition of every column (Jackson et al. 2005).

    Minimises the sum, over segments, of their residual sum of squares (each
    segment has its own level), plus ``penalty`` and the cut cost of the chain
    at each breakpoint. Segments are independent given the breakpoints. The
    cost is O(n^2) for n targets (``segment_run`` partitions each gene on its
    own); PELT's pruning (Killick et al. 2012) does not apply, because cutting
    the chain changes the likelihood of the target after the cut.

    Returns:
        For each column, its segments as (first, last) row positions.
    """
    n, m = chain.shape
    best = np.empty((n + 1, m))
    best[0] = -penalty
    last = np.zeros((n + 1, m), dtype=np.intp)
    columns = np.arange(m)
    for k in range(1, n + 1):
        total = best[:k] + chain.costs_ending_at(k - 1) + chain.cut_cost[:k] + penalty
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
    suffix = chain.costs_ending_at(n - 1) + chain.cut_cost  # [s, n-1], cut before s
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
    sigma: np.ndarray,
    rho: np.ndarray,
    n_profiles: int,
    rng: np.random.Generator,
    blocks: np.ndarray | None = None,
    tau: np.ndarray | float = 0.0,
) -> np.ndarray:
    """Profiles without CNV (targets in rows): Gauss-Markov chains of standard
    deviation ``sigma`` and neighbour correlations ``rho``, cut between
    ``blocks``, plus an offset per block, of standard deviation ``tau`` (a
    scalar, or one value per target, constant within blocks)."""
    sigma = np.asarray(sigma, dtype=float)
    rho = np.asarray(rho, dtype=float)
    labels = np.zeros(len(sigma), dtype=np.intp) if blocks is None else np.asarray(blocks)
    same = labels[1:] == labels[:-1]
    rho = np.where(same, rho, 0.0)
    noise = rng.standard_normal((len(sigma), n_profiles))
    unit = np.empty_like(noise)
    unit[0] = noise[0]
    scale = np.sqrt(1 - rho**2)
    for t in range(1, len(sigma)):
        unit[t] = rho[t - 1] * unit[t - 1] + scale[t - 1] * noise[t]
    profiles = unit * sigma[:, np.newaxis]
    tau = np.broadcast_to(np.asarray(tau, dtype=float), (len(sigma),))
    if (tau > 0).any():
        block = np.concatenate([[0], np.cumsum(~same)])
        offsets = rng.standard_normal((block[-1] + 1, n_profiles))[block]
        profiles += tau[:, np.newaxis] * offsets
    return profiles


def calibrate_penalty(
    sigma: np.ndarray,
    rho: np.ndarray,
    blocks: np.ndarray,
    *,
    alpha: float,
    simulations: int,
    seed: int,
) -> float:
    """Penalty with which a profile without CNV gets a breakpoint within a
    block with probability ``alpha``, estimated on simulated profiles.

    Breakpoints are searched within blocks only. A profile gets one when the
    largest critical penalty of its blocks exceeds the penalty; the penalty is
    the 1 - alpha quantile of those of ``simulations`` profiles, each block
    drawn from the chain of the model (standard deviations ``sigma``,
    correlations ``rho`` between each target and the next). The offset of a
    block does not matter: a segment absorbs the offset of its block.
    """
    rng = np.random.default_rng(seed)
    critical = np.full(simulations, -math.inf)
    for rows in block_slices(blocks):
        if rows.stop - rows.start < 2:
            continue
        sd = sigma[rows]
        r = rho[rows.start : rows.stop - 1]
        profiles = null_profiles(sd, r, simulations, rng)
        critical = np.maximum(critical, critical_penalties(Chain(profiles, sd, r)))
    if not np.isfinite(critical).any():
        return 0.0
    return max(float(np.quantile(critical, 1 - alpha)), 0.0)


# --- offsets of genes -------------------------------------------------------------

#: Smallest and largest offset variances of the grid on which the likelihood
#: of each block is computed (log2 ratio squared).
MIN_OFFSET_VARIANCE = 1e-6
MAX_OFFSET_VARIANCE = 1.0

#: Largest array (targets x members x grid points) computed at once.
GRID_CHUNK = 2_000_000

#: Step of that grid, in natural log of the variance. The log-likelihoods are
#: interpolated (cubic spline) on a grid FINE_STEP apart, on which the prior
#: is integrated.
GRID_STEP = 0.25
FINE_STEP = 0.01

#: Bounds of the degrees of freedom of the prior of the offset variances.
PRIOR_DF_BOUNDS = (0.1, 1000.0)

#: A block mean m of variance v + tau2 under the model is left out as an
#: outlier (a CNV, typically) when m^2 / (v + tau2) exceeds this quantile of
#: chi-squared with one degree of freedom.
OUTLIER_CHI2 = float(stats.chi2.ppf(0.999, 1))

#: Largest factor of the offset variances of the samples outside the PoN.
MAX_SELECTION = 100.0

BLOCK_COLUMNS = (
    "chrom",
    "start",
    "end",
    "first_target",
    "last_target",
    "gene",
    "targets",
    "fitted",
    "members",
    "outliers",
    "tau_own",
    "tau",
)


def target_blocks(targets: pd.DataFrame, gap: int) -> np.ndarray:
    """Block of each target: its gene, a run of consecutive targets of one
    chromosome with the same region (``targets["region"]``); targets without
    a gene (empty region) form runs of targets each less than ``gap`` bases
    from the previous one."""
    if not len(targets):
        return np.zeros(0, dtype=int)
    region = targets["region"].astype(str).to_numpy()
    gaps = neighbour_gaps(targets)
    same = np.isfinite(gaps) & (region[1:] == region[:-1])
    close = np.nan_to_num(gaps, nan=np.inf) < gap
    joined = same & ((region[1:] != "") | close)
    return np.concatenate([[0], np.cumsum(~joined)])


def block_slices(blocks: np.ndarray) -> list[slice]:
    """Rows of each block, in order."""
    starts = block_starts(blocks)
    bounds = [*starts.tolist(), len(blocks)]
    return [slice(a, b) for a, b in itertools.pairwise(bounds)]


def within_block_sd(sd: np.ndarray, offset: np.ndarray | float, floor: float) -> np.ndarray:
    """Standard deviation of the noise once the offset of the block is taken
    out: sqrt(sd^2 - offset), but at least ``floor`` x sd.

    For a sample of noise factor 1, ``sd`` is the standard deviation of the
    noise model and ``offset`` is c x tau2, with c the mean of 1 / k^2 over the
    PoN members: the noise model estimates sd^2 as the variance of r / k over
    the members, in which the noise within blocks (which scales with k)
    contributes sigma^2 and the offset (which does not) tau2 / k^2.
    """
    sd = np.asarray(sd, dtype=float)
    return np.sqrt(np.maximum(sd**2 - offset, (floor * sd) ** 2))


def within_block_rho(
    shrunk: np.ndarray,
    sd: np.ndarray,
    sigma: np.ndarray,
    tau2: np.ndarray | float,
    same_block: np.ndarray,
    max_rho: float,
) -> np.ndarray:
    """Correlation of the noise of neighbouring targets within a block, from
    the correlation of their z-scores, which include the block's offset.

    Over the members j, with total standard deviations s and standard
    deviations without the offset sigma, the z-scores of two neighbours
    correlate at mean(tau2 / (s s')) + rho mean(sigma sigma' / (s s')).
    Kept in [0, max_rho]; 0 between blocks, and where undefined.

    Args:
        shrunk: Correlation of the z-scores of each pair of neighbours.
        sd: Total standard deviations of the members (targets in rows).
        sigma: Their standard deviations without the offset; trailing axes
            (a grid of offset variances) carry over to the result.
        tau2: Offset variance of each pair (its first target's block): a
            scalar, one value per pair, or one per pair and point of the
            trailing axes.
        same_block: Pairs within one block.
        max_rho: Largest correlation.
    """
    sd = np.asarray(sd, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    extra = (1,) * (sigma.ndim - sd.ndim)
    offset, noise = within_block_terms(sd, sigma, tau2)
    shrunk = np.asarray(shrunk, dtype=float).reshape(-1, *extra)
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = (shrunk - offset) / noise
    rho = np.clip(np.where(np.isfinite(rho), rho, 0.0), 0.0, max_rho)
    rho[~np.asarray(same_block, dtype=bool)] = 0.0
    return rho


def within_block_terms(
    sd: np.ndarray, sigma: np.ndarray, tau2: np.ndarray | float
) -> tuple[np.ndarray, np.ndarray]:
    """mean(tau2 / (s s')) and mean(sigma sigma' / (s s')) over the members,
    for each pair (:func:`within_block_rho`)."""
    extra = (1,) * (sigma.ndim - sd.ndim)
    total = (sd[:-1] * sd[1:]).reshape(len(sd) - 1, sd.shape[1], *extra)
    tau2 = np.asarray(tau2, dtype=float)
    if tau2.ndim:
        tau2 = tau2.reshape(tau2.shape[0], 1, *tau2.shape[1:])
    return _member_mean(tau2 / total), _member_mean(sigma[:-1] * sigma[1:] / total)


def _member_mean(values: np.ndarray) -> np.ndarray:
    """Mean over axis 1 (the members) of the finite values; NaN where there
    are none."""
    finite = np.isfinite(values)
    count = finite.sum(axis=1)
    total = np.where(finite, values, 0.0).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(count > 0, total / count, np.nan)


def block_starts(blocks: np.ndarray) -> np.ndarray:
    """Position of the first target of each block."""
    blocks = np.asarray(blocks)
    if len(blocks) == 0:
        return np.zeros(0, dtype=np.intp)
    return np.flatnonzero(np.concatenate([[True], blocks[1:] != blocks[:-1]]))


def chain_statistics(
    x: np.ndarray, sigma: np.ndarray, rho: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Sufficient statistics of a Gauss-Markov chain along the first axis.

    With S the covariance of the chain (standard deviations ``sigma``,
    correlations ``rho`` between consecutive elements, first axis one
    shorter), returns 1'S^-1 1, 1'S^-1 x, x'S^-1 x and log det(2 pi S), over
    the first axis; the other axes broadcast. With an offset of variance tau2
    shared by all the elements, the log-likelihood of x is

        -1/2 [log det(2 pi S) + log(1 + tau2 cc) + ww - tau2 cw^2 / (1 + tau2 cc)]

    (matrix determinant lemma and Sherman-Morrison formula), and the
    generalised least squares mean is cw / cc, of variance 1 / cc + tau2.
    """
    x, sigma, rho = (np.asarray(a, dtype=float) for a in (x, sigma, rho))
    inverse = 1 / sigma
    u = x * inverse
    scale = np.sqrt(1 - rho**2)
    c = np.broadcast_to(inverse, np.broadcast_shapes(inverse.shape, u.shape)).copy()
    w = np.broadcast_to(u, c.shape).copy()
    c[1:] = (inverse[1:] - rho * inverse[:-1]) / scale
    w[1:] = (u[1:] - rho * u[:-1]) / scale
    log_det = np.log(2 * math.pi * sigma**2).sum(axis=0) + np.log1p(-(rho**2)).sum(axis=0)
    return (c * c).sum(axis=0), (c * w).sum(axis=0), (w * w).sum(axis=0), log_det


@dataclass(frozen=True)
class VariancePrior:
    """Scaled inverse chi-squared prior of variances: ``df`` degrees of freedom
    and scale ``scale`` (a variance). With ``df`` infinite, all the mass is at
    ``scale``."""

    df: float
    scale: float

    def log_weights(self, grid: np.ndarray) -> np.ndarray:
        """Log prior probability of each point of an evenly spaced grid of log
        variances, normalised on the grid.

        The density of u = log variance is proportional to
        exp(-df / 2 x (u + scale x exp(-u))).
        """
        if math.isinf(self.df):
            weights = np.full(len(grid), -math.inf)
            weights[np.argmin(np.abs(grid - math.log(self.scale)))] = 0.0
            return weights
        log_density = -0.5 * self.df * (grid + self.scale * np.exp(-grid))
        return log_density - special.logsumexp(log_density)

    def median(self, grid: np.ndarray) -> float:
        """Median of the prior on the grid."""
        cumulative = np.cumsum(np.exp(self.log_weights(grid)))
        return float(np.exp(grid[min(np.searchsorted(cumulative, 0.5), len(grid) - 1)]))


def prior_objective(
    theta: np.ndarray, loglik: np.ndarray, grid: np.ndarray, df: float | None = None
) -> tuple[float, np.ndarray]:
    """Minus the log marginal likelihood of blocks under a scaled inverse
    chi-squared prior, and its gradient.

    Args:
        theta: (log df, log scale), or (log scale,) when ``df`` is given.
        loglik: Log-likelihood of the data of each block (columns) at each log
            variance of ``grid`` (rows).
        grid: Evenly spaced log variances.
        df: Fixed degrees of freedom, or None.

    With ld the unnormalised log prior on the grid, q the prior and p_gb the
    posterior of block b, the gradient is
    -sum_b sum_g p_gb (dld_g - sum_h q_h dld_h): one pass over the grid,
    instead of one per parameter for a numerical gradient.
    """
    prior_df = math.exp(theta[0]) if df is None else float(df)
    scale = math.exp(theta[-1])
    log_density = -0.5 * prior_df * (grid + scale * np.exp(-grid))
    log_weights = log_density - special.logsumexp(log_density)
    total = log_weights[:, np.newaxis] + loglik
    top = total.max(axis=0)
    density = np.exp(total - top)
    sums = density.sum(axis=0)
    mass = (density / sums).sum(axis=1)
    weights = np.exp(log_weights)
    derivatives = [-0.5 * prior_df * scale * np.exp(-grid)]
    if df is None:
        derivatives.insert(0, log_density)
    gradient = [-(mass @ d - loglik.shape[1] * (weights @ d)) for d in derivatives]
    return -float((np.log(sums) + top).sum()), np.array(gradient)


def fit_variance_prior(
    loglik: np.ndarray, grid: np.ndarray, df: float | None = None
) -> VariancePrior:
    """Prior of the variances of blocks that maximises the marginal likelihood
    of their data, the likelihood of each block being integrated over the prior
    on the grid (type II maximum likelihood, :func:`prior_objective`; Smyth
    2004 for a scaled inverse chi-squared prior of variances).

    Args:
        loglik: Log-likelihood of the data of each block (columns) at each log
            variance of ``grid`` (rows).
        grid: Evenly spaced log variances.
        df: Degrees of freedom of the prior, or None to estimate them;
            ``math.inf`` fits one variance shared by all the blocks.
    """
    common = float(np.exp(grid[np.argmax(loglik.sum(axis=1))]))
    if df is not None and math.isinf(df):
        return VariancePrior(math.inf, common)
    scale_bounds = (float(grid[0]), float(grid[-1]))
    if df is None:
        df_bounds = (math.log(PRIOR_DF_BOUNDS[0]), math.log(PRIOR_DF_BOUNDS[1]))
        starts = [np.array([math.log(d), math.log(common)]) for d in (1.0, 10.0, 100.0)]
        bounds = [df_bounds, scale_bounds]
    else:
        starts = [np.array([math.log(common)])]
        bounds = [scale_bounds]
    best = min(
        (
            optimize.minimize(
                prior_objective,
                start,
                args=(loglik, grid, df),
                jac=True,
                method="L-BFGS-B",
                bounds=bounds,
            )
            for start in starts
        ),
        key=lambda fit: fit.fun,
    )
    return VariancePrior(math.exp(best.x[0]) if df is None else float(df), math.exp(best.x[-1]))


def posterior_variances(loglik: np.ndarray, grid: np.ndarray, prior: VariancePrior) -> np.ndarray:
    """Posterior mean of the variance of each block (columns of ``loglik``)."""
    log_post = prior.log_weights(grid)[:, np.newaxis] + loglik
    log_post = log_post - special.logsumexp(log_post, axis=0)
    return np.exp(special.logsumexp(log_post + grid[:, np.newaxis], axis=0))


def _crossing(values: np.ndarray, level: float, grid: np.ndarray) -> np.ndarray:
    """For each column of ``values`` (decreasing along the grid, in rows), the
    grid value at which it falls to ``level``, interpolated linearly; the ends
    of the grid when it does not cross; NaN for a column without values."""
    below = values <= level
    first = np.argmax(below, axis=0)
    columns = np.arange(values.shape[1])
    result = np.where(below.any(axis=0), grid[first], grid[-1])
    inside = below.any(axis=0) & (first > 0)
    high = values[first[inside] - 1, columns[inside]]
    low = values[first[inside], columns[inside]]
    share = (high - level) / (high - low)
    before, after = grid[first[inside] - 1], grid[first[inside]]
    result[inside] = before + share * (after - before)
    result[np.isnan(values).all(axis=0)] = np.nan
    return result


@dataclass(frozen=True)
class OffsetModel:
    """Offsets of the blocks of targets (roughly, genes).

    Attributes:
        tau2: Variance of the offset of each target's block, in a PoN member.
        rho: Correlation of the noise within blocks between each target and
            the next one (0 between blocks).
        sample_rho: The same for each sample (pairs in rows), from its own
            correlations of z-scores (``sample_shrunk`` of
            :func:`fit_offsets`).
        spread: Mean of 1 / k^2 over the PoN members (k: noise factor), which
            turns an offset variance into its share of the noise model's
            variance of a sample of factor 1 (:func:`within_block_sd`).
        block_tau2: Posterior mean of the offset variance of each block.
        block_own: Maximum likelihood estimate of that variance from the block
            alone (NaN without data).
        block_fitted: Blocks that entered the estimate of the prior (autosomal,
            with at least ``min_block_targets`` targets).
        block_members: PoN members whose mean entered the estimate, per block.
        block_outliers: PoN members left out of it as outliers, per block.
        prior: Prior of the offset variances of blocks.
        selection: Factor of the offset variances in the samples outside the
            PoN.
        selection_pairs: Block means of samples outside the PoN that entered
            the estimate of that factor.
    """

    tau2: np.ndarray
    rho: np.ndarray
    sample_rho: np.ndarray
    spread: float
    block_tau2: np.ndarray
    block_own: np.ndarray
    block_fitted: np.ndarray
    block_members: np.ndarray
    block_outliers: np.ndarray
    prior: VariancePrior
    selection: float
    selection_pairs: int


def fit_offsets(
    ratio: np.ndarray,
    unit_sd: np.ndarray,
    factors: np.ndarray,
    in_pon: np.ndarray,
    shrunk: np.ndarray,
    blocks: np.ndarray,
    usable: np.ndarray,
    config: SegmentConfig,
    sample_shrunk: np.ndarray | None = None,
) -> OffsetModel:
    """Offset variance of every block, and the correlation of the noise within
    blocks, estimated together from the PoN members.

    Args:
        ratio: log2 ratios (targets in rows, samples in columns).
        unit_sd: Their standard deviations from the noise model, divided by
            the noise factors (offsets included).
        factors: Noise factor of each sample.
        in_pon: PoN members.
        shrunk: Correlation of the members' z-scores between each target and
            the next one (:attr:`CorrelationModel.rho`).
        blocks: Block of each target.
        usable: Targets whose blocks may enter the estimate of the prior (the
            autosomal ones).
        config: Parameters of the segmentation.
        sample_shrunk: Correlation of the z-scores of each pair for each
            sample (:attr:`CorrelationModel.sample_rho`), turned into
            ``sample_rho`` with the terms of ``shrunk``; ``shrunk`` for every
            sample when None.

    In member j, the log2 ratio of a target is the offset of its block, of
    variance tau2_b, plus noise within the block of standard deviation k_j x
    :func:`within_block_sd` and neighbour correlations
    :func:`within_block_rho`, both of which depend on tau2_b. The block's
    log2 ratios in a member are then Gaussian, of covariance S + tau2_b 11'
    with S that of the chain, and their likelihood (:func:`chain_statistics`)
    is computed on a grid of log variances of tau2_b, the chain being
    recomputed at every point. The offset adds the same covariance to all
    the pairs of targets of the block, whatever their distance, while that
    of the chain decays with it: the pairs of distant targets of the block
    tell the offset from the noise.

    The offset variances of blocks get a scaled inverse chi-squared prior,
    fitted by marginal likelihood over the blocks that have at least
    ``min_block_targets`` autosomal targets (:func:`fit_variance_prior`), and
    each block gets the posterior mean of its variance. A member whose
    m^2 / (v + tau2_b) exceeds the 0.999 quantile of chi-squared (1 df) is
    left out as an outlier (a CNV in a member, typically): first against a
    robust estimate of each block (the median of m^2 / (v + tau2_b) over the
    members matches that of chi-squared), then against the posterior mean,
    until the outliers no longer change; m is the generalised least squares
    mean of the block and v its variance under the chain. Blocks without any
    member get the prior median.

    The samples outside the PoN may have been left out for their larger
    offsets: their offset variances are tau2_b times a factor, estimated on
    their own means of the fitted blocks (:func:`fit_selection`).
    """
    in_pon = np.asarray(in_pon, dtype=bool)
    n = len(blocks)
    same = blocks[1:] == blocks[:-1]
    starts = block_starts(blocks)
    ends = np.append(starts[1:], n)
    sizes = ends - starts
    first_of = np.repeat(np.arange(len(starts)), sizes)
    members = np.flatnonzero(in_pon)
    k = factors[members]
    unit = unit_sd[:, members]
    sd = unit * k
    spread = float(np.mean(1 / k**2)) if len(k) else 1.0
    floor = config.min_within_sd
    fitted = (
        np.logical_and.reduceat(np.asarray(usable, dtype=bool), starts)
        & (sizes >= config.min_block_targets)
        if n
        else np.zeros(0, dtype=bool)
    )

    def chain_rho(tau2_targets: np.ndarray) -> np.ndarray:
        sigma = k * within_block_sd(unit, spread * tau2_targets[:, np.newaxis], floor)
        return within_block_rho(shrunk, sd, sigma, tau2_targets[:-1], same, config.max_rho)

    def sample_chain_rho(tau2_targets: np.ndarray, rho: np.ndarray) -> np.ndarray:
        if sample_shrunk is None or n < 2:
            return np.repeat(rho[:, np.newaxis], ratio.shape[1], axis=1)
        sigma = k * within_block_sd(unit, spread * tau2_targets[:, np.newaxis], floor)
        offset, noise = within_block_terms(sd, sigma, tau2_targets[:-1])
        with np.errstate(divide="ignore", invalid="ignore"):
            values = (np.asarray(sample_shrunk, dtype=float) - offset[:, np.newaxis]) / noise[
                :, np.newaxis
            ]
        values = np.clip(np.where(np.isfinite(values), values, 0.0), 0.0, config.max_rho)
        values[~same] = 0.0
        return values

    if n == 0 or len(members) == 0 or not fitted.any():
        zero = np.zeros(n)
        rho = chain_rho(zero) if n else np.zeros(0)
        return OffsetModel(
            tau2=zero,
            rho=rho,
            sample_rho=sample_chain_rho(zero, rho),
            spread=spread,
            block_tau2=np.zeros(len(starts)),
            block_own=np.full(len(starts), np.nan),
            block_fitted=fitted,
            block_members=np.zeros(len(starts), dtype=int),
            block_outliers=np.zeros(len(starts), dtype=int),
            prior=VariancePrior(math.inf, 0.0),
            selection=1.0,
            selection_pairs=0,
        )

    # Log-likelihood of each block's log2 ratios in each member on a grid of
    # log offset variances; the chain is recomputed at every point.
    x = ratio[:, members]
    grid = np.arange(math.log(MIN_OFFSET_VARIANCE), math.log(MAX_OFFSET_VARIANCE), GRID_STEP)
    points = np.exp(grid)
    log_density = np.empty((len(grid), len(starts), len(members)))
    standardised = np.empty_like(log_density)
    for b, (a, z) in enumerate(zip(starts, ends, strict=True)):
        step = max(1, GRID_CHUNK // ((z - a) * len(members)))
        for chunk in range(0, len(grid), step):
            tau2 = points[chunk : chunk + step]
            sigma = k[:, np.newaxis] * within_block_sd(
                unit[a:z, :, np.newaxis], spread * tau2, floor
            )
            rho = within_block_rho(
                shrunk[a : z - 1],
                sd[a:z],
                sigma,
                np.broadcast_to(tau2, (z - a - 1, len(tau2))),
                np.ones(z - a - 1, dtype=bool),
                config.max_rho,
            )
            cc, cw, ww, log_det = chain_statistics(
                x[a:z, :, np.newaxis], sigma, rho[:, np.newaxis, :]
            )
            shrink = 1 + tau2 * cc
            log_density[chunk : chunk + step, b] = (
                -0.5 * (log_det + np.log(shrink) + ww - tau2 * cw**2 / shrink)
            ).T
            # The generalised least squares mean, over its standard deviation.
            standardised[chunk : chunk + step, b] = (cw**2 / (cc * shrink)).T
    present = np.isfinite(log_density).all(axis=0)
    fine = np.arange(grid[0], grid[-1] + FINE_STEP / 2, FINE_STEP)
    blocks_index = np.arange(len(starts))

    def outliers_at(log_tau2: np.ndarray) -> np.ndarray:
        nearest = np.clip(np.rint((log_tau2 - grid[0]) / GRID_STEP).astype(int), 0, len(grid) - 1)
        return present & ~(standardised[nearest, blocks_index] <= OUTLIER_CHI2)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        robust = _crossing(
            np.nanmedian(np.where(present, standardised, np.nan), axis=2), CHI2_1_MEDIAN, grid
        )
    outlier = outliers_at(np.nan_to_num(robust, nan=grid[0])) & np.isfinite(robust)[:, None]
    df = config.offset_prior_df if fitted.sum() >= config.min_offset_blocks else math.inf
    for _ in range(10):
        keep = present & ~outlier
        loglik = interpolate.CubicSpline(
            grid, np.where(keep, log_density, 0.0).sum(axis=2), axis=0
        )(fine)
        prior = fit_variance_prior(loglik[:, fitted], fine, df)
        posterior = posterior_variances(loglik, fine, prior)
        posterior[~keep.any(axis=1)] = prior.median(fine)
        updated = outliers_at(np.log(posterior))
        if (updated == outlier).all():
            break
        outlier = updated
    keep = present & ~outlier
    own = np.where(keep.any(axis=1), np.exp(fine[np.argmax(loglik, axis=0)]), np.nan)
    tau2 = posterior[first_of]
    rho = chain_rho(tau2)
    sample_rho = sample_chain_rho(tau2, rho)

    selection, pairs = 1.0, 0
    others = np.flatnonzero(~in_pon)
    if config.selection_correction and len(others):
        # Generalised least squares means under the final chain: the noise
        # model was not estimated on these samples, so its weights do not
        # shrink their offsets.
        mean = np.empty((int(fitted.sum()), len(others)))
        variance = np.empty_like(mean)
        for row, b in enumerate(np.flatnonzero(fitted)):
            a, z = starts[b], ends[b]
            sigma = factors[others] * within_block_sd(
                unit_sd[a:z][:, others], spread * posterior[b], floor
            )
            cc, cw, _, _ = chain_statistics(
                ratio[a:z][:, others], sigma, rho[a : z - 1, np.newaxis]
            )
            mean[row], variance[row] = cw / cc, 1 / cc
        selection, pairs = fit_selection(
            mean, variance, posterior[fitted], config.min_selection_pairs
        )
    return OffsetModel(
        tau2=tau2,
        rho=rho,
        sample_rho=sample_rho,
        spread=spread,
        block_tau2=posterior,
        block_own=own,
        block_fitted=fitted,
        block_members=keep.sum(axis=1),
        block_outliers=(present & ~keep).sum(axis=1),
        prior=prior,
        selection=selection,
        selection_pairs=pairs,
    )


def fit_selection(
    mean: np.ndarray, variance: np.ndarray, tau2: np.ndarray, min_pairs: int
) -> tuple[float, int]:
    """Factor gamma of the offset variances of the samples outside the PoN.

    Args:
        mean: Means m of blocks (rows) in those samples (columns).
        variance: Their variances v under the chain, offsets excluded.
        tau2: Offset variance of each block in the PoN members.
        min_pairs: Fewest means needed; with fewer, gamma is 1.

    The samples outside the PoN are those most likely to carry CNVs, and a
    CNV of a whole block cannot be told from a large offset. So the means
    beyond the 0.999 quantile of the members' model, m^2 / (v + tau2) >
    OUTLIER_CHI2, are left out whatever gamma, and gamma maximises, in
    [1, MAX_SELECTION], the likelihood of the other means under
    m ~ N(0, v + gamma tau2) truncated at that bound. The bound does not
    move with gamma: left out against the estimate itself, the CNVs would
    raise gamma, which would then keep them in.

    Returns:
        gamma, and the number of means it was estimated from.
    """
    t = np.broadcast_to(np.asarray(tau2, dtype=float)[:, np.newaxis], mean.shape)
    present = np.isfinite(mean) & np.isfinite(variance) & (t > 0)
    m2, v, t = mean[present] ** 2, variance[present], t[present]
    bound = OUTLIER_CHI2 * (v + t)
    keep = m2 <= bound
    if keep.sum() < min_pairs:
        return 1.0, int(keep.sum())
    m2, v, t, bound = m2[keep], v[keep], t[keep], bound[keep]

    def negative_loglik(gamma: float) -> float:
        total = v + gamma * t
        inside = special.erf(np.sqrt(bound / (2 * total)))
        return float(np.sum(np.log(total) + m2 / total + 2 * np.log(inside)))

    fit = optimize.minimize_scalar(negative_loglik, bounds=(1.0, MAX_SELECTION), method="bounded")
    # The optimum on the bound: gamma = 1 exactly.
    gamma = min((1.0, float(fit.x)), key=negative_loglik)
    return gamma, int(keep.sum())


# --- the run ------------------------------------------------------------------------


@dataclass(frozen=True)
class SegmentResult:
    """Segments of every sample of a run.

    Attributes:
        segments: One row per segment, with the columns of ``SEGMENT_COLUMNS``:
            ``start`` and ``end`` of its first and last targets, ``gene`` (the
            region of its block, empty for targets without a gene),
            ``targets``, ``n_eff`` (independent targets it is worth, given the
            correlations), ``log2_ratio`` (generalised least squares level),
            ``se`` (its standard error, offset of its block included) and
            ``t`` (log2_ratio / se). Each segment lies within one block.
        samples: One row per sample: ``breakpoints`` (within genes) and
            ``residual_autocorrelation`` (correlation between the whitened
            residuals of neighbouring targets; near 0 when the correlation
            model fits the sample).
        correlation: The correlation between neighbouring targets; its
            ``pairs`` include the ``rho`` used.
        rho: Correlation of the noise between each target and the next one
            within blocks (0 between blocks and chromosomes).
        sample_rho: The same for each sample (pairs in rows, samples in
            columns): a PoN member's is estimated without its own z-scores
            (:func:`fit_correlation`).
        blocks: Block of each target.
        offsets: One row per block, with the columns of ``BLOCK_COLUMNS``:
            its first and last targets, ``gene``, ``targets``, ``fitted`` (it entered
            the estimate of the prior), ``members`` (PoN members whose mean
            entered the estimate), ``outliers`` (members left out),
            ``tau_own`` (standard deviation of the offsets from the block
            alone, maximum likelihood) and ``tau`` (the one used: square root
            of the posterior mean of the variance), for PoN members.
        tau2: Offset variance of each target's block in a PoN member.
        offset_prior: Prior of the offset variances of blocks.
        selection: Factor of the offset variances in the samples outside the
            PoN.
        typical_sd: Standard deviations of the noise within blocks of a
            typical sample, with which the penalty was calibrated.
        alpha: Probability of a breakpoint in a sample without CNV, which set
            the penalty.
        penalty: Penalty of a breakpoint (on the scale of -2 log likelihood).
        sigma: Standard deviation of the noise within blocks of each target
            and sample (targets in rows), noise factor included.
        sample_tau2: Offset variance of each target's block in each sample
            (targets in rows).
        bounds: Positions, in the target table, of the first and last targets
            of each segment (one row per row of ``segments``).
    """

    segments: pd.DataFrame
    samples: pd.DataFrame
    correlation: CorrelationModel
    rho: np.ndarray
    sample_rho: np.ndarray
    blocks: np.ndarray
    offsets: pd.DataFrame
    tau2: np.ndarray
    offset_prior: VariancePrior
    selection: float
    typical_sd: np.ndarray
    alpha: float
    penalty: float
    sigma: np.ndarray
    sample_tau2: np.ndarray
    bounds: np.ndarray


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
    regions = targets["region"].astype(str).to_numpy()
    starts = targets["start"].to_numpy()
    ends = targets["end"].to_numpy()
    autosomal = autosomal_mask(targets)

    correlation = fit_correlation(noise.z.to_numpy(dtype=float), targets, in_pon, config)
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
    unit = sd / factors
    offsets = fit_offsets(
        values,
        unit,
        factors,
        in_pon,
        correlation.rho,
        blocks,
        autosomal,
        config,
        sample_shrunk=correlation.sample_rho,
    )
    rho = offsets.rho
    sample_rho = offsets.sample_rho
    # The noise within blocks scales with the noise factor; the offsets do not,
    # and those of the samples outside the PoN may have their own factor.
    sigma = factors * within_block_sd(
        unit, offsets.spread * offsets.tau2[:, np.newaxis], config.min_within_sd
    )
    tau2 = offsets.tau2[:, np.newaxis] * np.where(in_pon, 1.0, offsets.selection)
    pairs = correlation.pairs.assign(rho=rho[correlation.pairs["first"].to_numpy()])
    correlation = replace(correlation, pairs=pairs)
    block_table = _block_table(offsets, blocks, targets)
    fitted = block_table["fitted"].to_numpy(dtype=bool)
    log.info(
        "Gene offsets: %d blocks (%d fitted); standard deviation %s (log2, median over the "
        "fitted blocks); prior: %s degrees of freedom, standard deviation %.3f%s",
        len(block_table),
        int(fitted.sum()),
        f"{np.median(block_table['tau'][fitted]):.3f}" if fitted.any() else "-",
        f"{offsets.prior.df:.3g}",
        math.sqrt(offsets.prior.scale),
        f"; factor outside the PoN {offsets.selection:.2f} ({offsets.selection_pairs} block means)"
        if config.selection_correction
        else "",
    )

    # Standard deviations of a typical sample (factor 1): the penalty does not
    # depend on a sample's factor, which scales the noise within blocks.
    total = np.median(unit[:, in_pon], axis=1)
    undefined = ~np.isfinite(total)
    if undefined.any():
        total[undefined] = np.max(total[~undefined]) if (~undefined).any() else 1.0
    typical = within_block_sd(total, offsets.spread * offsets.tau2, config.min_within_sd)
    penalty = calibrate_penalty(
        typical,
        rho,
        blocks,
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
    bounds = []
    breakpoints = np.zeros(len(samples), dtype=int)
    residual_pairs: list[list[tuple[np.ndarray, np.ndarray]]] = [[] for _ in samples]
    for block_rows in block_slices(blocks):
        x = values[block_rows]
        s = sigma[block_rows]
        r = sample_rho[block_rows.start : block_rows.stop - 1]
        usable = np.flatnonzero(np.isfinite(x).all(axis=0) & np.isfinite(s).all(axis=0))
        if len(usable) == 0:
            continue
        t2 = tau2[block_rows][:, usable]
        chain = Chain(x[:, usable], s[:, usable], r[:, usable], tau2=t2)
        partitions = optimal_partition(chain, penalty)
        offset = block_rows.start
        for k, column in enumerate(usable):
            segments = partitions[k]
            breakpoints[column] += len(segments) - 1
            for first, last in segments:
                record, residuals = _segment_record(chain, k, first, last)
                record.update(
                    sample=samples[column],
                    chrom=chrom[offset + first],
                    start=starts[offset + first],
                    end=ends[offset + last],
                    first_target=names[offset + first],
                    last_target=names[offset + last],
                    gene=regions[offset],
                )
                rows.append(record)
                bounds.append((offset + first, offset + last))
                if len(residuals) > 1:
                    residual_pairs[column].append((residuals[:-1], residuals[1:]))

    # Sample by sample, in genomic order.
    segments = pd.DataFrame(rows, columns=list(SEGMENT_COLUMNS))
    column_of = {name: i for i, name in enumerate(samples)}
    order = np.lexsort(
        (
            np.array([first for first, _ in bounds], dtype=np.intp),
            np.array([column_of[name] for name in segments["sample"]], dtype=np.intp),
        )
    )
    segments = segments.iloc[order].reset_index(drop=True)
    bounds = [bounds[i] for i in order]
    autocorrelation = np.array(
        [_pooled_correlation(pairs, config.clip) for pairs in residual_pairs]
    )
    sample_table = pd.DataFrame(
        {"breakpoints": breakpoints, "residual_autocorrelation": autocorrelation},
        index=samples,
    ).rename_axis("sample")
    with_breakpoints = int((breakpoints[in_pon] > 0).sum())
    log.info(
        "Segments: %d breakpoints within genes in %d of %d samples; PoN members with a "
        "breakpoint: %d of %d",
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
        rho=rho,
        sample_rho=sample_rho,
        blocks=blocks,
        offsets=block_table,
        tau2=offsets.tau2,
        offset_prior=offsets.prior,
        selection=offsets.selection,
        typical_sd=typical,
        alpha=config.alpha,
        penalty=penalty,
        sigma=sigma,
        sample_tau2=np.broadcast_to(tau2, values.shape).copy(),
        bounds=np.array(bounds, dtype=np.intp).reshape(-1, 2),
    )


def _block_table(offsets: OffsetModel, blocks: np.ndarray, targets: pd.DataFrame) -> pd.DataFrame:
    """One row per block: its targets and the estimates of its offset variance."""
    starts = block_starts(blocks)
    lasts = np.append(starts[1:], len(blocks)) - 1
    names = targets["name"].to_numpy()
    return pd.DataFrame(
        {
            "chrom": targets["chrom"].to_numpy()[starts],
            "start": targets["start"].to_numpy()[starts],
            "end": targets["end"].to_numpy()[lasts],
            "first_target": names[starts],
            "last_target": names[lasts],
            "gene": targets["region"].astype(str).to_numpy()[starts],
            "targets": lasts - starts + 1,
            "fitted": offsets.block_fitted,
            "members": offsets.block_members,
            "outliers": offsets.block_outliers,
            "tau_own": np.sqrt(offsets.block_own),
            "tau": np.sqrt(offsets.block_tau2),
        },
        columns=list(BLOCK_COLUMNS),
    )


def _segment_record(chain: Chain, column: int, first: int, last: int) -> tuple[dict, np.ndarray]:
    """Statistics of one segment of one column of a chain, and its whitened
    residuals around the means of its parts (which absorb the offsets)."""
    level, variance = chain.level(first, last)
    se = math.sqrt(float(variance[column]))
    means = chain.part_means(first, last)[:, column]
    residuals = np.concatenate(
        [
            [chain.u[first, column] - means[0] * chain.inverse[first, column]],
            chain.w[first + 1 : last + 1, column]
            - means[1:] * chain.c[first + 1 : last + 1, column],
        ]
    )
    record = {
        "targets": last - first + 1,
        "n_eff": effective_targets(chain.rho[first:last, column]),
        "log2_ratio": float(level[column]),
        "se": se,
        "t": float(level[column]) / se,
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
