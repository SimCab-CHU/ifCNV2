from __future__ import annotations

import itertools
import math

import numpy as np
import pandas as pd
import pytest
from runfactory import Cnv, simulate_depth, simulate_targets
from scipy import optimize, stats

from ifcnv.config import SegmentConfig
from ifcnv.errors import InputError
from ifcnv.noise import fit_noise
from ifcnv.pon import select_pon
from ifcnv.segment import (
    BLOCK_COLUMNS,
    Chain,
    VariancePrior,
    block_slices,
    calibrate_penalty,
    chain_statistics,
    critical_penalties,
    distance_classes,
    effective_targets,
    fit_correlation,
    fit_offsets,
    fit_selection,
    fit_variance_prior,
    leave_one_out_pair_correlations,
    neighbour_gaps,
    null_profiles,
    optimal_partition,
    pair_correlations,
    posterior_variances,
    prior_objective,
    segment_run,
    target_blocks,
    within_block_rho,
    within_block_sd,
)
from ifcnv.targets import make_targets


def markov_covariance(sigma: np.ndarray, rho: np.ndarray) -> np.ndarray:
    n = len(sigma)
    correlation = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            correlation[i, j] = correlation[j, i] = np.prod(rho[i:j])
    return correlation * np.outer(sigma, sigma)


def test_chain_sums_are_generalised_least_squares():
    rng = np.random.default_rng(1)
    sigma = rng.uniform(0.1, 0.4, 7)
    rho = rng.uniform(0, 0.9, 6)
    x = rng.normal(0, 0.3, 7)
    covariance = markov_covariance(sigma, rho)
    chain = Chain(x, sigma, rho)
    for first, last in [(0, 6), (2, 5), (3, 3), (1, 6)]:
        rows = slice(first, last + 1)
        precision = np.linalg.inv(covariance[rows, rows])
        ones = np.ones(last - first + 1)
        cw, cc, ww = chain.sums(first, last)
        assert cw[0] == pytest.approx(ones @ precision @ x[rows])
        assert cc[0] == pytest.approx(ones @ precision @ ones)
        assert ww[0] == pytest.approx(x[rows] @ precision @ x[rows])
        # Cutting the chain before a target adds -log(1 - rho^2) to the log-determinant.
        log_det = np.linalg.slogdet(covariance[rows, rows])[1]
        cut = chain.cut_cost[first + 1 : last + 1, 0]
        expected = np.sum(np.log(sigma[rows] ** 2)) - np.sum(cut)
        assert log_det == pytest.approx(expected)


def test_chain_with_correlations_per_column_matches_each_column():
    rng = np.random.default_rng(34)
    n, m = 12, 3
    x = rng.normal(0, 0.3, (n, m))
    sigma = rng.uniform(0.1, 0.4, (n, m))
    rho = rng.uniform(0, 0.8, (n - 1, m))
    blocks = np.repeat([0, 1], [7, n - 7])
    tau2 = rng.uniform(0, 0.02, (n, m))
    chain = Chain(x, sigma, rho, blocks, tau2)
    found = optimal_partition(chain, 4.0)
    for j in range(m):
        alone = Chain(x[:, j], sigma[:, j], rho[:, j], blocks, tau2[:, j])
        np.testing.assert_allclose(chain.cut_cost[:, j], alone.cut_cost[:, 0])
        assert chain.cut_cost[7, j] == 0  # no correlation between blocks
        for start in range(n):
            np.testing.assert_allclose(
                chain.costs_starting_at(start)[:, j], alone.costs_starting_at(start)[:, 0]
            )
        assert found[j] == optimal_partition(alone, 4.0)[0]
    with pytest.raises(ValueError, match="rho needs"):
        Chain(x, sigma, rho[:, :2], blocks)


def segment_covariance(sigma, rho, blocks, tau2, first, last):
    """Covariance of a segment cut into parts by blocks, each part with its own
    offset, of its block's variance tau2 (one value per target), when the
    segment spans several blocks."""
    rows = np.arange(first, last + 1)
    cut = np.where(blocks[1:] == blocks[:-1], rho, 0.0)
    covariance = np.zeros((len(rows), len(rows)))
    labels = blocks[rows]
    for label in np.unique(labels):
        part = np.flatnonzero(labels == label)
        inner = rows[part]
        block = markov_covariance(sigma[inner], cut[inner[0] : inner[-1]])
        if len(np.unique(labels)) > 1:
            block = block + tau2[inner[0]]
        covariance[np.ix_(part, part)] = block
    return covariance


@pytest.mark.parametrize("per_column", [False, True])
def test_block_chain_costs_are_generalised_least_squares(per_column):
    rng = np.random.default_rng(12)
    n = 9
    sigma = rng.uniform(0.1, 0.4, n)
    rho = rng.uniform(0, 0.9, n - 1)
    blocks = np.array([0, 0, 0, 1, 1, 2, 2, 2, 2])
    tau2 = np.array([0.03, 0.01, 0.08])[blocks]
    factor = np.array([1.0, 2.0, 0.5]) if per_column else np.ones(3)
    x = rng.normal(0, 0.3, (n, 3))
    chain = Chain(x, sigma, rho, blocks, tau2[:, np.newaxis] * factor if per_column else tau2)
    for first, last in [(0, 8), (1, 4), (2, 3), (4, 7), (5, 8), (6, 6)]:
        spans = len(np.unique(blocks[first : last + 1])) > 1
        level, variance = chain.level(first, last)
        for column in range(3):
            t2 = tau2 * factor[column]
            covariance = segment_covariance(sigma, rho, blocks, t2, first, last)
            precision = np.linalg.inv(covariance)
            ones = np.ones(last - first + 1)
            segment = x[first : last + 1, column]
            d = ones @ precision @ segment / (ones @ precision @ ones)
            cost = (segment - d) @ precision @ (segment - d)
            assert chain.costs_ending_at(last)[first, column] == pytest.approx(cost)
            assert chain.costs_starting_at(first)[last - first, column] == pytest.approx(cost)
            assert level[column] == pytest.approx(d)
            # Within one block, the level carries the block's offset.
            expected = 1 / (ones @ precision @ ones) + (0 if spans else t2[first])
            assert variance[column] == pytest.approx(expected)
    # Without offsets, a chain cut between blocks is the chain with rho = 0 there.
    cut = np.where(blocks[1:] == blocks[:-1], rho, 0.0)
    np.testing.assert_allclose(
        Chain(x, sigma, rho, blocks, 0.0).costs_ending_at(8),
        Chain(x, sigma, cut).costs_ending_at(8),
    )


@pytest.mark.parametrize("with_blocks", [False, True])
def test_optimal_partition_matches_exhaustive_search(with_blocks):
    rng = np.random.default_rng(2)
    n = 8
    sigma = rng.uniform(0.1, 0.4, n)
    rho = rng.uniform(0, 0.9, n - 1)
    x = rng.normal(0, 0.3, (n, 5))
    x[3:6, :2] -= 1
    if with_blocks:
        blocks = np.array([0, 0, 1, 1, 1, 1, 2, 2])
        x[:2] += 0.2
        chain = Chain(x, sigma, rho, blocks, 0.04)
    else:
        chain = Chain(x, sigma, rho)
    penalty = 6.0
    found = optimal_partition(chain, penalty)
    for column in range(5):
        best, expected = math.inf, None
        for k in range(n):
            for cuts in itertools.combinations(range(1, n), k):
                bounds = [0, *cuts, n]
                cost = penalty * k
                for a, b in itertools.pairwise(bounds):
                    cost += (
                        chain.costs_starting_at(a)[b - 1 - a, column] + chain.cut_cost[a, column]
                    )
                if cost < best - 1e-12:
                    best, expected = cost, list(itertools.pairwise(bounds))
        assert found[column] == [(a, b - 1) for a, b in expected]
    assert found[0] == [(0, 2), (3, 5), (6, 7)]


@pytest.mark.parametrize("tau", [0.0, 0.1])
def test_critical_penalty_matches_optimal_partition(tau):
    rng = np.random.default_rng(3)
    n = 40
    sigma = rng.uniform(0.15, 0.3, n)
    rho = rng.uniform(0, 0.8, n - 1)
    blocks = np.repeat([0, 1, 2, 3], [12, 8, 15, 5]) if tau else None
    profiles = null_profiles(sigma, rho, 1000, rng, blocks, tau)
    chain = Chain(profiles, sigma, rho, blocks, tau**2)
    critical = critical_penalties(chain)
    for quantile, tolerance in [(0.7, 0.015), (0.95, 0.003)]:
        penalty = float(np.quantile(critical, quantile))
        with_breakpoints = np.array([len(s) > 1 for s in optimal_partition(chain, penalty)])
        # Above its critical penalty, a profile always gets a breakpoint...
        assert with_breakpoints[critical > penalty].all()
        # ...and below it rarely: only when no partition with one or two
        # breakpoints beats the whole chain, but one with more does.
        assert (with_breakpoints & (critical <= penalty)).mean() < tolerance


@pytest.mark.parametrize("tau", [0.0, 0.1])
def test_calibrated_penalty_controls_false_breakpoints(tau):
    """Breakpoints are searched within blocks; the offsets of blocks, which
    segments absorb, do not change the rate."""
    sizes = [20, 40, 1, 30, 30, 2, 30, 30]
    blocks = np.repeat(np.arange(len(sizes)), sizes)
    rng = np.random.default_rng(4)
    sigma = rng.uniform(0.15, 0.3, len(blocks))
    rho = np.where(blocks[1:] == blocks[:-1], 0.6, 0.0)
    penalty = calibrate_penalty(sigma, rho, blocks, alpha=0.1, simulations=2000, seed=5)
    fresh = np.random.default_rng(6)
    any_breakpoint = np.zeros(800, dtype=bool)
    for rows in block_slices(blocks):
        r = rho[rows.start : rows.stop - 1]
        profiles = null_profiles(sigma[rows], r, 800, fresh, tau=tau)
        chain = Chain(profiles, sigma[rows], r, tau2=tau**2)
        any_breakpoint |= np.array([len(s) > 1 for s in optimal_partition(chain, penalty)])
    assert 0.06 < any_breakpoint.mean() < 0.14


def test_null_profiles_offsets_per_block():
    rng = np.random.default_rng(20)
    blocks = np.repeat([0, 1], [3, 4])
    tau = np.array([0.1, 0.3])[blocks]
    profiles = null_profiles(np.full(7, 0.05), np.zeros(6), 20_000, rng, blocks, tau)
    covariance = np.cov(profiles)
    assert covariance[0, 2] == pytest.approx(0.01, abs=0.002)
    assert covariance[3, 6] == pytest.approx(0.09, abs=0.006)
    assert covariance[2, 3] == pytest.approx(0, abs=0.003)


def test_penalty_depends_on_targets_alpha_and_correlation_not_scale():
    def penalty(n, alpha, rho=0.0, sd=0.2, genes=1):
        blocks = np.repeat(np.arange(genes), n // genes)
        return calibrate_penalty(
            np.full(n, sd),
            np.where(blocks[1:] == blocks[:-1], rho, 0.0),
            blocks,
            alpha=alpha,
            simulations=2000,
            seed=1,
        )

    assert 0 < penalty(10, 0.05) < penalty(200, 0.05) < penalty(200, 0.01)
    # More genes of the same size: more places for a false breakpoint. A
    # target at either end of a gene is cut out by one breakpoint, the end of
    # the gene being free: 20 genes of 10 targets need more than one of 200.
    assert penalty(10, 0.05) < penalty(200, 0.05) < penalty(200, 0.05, genes=20)
    assert penalty(100, 0.05, rho=0.6) != pytest.approx(penalty(100, 0.05), rel=0.03)
    # A sample's factor scales all its standard deviations: same penalty.
    assert penalty(100, 0.05, rho=0.6, sd=0.5) == pytest.approx(penalty(100, 0.05, rho=0.6))


def test_effective_targets():
    assert effective_targets(np.zeros(4)) == pytest.approx(5)
    assert effective_targets(np.array([0.83])) == pytest.approx(1 + 0.17 / 1.83)
    assert effective_targets(np.zeros(0)) == pytest.approx(1)


def overlapping_targets() -> pd.DataFrame:
    """4 chromosomes; exons of 3 overlapping amplicons, 3 kb apart."""
    chrom, start = [], []
    for c in range(4):
        position = 1_000_000
        for _ in range(20):
            for _ in range(3):
                chrom.append(f"chr{c + 1}")
                start.append(position)
                position += 100
            position += 3_000
    start = np.asarray(start)
    return make_targets(chrom, start, start + 150)


def test_neighbour_gaps_and_distance_classes():
    targets = overlapping_targets()
    gaps = neighbour_gaps(targets)
    assert np.isnan(gaps[59])  # last target of chr1
    assert gaps[0] == -50
    assert gaps[2] == 2950
    used = np.isfinite(gaps)
    groups, ranges = distance_classes(gaps, (0, 200, 1000, 10_000, 100_000), used, 20)
    # Overlaps form one class; the empty classes up to 10 kb join the 3 kb gaps,
    # and the empty classes beyond join them too.
    assert ranges == [(-math.inf, 0.0), (0.0, math.inf)]
    assert groups[[0, 2, 59]].tolist() == [0, 1, -1]
    groups, ranges = distance_classes(gaps, (0, 200), used, 10_000)
    assert ranges == [(-math.inf, math.inf)]


def test_pair_correlations():
    rng = np.random.default_rng(7)
    a = rng.normal(size=500)
    z = np.vstack([a, a + rng.normal(size=500), -a, np.zeros(500)])
    r = pair_correlations(z, clip=4.0)
    assert r[0] == pytest.approx(1 / math.sqrt(2), abs=0.05)
    assert r[1] == pytest.approx(-1 / math.sqrt(2), abs=0.05)
    assert np.isnan(r[2])


def test_leave_one_out_pair_correlations_match_the_direct_computation():
    rng = np.random.default_rng(33)
    z = rng.normal(size=(7, 8))
    z[2, 3] = 9.0  # clipped
    z[4] = 1.0  # constant: undefined
    z[6] = 0.0
    z[6, 5] = 2.0  # constant without its sixth value
    loo = leave_one_out_pair_correlations(z, clip=4.0)
    assert loo.shape == (6, 8)
    for column in range(z.shape[1]):
        expected = pair_correlations(np.delete(z, column, axis=1), clip=4.0)
        np.testing.assert_allclose(loo[:, column], expected, rtol=1e-9, atol=1e-12)
    assert np.isnan(loo[3:5]).all()
    assert np.isnan(loo[5, 5])
    assert np.isfinite(np.delete(loo[5], 5)).all()
    assert np.isnan(leave_one_out_pair_correlations(z[:, :2], clip=4.0)).all()


def simulated_members(targets: pd.DataFrame, rho: np.ndarray, m: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    sigma = np.ones(len(targets))
    z = np.empty((len(targets), m))
    for rows in _chromosomes(targets):
        z[rows] = null_profiles(sigma[rows], rho[rows.start : rows.stop - 1], m, rng)
    return z


def _chromosomes(targets: pd.DataFrame) -> list[slice]:
    chrom = targets["chrom"].to_numpy()
    edges = [0, *(np.flatnonzero(chrom[1:] != chrom[:-1]) + 1).tolist(), len(chrom)]
    return [slice(a, b) for a, b in itertools.pairwise(edges)]


def test_fit_correlation_recovers_pairs_and_classes():
    targets = overlapping_targets()
    gaps = neighbour_gaps(targets)
    overlap = np.nan_to_num(gaps, nan=1e9) < 0
    rho = np.where(overlap, 0.85, 0.3)
    rho[~np.isfinite(gaps)] = 0
    special = np.flatnonzero(overlap)[::10]  # amplicons from another pool: uncorrelated
    rho[special] = 0.0
    z = simulated_members(targets, rho, m=30, seed=8)
    model = fit_correlation(z, targets, np.ones(30, dtype=bool), SegmentConfig())
    classes = model.classes.set_index("distance")
    assert classes.loc["overlap", "pairs"] == 160
    assert classes.loc["overlap", "correlation"] == pytest.approx(0.85 * 0.9, abs=0.08)
    assert classes.loc["overlap", "weight"] > 0.5
    assert classes.loc[">=0", "correlation"] == pytest.approx(0.3, abs=0.1)
    assert np.median(model.rho[special]) < 0.4
    others = np.setdiff1d(np.flatnonzero(overlap), special)
    assert np.median(model.rho[others]) == pytest.approx(0.85, abs=0.05)
    assert (model.rho[~np.isfinite(gaps)] == 0).all()
    assert len(model.pairs) == len(targets) - 4
    assert model.pairs["distance"].isin(["overlap", ">=0"]).all()


def test_fit_correlation_leaves_each_member_out_of_its_own_correlations():
    """A change that a member carries over a pair raises the correlation of
    the pair, but not the one the member is tested with."""
    targets = overlapping_targets()
    gaps = neighbour_gaps(targets)
    overlap = np.nan_to_num(gaps, nan=1e9) < 0
    rho = np.where(overlap, 0.85, 0.3)
    rho[~np.isfinite(gaps)] = 0
    special = np.flatnonzero(overlap)[::10]  # uncorrelated pairs: the class has a spread
    rho[special] = 0.0
    z = simulated_members(targets, rho, m=30, seed=10)
    members = np.ones(30, dtype=bool)
    members[-1] = False
    config = SegmentConfig()
    before = fit_correlation(z, targets, members, config)
    assert before.sample_rho.shape == (len(targets) - 1, 30)
    pair = int(special[3])
    shifted = z.copy()
    shifted[pair : pair + 2, 0] = -3.5  # a change of member 0 over the pair
    after = fit_correlation(shifted, targets, members, config)
    assert after.rho[pair] > before.rho[pair] + 0.1
    assert after.sample_rho[pair, 1] > before.sample_rho[pair, 1] + 0.1
    assert after.sample_rho[pair, 0] == pytest.approx(before.sample_rho[pair, 0], abs=0.02)
    # A sample outside the PoN is tested with the correlations of all members.
    np.testing.assert_array_equal(after.sample_rho[:, -1], after.rho)
    assert (after.sample_rho[~np.isfinite(gaps)] == 0).all()


def test_fit_correlation_with_few_members_uses_class_values():
    targets = overlapping_targets()
    gaps = neighbour_gaps(targets)
    rho = np.where(np.nan_to_num(gaps, nan=1e9) < 0, 0.85, 0.3)
    z = simulated_members(targets, rho, m=4, seed=9)
    model = fit_correlation(z, targets, np.ones(4, dtype=bool), SegmentConfig())
    assert (model.classes["weight"] == 0).all()
    overlap = model.pairs["distance"] == "overlap"
    assert model.pairs.loc[overlap, "rho"].nunique() == 1


def test_target_blocks():
    # Without gene names: runs of targets less than the gap apart.
    targets = make_targets(
        ["chr1"] * 4 + ["chr2"] * 2,
        [0, 1_000, 200_000, 201_000, 0, 50_000],
        [100, 1_100, 200_100, 201_100, 100, 50_100],
    )
    np.testing.assert_array_equal(target_blocks(targets, 100_000), [0, 0, 1, 1, 2, 2])
    np.testing.assert_array_equal(
        block_slices(np.array([0, 0, 1, 2, 2])), [slice(0, 2), slice(2, 3), slice(3, 5)]
    )


def test_target_blocks_are_genes():
    """Genes are blocks however close or far apart their targets are; targets
    without a gene are grouped by distance, and never with a gene."""
    targets = make_targets(
        ["chr9"] * 8 + ["chr10"] * 2,
        [0, 30_000, 40_000, 500_000, 510_000, 520_000, 600_000, 700_000, 0, 10],
        [100, 30_100, 40_100, 500_100, 510_100, 520_100, 600_100, 700_100, 5, 15],
        [
            "MTAP_E1",
            "CDKN2A_E1",
            "CDKN2A_E2",
            "CDKN2B_E1",
            None,
            "chr9:520001-520100",
            ".",
            "CDKN2B_E2",
            "MTAP_E1",
            "PTEN_E1",
        ],
    )
    assert targets["region"].tolist() == [
        "MTAP",
        "CDKN2A",
        "CDKN2A",
        "CDKN2B",
        "",
        "",
        "",
        "CDKN2B",
        "MTAP",
        "PTEN",
    ]
    np.testing.assert_array_equal(target_blocks(targets, 100_000), [0, 1, 1, 2, 3, 3, 3, 4, 5, 6])
    np.testing.assert_array_equal(target_blocks(targets, 50_000), [0, 1, 1, 2, 3, 3, 4, 5, 6, 7])


def offset_members(taus, per_block, m, seed, factors=None, rho=0.5, sigma=0.2):
    """log2 ratios of m members: an offset per block, of standard deviation
    taus[b], plus noise within blocks scaled by each member's factor; and the
    noise model's view of them (standard deviation for a factor of 1, and the
    correlation of the z-scores between neighbours)."""
    rng = np.random.default_rng(seed)
    taus = np.asarray(taus, dtype=float)
    blocks = np.repeat(np.arange(len(taus)), per_block)
    n = len(blocks)
    factors = np.ones(m) if factors is None else np.asarray(factors, dtype=float)
    within = np.where(np.diff(blocks) == 0, rho, 0.0)
    noise = null_profiles(np.full(n, sigma), within, m, rng, blocks) * factors
    ratio = noise + taus[blocks, np.newaxis] * rng.standard_normal((len(taus), m))[blocks]
    spread = np.mean(1 / factors**2)
    unit = np.sqrt(sigma**2 + spread * taus[blocks] ** 2)
    unit_sd = np.broadcast_to(unit[:, np.newaxis], (n, m)).copy()
    pair_tau2 = taus[blocks[:-1]] ** 2
    shrunk = np.where(
        np.diff(blocks) == 0, (rho * sigma**2 + spread * pair_tau2) / (unit[:-1] * unit[1:]), 0.0
    )
    return ratio, unit_sd, factors, shrunk, blocks


@pytest.mark.parametrize("tau", [0.0, 0.1])
@pytest.mark.parametrize("varied_factors", [False, True])
def test_fit_offsets_recovers_tau_and_rho(tau, varied_factors):
    m = 40
    factors = np.linspace(0.7, 1.4, m) if varied_factors else None
    ratio, unit_sd, factors, shrunk, blocks = offset_members(
        np.full(30, tau), 20, m, seed=10, factors=factors
    )
    n = len(blocks)
    model = fit_offsets(
        ratio, unit_sd, factors, np.ones(m, dtype=bool), shrunk, blocks,
        np.ones(n, dtype=bool), SegmentConfig(),
    )  # fmt: skip
    assert model.spread == pytest.approx(np.mean(1 / factors**2))
    assert math.sqrt(np.median(model.block_tau2)) == pytest.approx(tau, abs=0.02)
    assert model.tau2.shape == (n,)
    same = np.diff(blocks) == 0
    assert np.median(model.rho[same]) == pytest.approx(0.5, abs=0.07)
    assert (model.rho[~same] == 0).all()
    assert model.block_fitted.all()
    # Outliers at the 0.001 level: about one false one in 1200 block means.
    assert model.block_outliers.sum() <= 3
    assert (model.block_members + model.block_outliers == m).all()
    if tau:
        # Every block has the same variance: the prior is (nearly) a point mass.
        assert model.prior.df > 50
        assert np.std(np.sqrt(model.block_tau2)) < 0.005


def test_fit_offsets_moderates_the_variances_of_blocks():
    taus = np.tile([0.05, 0.2], 15)
    ratio, unit_sd, factors, shrunk, blocks = offset_members(taus, 20, 30, seed=11)
    m = ratio.shape[1]
    model = fit_offsets(
        ratio, unit_sd, factors, np.ones(m, dtype=bool), shrunk, blocks,
        np.ones(len(blocks), dtype=bool), SegmentConfig(),
    )  # fmt: skip
    estimate = np.sqrt(model.block_tau2)
    assert np.median(estimate[taus == 0.05]) == pytest.approx(0.05, abs=0.02)
    assert np.median(estimate[taus == 0.2]) == pytest.approx(0.2, abs=0.04)
    # Each block is moved towards the others, less than half way.
    own = np.sqrt(model.block_own)
    assert np.mean(np.abs(np.log(estimate / taus))) < np.mean(np.abs(np.log(own / taus)))
    assert model.prior.df < 20
    common = fit_offsets(
        ratio, unit_sd, factors, np.ones(m, dtype=bool), shrunk, blocks,
        np.ones(len(blocks), dtype=bool), SegmentConfig(offset_prior_df=math.inf),
    )  # fmt: skip
    assert np.ptp(common.block_tau2) == 0
    assert math.isinf(common.prior.df)


def test_fit_offsets_leaves_out_a_deletion_in_a_member():
    ratio, unit_sd, factors, shrunk, blocks = offset_members(np.full(10, 0.05), 20, 25, seed=12)
    ratio[blocks == 3, 7] -= 1.0
    m = ratio.shape[1]
    model = fit_offsets(
        ratio, unit_sd, factors, np.ones(m, dtype=bool), shrunk, blocks,
        np.ones(len(blocks), dtype=bool), SegmentConfig(),
    )  # fmt: skip
    assert model.block_outliers.tolist() == [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]
    assert model.block_members[3] == m - 1
    assert math.sqrt(model.block_tau2[3]) < 0.08


def test_fit_offsets_selection_factor():
    # The members have offsets of 0.08, the other samples of 0.16: factor 4,
    # estimated from 40 x 30 block means (about 7 % of standard error).
    taus = np.full(40, 0.08)
    ratio, unit_sd, factors, shrunk, blocks = offset_members(taus, 15, 30, seed=13)
    others, *_ = offset_members(2 * taus, 15, 30, seed=14)
    ratio = np.hstack([ratio, others])
    unit_sd = np.hstack([unit_sd, unit_sd])
    factors = np.ones(60)
    in_pon = np.arange(60) < 30
    usable = np.ones(len(blocks), dtype=bool)
    on = SegmentConfig(selection_correction=True)
    model = fit_offsets(ratio, unit_sd, factors, in_pon, shrunk, blocks, usable, on)
    assert model.selection == pytest.approx(4, rel=0.25)
    # Beyond the members' 0.999 bound: |m| > 3.29 sd under the members' model,
    # about 1.7 sd under the others' (about 9 % of the means).
    assert 1050 <= model.selection_pairs <= 1200
    default = fit_offsets(ratio, unit_sd, factors, in_pon, shrunk, blocks, usable, SegmentConfig())
    assert (default.selection, default.selection_pairs) == (1, 0)


def test_fit_offsets_without_blocks_to_fit():
    ratio, unit_sd, factors, shrunk, blocks = offset_members(np.full(4, 0.1), 3, 10, seed=15)
    model = fit_offsets(
        ratio, unit_sd, factors, np.ones(10, dtype=bool), shrunk, blocks,
        np.ones(len(blocks), dtype=bool), SegmentConfig(),
    )  # fmt: skip
    assert not model.block_fitted.any()
    assert (model.tau2 == 0).all()
    assert model.selection == 1


def test_fit_selection():
    rng = np.random.default_rng(16)
    tau2 = np.full(40, 0.01)
    variance = np.full((40, 10), 0.002)
    mean = rng.normal(0, np.sqrt(variance + 2.5 * tau2[:, np.newaxis]))
    gamma, pairs = fit_selection(mean, variance, tau2, min_pairs=20)
    assert gamma == pytest.approx(2.5, rel=0.2)
    # Means beyond the members' 0.999 bound are left out: here, about 3 %.
    assert 380 <= pairs < 400
    # CNVs of whole blocks in a quarter of the means do not move gamma much.
    cnv = mean.copy()
    cnv[:, :3] -= 1.0
    cnv[:10, 3] += 0.58
    assert fit_selection(cnv, variance, tau2, 20) == pytest.approx((gamma, pairs - 130), rel=0.15)
    # Smaller offsets than the members' give 1; too few means give 1.
    small = rng.normal(0, np.sqrt(variance + 0.3 * tau2[:, np.newaxis]))
    assert fit_selection(small, variance, tau2, 20) == (1.0, 400)
    assert fit_selection(mean[:2, :5], variance[:2, :5], tau2[:2], 20) == (1.0, 10)


def test_fit_variance_prior_and_posterior():
    rng = np.random.default_rng(17)
    grid = np.arange(math.log(1e-5), math.log(1.0), 0.01)
    # Variances of 200 blocks from a scaled inverse chi-squared prior (df 8,
    # scale 0.01), each observed through 10 values of known extra variance.
    true = 8 * 0.01 / rng.chisquare(8, 200)
    values = rng.normal(0, np.sqrt(true + 0.001)[:, np.newaxis], (200, 10))
    total = np.exp(grid)[:, np.newaxis, np.newaxis] + 0.001
    loglik = -0.5 * (np.log(total) + values[np.newaxis] ** 2 / total).sum(axis=2)
    prior = fit_variance_prior(loglik, grid)
    assert prior.df == pytest.approx(8, rel=0.5)
    assert prior.scale == pytest.approx(0.01, rel=0.25)
    posterior = posterior_variances(loglik, grid, prior)
    own = np.exp(grid[np.argmax(loglik, axis=0)])
    # Moderated variances are closer to the truth than each block's own estimate.
    assert np.mean(np.log(posterior / true) ** 2) < np.mean(np.log(own / true) ** 2)
    # The analytic gradient of the marginal likelihood matches finite differences.
    for theta, df in (([math.log(8), math.log(0.01)], None), ([math.log(0.02)], 5.0)):
        theta = np.array(theta)
        numerical = optimize.approx_fprime(
            theta, lambda x, df=df: prior_objective(x, loglik, grid, df)[0], 1e-6
        )
        np.testing.assert_allclose(
            prior_objective(theta, loglik, grid, df)[1], numerical, rtol=1e-3
        )
    common = fit_variance_prior(loglik, grid, df=math.inf)
    assert math.isinf(common.df)
    assert posterior_variances(loglik, grid, common) == pytest.approx(common.scale, rel=0.02)
    assert VariancePrior(4.0, 0.01).median(grid) == pytest.approx(
        4 * 0.01 / 3.3567,
        rel=0.02,  # median of chi-squared with 4 df: 3.3567
    )


def test_chain_statistics_match_the_dense_covariance():
    rng = np.random.default_rng(18)
    sigma = rng.uniform(0.1, 0.4, 7)
    rho = rng.uniform(0, 0.9, 6)
    x = rng.normal(0, 0.3, 7)
    cov = markov_covariance(sigma, rho)
    inverse, ones = np.linalg.inv(cov), np.ones(7)
    cc, cw, ww, log_det = chain_statistics(x, sigma, rho)
    assert cc == pytest.approx(ones @ inverse @ ones)
    assert cw == pytest.approx(ones @ inverse @ x)
    assert ww == pytest.approx(x @ inverse @ x)
    assert log_det == pytest.approx(np.linalg.slogdet(2 * math.pi * cov)[1])
    # With an offset shared by the whole chain: the multivariate normal density.
    tau2 = 0.02
    shrink = 1 + tau2 * cc
    loglik = -0.5 * (log_det + math.log(shrink) + ww - tau2 * cw**2 / shrink)
    assert loglik == pytest.approx(stats.multivariate_normal(np.zeros(7), cov + tau2).logpdf(x))
    # Further axes broadcast.
    two = chain_statistics(np.column_stack([x, 2 * x]), sigma[:, np.newaxis], rho[:, np.newaxis])
    np.testing.assert_allclose(two[0], [cc, cc])
    np.testing.assert_allclose(two[1], [cw, 2 * cw])
    np.testing.assert_allclose(two[2], [ww, 4 * ww])


def test_within_block_sd_and_rho():
    np.testing.assert_allclose(within_block_sd(np.array([0.5, 0.2]), 0.09, 0.5), [0.4, 0.1])
    rng = np.random.default_rng(19)
    sd = rng.uniform(0.2, 0.3, (6, 4))
    shrunk = rng.uniform(0.3, 0.8, 5)
    same = np.array([True, True, False, True, True])
    grid = np.array([0.0, 0.01, 0.03])
    sigma = within_block_sd(sd[..., np.newaxis], grid, 0.5)
    on_grid = within_block_rho(shrunk, sd, sigma, np.broadcast_to(grid, (5, 3)), same, 0.98)
    for g, t in enumerate(grid):
        one = within_block_rho(shrunk, sd, sigma[..., g], np.full(5, t), same, 0.98)
        np.testing.assert_allclose(on_grid[:, g], one)
    assert (on_grid[~same] == 0).all()
    # More offset variance leaves less correlation to the noise.
    assert (np.diff(on_grid[same], axis=1) <= 0).all()


def correlated_run(cnvs, seed=0):
    targets = simulate_targets({f"chr{i}": 60 for i in range(1, 7)})
    depth = simulate_depth(targets, 24, noise=0.15, correlation=0.6, cnvs=cnvs, seed=seed)
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    return targets, pon, noise


def test_segment_run_finds_a_deletion():
    cnv = Cnv(sample=3, chrom="chr2", first=20, n_targets=6, log2=-1.0)
    targets, pon, noise = correlated_run([cnv])
    result = segment_run(pon.log2_ratio, noise, targets, pon, SegmentConfig(simulations=500))
    segments = result.segments
    assert segments.columns.tolist()[:4] == ["sample", "chrom", "start", "end"]
    found = segments[(segments["sample"] == "S03") & (segments["chrom"] == "chr2")]
    deletion = found[found["log2_ratio"] < -0.5]
    assert len(deletion) == 1
    row = deletion.iloc[0]
    chr2 = targets[targets["chrom"] == "chr2"].reset_index(drop=True)
    assert row["first_target"] == chr2.loc[20, "name"]
    assert row["last_target"] == chr2.loc[25, "name"]
    assert row["log2_ratio"] == pytest.approx(-1.0, abs=0.2)
    assert row["t"] < -5
    assert 1 < row["n_eff"] < 6
    # Every sample has one segment per chromosome at least, and few breakpoints elsewhere.
    assert segments.groupby("sample")["chrom"].nunique().eq(6).all()
    assert result.samples.loc["S03", "breakpoints"] == 2
    assert (result.samples.drop(index="S03")["breakpoints"] > 0).sum() <= 4
    assert result.samples["residual_autocorrelation"].abs().max() < 0.3
    classes = result.correlation.classes
    assert classes["correlation"].iloc[0] == pytest.approx(0.6, abs=0.1)
    assert result.penalty > 0


def two_gene_targets() -> pd.DataFrame:
    """6 chromosomes, each with two genes of 30 targets 1 Mb apart."""
    chrom, start = [], []
    for c in range(1, 7):
        for g in range(2):
            chrom += [f"chr{c}"] * 30
            start += list(range(1_000_000 * (g + 1), 1_000_000 * (g + 1) + 30_000, 1000))
    start = np.asarray(start)
    return make_targets(chrom, start, start + 120)


def test_segment_run_with_gene_offsets():
    targets = two_gene_targets()
    genes = np.repeat(np.arange(12), 30)
    depth = simulate_depth(
        targets, 40, noise=0.15, correlation=0.6, gene_offset=0.1, genes=genes, seed=3
    )
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    result = segment_run(pon.log2_ratio, noise, targets, pon, SegmentConfig(simulations=500))
    np.testing.assert_array_equal(result.blocks, genes)
    assert result.offsets.columns.tolist() == list(BLOCK_COLUMNS)
    assert len(result.offsets) == 12
    assert result.offsets["fitted"].all()
    assert result.offsets["tau"].median() == pytest.approx(0.1, abs=0.03)
    assert result.tau2.shape == (len(targets),)
    assert result.selection >= 1
    same = np.diff(genes) == 0
    assert np.median(result.rho[same]) == pytest.approx(0.6, abs=0.1)
    assert (result.rho[~same] == 0).all()
    assert result.correlation.pairs["shrunk"].median() > np.median(result.rho[same])
    # No CNV: few samples get a breakpoint, and t is calibrated.
    assert (result.samples["breakpoints"] > 0).mean() <= 0.15
    # Segments never span two genes; most are whole genes.
    block = result.blocks[result.bounds]
    assert (block[:, 0] == block[:, 1]).all()
    whole = result.segments["targets"] == 30
    assert whole.mean() > 0.9
    assert result.segments.loc[whole, "t"].std() == pytest.approx(1, abs=0.25)
    # The variance of a segment includes the offset of its gene.
    tau = result.offsets["tau"].to_numpy()[block[:, 0]]
    assert (result.segments["se"].to_numpy() >= tau * (1 - 1e-9)).all()
    # Sample by sample, in genomic order.
    order = result.segments["sample"].map({s: i for i, s in enumerate(pon.log2_ratio.columns)})
    assert (np.diff(order.to_numpy()) >= 0).all()


def test_segment_config_validation():
    SegmentConfig()
    with pytest.raises(InputError, match="alpha"):
        SegmentConfig(alpha=0)
    with pytest.raises(InputError, match="too few"):
        SegmentConfig(alpha=0.001, simulations=1000)
    with pytest.raises(InputError, match="increase"):
        SegmentConfig(correlation_gaps=(0, 0))
    with pytest.raises(InputError, match="min_pair_members"):
        SegmentConfig(min_pair_members=3)
    with pytest.raises(InputError, match="max_rho"):
        SegmentConfig(max_rho=1.0)
    with pytest.raises(InputError, match="block_gap"):
        SegmentConfig(block_gap=0)
    with pytest.raises(InputError, match="min_within_sd"):
        SegmentConfig(min_within_sd=0)
    with pytest.raises(InputError, match="offset_prior_df"):
        SegmentConfig(offset_prior_df=0)
    with pytest.raises(InputError, match="min_offset_blocks"):
        SegmentConfig(min_offset_blocks=0)
    with pytest.raises(InputError, match="min_selection_pairs"):
        SegmentConfig(min_selection_pairs=0)
