from __future__ import annotations

import itertools
import math

import numpy as np
import pandas as pd
import pytest
from runfactory import Cnv, simulate_depth, simulate_targets

from ifcnv.config import SegmentConfig
from ifcnv.errors import InputError
from ifcnv.noise import fit_noise
from ifcnv.pon import select_pon
from ifcnv.segment import (
    Chain,
    calibrate_penalty,
    critical_penalties,
    distance_classes,
    effective_targets,
    fit_correlation,
    fit_offsets,
    neighbour_gaps,
    null_profiles,
    optimal_partition,
    pair_correlations,
    segment_run,
    target_blocks,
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
        expected = np.sum(np.log(sigma[rows] ** 2)) - np.sum(chain.cut_cost[first + 1 : last + 1])
        assert log_det == pytest.approx(expected)


def segment_covariance(sigma, rho, blocks, tau2, first, last):
    """Covariance of a segment cut into parts by blocks, each part with its own
    offset of variance tau2 when the segment spans several blocks."""
    rows = np.arange(first, last + 1)
    cut = np.where(blocks[1:] == blocks[:-1], rho, 0.0)
    covariance = np.zeros((len(rows), len(rows)))
    labels = blocks[rows]
    for label in np.unique(labels):
        part = np.flatnonzero(labels == label)
        inner = rows[part]
        block = markov_covariance(sigma[inner], cut[inner[0] : inner[-1]])
        if len(np.unique(labels)) > 1:
            block = block + tau2
        covariance[np.ix_(part, part)] = block
    return covariance


def test_block_chain_costs_are_generalised_least_squares():
    rng = np.random.default_rng(12)
    n = 9
    sigma = rng.uniform(0.1, 0.4, n)
    rho = rng.uniform(0, 0.9, n - 1)
    blocks = np.array([0, 0, 0, 1, 1, 2, 2, 2, 2])
    tau2 = 0.03
    x = rng.normal(0, 0.3, (n, 3))
    chain = Chain(x, sigma, rho, blocks, tau2)
    for first, last in [(0, 8), (1, 4), (2, 3), (4, 7), (5, 8), (6, 6)]:
        covariance = segment_covariance(sigma, rho, blocks, tau2, first, last)
        precision = np.linalg.inv(covariance)
        ones = np.ones(last - first + 1)
        spans = len(np.unique(blocks[first : last + 1])) > 1
        level, variance = chain.level(first, last)
        for column in range(3):
            segment = x[first : last + 1, column]
            d = ones @ precision @ segment / (ones @ precision @ ones)
            cost = (segment - d) @ precision @ (segment - d)
            assert chain.costs_ending_at(last)[first, column] == pytest.approx(cost)
            assert chain.costs_starting_at(first)[last - first, column] == pytest.approx(cost)
            assert level[column] == pytest.approx(d)
            # Within one block, the level carries the block's offset.
            expected = 1 / (ones @ precision @ ones) + (0 if spans else tau2)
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
                    cost += chain.costs_starting_at(a)[b - 1 - a, column] + chain.cut_cost[a]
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
    chrom = np.repeat(["chr1", "chr2", "chr3"], [60, 30, 90])
    blocks = np.repeat(np.arange(6), [20, 40, 30, 30, 30, 30])
    rng = np.random.default_rng(4)
    sigma = rng.uniform(0.15, 0.3, len(chrom))
    rho = np.where(chrom[1:] == chrom[:-1], 0.6, 0.0)
    chains = [slice(0, 60), slice(60, 90), slice(90, 180)]
    penalty = calibrate_penalty(
        sigma, rho, chains, alpha=0.1, simulations=2000, seed=5, blocks=blocks, tau2=tau**2
    )
    fresh = np.random.default_rng(6)
    any_breakpoint = np.zeros(800, dtype=bool)
    for rows in chains:
        r = rho[rows.start : rows.stop - 1]
        b = blocks[rows]
        profiles = null_profiles(sigma[rows], r, 800, fresh, b, tau)
        chain = Chain(profiles, sigma[rows], r, b, tau**2)
        any_breakpoint |= np.array([len(s) > 1 for s in optimal_partition(chain, penalty)])
    assert 0.06 < any_breakpoint.mean() < 0.14


def test_penalty_depends_on_targets_alpha_and_correlation_not_scale():
    def penalty(n, alpha, rho=0.0, sd=0.2):
        return calibrate_penalty(
            np.full(n, sd),
            np.full(n - 1, rho),
            [slice(0, n)],
            alpha=alpha,
            simulations=2000,
            seed=1,
        )

    assert 0 < penalty(10, 0.05) < penalty(200, 0.05) < penalty(200, 0.01)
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
    targets = make_targets(
        ["chr1"] * 4 + ["chr2"] * 2,
        [0, 1_000, 200_000, 201_000, 0, 50_000],
        [100, 1_100, 200_100, 201_100, 100, 50_100],
    )
    np.testing.assert_array_equal(target_blocks(targets, 100_000), [0, 0, 1, 1, 2, 2])


@pytest.mark.parametrize("tau", [0.0, 0.1])
def test_fit_offsets_recovers_tau_and_rho(tau):
    rng = np.random.default_rng(10)
    n_blocks, per_block, m = 30, 20, 40
    n = n_blocks * per_block
    blocks = np.repeat(np.arange(n_blocks), per_block)
    sigma = np.full(n, 0.2)
    rho = np.where(np.diff(blocks) == 0, 0.5, 0.0)
    ratio = null_profiles(sigma, rho, m, rng, blocks, tau)
    sd = np.full((n, m), math.sqrt(0.2**2 + tau**2))
    # Correlation of the z-scores: the offsets add to that of the noise.
    shrunk = np.where(np.diff(blocks) == 0, (0.5 * 0.2**2 + tau**2) / sd[0, 0] ** 2, 0.0)
    tau2, within = fit_offsets(ratio, sd, shrunk, blocks, np.ones(n, dtype=bool), SegmentConfig())
    assert math.sqrt(tau2) == pytest.approx(tau, abs=0.03)
    assert np.median(within[np.diff(blocks) == 0]) == pytest.approx(0.5, abs=0.07)
    assert (within[np.diff(blocks) != 0] == 0).all()


def test_within_block_sd_has_a_floor():
    from ifcnv.segment import within_block_sd

    np.testing.assert_allclose(within_block_sd(np.array([0.5, 0.2]), 0.09, 0.5), [0.4, 0.1])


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
    assert result.offset_sd == pytest.approx(0.1, abs=0.03)
    same = np.diff(genes) == 0
    assert np.median(result.rho[same]) == pytest.approx(0.6, abs=0.1)
    assert (result.rho[~same] == 0).all()
    assert result.correlation.pairs["shrunk"].median() > np.median(result.rho[same])
    # No CNV: few samples get a breakpoint, and t is calibrated.
    assert (result.samples["breakpoints"] > 0).mean() <= 0.15
    whole = result.segments[result.segments["targets"] == 60]
    assert len(whole) > 0.8 * 6 * 40
    assert whole["t"].std() == pytest.approx(1, abs=0.25)
    # A segment over two genes: its variance has the offsets of both.
    assert (whole["se"] > 0.1 / math.sqrt(2)).all()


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
