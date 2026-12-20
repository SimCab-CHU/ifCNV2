from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest
from runfactory import Cnv, simulate_depth
from scipy import stats

from ifcnv.call import (
    MAX_DF,
    RunSums,
    call_run,
    germline_state,
    neutral_band,
    normal_copy_number,
)
from ifcnv.config import CallConfig, SegmentConfig, TargetConfig
from ifcnv.errors import InputError
from ifcnv.lod import (
    LOD_COLUMNS,
    SUMMARY_COLUMNS,
    breakpoint_probability,
    breakpoint_terms,
    chi_nodes,
    detection_probability,
    exon_units,
    lod_run,
    lod_summary,
    single_target_terms,
)
from ifcnv.noise import fit_noise
from ifcnv.pon import select_pon
from ifcnv.segment import Chain, segment_run
from ifcnv.targets import make_targets


def markov_covariance(sigma: np.ndarray, rho: np.ndarray) -> np.ndarray:
    n = len(sigma)
    correlation = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            correlation[i, j] = correlation[j, i] = np.prod(rho[i:j])
    return correlation * np.outer(sigma, sigma)


def test_exon_units():
    names = ["G1_E1_a", "G1_E1_b", "G1_E2_a", "G1", "G1_E2_b", "G2_E2_a", "G2_E2_b"]
    starts = np.array([100, 200, 300, 400, 500, 600, 700])
    targets = make_targets(["chr1"] * 7, starts, starts + 50, names)
    blocks = np.array([0, 0, 0, 0, 0, 1, 1])
    units = exon_units(targets, blocks, TargetConfig(exon_field=1))
    # A target without exon is alone, and so splits its neighbours.
    np.testing.assert_array_equal(units.first, [0, 2, 3, 4, 5])
    np.testing.assert_array_equal(units.last, [1, 2, 3, 4, 6])
    assert units.gene.tolist() == ["G1", "G1", "G1", "G1", "G2"]
    assert units.exon.tolist() == ["E1", "E2", "", "E2", "E2"]
    np.testing.assert_array_equal(units.of_targets(), [0, 0, 1, 2, 3, 4, 4])
    # Blocks split exons; without an exon field, each target is a unit.
    split = exon_units(targets, np.array([0, 1, 1, 1, 1, 2, 2]), TargetConfig(exon_field=1))
    np.testing.assert_array_equal(split.first, [0, 1, 2, 3, 4, 5])
    alone = exon_units(targets, blocks, TargetConfig())
    np.testing.assert_array_equal(alone.first, np.arange(7))
    assert set(alone.exon) == {""}


def test_neutral_band_matches_germline_state():
    config = CallConfig()
    for ploidy in (1, 2):
        low, high = neutral_band(ploidy, config)
        for level, neutral in ((high - 1e-6, True), (high + 1e-6, False)):
            assert germline_state(level, 1e-4, MAX_DF, ploidy, config).neutral is neutral
        for level, neutral in ((low + 1e-6, True), (low - 1e-6, False)):
            assert germline_state(level, 1e-4, MAX_DF, ploidy, config).neutral is neutral
    assert normal_copy_number(True, "low") == 1
    assert normal_copy_number(True, "high") == 2
    assert normal_copy_number(False, "low") == 2


def test_detection_probability_is_a_noncentral_t():
    for df in (4.0, 17.7, MAX_DF):
        for shift in (0.2, 0.4, 0.7):
            se, q = 0.1, 4.0
            nodes = chi_nodes(np.array([df]))
            got = detection_probability(
                np.array([shift]), np.array([se]), np.array([q]), np.array([0.0]), nodes
            )[0]
            if df >= MAX_DF:
                expected = stats.norm.sf(q - shift / se)
            else:
                expected = stats.nct.sf(q, df, shift / se)
            assert got == pytest.approx(expected, abs=5e-3)
    # The neutral band bounds the estimate itself.
    bounded = detection_probability(
        np.array([0.2]), np.array([0.01]), np.array([3.0]), np.array([0.25]), chi_nodes([MAX_DF])
    )
    assert bounded[0] == pytest.approx(stats.norm.cdf((0.2 - 0.25) / 0.01))


def test_breakpoint_probability():
    k = np.array([-1, 0, 1, 2, 2])
    threshold = np.array([10.0, 10.0, 10.0, 20.0, 20.0])
    noncentrality = np.array([50.0, 0.0, 0.0, 0.0, 30.0])
    got = breakpoint_probability(k, threshold, noncentrality)
    assert got[0] == 0
    assert got[1] == 1
    assert got[2] == pytest.approx(stats.chi2.sf(10, 1))
    assert got[3] == pytest.approx(stats.chi2.sf(20, 2))
    assert got[4] == pytest.approx(stats.ncx2.sf(20, 2, 30))


def chain_targets(n: int = 14, seed: int = 0):
    rng = np.random.default_rng(seed)
    sigma = rng.uniform(0.1, 0.4, (n, 2))
    rho = rng.uniform(0.2, 0.9, n - 1)
    blocks = np.repeat([0, 1, 2], [4, 7, n - 11])
    rho[[3, 10]] = 0.0
    x = rng.normal(0, 0.3, (n, 2))
    return x, sigma, rho, blocks


def test_single_target_gain_matches_the_dense_computation():
    x, sigma, rho, blocks = chain_targets()
    sums = RunSums(x, sigma, rho, blocks)
    # Exons: [0, 1], [2, 3] | [4, 6], [7], [8, 10] | [11, 13]
    exon_of_target = np.array([0, 0, 1, 1, 2, 2, 2, 3, 4, 4, 4, 5, 5, 5])
    pieces = [(0, 3), (4, 10), (11, 13)]
    for column in range(2):
        rows, exons, gain, se = single_target_terms(sums, column, pieces, exon_of_target)
        np.testing.assert_array_equal(rows, np.arange(14))
        np.testing.assert_array_equal(exons, exon_of_target)
        for first, last in pieces:
            span = slice(first, last + 1)
            q = np.linalg.inv(markov_covariance(sigma[span, column], rho[first:last]))
            ones = np.ones(last - first + 1)
            m = q - np.outer(q @ ones, ones @ q) / (ones @ q @ ones)
            for i in range(first, last + 1):
                exon = (exon_of_target[span] == exon_of_target[i]).astype(float)
                e = np.zeros(last - first + 1)
                e[i - first] = 1
                assert gain[i] == pytest.approx((e @ m @ exon) / (e @ m @ e), rel=1e-9)
                assert se[i] == pytest.approx(1 / math.sqrt(e @ m @ e), rel=1e-9)
    # A target alone in its exon has a gain of 1.
    assert gain[7] == pytest.approx(1.0)


def test_breakpoint_gain_is_the_cost_of_the_segment():
    x, sigma, rho, blocks = chain_targets(seed=3)
    tau2 = np.repeat([0.01, 0.04, 0.02], [4, 7, 3])[:, np.newaxis] * np.ones((1, 2))
    sums = RunSums(x, sigma, rho, blocks)
    exon_of_target = np.array([0, 0, 1, 1, 2, 2, 2, 3, 4, 4, 4, 5, 5, 5])
    units = exon_units(
        make_targets(
            ["chr1"] * 14,
            np.arange(14) * 1000 + 100,
            np.arange(14) * 1000 + 200,
            [f"G_E{u}_{t}" for t, u in enumerate(exon_of_target)],
        ),
        blocks,
        TargetConfig(exon_field=1),
    )
    np.testing.assert_array_equal(units.of_targets(), exon_of_target)
    for segment_first, segment_last in (
        (np.array([0]), np.array([13])),  # the whole chromosome: segments across blocks
        (np.array([0, 4, 9]), np.array([3, 8, 13])),  # segments within and across blocks
    ):
        for column in range(2):
            k, cuts, gain = breakpoint_terms(sums, tau2, column, units, segment_first, segment_last)
            for u in range(len(units)):
                a, b = int(units.first[u]), int(units.last[u])
                s = int(segment_first[segment_last >= a][0])
                t = int(segment_last[segment_last >= b][0])
                if s > a:
                    assert k[u] == -1  # no segment holds the exon whole
                    continue
                profile = np.zeros(14)
                profile[a : b + 1] = 1
                chain = Chain(profile, sigma[:, column], rho, blocks, tau2[:, column])
                cost = chain.costs_ending_at(t)[s, 0]
                assert gain[u] == pytest.approx(cost, rel=1e-8, abs=1e-10)
                # The three segments of the split cost nothing on this profile.
                for p, q in ((s, a - 1), (a, b), (b + 1, t)):
                    if p <= q:
                        assert chain.costs_ending_at(q)[p, 0] == pytest.approx(0, abs=1e-9)
                assert k[u] == (a > s) + (b < t)
                expected_cuts = sum(
                    chain.cut_cost[point, 0]
                    for point, needed in ((a, a > s), (b + 1, b < t))
                    if needed
                )
                assert cuts[u] == pytest.approx(expected_cuts)


def exon_targets() -> pd.DataFrame:
    """4 chromosomes, each with two genes of 8 exons of 3 targets, 1 Mb apart."""
    chrom, start, name = [], [], []
    gene = 0
    for c in range(1, 5):
        for g in range(2):
            starts = list(range(1_000_000 * (g + 1), 1_000_000 * (g + 1) + 24_000, 1000))
            chrom += [f"chr{c}"] * 24
            start += starts
            name += [f"G{gene}_E{t // 3 + 1}_T{t}" for t in range(24)]
            gene += 1
    start = np.asarray(start)
    return make_targets(chrom, start, start + 120, name)


@pytest.fixture(scope="module")
def lod_example():
    targets = exon_targets()
    genes = np.repeat(np.arange(8), 24)
    cnvs = [
        Cnv(sample=3, chrom="chr2", first=24 + 6, n_targets=6, log2=-1.0),  # G3, E3-E4
        Cnv(sample=5, chrom="chr3", first=0, n_targets=24, log2=math.log2(1.5)),  # G4
    ]
    depth = simulate_depth(
        targets, 24, noise=0.12, correlation=0.5, gene_offset=0.03, genes=genes, cnvs=cnvs, seed=2
    )
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    segmentation = segment_run(
        pon.log2_ratio, noise, targets, pon, SegmentConfig(alpha=0.05 / 3, simulations=300)
    )
    config = CallConfig()
    target_config = TargetConfig(exon_field=1)
    result = call_run(
        pon.log2_ratio, targets, pon, noise, segmentation, config, target_config=target_config
    )
    lod = lod_run(
        pon.log2_ratio,
        targets,
        pon,
        noise,
        segmentation,
        result,
        config,
        target_config=target_config,
    )
    return {
        "targets": targets,
        "pon": pon,
        "noise": noise,
        "segmentation": segmentation,
        "result": result,
        "lod": lod,
        "config": config,
    }


def test_lod_run(lod_example):
    lod, result = lod_example["lod"], lod_example["result"]
    samples = list(lod_example["pon"].log2_ratio.columns)
    assert lod.columns.tolist() == list(LOD_COLUMNS)
    assert len(lod) == 24 * 64
    assert set(lod["normal_copies"]) == {2}
    for kind in ("del", "dup"):
        power = lod[f"power_{kind}"].to_numpy(dtype=float)
        assert ((power >= 0) & (power <= 1)).all()
        assert set(lod[f"limit_{kind}"]) <= {"target", "breakpoint", "level", "none"}
    lod_del = lod["lod_del"].dropna()
    lod_dup = lod["lod_dup"].dropna()
    assert ((lod_del > 0) & (lod_del < 2)).all()
    assert ((lod_dup > 2) & (lod_dup <= 6)).all()
    # The limit of detection and the power at one copy agree.
    reached = lod["power_del"] >= 0.95
    assert (lod.loc[reached, "lod_del"] >= 1 - 1e-6).all()
    assert (lod.loc[~reached & lod["lod_del"].notna(), "lod_del"] < 1 + 1e-6).all()
    # The exons of calls have the status "call"; the others are rarely
    # suggestive.
    called = lod[lod["call"] != ""]
    assert set(called["status_del"]) == {"call"}
    deleted = lod[(lod["sample"] == "S03") & (lod["gene"] == "G3") & lod["exon"].isin(["E3", "E4"])]
    assert set(deleted["call"]) == {"DEL"}
    assert (lod["status_del"] == "suggestive").mean() < 0.02
    assert (lod["status_del"] == "negative").mean() > 0.5
    # Positive log10 likelihood ratios favour the normal copy number.
    quiet = lod[lod["call"] == ""]
    assert (quiet["log10_lr_del"] > 0).mean() > 0.95
    summary = lod_summary(lod, samples)
    assert summary.columns.tolist() == list(SUMMARY_COLUMNS)
    assert (summary["lod_units"] == 64).all()
    assert summary.loc["S03", "negative_del"] < 64
    assert result.baselines.keys() == set(samples)


def test_lod_run_needs_the_germline_profile(lod_example):
    with pytest.raises(InputError, match="germline"):
        lod_run(
            lod_example["pon"].log2_ratio,
            lod_example["targets"],
            lod_example["pon"],
            lod_example["noise"],
            lod_example["segmentation"],
            lod_example["result"],
            CallConfig(profile="somatic"),
        )


def test_lod_level_validation():
    with pytest.raises(InputError, match="lod_level"):
        CallConfig(lod_level=1.0)
    with pytest.raises(InputError, match="lod_level"):
        CallConfig(lod_level=0.4)
