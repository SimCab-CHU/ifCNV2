from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pysam
import pytest
from runfactory import Cnv, simulate_depth

from ifcnv.call import (
    ARM_TEST_COLUMNS,
    CALL_COLUMNS,
    GENE_COLUMNS,
    MAX_DF,
    SAMPLE_COLUMNS,
    TEST_COLUMNS,
    Contraster,
    RunSums,
    alpha_parts,
    call_run,
    deletion_residuals,
    germline_state,
    mask_ranges,
    merge_ranges,
    noise_df,
    offset_variance,
    offset_variances,
    overlapping_names,
    purity_corrected,
    read_annotation,
    read_purity,
    run_arms,
    satterthwaite_df,
    somatic_class,
    somatic_state,
    subtract_ranges,
)
from ifcnv.config import CallConfig, SegmentConfig, TargetConfig
from ifcnv.errors import InputError
from ifcnv.noise import fit_noise
from ifcnv.pon import select_pon
from ifcnv.segment import segment_run, target_blocks
from ifcnv.targets import exon_of, make_targets
from ifcnv.vcf import phred, write_vcf


def markov_covariance(sigma: np.ndarray, rho: np.ndarray) -> np.ndarray:
    n = len(sigma)
    correlation = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            correlation[i, j] = correlation[j, i] = np.prod(rho[i:j])
    return correlation * np.outer(sigma, sigma)


def test_ranges():
    assert merge_ranges([(5, 7), (0, 2), (3, 4), (10, 12)]) == [(0, 7), (10, 12)]
    assert subtract_ranges([(0, 9), (20, 29)], [(3, 5)]) == [(0, 2), (6, 9), (20, 29)]
    assert subtract_ranges([(0, 9)], [(0, 9)]) == []
    assert subtract_ranges([(0, 9), (20, 29)], [(8, 21)]) == [(0, 7), (22, 29)]
    # Several ranges removed, in any order, overlapping or adjacent.
    ranges = [(0, 9), (20, 29), (40, 49)]
    removed = [(45, 60), (2, 3), (3, 4), (25, 25), (26, 27), (8, 8)]
    expected = [(0, 1), (5, 7), (9, 9), (20, 24), (28, 29), (40, 44)]
    assert subtract_ranges(ranges, removed) == expected
    rows = set().union(*(range(a, b + 1) for a, b in ranges))
    rows -= set().union(*(range(a, b + 1) for a, b in removed))
    assert set().union(*(range(a, b + 1) for a, b in expected)) == rows
    assert subtract_ranges(ranges, []) == ranges
    assert mask_ranges(np.array([0, 1, 1, 0, 1], dtype=bool)) == [(1, 2), (4, 4)]
    assert mask_ranges(np.zeros(3, dtype=bool)) == []


def chain_run(seed: int = 0, n: int = 12, columns: int = 3):
    rng = np.random.default_rng(seed)
    sigma = rng.uniform(0.1, 0.4, (n, columns))
    rho = rng.uniform(0.2, 0.8, n - 1)
    blocks = np.repeat([0, 1], [7, n - 7])
    rho[6] = 0.0  # between the blocks
    x = rng.normal(0, 0.3, (n, columns))
    return x, sigma, rho, blocks


def test_run_sums_are_generalised_least_squares():
    x, sigma, rho, blocks = chain_run()
    sums = RunSums(x, sigma, rho, blocks)
    for a, b in [(0, 6), (2, 5), (7, 11), (9, 9)]:
        cw, cc = sums.sums(np.array([a]), np.array([b]))
        for j in range(x.shape[1]):
            inverse = np.linalg.inv(markov_covariance(sigma[a : b + 1, j], rho[a:b]))
            ones = np.ones(b - a + 1)
            assert cw[0, j] == pytest.approx(ones @ inverse @ x[a : b + 1, j])
            assert cc[0, j] == pytest.approx(ones @ inverse @ ones)
    # A set across blocks is cut at their boundary; runs of one block add up.
    parts = sums.parts([(3, 9)])
    np.testing.assert_array_equal(parts.blocks, [0, 1])
    np.testing.assert_array_equal(parts.first, [3, 7])
    own = sums.parts([(3, 9)], column=1)
    np.testing.assert_allclose(own.of(1)[0], parts.cw[:, 1])
    with pytest.raises(ValueError, match="sample 1"):
        own.of(0)
    # A missing value makes its runs missing in that sample only.
    x[4, 2] = np.nan
    cw, _ = RunSums(x, sigma, rho, blocks).sums(np.array([0, 7]), np.array([6, 11]))
    assert np.isnan(cw[0, 2])
    assert np.isfinite(cw[0, :2]).all()
    assert np.isfinite(cw[1]).all()


def test_run_sums_with_correlations_and_df_per_sample():
    x, sigma, _, blocks = chain_run(seed=6)
    rng = np.random.default_rng(6)
    rho = rng.uniform(0.1, 0.8, (len(x) - 1, x.shape[1]))
    rho[6] = 0.0  # between the blocks
    df = rng.uniform(3, 30, x.shape)
    sums = RunSums(x, sigma, rho, blocks, df)
    a, b = np.array([0, 2, 7, 9]), np.array([6, 5, 11, 9])
    cw, cc = sums.sums(a, b)
    squares = sums.squares(a, b)
    for j in range(x.shape[1]):
        alone = RunSums(x[:, [j]], sigma[:, [j]], rho[:, j], blocks, df[:, j])
        cw1, cc1 = alone.sums(a, b)
        np.testing.assert_allclose(cw[:, j], cw1[:, 0])
        np.testing.assert_allclose(cc[:, j], cc1[:, 0])
        np.testing.assert_allclose(squares[:, j], alone.squares(a, b)[:, 0])
        np.testing.assert_allclose(sums.squares(a, b, column=j)[:, 0], squares[:, j])
    with pytest.raises(ValueError, match="df needs"):
        RunSums(x, sigma, rho, blocks, df[:, :2])
    with pytest.raises(ValueError, match="rho needs"):
        RunSums(x, sigma, rho[:, :2], blocks)


def test_noise_squares_match_the_dense_computation():
    x, sigma, rho, blocks = chain_run(seed=4)
    df = np.random.default_rng(5).uniform(5, 40, len(x))
    sums = RunSums(x, sigma, rho, blocks, df)
    runs = [(0, 6), (2, 5), (3, 4), (7, 11), (9, 9), (0, 0), (11, 11)]
    squares = sums.squares(np.array([a for a, _ in runs]), np.array([b for _, b in runs]))
    _, cc = sums.sums(np.array([a for a, _ in runs]), np.array([b for _, b in runs]))
    for k, (a, b) in enumerate(runs):
        for j in range(x.shape[1]):
            q = np.linalg.inv(markov_covariance(sigma[a : b + 1, j], rho[a:b])) @ np.ones(b - a + 1)
            assert squares[k, j] == pytest.approx(np.sum(q**2 / df[a : b + 1]))
            assert q.sum() == pytest.approx(cc[k, j])
    # One target: the noise variance of its mean has the target's df.
    k = runs.index((9, 9))
    np.testing.assert_allclose(cc[k] ** 2 / squares[k], df[9])
    # Without df, the variances are known.
    assert (RunSums(x, sigma, rho, blocks).squares(np.array([0]), np.array([6])) == 0).all()
    # One column only, as parts() asks for it.
    column = sums.squares(np.array([2]), np.array([5]), column=1)
    assert column.shape == (1, 1)
    assert column[0, 0] == pytest.approx(squares[1, 1])
    with pytest.raises(ValueError, match="df needs"):
        RunSums(x, sigma, rho, blocks, np.zeros(len(x)))


def test_noise_df():
    # One value per ratio, from the noise model; a ratio without one is taken
    # as known, and the values stay between 1 and MAX_DF.
    df = pd.DataFrame([[14.0, np.nan], [0.5, 2e7], [9.0, 16.0]])
    model = SimpleNamespace(df=df)
    np.testing.assert_array_equal(noise_df(model), [[14.0, MAX_DF], [1.0, MAX_DF], [9.0, 16.0]])


def test_satterthwaite_df():
    # The offsets alone: 2 V^2 I, as before the noise had df.
    assert satterthwaite_df(0.02, 0.0, 1e5) == pytest.approx(2 * 0.02**2 * 1e5)
    # The noise alone (offsets of the model, known).
    assert satterthwaite_df(0.02, 0.02**2 / 15, math.inf) == pytest.approx(15)
    # Both: V^2 / (N^2 / df_N + 1 / (2 I)).
    noise, v, df_noise, information = 0.015, 0.005, 20.0, 4e4
    expected = (noise + v) ** 2 / (noise**2 / df_noise + 0.5 / information)
    assert satterthwaite_df(noise + v, noise**2 / df_noise, information) == pytest.approx(expected)
    assert satterthwaite_df(0.02, 0.0, math.inf) == MAX_DF
    assert satterthwaite_df(0.02, 1.0, 1.0) == 1.0


def test_contrast_degrees_of_freedom():
    x, sigma, rho, blocks = chain_run(seed=6, n=30, columns=3)
    blocks = np.zeros(30, dtype=int)
    rho[6] = 0.3
    df = np.full(30, 18.0)
    contraster = Contraster(RunSums(x, sigma, rho, blocks, df), 0.0, np.ones(3, bool), 10)
    # One target against a long baseline, without offsets: about the target's
    # df, a little more since the baseline's noise is better known.
    single = contraster.contrast(0, [(12, 12)], [(0, 11), (13, 29)])
    assert 18.0 < single.df < 25.0
    # A long segment against a long baseline: many more.
    long = contraster.contrast(0, [(0, 14)], [(15, 29)])
    assert long.df > 100.0
    # Known variances: MAX_DF, as without offsets to estimate.
    known = Contraster(RunSums(x, sigma, rho, blocks), 0.0, np.ones(3, bool), 10)
    assert known.contrast(0, [(12, 12)], [(0, 11), (13, 29)]).df == MAX_DF


def test_deletion_residuals_match_the_dense_computation():
    x, sigma, rho, blocks = chain_run(seed=1)
    sums = RunSums(x, sigma, rho, blocks)
    pieces = [(0, 6), (7, 8), (9, 11)]
    for column in range(x.shape[1]):
        rows, delta, se = deletion_residuals(sums, column, pieces)
        np.testing.assert_array_equal(rows, np.arange(12))
        for first, last in pieces:
            span = slice(first, last + 1)
            q = np.linalg.inv(markov_covariance(sigma[span, column], rho[first:last]))
            ones = np.ones(last - first + 1)
            m = q - np.outer(q @ ones, ones @ q) / (ones @ q @ ones)
            expected = (m @ x[span, column]) / np.diag(m)
            np.testing.assert_allclose(delta[span], expected, rtol=1e-9)
            np.testing.assert_allclose(se[span], 1 / np.sqrt(np.diag(m)), rtol=1e-9)
    # Pieces of one target are not tested.
    rows, _, _ = deletion_residuals(sums, 0, [(0, 0), (1, 3)])
    np.testing.assert_array_equal(rows, [1, 2, 3])


def test_offset_variance():
    rng = np.random.default_rng(2)
    noise = rng.uniform(0.002, 0.02, 400)
    values = rng.normal(0, np.sqrt(noise + 0.01))
    v, information, kept = offset_variance(values, noise, 5)
    assert v == pytest.approx(0.01, abs=0.003)
    assert kept >= 395
    assert 1 / math.sqrt(information) < 0.002
    # A member with a CNV is left out.
    values[0] = 3.0
    v2, _, kept2 = offset_variance(values, noise, 5)
    assert v2 == pytest.approx(v, abs=0.001)
    assert kept2 < 400
    # Without offsets, v is 0 or near it; with too few members, no estimate.
    v0, _, _ = offset_variance(rng.normal(0, np.sqrt(noise)), noise, 5)
    assert v0 < 0.002
    assert offset_variance(values[:4], noise[:4], 5) is None


def test_offset_variance_is_not_trimmed_from_a_low_start():
    # Values of a whole-gene contrast in 17 PoN members (simulated run, offset
    # sd 0.07): the median start is below the noise, and trimming from it
    # would leave out 0.131 and -0.095, then give v = 0.
    values = np.array(
        [0.008, -0.01, 0.002, 0.006, 0.131, 0.017, 0.086, -0.046, 0.013]
        + [0.03, -0.018, -0.036, -0.005, -0.003, -0.095, 0.014, -0.023]
    )
    noise = np.full(17, 0.00078)
    v, _, kept = offset_variance(values, noise, 5, start=0.0044)
    assert kept == 17
    assert v == pytest.approx(np.mean(values**2) - 0.00078, rel=0.05)
    _, _, trimmed = offset_variance(values, noise, 5)
    assert trimmed == 15


def test_contrast_with_the_offset_model():
    x, sigma, rho, blocks = chain_run(seed=3, columns=4)
    tau2 = np.full_like(x, 0.01)
    contraster = Contraster(RunSums(x, sigma, rho, blocks), tau2, np.ones(4, bool), 10)
    test = contraster.contrast(0, [(2, 4)], [(7, 11)])
    # By hand: one part per set.
    sums = RunSums(x, sigma, rho, blocks)
    cw_a, cc_a = sums.sums(np.array([2]), np.array([4]))
    cw_b, cc_b = sums.sums(np.array([7]), np.array([11]))
    level = cw_a[0, 0] / cc_a[0, 0] - cw_b[0, 0] / cc_b[0, 0]
    variance = 1 / cc_a[0, 0] + 1 / cc_b[0, 0] + 2 * 0.01
    assert test.level == pytest.approx(level)
    assert test.se == pytest.approx(math.sqrt(variance))
    assert test.df == MAX_DF
    assert test.members == 0
    assert not test.uncentred
    # Within one block, the offset cancels.
    within = contraster.contrast(0, [(0, 2)], [(3, 6)])
    cw_a, cc_a = sums.sums(np.array([0]), np.array([2]))
    cw_b, cc_b = sums.sums(np.array([3]), np.array([6]))
    assert within.se == pytest.approx(math.sqrt(1 / cc_a[0, 0] + 1 / cc_b[0, 0]))
    # Without a baseline, the level is against 0.
    cw_b, cc_b = sums.sums(np.array([7]), np.array([11]))
    alone = contraster.contrast(0, [(7, 11)], [])
    assert alone.uncentred
    assert alone.level == pytest.approx(cw_b[0, 0] / cc_b[0, 0])
    assert alone.se == pytest.approx(math.sqrt(1 / cc_b[0, 0] + 0.01))


def test_offset_variances_match_one_contrast_at_a_time():
    rng = np.random.default_rng(11)
    noise = rng.uniform(0.002, 0.02, (40, 12))
    values = rng.normal(0, np.sqrt(noise + rng.uniform(0, 0.02, (40, 1))))
    values[3, 0] = 2.0  # a member with a CNV, left out
    values[5] = rng.normal(0, np.sqrt(noise[5]))  # no offsets: v at or near 0
    values[7, :9] = np.nan  # too few members
    start = rng.uniform(0, 0.01, 40)
    v, information, kept = offset_variances(values, noise, 5, start)
    for row in range(40):
        one = offset_variance(values[row], noise[row], 5, start=start[row])
        if one is None:
            assert math.isnan(v[row])
            assert information[row] == 0
            assert kept[row] == 0
            continue
        assert v[row] == pytest.approx(one[0], abs=1e-11)
        assert information[row] == pytest.approx(one[1], rel=1e-8)
        assert kept[row] == one[2]
    assert math.isnan(v[7])
    assert kept[3] == 11


def test_unit_contrasts_match_one_contrast_at_a_time():
    x, sigma, rho, blocks = chain_run(seed=8, n=30, columns=8)
    blocks = np.repeat([0, 1, 2, 3], [7, 9, 6, 8])
    rho[[6, 15, 21]] = 0.0
    df = np.random.default_rng(8).uniform(8, 40, x.shape)
    tau2 = np.repeat([0.004, 0.01, 0.0, 0.02], [7, 9, 6, 8])[:, np.newaxis] * np.ones(8)
    contraster = Contraster(RunSums(x, sigma, rho, blocks, df), tau2, np.ones(8, bool), 5)
    units = [(0, 1), (2, 2), (3, 6), (7, 9), (10, 15), (16, 16), (17, 21), (22, 24), (25, 29)]
    first, last = (np.array(side) for side in zip(*units, strict=True))
    baselines = [
        [(0, 29)],
        # Holes inside units and runs that units straddle.
        [(0, 4), (6, 12), (14, 16), (18, 29)],
        # Block 2 is the unit (16, 16) alone; block 0 is outside the baseline.
        [(9, 13), (16, 16), (25, 29)],
        # The baseline is one unit: no baseline is left without it.
        [(22, 24)],
        [],
    ]
    for column in (0, 5):
        for baseline in baselines:
            fast = contraster.unit_contrasts(column, first, last, baseline)
            for u, (a, b) in enumerate(units):
                slow = contraster.contrast(column, [(a, b)], subtract_ranges(baseline, [(a, b)]))
                assert fast.level[u] == pytest.approx(slow.level, rel=1e-9, abs=1e-12)
                assert fast.se[u] == pytest.approx(slow.se, rel=1e-9)
                assert fast.df[u] == pytest.approx(slow.df, rel=1e-8)
                assert fast.members[u] == slow.members
                assert fast.uncentred[u] == slow.uncentred
    assert contraster.unit_contrasts(0, first, last, [(22, 24)]).uncentred[7]
    # A missing value in the baseline: one contrast at a time.
    x[12, 0] = np.nan
    missing = Contraster(RunSums(x, sigma, rho, blocks, df), tau2, np.ones(8, bool), 5)
    assert missing.unit_contrasts(0, first, last, [(0, 29)]) is None


def test_germline_states():
    config = CallConfig()
    loss = germline_state(-1.0, 0.05, MAX_DF, 2, config)
    assert loss.cn == 1
    assert loss.label == "loss"
    assert loss.cn_probability > 0.99
    assert not loss.neutral
    assert not loss.intermediate
    assert germline_state(0.0, 0.05, MAX_DF, 2, config).neutral
    gain = germline_state(math.log2(1.5), 0.05, 12, 2, config)
    assert (gain.cn, gain.label) == (3, "gain")
    assert gain.copy_number_low < 3 < gain.copy_number_high
    deep = germline_state(-5.0, 0.3, MAX_DF, 2, config)
    assert (deep.cn, deep.label) == (0, "deep_deletion")
    assert deep.cn_probability > 0.99
    capped = germline_state(3.0, 0.02, MAX_DF, 2, config)  # 16 copies: "6 or more"
    assert (capped.cn, capped.label) == (config.max_copies, "amplification")
    assert not capped.intermediate
    # Mosaic: 1.6 copies, precisely measured, is intermediate.
    mosaic = germline_state(math.log2(0.8), 0.02, MAX_DF, 2, config)
    assert mosaic.cn == 2
    assert mosaic.intermediate
    assert not mosaic.neutral
    assert mosaic.label == "loss"
    assert not germline_state(math.log2(0.8), 0.3, MAX_DF, 2, config).intermediate
    # One copy of X is normal in the low X group.
    assert germline_state(0.0, 0.05, MAX_DF, 1, config).neutral
    assert germline_state(1.0, 0.05, MAX_DF, 1, config).cn == 2


def test_somatic_states():
    thresholds = CallConfig().thresholds
    assert somatic_class(-1.1, thresholds) == "deep_deletion"
    assert somatic_class(-1.0999, thresholds) == "loss"
    assert somatic_class(-0.25, thresholds) == "loss"
    assert somatic_class(0.2, thresholds) == "neutral"
    assert somatic_class(0.2001, thresholds) == "gain"
    assert somatic_class(0.7, thresholds) == "gain"
    assert somatic_class(0.71, thresholds) == "amplification"
    # One copy lost in half the cells: ratio 0.75, which is 0.5 in tumour cells.
    assert purity_corrected(math.log2(0.75), 0.5) == pytest.approx(0.5)
    config = CallConfig(profile="somatic")
    corrected = somatic_state(math.log2(0.75), 0.05, MAX_DF, 2, 0.5, config)
    assert corrected.label == "loss"
    assert corrected.copy_number == pytest.approx(1.0)
    assert somatic_state(math.log2(0.75), 0.05, MAX_DF, 2, 1.0, config).label == "loss"
    assert somatic_state(math.log2(0.4), 0.05, MAX_DF, 2, 0.5, config).label == "deep_deletion"
    assert somatic_state(0.1, 0.05, MAX_DF, 2, 1.0, config).neutral


def test_call_config_validation():
    with pytest.raises(InputError, match="profile"):
        CallConfig(profile="tumour")
    with pytest.raises(InputError, match="increasing"):
        CallConfig(thresholds=(-1.1, -0.25, 0.7, 0.2))
    with pytest.raises(InputError, match="contain 0"):
        CallConfig(thresholds=(-1.1, 0.1, 0.2, 0.7))
    with pytest.raises(InputError, match="max_copies"):
        CallConfig(max_copies=2)
    with pytest.raises(InputError, match="recurrent_samples"):
        CallConfig(recurrent_samples=1)


def test_segment_config_of_a_call():
    segment = CallConfig().segment_config(seed=3)
    assert segment.alpha == pytest.approx(0.05 / 3)
    assert (segment.simulations, segment.seed) == (1000, 3)
    assert CallConfig(alpha=0.01).segment_config().simulations == 1500
    assert CallConfig(alpha=0.01).segment_config(2000).simulations == 2000
    with pytest.raises(InputError, match="at least 1500"):
        CallConfig(alpha=0.01).segment_config(1000)


def test_inputs(tmp_path):
    path = tmp_path / "purity.tsv"
    path.write_text("sample\tpurity\nT1\t0.6\nT2\t1\n")
    assert read_purity(path).to_dict() == {"T1": 0.6, "T2": 1.0}
    path.write_text("sample\tpurity\nT1\t0\n")
    with pytest.raises(InputError, match="purity of T1"):
        read_purity(path)
    path.write_text("sample\tcellularity\nT1\t0.5\n")
    with pytest.raises(InputError, match="lacks the columns purity"):
        read_purity(path)
    bed = tmp_path / "features.bed"
    bed.write_text("chr1\t100\t200\tA\nchr1\t150\t250\tB\nchr1\t150\t250\tB\nchr2\t0\t10\tC\n")
    annotation = read_annotation(bed)
    assert len(annotation) == 4
    assert overlapping_names(annotation, "chr1", 180, 300) == "A,B"
    assert overlapping_names(annotation, "chr1", 300, 400) == ""
    many = pd.DataFrame(
        {
            "chrom": "chr1",
            "start": range(30),
            "end": range(1, 31),
            "name": [f"F{i}" for i in range(30)],
        }
    )
    assert overlapping_names(many, "chr1", 0, 30) == "F0,...,F29 (30 features)"
    config = TargetConfig(exon_field=1)
    assert exon_of("BRCA2_E11_amp3", config) == "E11"
    assert exon_of("BRCA2", config) is None
    assert exon_of("BRCA2_E11", TargetConfig()) is None


def gene_targets() -> pd.DataFrame:
    """6 chromosomes, each with two genes of 30 targets (3 per exon), 1 Mb apart."""
    chrom, start, name = [], [], []
    gene = 0
    for c in range(1, 7):
        for g in range(2):
            starts = list(range(1_000_000 * (g + 1), 1_000_000 * (g + 1) + 30_000, 1000))
            chrom += [f"chr{c}"] * 30
            start += starts
            name += [f"G{gene}_E{t // 3 + 1}_T{t}" for t in range(30)]
            gene += 1
    start = np.asarray(start)
    return make_targets(chrom, start, start + 120, name)


@pytest.fixture(scope="module")
def simulated_calls():
    targets = gene_targets()
    genes = np.repeat(np.arange(12), 30)
    gene_rows = {g: np.flatnonzero(genes == g) for g in range(12)}

    def on(gene: int, first: int, n: int, log2: float, sample: int) -> Cnv:
        row = gene_rows[gene][first]
        chrom = targets["chrom"].iloc[row]
        offset = row - np.flatnonzero(targets["chrom"].to_numpy() == chrom)[0]
        return Cnv(sample=sample, chrom=chrom, first=int(offset), n_targets=n, log2=log2)

    cnvs = [
        on(2, 0, 30, -1.0, 3),  # whole gene, one copy lost
        on(7, 10, 4, -1.0, 5),  # 4 targets
        on(4, 15, 1, -3.0, 7),  # one target, both copies lost
        on(9, 5, 15, math.log2(1.5), 9),  # 15 targets, one copy gained
        on(5, 0, 10, -0.8, 11),  # two parts in the same state
        on(5, 10, 10, -1.2, 11),
        *(on(10, 0, 30, -1.0, s) for s in (13, 14, 15)),  # the same in 3 samples
    ]
    depth = simulate_depth(
        targets, 30, noise=0.15, correlation=0.6, gene_offset=0.04, genes=genes, cnvs=cnvs, seed=5
    )
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    segmentation = segment_run(
        pon.log2_ratio, noise, targets, pon, SegmentConfig(alpha=0.05 / 3, simulations=300)
    )
    annotation = pd.DataFrame(
        {"chrom": ["chr2"], "start": [1_000_000], "end": [1_001_000], "name": ["FEATURE"]}
    )
    result = call_run(
        pon.log2_ratio,
        targets,
        pon,
        noise,
        segmentation,
        CallConfig(),
        target_config=TargetConfig(exon_field=1),
        annotation=annotation,
    )
    return {
        "targets": targets,
        "pon": pon,
        "noise": noise,
        "segmentation": segmentation,
        "result": result,
    }


def test_call_run_tables(simulated_calls):
    pon, result = simulated_calls["pon"], simulated_calls["result"]
    assert result.calls.columns.tolist() == list(CALL_COLUMNS)
    assert result.samples.columns.tolist() == list(SAMPLE_COLUMNS)
    assert result.genes.columns.tolist() == list(GENE_COLUMNS)
    assert result.arms.columns.tolist() == list(ARM_TEST_COLUMNS)
    assert result.arms.empty  # no genome build
    assert result.alpha_parts == 3
    assert set(TEST_COLUMNS) <= set(result.segments.columns)
    assert result.samples.index.tolist() == pon.log2_ratio.columns.tolist()
    assert len(result.genes) == 30 * 12
    assert result.samples["converged"].all()
    counts = result.calls["sample"].value_counts()
    assert (result.samples["calls"] == counts.reindex(result.samples.index).fillna(0)).all()


def test_call_run_finds_the_changes(simulated_calls):
    targets, result = simulated_calls["targets"], simulated_calls["result"]
    calls = result.calls.set_index("sample")
    names = targets["name"].to_numpy()

    whole = calls.loc[["S03"]]
    assert len(whole) == 1
    assert (whole["genes"].iloc[0], whole["cn"].iloc[0], whole["type"].iloc[0]) == ("G2", 1, "DEL")
    assert whole["targets"].iloc[0] == 30
    assert whole["exons"].iloc[0] == "E1-E10"
    assert whole["annotation"].iloc[0] == "FEATURE"
    assert whole["source"].iloc[0] == "gene"
    assert whole["arm"].iloc[0] == ""  # no genome build
    assert whole["log2_ratio"].iloc[0] == pytest.approx(-1, abs=0.15)
    assert whole["df"].iloc[0] < 100  # the offsets dominate

    short = calls.loc[["S05"]]
    assert len(short) == 1
    gene7 = names[7 * 30 : 8 * 30]
    assert (short["first_target"].iloc[0], short["last_target"].iloc[0]) == (gene7[10], gene7[13])
    assert short["cn"].iloc[0] == 1
    assert short["df"].iloc[0] > 100  # the noise dominates
    assert short["source"].iloc[0] == "segment"

    single = calls.loc[["S07"]]
    assert len(single) == 1
    assert single["first_target"].iloc[0] == names[4 * 30 + 15]
    assert single["targets"].iloc[0] == 1
    assert "single_target" in single["flags"].iloc[0]
    assert single["cn"].iloc[0] == 0
    assert single["source"].iloc[0] == "segment"  # two breakpoints around it

    gain = calls.loc[["S09"]]
    assert len(gain) == 1
    assert (gain["type"].iloc[0], gain["cn"].iloc[0]) == ("DUP", 3)

    merged = calls.loc[["S11"]]
    assert len(merged) == 1
    assert merged["segments"].iloc[0] == 2
    assert merged["targets"].iloc[0] == 20
    assert merged["cn"].iloc[0] == 1

    recurrent = calls.loc[["S13", "S14", "S15"]]
    recurrent = recurrent[recurrent["chrom"] == "chr6"]
    assert len(recurrent) == 3
    assert recurrent["flags"].str.contains("recurrent").all()
    assert (recurrent["source"] == "gene").all()
    assert not calls.loc[["S03", "S05", "S09"], "flags"].str.contains("recurrent").any()

    # Few false calls (alpha = 0.05 per sample, 30 samples).
    expected = {
        ("S03", "chr2"),
        ("S05", "chr4"),
        ("S07", "chr3"),
        ("S09", "chr5"),
        ("S11", "chr3"),
        ("S13", "chr6"),
        ("S14", "chr6"),
        ("S15", "chr6"),
    }
    found = list(zip(result.calls["sample"], result.calls["chrom"], strict=True))
    assert expected <= set(found)
    assert len(found) - len(expected) <= 3


def test_somatic_run(simulated_calls):
    run = simulated_calls
    result = call_run(
        run["pon"].log2_ratio,
        run["targets"],
        run["pon"],
        run["noise"],
        run["segmentation"],
        CallConfig(profile="somatic"),
        purity={"S03": 0.5},
    )
    calls = result.calls.set_index("sample")
    assert calls.loc["S03", "class"] == "deep_deletion"  # one copy lost in half the cells
    assert calls.loc["S05", "class"] == "loss"
    assert calls.loc["S09", "class"] == "gain"
    assert calls["cn"].isna().all()
    assert result.samples.loc["S03", "purity"] == 0.5
    assert math.isnan(result.samples.loc["S05", "purity"])
    with pytest.raises(InputError, match="somatic"):
        call_run(
            run["pon"].log2_ratio,
            run["targets"],
            run["pon"],
            run["noise"],
            run["segmentation"],
            CallConfig(),
            purity={"S03": 0.5},
        )


#: Arms of the arm test (hg38): chromosome, start and end of each arm, and the
#: number of genes placed along it.
ARM_LAYOUT = {
    "1p": ("chr1", 0, 123_400_000, 6),
    "1q": ("chr1", 123_400_000, 248_956_422, 6),
    "2p": ("chr2", 0, 93_900_000, 6),
    "2q": ("chr2", 93_900_000, 242_193_529, 6),
    "3p": ("chr3", 0, 90_900_000, 6),
    "3q": ("chr3", 90_900_000, 198_295_559, 6),
    "7p": ("chr7", 0, 60_100_000, 6),
    "7q": ("chr7", 60_100_000, 159_345_973, 10),
}


def arm_targets() -> pd.DataFrame:
    """Genes of 10 targets spread along the arms of ``ARM_LAYOUT``."""
    chrom, start, name = [], [], []
    gene = 0
    for chrom_name, arm_start, arm_end, n_genes in ARM_LAYOUT.values():
        for position in np.linspace(0.02, 0.97, n_genes):
            first = int(arm_start + position * (arm_end - arm_start))
            chrom += [chrom_name] * 10
            start += list(range(first, first + 20_000, 2000))
            name += [f"G{gene}_E{t + 1}" for t in range(10)]
            gene += 1
    start = np.asarray(start)
    return make_targets(chrom, start, start + 120, name)


def test_call_run_tests_chromosome_arms():
    targets = arm_targets()
    regions = targets["region"].to_numpy()
    arm_genes = {}
    for arm, (chrom_name, arm_start, arm_end, _) in ARM_LAYOUT.items():
        on = (targets["chrom"] == chrom_name) & targets["start"].between(arm_start, arm_end)
        arm_genes[arm] = list(dict.fromkeys(regions[on.to_numpy()]))
    rows = {arm: np.flatnonzero(np.isin(regions, genes)) for arm, genes in arm_genes.items()}
    chrom_rows = {c: np.flatnonzero(targets["chrom"].to_numpy() == c) for c in ("chr7",)}

    def cnv(arm: str, log2: float, sample: int, genes: slice = slice(None)) -> list[Cnv]:
        chrom_name = ARM_LAYOUT[arm][0]
        offset = chrom_rows.get(chrom_name, np.flatnonzero(targets["chrom"] == chrom_name))[0]
        changes = []
        for gene in arm_genes[arm][genes]:
            gene_rows = np.flatnonzero(regions == gene)
            changes.append(Cnv(sample, chrom_name, int(gene_rows[0] - offset), 10, log2))
        return changes

    cnvs = [
        *cnv("7q", 0.3, 3),  # a weak gain of 7q
        *cnv("7q", -3.0, 5, slice(4, 5)),  # a focal deletion on 7q
        *cnv("7p", 0.3, 7),  # a weak gain of chromosome 7
        *cnv("7q", 0.3, 7),
    ]
    depth = simulate_depth(
        targets,
        24,
        noise=0.15,
        correlation=0.5,
        gene_offset=0.04,
        genes=regions,
        cnvs=cnvs,
        seed=11,
    )
    config = CallConfig(profile="somatic", genome="GRCh38")
    blocks = target_blocks(targets, SegmentConfig().block_gap)
    arms = run_arms(targets, config, blocks)
    assert arms.table["covered"].all()
    assert list(arms.table["arm"]) == list(ARM_LAYOUT)
    assert (arms.label[rows["7q"]] == "7q").all()
    parts = alpha_parts(arms)
    assert parts == 4
    assert alpha_parts(None) == 3
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    segmentation = segment_run(
        pon.log2_ratio, noise, targets, pon, config.segment_config(400, parts=parts)
    )
    assert segmentation.alpha == pytest.approx(0.05 / 4)
    result = call_run(pon.log2_ratio, targets, pon, noise, segmentation, config)
    assert result.alpha_parts == 4
    table = result.arms.set_index(["sample", "arm"])
    assert len(table) == 24 * len(ARM_LAYOUT)
    calls = result.calls

    # The gain of 7q: an arm call.
    gain = calls[(calls["sample"] == "S03") & (calls["source"] == "arm")]
    assert len(gain) == 1
    assert (gain["arm"].iloc[0], gain["class"].iloc[0], gain["type"].iloc[0]) == (
        "7q",
        "gain",
        "DUP",
    )
    assert gain["log2_ratio"].iloc[0] == pytest.approx(0.3, abs=0.08)
    assert table.loc[("S03", "7q"), "significant"]
    # The focal deletion: a gene call; the level of 7q leaves it out.
    focal = calls[calls["sample"] == "S05"]
    assert len(focal) == 1
    assert (focal["source"].iloc[0], focal["arm"].iloc[0]) == ("gene", "7q")
    assert focal["genes"].iloc[0] == arm_genes["7q"][4]
    row = table.loc[("S05", "7q")]
    assert (row["units"], row["significant_units"], row["blocks"]) == (10, 1, 9)
    assert not row["significant"]
    # The gain of chromosome 7: the calls of its two arms are merged.
    whole = calls[(calls["sample"] == "S07") & (calls["source"] == "arm")]
    assert len(whole) == 1
    assert whole["arm"].iloc[0] == "7p,7q"
    assert whole["targets"].iloc[0] == len(chrom_rows["chr7"])
    # No arm call elsewhere.
    others = calls[(calls["source"] == "arm") & ~calls["sample"].isin(["S03", "S07"])]
    assert others.empty


def test_write_vcf(tmp_path, simulated_calls):
    targets, result = simulated_calls["targets"], simulated_calls["result"]
    path = tmp_path / "S03.vcf"
    contigs = dict.fromkeys(dict.fromkeys(targets["chrom"]))
    write_vcf(result.calls, "S03", targets, path, profile="germline", contigs=contigs)
    text = path.read_text()
    assert text.startswith("##fileformat=VCFv4.4\n")
    assert (
        '##FORMAT=<ID=CNQ,Number=1,Type=Float,Description="Copy number genotype quality">' in text
    )
    call = result.calls[result.calls["sample"] == "S03"].iloc[0]
    with pysam.VariantFile(str(path)) as vcf:
        assert list(vcf.header.samples) == ["S03"]
        records = list(vcf)
    assert len(records) == 1
    record = records[0]
    assert record.chrom == call["chrom"]
    assert record.pos == call["start"]  # the base before the first target
    assert record.stop == call["end"]
    assert record.info["SVLEN"] == (call["end"] - call["start"],)
    assert record.info["SVCLAIM"] == ("D",)
    assert record.info["IMPRECISE"]
    assert record.alts == ("<DEL>",)
    assert record.ref == "N"
    assert record.info["GENES"] == ("G2",)
    assert record.samples["S03"]["CN"] == pytest.approx(call["copy_number"], abs=0.01)
    assert record.qual == pytest.approx(phred(call["p_adjusted"]), abs=0.1)
    assert list(record.filter) == ["PASS"]
    # A sample without calls gets a header only.
    quiet = next(s for s in result.samples.index if s not in set(result.calls["sample"]))
    write_vcf(result.calls, quiet, targets, tmp_path / "quiet.vcf", profile="somatic", contigs={})
    lines = (tmp_path / "quiet.vcf").read_text().splitlines()
    assert not [line for line in lines if line[0] != "#"]
    assert phred(0.0) == 999.0
    assert phred(0.1) == pytest.approx(10.0)
