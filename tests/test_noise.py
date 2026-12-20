from __future__ import annotations

import logging
import math

import numpy as np
import pytest
from runfactory import Cnv, simulate_depth, simulate_targets
from scipy import stats

from ifcnv.config import NoiseConfig
from ifcnv.errors import InputError
from ifcnv.noise import (
    TARGET_COLUMNS,
    benjamini_hochberg,
    depth_prior,
    fit_noise,
    leave_one_out_variance,
    log_ratio_mad,
    moderate,
    noise_factors,
    prior_df_from_mad,
    trim_mask,
    trimmed_variance,
    variance_p_values,
)
from ifcnv.pon import select_pon


def test_trimmed_variance_without_outliers_is_the_sample_variance():
    # Evenly spaced values: none is more than 2 MAD from the median.
    rng = np.random.default_rng(1)
    spread = rng.permuted(np.tile(np.linspace(-1, 1, 12), (50, 1)), axis=1)
    values = spread * rng.uniform(0.1, 2, (50, 1)) + rng.normal(0, 1, (50, 1))
    variance, df, outliers = trimmed_variance(values)
    np.testing.assert_allclose(variance, values.var(axis=1, ddof=1))
    assert (df == 11).all()
    assert (outliers == 0).all()


def test_trimmed_variance_leaves_out_far_values():
    kept = [0.1, -0.2, 0.05, 0.0, -0.1, 0.15]
    values = np.array([[*kept, 5.0], [1, 1, 1, 1, 2, 3, 4.0]])
    variance, df, outliers = trimmed_variance(values)
    assert variance[0] == pytest.approx(np.var(kept, ddof=1))
    assert df.tolist() == [5, 6]
    assert outliers.tolist() == [1, 0]
    # A MAD of zero leaves every value in.
    assert variance[1] == pytest.approx(np.var(values[1], ddof=1))


def test_trimmed_variance_needs_two_values():
    variance, df, outliers = trimmed_variance(np.ones((3, 1)))
    assert np.isnan(variance).all()
    assert (df == 0).all()
    assert (outliers == 0).all()


def test_leave_one_out_variance_matches_the_direct_computation():
    rng = np.random.default_rng(31)
    values = rng.normal(0, 1, (5, 9))
    values[1, 4] = 12.0  # trimmed
    values[3] = 0.0  # a zero MAD keeps every value
    variance, df = leave_one_out_variance(values, trim=5.0)
    keep = trim_mask(values, 5.0)
    assert not keep[1, 4]
    columns = np.arange(values.shape[1])
    for row in range(len(values)):
        for column in columns:
            others = values[row, keep[row] & (columns != column)]
            assert df[row, column] == len(others) - 1
            assert variance[row, column] == pytest.approx(others.var(ddof=1), abs=1e-12)
    # With a single other value, the variance is undefined.
    variance, df = leave_one_out_variance(np.array([[1.0, 2.0]]))
    assert np.isnan(variance).all()
    assert (df == 0).all()


def test_moderate():
    variance = np.array([1.0, 4.0, np.nan])
    df = np.array([10.0, 10.0, 0.0])
    prior = np.array([1.0, 1.0, 2.0])
    # Without a prior, each keeps its own variance, the prior's where it has none.
    final, own, p, total = moderate(variance, df, prior, 0.0, 0.05)
    np.testing.assert_array_equal(final, [1.0, 4.0, 2.0])
    np.testing.assert_array_equal(own, [True, True, False])
    assert np.isnan(p).all()
    np.testing.assert_array_equal(total, df)
    # With one, the posterior mean, unless the variance exceeds the prior.
    final, own, p, total = moderate(variance, df, prior, 5.0, 0.01)
    np.testing.assert_allclose(p[:2], stats.f.sf([1.0, 4.0], 10, 5))
    np.testing.assert_array_equal(own, [False, False, False])
    np.testing.assert_allclose(final, [1.0, (5 + 40) / 15, 2.0])
    np.testing.assert_array_equal(total, [15.0, 15.0, 5.0])
    final, own, _, total = moderate(variance, df, prior, math.inf, 0.05)
    np.testing.assert_array_equal(own, [False, True, False])
    np.testing.assert_allclose(final, [1.0, 4.0, 2.0])
    np.testing.assert_array_equal(total, [math.inf, 10.0, math.inf])


def test_log_ratio_mad_decreases_to_the_chi_square_limit():
    spreads = [log_ratio_mad(12, d0) for d0 in (1, 5, 20, 100, math.inf)]
    assert spreads == sorted(spreads, reverse=True)
    sample = np.log(np.random.default_rng(2).chisquare(12, 200_000) / 12)
    observed = np.median(np.abs(sample - np.median(sample)))
    assert spreads[-1] == pytest.approx(observed, rel=0.02)


def _prior_sample(d: float, d0: float, n: int = 20_000, seed: int = 3) -> np.ndarray:
    """Sample variances of d degrees of freedom, around true variances drawn
    from the prior of Smyth (2004) with d0 degrees of freedom."""
    rng = np.random.default_rng(seed)
    true = 0.04 if math.isinf(d0) else 0.04 * d0 / rng.chisquare(d0, n)
    return true * rng.chisquare(d, n) / d


@pytest.mark.parametrize("d0", [4.0, 20.0])
def test_prior_df_is_recovered(d0):
    log_variance = np.log(_prior_sample(12, d0))
    mad = np.median(np.abs(log_variance - np.median(log_variance)))
    assert prior_df_from_mad(mad, 12) == pytest.approx(d0, rel=0.25)


def test_prior_df_is_large_when_true_variances_are_equal():
    log_variance = np.log(_prior_sample(12, math.inf))
    mad = np.median(np.abs(log_variance - np.median(log_variance)))
    assert prior_df_from_mad(mad, 12) > 100


def test_depth_prior_follows_the_depth_trend():
    rng = np.random.default_rng(4)
    n, d = 4000, 12.0
    depth = rng.uniform(6, 12, n)
    true_sd = 0.1 + 0.3 * 2 ** (-(depth - 6) / 2)
    variance = true_sd**2 * rng.chisquare(d, n) / d
    prior = depth_prior(depth, variance, np.full(n, d), np.ones(n, dtype=bool))
    assert prior is not None
    assert prior.df > 50
    inside = (depth > 7) & (depth < 11)
    np.testing.assert_allclose(np.sqrt(prior.variance[inside]), true_sd[inside], rtol=0.1)
    assert depth_prior(depth[:10], variance[:10], np.full(10, d), np.ones(10, dtype=bool)) is None


def test_variance_p_values_are_uniform_under_the_prior():
    d, d0 = 12.0, 8.0
    variance = _prior_sample(d, d0, seed=5)
    n = len(variance)
    p = variance_p_values(variance, np.full(n, 0.04), np.full(n, d), d0)
    assert np.quantile(p, [0.1, 0.5, 0.9]) == pytest.approx([0.1, 0.5, 0.9], abs=0.02)
    undefined = variance_p_values(np.array([np.nan]), np.array([0.04]), np.array([0.0]), d0)
    assert np.isnan(undefined).all()


def test_benjamini_hochberg():
    q = benjamini_hochberg(np.array([0.01, 0.04, 0.03, np.nan, 0.5]))
    np.testing.assert_allclose(q, [0.04, 0.16 / 3, 0.16 / 3, np.nan, 0.5])
    assert np.isnan(benjamini_hochberg(np.array([np.nan]))).all()


def test_noise_factors_ignore_copy_number_changes():
    rng = np.random.default_rng(6)
    chrom = np.repeat(["1", "2"], 500)
    unit = rng.normal(0, 1, (1000, 6))
    unit[:, 4] *= 2
    unit[100:400, 5] += 3
    factors = noise_factors(unit, chrom, np.array([True] * 4 + [False] * 2))
    assert factors == pytest.approx([1, 1, 1, 1, 2, 1], rel=0.1)


def _noisy_run(spread: float = 0.3):
    """30 samples: S00 twice as noisy, S01 with a deletion. The noise of the
    targets varies log-normally (``spread``), and 40 targets are three times as
    noisy as that."""
    targets = simulate_targets({"chr1": 400, "chr2": 400, "chr3": 400})
    rng = np.random.default_rng(21)
    scale = rng.lognormal(0, spread, len(targets))
    hyper = np.zeros(len(targets), dtype=bool)
    hyper[rng.choice(len(targets), 40, replace=False)] = True
    scale[hyper] *= 3
    depth = simulate_depth(
        targets,
        30,
        target_scale=scale,
        noise_by_sample={0: 0.3},
        cnvs=[Cnv(1, "chr2", 100, 40, -1.0)],
        seed=22,
    )
    return depth, targets, scale, hyper


def test_fit_noise_calibrates_z_scores():
    depth, targets, scale, hyper = _noisy_run()
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    assert noise.targets.columns.tolist() == list(TARGET_COLUMNS)
    assert (noise.targets["group"] == "all").all()
    z = noise.z.to_numpy()
    normal = np.arange(2, 30)
    assert z[:, normal].std() == pytest.approx(1, abs=0.05)
    # Hypervariable targets keep their own variance, so their z-scores stay calibrated.
    assert z[np.ix_(hyper, normal)].std() == pytest.approx(1, abs=0.1)
    own = noise.targets["own_variance"].to_numpy()
    assert own[hyper].mean() > 0.8
    assert own[~hyper].mean() < 0.1
    assert not noise.targets["hypervariable"].to_numpy()[~hyper].any()
    assert np.corrcoef(noise.targets["sd"], scale)[0, 1] > 0.9
    assert noise.factors["S00"] == pytest.approx(2, rel=0.15)
    assert noise.factors.iloc[normal].median() == pytest.approx(1, abs=0.05)
    deleted = np.flatnonzero((targets["chrom"] == "chr2").to_numpy())[100:140]
    assert np.median(z[deleted, 1]) < -4
    assert abs(noise.autocorrelation) < 0.1
    np.testing.assert_allclose(noise.z.to_numpy() * noise.sd.to_numpy(), pon.log2_ratio)


def test_a_member_is_not_tested_against_its_own_ratio():
    """The variance a PoN member is tested against leaves out its own ratio
    (leave-one-out): shifting that ratio moves its z-score by the whole shift
    over its standard deviation, which stays, while the variance of the other
    members takes the shift in."""
    depth, targets, _, hyper = _noisy_run()
    pon = select_pon(depth, targets)
    ratio = pon.log2_ratio
    before = fit_noise(ratio, depth, targets, pon)
    in_pon = pon.samples["in_pon"].to_numpy(dtype=bool)
    members = np.flatnonzero(in_pon[2:]) + 2  # not S00 (noisy) nor S01 (deletion)
    target = int(np.flatnonzero(~hyper)[10])
    member, others = members[0], members[1:]
    shift = -3.5 * before.sd.iloc[target, member]
    shifted = ratio.copy()
    shifted.iloc[target, member] += shift
    after = fit_noise(shifted, depth, targets, pon)
    assert after.sd.iloc[target, member] == pytest.approx(before.sd.iloc[target, member], rel=0.01)
    # (The prior degrees of freedom, fitted on every target, hardly move.)
    assert after.df.iloc[target, member] == pytest.approx(before.df.iloc[target, member], rel=0.01)
    moved = after.z.iloc[target, member] - before.z.iloc[target, member]
    assert moved == pytest.approx(-3.5, rel=0.02)
    rise = after.sd.iloc[target, others] / before.sd.iloc[target, others]
    assert rise.median() > 1.05


def test_hypervariable_targets_stand_out_from_a_narrow_prior():
    """When target variances barely differ, d0 is large and a variance nine
    times the prior is significant after multiple-testing correction. (With
    the wider spread of _noisy_run, d0 is about 6 and such variances are not.)"""
    depth, targets, _, hyper = _noisy_run(spread=0.05)
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    assert noise.prior_df > 20
    flagged = noise.targets["hypervariable"].to_numpy()
    assert flagged[hyper].mean() > 0.8
    assert flagged[~hyper].mean() < 0.01


def test_fit_noise_compares_x_targets_within_dosage_groups():
    targets = simulate_targets({"chr1": 300, "chr2": 300, "chrX": 80})
    depth = simulate_depth(targets, 16, x_copies=[2] * 8 + [1] * 8, seed=23)
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    rows = noise.targets
    on_x = np.flatnonzero((targets["chrom"] == "chrX").to_numpy())
    assert len(rows) == len(targets) + len(on_x)
    x_rows = rows["target"].isin(on_x)
    assert set(rows.loc[x_rows, "group"]) == {"high", "low"}
    assert (rows.loc[~x_rows, "group"] == "all").all()
    z = noise.z.to_numpy()
    assert np.isfinite(z).all()
    assert z[on_x].std() == pytest.approx(1, abs=0.1)


def test_fit_noise_with_few_targets(caplog):
    targets = simulate_targets({"chr1": 6, "chr2": 4})
    depth = simulate_depth(targets, 8, seed=24)
    pon = select_pon(depth, targets)
    with caplog.at_level(logging.WARNING, logger="ifcnv"):
        noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    assert noise.prior_df == 0
    assert noise.targets["own_variance"].all()
    assert np.isfinite(noise.z.to_numpy()).all()
    assert "Too few autosomal targets" in caplog.text


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("trim", 0),
        ("own_variance_p", 1),
        ("hypervariable_q", 0),
        ("trend_window", 0),
        ("trend_min_window", 2),
        ("iterations", 0),
    ],
)
def test_noise_config_rejects_invalid_values(field, value):
    with pytest.raises(InputError):
        NoiseConfig(**{field: value})
