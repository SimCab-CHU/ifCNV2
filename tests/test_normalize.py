from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import pytest

from ifcnv.config import NormalizeConfig
from ifcnv.counts import RunCounts
from ifcnv.errors import InputError
from ifcnv.normalize import gc_trend, log2_depth, normalize, size_factors
from ifcnv.targets import make_targets


def _poisson_run(
    n_targets: int = 300,
    depths: tuple[float, ...] = (1.0, 2.0, 0.5, 1.5),
    seed: int = 0,
    chrom: list[str] | None = None,
) -> tuple[RunCounts, np.ndarray]:
    """Counts with target efficiencies around 500 and known sample depths."""
    rng = np.random.default_rng(seed)
    efficiency = rng.lognormal(np.log(500), 0.5, n_targets)
    counts = rng.poisson(np.outer(efficiency, depths))
    chroms = chrom or ["chr1"] * n_targets
    starts = np.arange(n_targets) * 1000
    targets = make_targets(chroms, starts, starts + 100)
    frame = pd.DataFrame(counts, columns=[f"S{j}" for j in range(len(depths))])
    return RunCounts(targets, frame), np.asarray(depths)


def _relative(factors: pd.Series) -> np.ndarray:
    return factors.to_numpy() / factors.iloc[0]


def test_size_factors_recover_depths():
    run, depths = _poisson_run()
    assert _relative(size_factors(run.counts)) == pytest.approx(depths / depths[0], rel=0.03)


def test_size_factors_scale_with_a_sample():
    run, _ = _poisson_run()
    before = _relative(size_factors(run.counts))
    after = _relative(size_factors(run.counts.assign(S2=run.counts["S2"] * 3)))
    assert after[2] == pytest.approx(3 * before[2])
    assert after[1] == pytest.approx(before[1])


def test_size_factors_resist_an_amplification():
    """30 % of targets at four copies in S1: the total count shifts the other
    targets by log2(1 / 1.9) = -0.93; the median, by a fraction of the noise.

    With a fraction e of targets shifted far up, the median of a sample's ratios
    moves to the 1 / (2 (1 - e)) quantile of the unaltered ones, 0.57 standard
    deviations for e = 0.3. The pseudo-reference includes S1, so the other
    samples move too: about 0.07 in log2 here.
    """
    run, depths = _poisson_run(seed=1)
    amplified = run.counts.copy()
    amplified.loc[:89, "S1"] *= 4
    factors = size_factors(amplified)
    assert _relative(factors)[1] == pytest.approx(depths[1] / depths[0], rel=0.05)

    normal = np.arange(90, 300)
    ratio = log2_depth(amplified, factors)["S1"] - log2_depth(amplified, factors)["S0"]
    assert abs(np.median(ratio.iloc[normal])) < 0.1
    totals = amplified.sum(axis=0)
    by_total = np.log2(amplified["S1"] / totals["S1"]) - np.log2(amplified["S0"] / totals["S0"])
    # 0.7 + 0.3 * 4 = 1.9 times more reads: log2(1 / 1.9) = -0.93.
    assert np.median(by_total.iloc[normal]) == pytest.approx(-0.93, abs=0.05)


def test_targets_with_a_zero_are_ignored():
    run, depths = _poisson_run()
    counts = run.counts.copy()
    counts.loc[0, "S3"] = 0
    counts.loc[1, "S3"] = 100_000
    expected = depths / depths[0]
    assert _relative(size_factors(counts)) == pytest.approx(expected, rel=0.03)
    with pytest.raises(InputError, match="non-zero count"):
        size_factors(counts * 0)


def test_sex_chromosomes_do_not_change_size_factors():
    chrom = ["chr1"] * 150 + ["chrX"] * 150
    run, _ = _poisson_run(chrom=chrom)
    counts = run.counts.copy()
    counts.loc[150:, "S1"] //= 2  # one X in S1
    reference = size_factors(counts.iloc[:150])
    result = normalize(RunCounts(run.targets, counts))
    pd.testing.assert_series_equal(result.size_factors, reference)


def test_log2_depth_uses_the_pseudocount():
    counts = pd.DataFrame({"A": [0, 3]})
    depth = log2_depth(counts, pd.Series({"A": 2.0}), pseudocount=0.5)
    assert depth["A"].tolist() == pytest.approx([np.log2(0.25), np.log2(1.75)])


def _gc_run(seed: int = 2) -> tuple[RunCounts, np.ndarray, np.ndarray]:
    """Log-normal depths with a different linear GC bias in each sample, and a
    one-copy loss (log2 ratio -1) of 30 consecutive targets in sample S5."""
    rng = np.random.default_rng(seed)
    n, samples = 400, 12
    gc = rng.uniform(0.3, 0.7, n)
    slopes = np.linspace(-3, 3, samples)
    log2 = (
        rng.normal(9, 0.7, n)[:, None]
        + (gc[:, None] - 0.5) * slopes[None, :]
        + rng.normal(0, 0.05, (n, samples))
    )
    deleted = np.arange(200, 230)
    log2[deleted, 5] -= 1
    counts = pd.DataFrame(
        np.round(2**log2).astype(np.int64), columns=[f"S{j}" for j in range(samples)]
    )
    starts = np.arange(n) * 1000
    targets = make_targets(["chr1"] * n, starts, starts + 100).assign(gc=gc)
    return RunCounts(targets, counts), gc, deleted


def _residual(depth: pd.DataFrame) -> pd.DataFrame:
    return depth.sub(depth.median(axis=1), axis=0)


def test_gc_correction_removes_sample_trends_and_keeps_cnvs():
    run, gc, deleted = _gc_run()
    raw = normalize(run, NormalizeConfig(gc_correction=False))
    corrected = normalize(run)
    assert corrected.gc_trend is not None

    def gc_correlations(depth: pd.DataFrame) -> np.ndarray:
        residual = _residual(depth)
        return np.array([np.corrcoef(gc, residual[s])[0, 1] for s in depth.columns])

    assert np.abs(gc_correlations(raw.log2_depth)).max() > 0.8
    assert np.abs(gc_correlations(corrected.log2_depth)).max() < 0.15
    loss = _residual(corrected.log2_depth)["S5"].iloc[deleted]
    assert loss.mean() == pytest.approx(-1, abs=0.1)


def test_gc_trend_is_centred():
    run, _, _ = _gc_run()
    trend = normalize(run).gc_trend
    assert np.abs(trend.median(axis=0)).max() < 0.02


def test_gc_correction_needs_gc_values(caplog):
    run, _, _ = _gc_run()
    without = normalize(RunCounts(run.targets.drop(columns="gc"), run.counts))
    assert without.gc_trend is None
    depth = log2_depth(run.counts, size_factors(run.counts))
    few = run.targets["gc"].where(run.targets.index < 10)
    with caplog.at_level(logging.WARNING):
        assert gc_trend(depth, few, np.ones(len(few), dtype=bool)) is None
    assert "GC correction skipped" in caplog.text


def test_normalize_needs_autosomes():
    run, _ = _poisson_run(n_targets=10, chrom=["chrX"] * 10)
    with pytest.raises(InputError, match="sex chromosomes"):
        normalize(run)
