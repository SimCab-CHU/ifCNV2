from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import pytest
from runfactory import Cnv, simulate_depth, simulate_targets

from ifcnv.config import PonConfig
from ifcnv.errors import InputError
from ifcnv.pon import (
    FEATURES,
    anomaly_scores,
    chromosome_blocks,
    leave_one_out_median,
    minimum_pon_size,
    sample_features,
    segment_scores,
    select_pon,
    x_dosage_groups,
)

GAIN = np.log2(3 / 2)


def _direct_leave_one_out_median(values: np.ndarray, members: np.ndarray) -> np.ndarray:
    expected = np.full(values.shape, np.nan)
    for j in range(values.shape[1]):
        others = members.copy()
        others[j] = False
        if others.any():
            expected[:, j] = np.median(values[:, others], axis=1)
    return expected


@pytest.mark.parametrize("n_columns", [2, 3, 4, 5, 8, 9])
def test_leave_one_out_median_matches_a_direct_computation(n_columns):
    rng = np.random.default_rng(n_columns)
    values = rng.integers(0, 4, size=(200, n_columns)).astype(float)  # many ties
    members = rng.random(n_columns) < 0.7
    members[:2] = True
    np.testing.assert_array_equal(
        leave_one_out_median(values, members), _direct_leave_one_out_median(values, members)
    )


def test_leave_one_out_median_with_one_or_no_member():
    values = np.arange(6.0).reshape(2, 3)
    assert np.isnan(leave_one_out_median(values, np.zeros(3, dtype=bool))).all()
    reference = leave_one_out_median(values, np.array([True, False, False]))
    assert np.isnan(reference[:, 0]).all()
    np.testing.assert_array_equal(reference[:, 1], values[:, 0])
    np.testing.assert_array_equal(reference[:, 2], values[:, 0])


def test_chromosome_blocks():
    blocks = chromosome_blocks(np.array(["1", "1", "2", "2", "2", "3"]))
    assert [(block.start, block.stop) for block in blocks] == [(0, 2), (2, 5), (5, 6)]
    assert chromosome_blocks(np.array([])) == []


def test_segment_scores_of_a_known_run():
    z = np.array([0, 0, 3, 3, 3, 0.0])
    one_chromosome = np.array(["1"] * 6)
    assert segment_scores(z, one_chromosome)[0] == pytest.approx(9 / np.sqrt(3))
    assert segment_scores(z, one_chromosome, max_length=1)[0] == pytest.approx(3)
    # Runs stop at chromosome ends.
    two_chromosomes = np.array(["1", "1", "1", "2", "2", "2"])
    assert segment_scores(z, two_chromosomes)[0] == pytest.approx(6 / np.sqrt(2))
    # Columns are scored separately, whatever the sign.
    np.testing.assert_allclose(
        segment_scores(np.column_stack([z, -2 * z]), one_chromosome),
        [9 / np.sqrt(3), 18 / np.sqrt(3)],
    )


def test_sample_features_separate_noise_from_copy_number_changes():
    rng = np.random.default_rng(5)
    chrom = np.repeat(["1", "2", "3", "4"], 500)
    flat = rng.normal(0, 0.2, len(chrom))
    shifted = flat.copy()
    shifted[100:400] += 1.0
    features = sample_features(np.column_stack([flat, shifted]), chrom)
    assert features.columns.tolist() == list(FEATURES)
    # Differences between neighbours ignore the shift, except at its two ends.
    assert features["noise"].to_numpy() == pytest.approx([0.2, 0.2], rel=0.1)
    assert features.loc[1, "segment_score"] > 5 * features.loc[0, "segment_score"]
    assert abs(features.loc[0, "autocorrelation"]) < 0.1
    assert features.loc[1, "autocorrelation"] > 0.5


def test_noise_without_neighbouring_targets():
    rng = np.random.default_rng(6)
    ratio = rng.normal(0, 0.3, (400, 1))
    chrom = np.array([f"c{i}" for i in range(400)])
    features = sample_features(ratio, chrom)
    assert features.loc[0, "noise"] == pytest.approx(0.3, rel=0.15)
    assert features.loc[0, "autocorrelation"] == 0


def _feature_table(n: int = 30, seed: int = 7) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "noise": rng.normal(0.15, 0.01, n),
            "segment_score": rng.normal(5, 0.4, n),
            "autocorrelation": rng.normal(0, 0.03, n),
        }
    )


def test_anomaly_scores_flag_worse_samples_only():
    features = _feature_table()
    features.loc[0, "noise"] = 0.6
    features.loc[1, "segment_score"] = 60
    features.loc[2, "noise"] = 0.03
    scores = anomaly_scores(features)
    assert ((scores > 0) & (scores < 1)).all()
    assert scores[0] > 0.5
    assert scores[1] > 0.5
    assert scores[2] <= 0.5
    np.testing.assert_array_equal(scores, anomaly_scores(features))
    # Without the clipping, being much cleaner than the others looks anomalous.
    assert anomaly_scores(features, clip_quantile=0)[2] > 0.5


def _cnv_run(seed: int = 11) -> tuple[pd.DataFrame, pd.DataFrame]:
    """24 samples: S00 has a gain, S01 a deletion, S02 three times the noise."""
    targets = simulate_targets({"chr1": 300, "chr2": 300, "chr3": 300, "chrX": 40})
    cnvs = [Cnv(0, "chr1", 50, 60, GAIN), Cnv(1, "chr2", 100, 30, -1.0)]
    depth = simulate_depth(targets, 24, cnvs=cnvs, noise_by_sample={2: 0.45}, seed=seed)
    return depth, targets


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_select_pon_leaves_out_cnv_carriers_and_noisy_samples(seed):
    depth, targets = _cnv_run()
    result = select_pon(depth, targets, PonConfig(seed=seed))
    samples = result.samples
    assert samples.columns.tolist() == [*FEATURES, "anomaly_score", "in_pon", "x_log2", "x_group"]
    assert samples.index.name == "sample"
    assert not samples.loc[["S00", "S01", "S02"], "in_pon"].any()
    # The forest also leaves out a few normal samples at the edge of the run's
    # spread (scores just above 0.5), which costs little: docs/design.md, section 7.
    assert samples["in_pon"].sum() >= 16
    assert result.members == samples.index[samples["in_pon"]].tolist()
    assert 1 <= result.passes <= PonConfig().max_iterations


def test_select_pon_is_reproducible():
    depth, targets = _cnv_run()
    first, second = select_pon(depth, targets), select_pon(depth, targets)
    pd.testing.assert_frame_equal(first.samples, second.samples)
    pd.testing.assert_frame_equal(first.log2_ratio, second.log2_ratio)


def test_log2_ratios_against_the_pon():
    depth, targets = _cnv_run()
    ratio = select_pon(depth, targets).log2_ratio
    assert ratio.shape == depth.shape
    assert ratio.columns.equals(depth.columns)
    chr1 = np.flatnonzero((targets["chrom"] == "chr1").to_numpy())
    gained = chr1[50:110]
    assert ratio.iloc[gained, 0].mean() == pytest.approx(GAIN, abs=0.05)
    assert ratio.iloc[np.setdiff1d(chr1, gained), 0].mean() == pytest.approx(0, abs=0.03)
    # A PoN member is not compared with itself: its ratios keep their noise.
    assert ratio["S05"].std() == pytest.approx(0.15 * np.sqrt(1 + np.pi / (2 * 20)), rel=0.1)


def test_select_pon_keeps_at_least_half_of_the_run(caplog):
    targets = simulate_targets({"chr1": 200, "chr2": 200})
    cnvs = [Cnv(j, "chr1", 25 * j, 20, -1.0) for j in range(6)]
    depth = simulate_depth(targets, 8, cnvs=cnvs, seed=12)
    with caplog.at_level(logging.WARNING, logger="ifcnv"):
        result = select_pon(depth, targets, PonConfig(threshold=0.01))
    assert "Only 8 samples" in caplog.text
    assert minimum_pon_size(8) == 4
    lowest = result.samples["anomaly_score"].nsmallest(4).index
    assert sorted(result.members) == sorted(lowest)


def test_select_pon_needs_three_samples_and_autosomal_targets():
    targets = simulate_targets({"chr1": 50, "chrX": 50})
    with pytest.raises(InputError, match="at least 3 samples"):
        select_pon(simulate_depth(targets, 2), targets)
    x_only = simulate_targets({"chrX": 50})
    with pytest.raises(InputError, match="autosomal"):
        select_pon(simulate_depth(x_only, 5), x_only)


def test_x_dosage_groups_and_sex_chromosome_ratios():
    targets = simulate_targets({"chr1": 200, "chr2": 200, "chrX": 60, "chrY": 10})
    depth = simulate_depth(targets, 12, x_copies=[2] * 6 + [1] * 6, seed=13)
    groups = x_dosage_groups(depth, targets)
    assert groups["x_group"].tolist() == ["high"] * 6 + ["low"] * 6
    gap = groups["x_log2"].iloc[:6].mean() - groups["x_log2"].iloc[6:].mean()
    assert gap == pytest.approx(1, abs=0.1)

    result = select_pon(depth, targets)
    assert result.samples["x_group"].tolist() == groups["x_group"].tolist()
    on_x = (targets["chrom"] == "chrX").to_numpy()
    # Each sample is compared with samples of the same X dosage.
    assert np.abs(np.median(result.log2_ratio.to_numpy()[on_x], axis=0)).max() < 0.1


def test_x_dosage_groups_without_a_gap_or_without_x():
    targets = simulate_targets({"chr1": 100, "chrX": 30})
    assert (x_dosage_groups(simulate_depth(targets, 10), targets)["x_group"] == "all").all()
    autosomes = simulate_targets({"chr1": 100})
    groups = x_dosage_groups(simulate_depth(autosomes, 4), autosomes)
    assert groups["x_log2"].isna().all()
    assert (groups["x_group"] == "all").all()


def test_a_sample_alone_in_its_x_group_gets_no_x_ratio(caplog):
    targets = simulate_targets({"chr1": 200, "chrX": 60})
    depth = simulate_depth(targets, 7, x_copies=[2] * 6 + [1], seed=14)
    with caplog.at_level(logging.WARNING, logger="ifcnv"):
        ratio = select_pon(depth, targets).log2_ratio.to_numpy()
    on_x = (targets["chrom"] == "chrX").to_numpy()
    assert np.isnan(ratio[on_x, 6]).all()
    assert not np.isnan(ratio[~on_x]).any()
    assert not np.isnan(ratio[:, :6]).any()
    assert "X and Y ratios not computed for S06" in caplog.text


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("threshold", 0),
        ("threshold", 1),
        ("n_trees", 0),
        ("clip_quantile", 1),
        ("max_iterations", 0),
        ("max_segment_length", 0),
    ],
)
def test_pon_config_rejects_invalid_values(field, value):
    with pytest.raises(InputError):
        PonConfig(**{field: value})
