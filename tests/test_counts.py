from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import pytest

from ifcnv.counts import RunCounts, read_counts, write_counts
from ifcnv.errors import InputError
from ifcnv.targets import make_targets


@pytest.fixture
def run() -> RunCounts:
    targets = make_targets(
        ["chr1", "chr1", "chr2"], [100, 300, 100], [200, 400, 200], ["A_1", "A_2", "B_1"]
    )
    counts = pd.DataFrame({"S1": [10, 20, 30], "S2": [1, 2, 3]})
    return RunCounts(targets, counts)


def test_round_trip(tmp_path, run):
    path = tmp_path / "counts.tsv"
    write_counts(run, path)
    assert path.read_text().splitlines()[0] == "chrom\tstart\tend\tname\tS1\tS2"
    again = read_counts(path)
    pd.testing.assert_frame_equal(again.counts, run.counts)
    assert again.targets[["chrom", "start", "end", "name"]].equals(
        run.targets[["chrom", "start", "end", "name"]]
    )


def test_rows_are_sorted_on_reading(tmp_path):
    path = tmp_path / "counts.tsv"
    path.write_text("chrom\tstart\tend\tname\tS1\nchr10\t0\t10\tB\t5\nchr2\t0\t10\tA\t7\n")
    run = read_counts(path)
    assert run.targets["name"].tolist() == ["A", "B"]
    assert run.counts["S1"].tolist() == [7, 5]


def test_matrix_matched_to_bed_by_coordinates(tmp_path, run, caplog):
    path = tmp_path / "counts.tsv"
    write_counts(run, path)
    bed_targets = make_targets(
        ["chr1", "chr2", "chr3"], [300, 100, 0], [400, 200, 10], ["X_2", "Y_1", "Z_1"]
    )
    with caplog.at_level(logging.WARNING):
        matched = read_counts(path, targets=bed_targets)
    assert matched.targets["name"].tolist() == ["X_2", "Y_1"]
    assert matched.counts["S1"].tolist() == [20, 30]
    assert "1 targets of the BED file" in caplog.text
    assert "1 targets of" in caplog.text


def test_legacy_matrix_matched_by_name(tmp_path):
    path = tmp_path / "readsMatrix.tsv"
    path.write_text("\tS1\tS2\nB_1\t30\t3\nA_1\t10\t1\n")
    targets = make_targets(["chr2", "chr1"], [100, 100], [200, 200], ["B_1", "A_1"])
    run = read_counts(path, targets=targets)
    assert run.targets["name"].tolist() == ["A_1", "B_1"]
    assert run.counts.to_numpy().tolist() == [[10, 1], [30, 3]]


def test_legacy_matrix_needs_unique_bed_names(tmp_path):
    path = tmp_path / "readsMatrix.tsv"
    path.write_text("V1\tS1\nA\t1\n")
    with pytest.raises(InputError, match="BED file"):
        read_counts(path)
    targets = make_targets(["chr1", "chr1"], [0, 20], [10, 30], ["A", "A"])
    with pytest.raises(InputError, match="repeats target names"):
        read_counts(path, targets=targets)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("chrom\tstart\tend\tname\tS1\tS1\nchr1\t0\t10\tA\t1\t2\n", "duplicated column"),
        ("chrom\tstart\tend\tname\tS1\nchr1\t0\t10\tA\tmany\n", "must be numbers"),
        ("chrom\tstart\tend\tname\tS1\nchr1\t0\t10\tA\t-1\n", ">= 0"),
        ("chrom\tstart\tend\tname\nchr1\t0\t10\tA\n", "no sample"),
    ],
)
def test_bad_matrices(tmp_path, text, message):
    path = tmp_path / "counts.tsv"
    path.write_text(text)
    with pytest.raises(InputError, match=message):
        read_counts(path)


def test_target_names_like_na_stay_text(tmp_path):
    path = tmp_path / "counts.tsv"
    path.write_text("chrom\tstart\tend\tname\tS1\nchr1\t0\t10\tNA\t4\n")
    assert read_counts(path).targets["name"].tolist() == ["NA"]


def test_subset_keeps_order(run):
    sub = run.subset(targets=[2, 0], samples=["S2"])
    assert sub.targets.index.tolist() == [0, 2]
    assert sub.counts.columns.tolist() == ["S2"]
    with pytest.raises(InputError, match="unknown samples"):
        run.subset(samples=["S9"])


def test_counts_must_be_aligned(run):
    with pytest.raises(InputError, match="same rows"):
        RunCounts(run.targets, run.counts.iloc[::-1])
    with pytest.raises(InputError, match="missing or infinite"):
        RunCounts(run.targets, run.counts.assign(S1=[1.0, np.nan, 2.0]))
