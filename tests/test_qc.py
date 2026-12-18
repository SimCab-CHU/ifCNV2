from __future__ import annotations

import pandas as pd
import pytest

from ifcnv.config import QCConfig
from ifcnv.counts import RunCounts
from ifcnv.errors import InputError
from ifcnv.qc import EXCLUDED_BY_NAME, LOW_COUNT, LOW_DEPTH, PASS, run_qc
from ifcnv.targets import make_targets


@pytest.fixture
def run() -> RunCounts:
    names = ["GENE_1", "GENE_2", "MSI_BAT25", "LOW_1"]
    targets = make_targets(["chr1"] * 4, [0, 100, 200, 300], [50, 150, 250, 350], names)
    counts = pd.DataFrame(
        {
            "S1": [100, 120, 90, 5],
            "S2": [110, 100, 95, 30],
            "S3": [90, 130, 80, 8],
            "FAILED": [2, 1, 0, 0],
            "NTC_1": [0, 0, 0, 0],
        }
    )
    return RunCounts(targets, counts)


def _status(table: pd.DataFrame) -> dict[str, str]:
    return table["status"].to_dict()


def test_statuses(run):
    result = run_qc(run, QCConfig(exclude_samples="^NTC", exclude_targets="^MSI"))
    assert _status(result.samples) == {
        "S1": PASS,
        "S2": PASS,
        "S3": PASS,
        "FAILED": LOW_DEPTH,
        "NTC_1": EXCLUDED_BY_NAME,
    }
    statuses = dict(zip(result.targets["name"], result.targets["status"], strict=True))
    assert statuses == {
        "GENE_1": PASS,
        "GENE_2": PASS,
        "MSI_BAT25": EXCLUDED_BY_NAME,
        "LOW_1": LOW_COUNT,
    }
    assert result.kept_samples == ["S1", "S2", "S3"]
    assert result.kept_targets.tolist() == [0, 1]


def test_target_medians_ignore_failed_samples(run):
    """Over all five samples, GENE_1 has median 90; over the passing ones, 100."""
    result = run_qc(run, QCConfig(exclude_samples="^NTC"))
    assert result.targets.loc[0, "median_count"] == 100


def test_patterns_search_anywhere_in_names(run):
    result = run_qc(run, QCConfig(exclude_targets="BAT"))
    assert result.targets.loc[2, "status"] == EXCLUDED_BY_NAME


def test_invalid_pattern():
    with pytest.raises(InputError, match="regular expression"):
        QCConfig(exclude_samples="(")


def test_nothing_left(run):
    with pytest.raises(InputError, match="no sample"):
        run_qc(run, QCConfig(min_sample_median=1000))
    with pytest.raises(InputError, match="no target"):
        run_qc(run, QCConfig(min_target_median=1000))
    with pytest.raises(InputError, match="every target"):
        run_qc(run, QCConfig(exclude_targets="."))
