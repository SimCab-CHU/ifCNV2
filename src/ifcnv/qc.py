"""Quality control: which targets and samples enter the analysis.

Every target and sample keeps a status, ``pass`` or the reason it was left out,
so that the report can show what was not analysed and why.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd

from ifcnv.config import QCConfig
from ifcnv.counts import RunCounts
from ifcnv.errors import InputError

log = logging.getLogger(__name__)

PASS = "pass"
EXCLUDED_BY_NAME = "excluded_by_name"
LOW_DEPTH = "low_depth"
LOW_COUNT = "low_count"


@dataclass(frozen=True)
class QCResult:
    """Status of every target and sample, with the statistic behind it.

    Attributes:
        targets: Indexed like the target table: coordinates, name, region,
            ``median_count`` (over the samples that pass) and ``status``.
        samples: Indexed by sample name: ``median_count`` (over the targets not
            excluded by name), ``total_count`` and ``status``.
    """

    targets: pd.DataFrame
    samples: pd.DataFrame

    @property
    def kept_targets(self) -> pd.Index:
        return self.targets.index[self.targets["status"] == PASS]

    @property
    def kept_samples(self) -> list[str]:
        return self.samples.index[self.samples["status"] == PASS].tolist()


def _matches(pattern: str | None, names: pd.Index | pd.Series) -> np.ndarray:
    if pattern is None:
        return np.zeros(len(names), dtype=bool)
    regex = re.compile(pattern)
    return np.array([regex.search(str(name)) is not None for name in names], dtype=bool)


def run_qc(run: RunCounts, config: QCConfig | None = None) -> QCResult:
    """Flag the targets and samples that cannot be analysed.

    In order: names matching the exclusion patterns; samples whose median count
    is below ``min_sample_median``; then targets whose median count over the
    remaining samples is below ``min_target_median``, so that a failed sample
    does not make good targets fail.
    """
    config = config or QCConfig()
    counts = run.counts
    sample_status = pd.Series(PASS, index=counts.columns, dtype=object)
    target_status = pd.Series(PASS, index=counts.index, dtype=object)
    sample_status[_matches(config.exclude_samples, counts.columns)] = EXCLUDED_BY_NAME
    target_status[_matches(config.exclude_targets, run.targets["name"])] = EXCLUDED_BY_NAME

    named_targets = (target_status == PASS).to_numpy()
    if not named_targets.any():
        raise InputError("every target matches --exclude-targets")
    sample_median = counts.loc[named_targets].median(axis=0)
    sample_status[(sample_status == PASS) & (sample_median < config.min_sample_median)] = LOW_DEPTH
    kept_samples = (sample_status == PASS).to_numpy()
    if not kept_samples.any():
        raise InputError(
            f"no sample passes quality control (median count >= {config.min_sample_median:g}, "
            "name not excluded)"
        )

    target_median = counts.loc[:, kept_samples].median(axis=1)
    target_status[(target_status == PASS) & (target_median < config.min_target_median)] = LOW_COUNT
    if not (target_status == PASS).any():
        raise InputError(
            f"no target passes quality control (median count >= {config.min_target_median:g})"
        )

    targets = run.targets[["chrom", "start", "end", "name", "region"]].assign(
        median_count=target_median, status=target_status
    )
    samples = pd.DataFrame(
        {
            "median_count": sample_median,
            "total_count": counts.sum(axis=0),
            "status": sample_status,
        }
    )
    samples.index.name = "sample"
    result = QCResult(targets, samples)
    log.info(
        "Quality control kept %d of %d samples and %d of %d targets",
        len(result.kept_samples),
        len(samples),
        len(result.kept_targets),
        len(targets),
    )
    for kind, table in (("samples", samples), ("targets", targets)):
        for reason, number in table["status"].value_counts().items():
            if reason != PASS:
                log.info("  %d %s left out: %s", number, kind, reason)
    return result
