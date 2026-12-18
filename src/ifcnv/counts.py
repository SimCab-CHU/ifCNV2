"""Count matrices: one count per target and sample, with their target table.

ifCNV 2 writes matrices as tab-separated text whose first four columns are
``chrom``, ``start``, ``end`` and ``name``, followed by one column per sample,
so that they can be matched to a BED file by coordinates. Matrices written by
ifCNV 0.2 (option ``-rm``) have target names in their first column and no
coordinates; they can be read with the BED file they were made from.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from ifcnv._textio import open_text
from ifcnv.config import TargetConfig
from ifcnv.errors import InputError
from ifcnv.targets import genomic_order, make_targets, validate_targets

log = logging.getLogger(__name__)

COORDINATE_COLUMNS = ("chrom", "start", "end", "name")


@dataclass(frozen=True)
class RunCounts:
    """Counts of one sequencing run: targets in rows, samples in columns.

    Attributes:
        targets: Target table (see :mod:`ifcnv.targets`).
        counts: Finite, non-negative counts, indexed like ``targets``, with one
            column per sample.
    """

    targets: pd.DataFrame
    counts: pd.DataFrame

    def __post_init__(self) -> None:
        validate_targets(self.targets)
        if not self.counts.index.equals(self.targets.index):
            raise InputError("the counts and the target table do not have the same rows")
        columns = self.counts.columns
        if len(columns) == 0:
            raise InputError("no sample")
        if columns.has_duplicates:
            duplicated = ", ".join(map(str, columns[columns.duplicated()].unique()[:5]))
            raise InputError(f"duplicated sample names: {duplicated}")
        if not all(pd.api.types.is_numeric_dtype(dtype) for dtype in self.counts.dtypes):
            raise InputError("counts must be numbers")
        values = self.counts.to_numpy(dtype=float)
        if not np.isfinite(values).all():
            raise InputError("counts contain missing or infinite values")
        if (values < 0).any():
            raise InputError("counts must be >= 0")

    @property
    def samples(self) -> list[str]:
        """Sample names, in column order."""
        return [str(sample) for sample in self.counts.columns]

    def subset(
        self, targets: Iterable[object] | None = None, samples: Iterable[str] | None = None
    ) -> RunCounts:
        """Keep the given targets (index labels) and samples, in their current order."""
        rows = self.targets.index
        if targets is not None:
            rows = rows[rows.isin(list(targets))]
        columns = self.counts.columns
        if samples is not None:
            wanted = list(samples)
            unknown = sorted(set(wanted) - set(columns))
            if unknown:
                raise InputError(f"unknown samples: {', '.join(unknown[:5])}")
            columns = columns[columns.isin(wanted)]
        return RunCounts(self.targets.loc[rows], self.counts.loc[rows, columns])

    def with_targets(self, targets: pd.DataFrame) -> RunCounts:
        """Same counts with another table for the same targets (e.g. annotated)."""
        return RunCounts(targets, self.counts)


def write_matrix(
    targets: pd.DataFrame,
    values: pd.DataFrame,
    path: str | Path,
    *,
    float_format: str | None = None,
) -> None:
    """Write per-target values as a tab-separated matrix with coordinates first."""
    clash = sorted(set(map(str, values.columns)) & set(COORDINATE_COLUMNS))
    if clash:
        raise InputError(f"sample names clash with coordinate columns: {', '.join(clash)}")
    table = pd.concat([targets.loc[values.index, list(COORDINATE_COLUMNS)], values], axis=1)
    table.to_csv(path, sep="\t", index=False, float_format=float_format)


def write_counts(run: RunCounts, path: str | Path) -> None:
    """Write a count matrix in the ifCNV 2 format."""
    write_matrix(run.targets, run.counts, path)


def _read_header(path: Path) -> list[str]:
    with open_text(path) as handle:
        return handle.readline().rstrip("\r\n").split("\t")


def _parse_counts(frame: pd.DataFrame, path: Path) -> pd.DataFrame:
    """Convert text columns to numbers; integral columns become int64."""
    try:
        counts = frame.apply(pd.to_numeric)
    except (TypeError, ValueError) as exc:
        raise InputError(f"{path}: counts must be numbers ({exc})") from None
    values = counts.to_numpy(dtype=float)
    if np.isfinite(values).all() and (values == np.round(values)).all():
        counts = counts.astype(np.int64)
    return counts


def read_counts(
    path: str | Path,
    *,
    targets: pd.DataFrame | None = None,
    config: TargetConfig | None = None,
) -> RunCounts:
    """Read a count matrix written by ``ifcnv count`` or by ifCNV 0.2.

    Args:
        path: Tab-separated matrix, optionally gzipped.
        targets: Target table to match the matrix to. Required for ifCNV 0.2
            matrices, which are matched by target name; ifCNV 2 matrices are
            matched by coordinates. Targets found on one side only are dropped,
            with a warning.
        config: How regions are derived from target names, when ``targets`` is
            not given.
    """
    path = Path(path)
    try:
        header = _read_header(path)
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except OSError as exc:
        raise InputError(f"cannot read {path}: {exc.strerror or exc}") from None
    except (pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeDecodeError) as exc:
        raise InputError(f"{path} is not a tab-separated matrix ({exc})") from None
    duplicated = sorted({column for column in header if header.count(column) > 1})
    if duplicated:
        raise InputError(f"{path}: duplicated column names: {', '.join(duplicated[:5])}")

    if [column.strip().lower() for column in header[:4]] == list(COORDINATE_COLUMNS):
        run = _read_with_coordinates(table, path, config)
        if targets is None:
            return run
        key = ["chrom", "start", "end"]
        matrix_keys = pd.MultiIndex.from_frame(run.targets[key].astype({"chrom": object}))
        target_keys = pd.MultiIndex.from_frame(targets[key].astype({"chrom": object}))
        return _match(
            targets, run.counts, matrix_keys.get_indexer(target_keys), path, "coordinates"
        )

    if targets is None:
        raise InputError(
            f"{path} has no coordinate columns (ifCNV 0.2 format): give the BED file "
            "it was made from"
        )
    if table.shape[1] < 2:
        raise InputError(f"{path} has no sample column")
    names = pd.Index(table.iloc[:, 0])
    if names.has_duplicates:
        raise InputError(f"{path}: target names are duplicated, so it cannot be matched by name")
    if targets["name"].duplicated().any():
        raise InputError(
            "the BED file repeats target names, so it cannot be matched to a matrix "
            "without coordinates"
        )
    counts = _parse_counts(table.iloc[:, 1:], path)
    return _match(targets, counts, names.get_indexer(targets["name"]), path, "name")


def _read_with_coordinates(
    table: pd.DataFrame, path: Path, config: TargetConfig | None
) -> RunCounts:
    if table.shape[1] < 5:
        raise InputError(f"{path} has no sample column")
    coordinates = table.iloc[:, :4]
    try:
        start = coordinates.iloc[:, 1].astype(np.int64).to_numpy()
        end = coordinates.iloc[:, 2].astype(np.int64).to_numpy()
    except (TypeError, ValueError):
        raise InputError(f"{path}: start and end must be integers") from None
    chrom = coordinates.iloc[:, 0].tolist()
    order = genomic_order(chrom, start, end)
    try:
        targets = make_targets(
            [chrom[i] for i in order],
            start[order],
            end[order],
            coordinates.iloc[order, 3].tolist(),
            config=config,
        )
    except InputError as exc:
        raise InputError(f"{path}: {exc}") from None
    counts = _parse_counts(table.iloc[order, 4:].reset_index(drop=True), path)
    return RunCounts(targets, counts)


def _match(
    targets: pd.DataFrame, counts: pd.DataFrame, position: np.ndarray, path: Path, key: str
) -> RunCounts:
    """Keep the targets found in the matrix; ``position`` gives each target's row."""
    found = position >= 0
    if not found.any():
        raise InputError(f"{path} has no target in common with the BED file (matched by {key})")
    missing = int((~found).sum())
    extra = len(counts) - int(found.sum())
    if missing:
        log.warning("%d targets of the BED file are not in %s and are left out", missing, path)
    if extra:
        log.warning("%d targets of %s are not in the BED file and are left out", extra, path)
    kept = targets.loc[found].reset_index(drop=True)
    matched = counts.iloc[position[found]].reset_index(drop=True)
    return RunCounts(kept, matched)
