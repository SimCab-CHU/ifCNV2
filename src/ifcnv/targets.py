"""Target table: the intervals of a panel, in genomic order.

A target table is a :class:`pandas.DataFrame` with one row per target and the
columns ``chrom``, ``start`` and ``end`` (BED convention: 0-based start, end
excluded), ``name``, ``region`` and ``length``, plus ``gc`` once annotated by
:func:`annotate_gc`. Rows are in genomic order (see :func:`chrom_sort_key`).
The region of a target is its gene, read from its name; it is empty for a
target without a name, or named by its coordinates (``chr1:1001-2000``).
"""

from __future__ import annotations

import logging
import re
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from ifcnv._textio import open_text
from ifcnv.config import TargetConfig
from ifcnv.errors import InputError

log = logging.getLogger(__name__)

TARGET_COLUMNS = ("chrom", "start", "end", "name", "region", "length")

_SEX_CHROMOSOMES = frozenset({"X", "Y"})
_MITOCHONDRIAL = frozenset({"M", "MT"})
_BED_HEADER_PREFIXES = ("#", "track", "browser")

#: A name made of coordinates, such as ``chr1:1001-2000``: no gene.
_COORDINATE_NAME = re.compile(r"^[^\s:]+:\d[\d,]*-\d[\d,]*$")


def _strip_chr(chrom: str) -> str:
    return chrom[3:] if chrom[:3].lower() == "chr" else chrom


def chrom_sort_key(chrom: str) -> tuple[int, int, str]:
    """Sort key giving 1, 2, ..., 22, X, Y, M, then other contigs by name.

    The ``chr`` prefix is optional: ``chr10`` sorts after ``chr9``, not after
    ``chr1``.
    """
    core = _strip_chr(chrom).upper()
    if core.isascii() and core.isdecimal():
        return (0, int(core), "")
    if core in _SEX_CHROMOSOMES:
        return (1, 0 if core == "X" else 1, "")
    if core in _MITOCHONDRIAL:
        return (2, 0, "")
    return (3, 0, chrom)


def is_sex_chromosome(chrom: str) -> bool:
    """True for X and Y, with or without the ``chr`` prefix."""
    return _strip_chr(chrom).upper() in _SEX_CHROMOSOMES


def is_x_chromosome(chrom: str) -> bool:
    """True for X, with or without the ``chr`` prefix."""
    return _strip_chr(chrom).upper() == "X"


def is_mitochondrial(chrom: str) -> bool:
    """True for M and MT, with or without the ``chr`` prefix."""
    return _strip_chr(chrom).upper() in _MITOCHONDRIAL


def genomic_order(chrom: Sequence[str], start: Sequence[int], end: Sequence[int]) -> np.ndarray:
    """Return the permutation that puts intervals in genomic order."""
    keys = [chrom_sort_key(str(c)) for c in chrom]
    starts = [int(s) for s in start]
    ends = [int(e) for e in end]
    order = sorted(range(len(keys)), key=lambda i: (keys[i], starts[i], ends[i]))
    return np.asarray(order, dtype=np.intp)


def region_of(name: str, config: TargetConfig) -> str:
    """Region of a target name: one field of the name, or the whole name."""
    fields = name.split(config.region_sep)
    try:
        return fields[config.region_field]
    except IndexError:
        return name


def is_coordinate_name(name: str) -> bool:
    """True for a name made of coordinates (``chr1:1001-2000``), which names
    no gene."""
    return bool(_COORDINATE_NAME.match(name))


def exon_of(name: str, config: TargetConfig) -> str | None:
    """Exon of a target name: field ``exon_field`` of the name, or None when
    the field is not set or the name has too few fields."""
    if config.exon_field is None:
        return None
    fields = name.split(config.region_sep)
    try:
        return fields[config.exon_field]
    except IndexError:
        return None


def _missing_name(name: object) -> bool:
    if name is None:
        return True
    if isinstance(name, float) and np.isnan(name):
        return True
    return str(name).strip() in ("", ".")


def make_targets(
    chrom: Sequence[str],
    start: Sequence[int],
    end: Sequence[int],
    name: Sequence[object] | None = None,
    *,
    config: TargetConfig | None = None,
) -> pd.DataFrame:
    """Build a target table from intervals, sorted in genomic order.

    Targets without a name are named ``chrom:start-end``, with a 1-based start
    as in genome browsers. Two targets with the same interval are an error; two
    targets with the same name are allowed (BED files often repeat gene names).
    The region of a target is its gene (:func:`region_of`), empty for a target
    without a name or named by its coordinates.
    """
    config = config or TargetConfig()
    chroms = [str(c) for c in chrom]
    try:
        starts = np.asarray(start, dtype=np.int64)
        ends = np.asarray(end, dtype=np.int64)
    except (TypeError, ValueError) as exc:
        raise InputError(f"target starts and ends must be integers ({exc})") from None
    names = [None] * len(chroms) if name is None else list(name)
    if not len(chroms) == len(starts) == len(ends) == len(names):
        raise InputError("chrom, start, end and name must have the same length")
    if not chroms:
        raise InputError("no target")
    if any(not c for c in chroms):
        raise InputError("a target has an empty chromosome name")
    invalid = np.flatnonzero((starts < 0) | (ends <= starts))
    if invalid.size:
        i = invalid[0]
        raise InputError(
            f"invalid interval {chroms[i]}:{starts[i]}-{ends[i]} "
            "(BED intervals need 0 <= start < end)"
        )
    names = [
        f"{c}:{s + 1}-{e}" if _missing_name(n) else str(n).strip()
        for c, s, e, n in zip(chroms, starts, ends, names, strict=True)
    ]

    order = genomic_order(chroms, starts, ends)
    table = pd.DataFrame(
        {
            "chrom": [chroms[i] for i in order],
            "start": starts[order],
            "end": ends[order],
            "name": [names[i] for i in order],
        }
    )
    duplicated = table.duplicated(["chrom", "start", "end"])
    if duplicated.any():
        row = table[duplicated].iloc[0]
        raise InputError(f"interval {row['chrom']}:{row['start']}-{row['end']} is listed twice")
    table["region"] = ["" if is_coordinate_name(n) else region_of(n, config) for n in table["name"]]
    table["length"] = table["end"] - table["start"]
    return table


def validate_targets(targets: pd.DataFrame) -> None:
    """Check that a data frame has the columns and intervals of a target table."""
    missing = [column for column in TARGET_COLUMNS if column not in targets.columns]
    if missing:
        raise InputError(f"the target table lacks the columns {', '.join(missing)}")
    if not targets.index.is_unique:
        raise InputError("the target table index has duplicates")
    starts = targets["start"].to_numpy()
    ends = targets["end"].to_numpy()
    if ((starts < 0) | (ends <= starts)).any():
        raise InputError("the target table has invalid intervals")
    if targets.duplicated(["chrom", "start", "end"]).any():
        raise InputError("the target table lists an interval twice")


def read_bed(path: str | Path, config: TargetConfig | None = None) -> pd.DataFrame:
    """Read targets from a BED file (optionally gzipped).

    Only the first four columns are used. ``track``, ``browser`` and ``#``
    lines are skipped, and so is a first line whose start and end are not
    numbers (a column header). Columns must be separated by tabs.
    """
    path = Path(path)
    chrom: list[str] = []
    start: list[int] = []
    end: list[int] = []
    name: list[str | None] = []
    try:
        with open_text(path) as handle:
            for number, line in enumerate(handle, start=1):
                line = line.rstrip("\r\n")
                if not line.strip() or line.startswith(_BED_HEADER_PREFIXES):
                    continue
                fields = line.split("\t")
                if len(fields) < 3:
                    raise InputError(
                        f"{path}, line {number}: expected at least 3 tab-separated columns"
                    )
                try:
                    interval = int(fields[1]), int(fields[2])
                except ValueError:
                    if not chrom:
                        log.debug("%s, line %d: header skipped", path, number)
                        continue
                    raise InputError(
                        f"{path}, line {number}: start and end must be integers"
                    ) from None
                chrom.append(fields[0].strip())
                start.append(interval[0])
                end.append(interval[1])
                name.append(fields[3] if len(fields) > 3 else None)
    except OSError as exc:
        raise InputError(f"cannot read {path}: {exc.strerror or exc}") from None
    except UnicodeDecodeError:
        raise InputError(f"{path} is not a text BED file") from None
    if not chrom:
        raise InputError(f"{path} contains no target")
    try:
        return make_targets(chrom, start, end, name, config=config)
    except InputError as exc:
        raise InputError(f"{path}: {exc}") from None


def missing_contigs_message(missing: Sequence[str], available: Iterable[str], source: str) -> str:
    """Explain that some target contigs are absent from a file, with a hint."""
    available = set(available)
    shown = ", ".join(missing[:5])
    if len(missing) > 5:
        shown += f" and {len(missing) - 5} more"
    message = f"{source} has no contig named {shown}"
    swapped = [c[3:] if c.lower().startswith("chr") else f"chr{c}" for c in missing]
    if any(c in available for c in swapped):
        message += (
            " (the names differ by the 'chr' prefix: the BED file and the reference "
            "must use the same contig names)"
        )
    return message


def annotate_gc(targets: pd.DataFrame, fasta: str | Path) -> pd.DataFrame:
    """Return a copy of the target table with the GC fraction of each target.

    The fraction counts G and C among A, C, G and T; bases such as N are left
    out. A target made only of such bases gets NaN. The FASTA file needs an
    index (``.fai``); pysam creates it when it is missing and the directory is
    writable.
    """
    import pysam

    validate_targets(targets)
    try:
        reference = pysam.FastaFile(str(fasta))
    except (OSError, ValueError) as exc:
        raise InputError(f"cannot open the FASTA file {fasta}: {exc}") from None
    with reference:
        lengths = dict(zip(reference.references, reference.lengths, strict=True))
        missing = sorted(set(targets["chrom"]) - set(lengths), key=chrom_sort_key)
        if missing:
            raise InputError(missing_contigs_message(missing, lengths, str(fasta)))
        gc = np.full(len(targets), np.nan)
        rows = zip(targets["chrom"], targets["start"], targets["end"], strict=True)
        for i, (chrom, start, end) in enumerate(rows):
            if end > lengths[chrom]:
                raise InputError(
                    f"target {chrom}:{start}-{end} ends after the end of {chrom} "
                    f"({lengths[chrom]} bases) in {fasta}: is it the right genome build?"
                )
            sequence = reference.fetch(chrom, int(start), int(end)).upper()
            strong = sequence.count("G") + sequence.count("C")
            weak = sequence.count("A") + sequence.count("T")
            if strong + weak:
                gc[i] = strong / (strong + weak)
    annotated = targets.copy()
    annotated["gc"] = gc
    return annotated
