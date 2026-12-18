"""Fragment counts per target, read from BAM or CRAM files with pysam (HTSlib).

A fragment is counted once per target, however many of its reads overlap the
target: the two mates of a pair come from one DNA molecule, so counting both
would count that molecule twice. Reads are grouped into fragments by name.
"""

from __future__ import annotations

import logging
import multiprocessing
from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ifcnv.config import CountConfig, SampleNameSource
from ifcnv.counts import RunCounts
from ifcnv.errors import InputError
from ifcnv.targets import chrom_sort_key, missing_contigs_message, validate_targets

log = logging.getLogger(__name__)

ALIGNMENT_SUFFIXES = (".bam", ".cram")

# SAM flag bits (SAM format specification, section 1.4).
FLAG_UNMAPPED = 0x4
FLAG_SECONDARY = 0x100
FLAG_QC_FAIL = 0x200
FLAG_DUPLICATE = 0x400
FLAG_SUPPLEMENTARY = 0x800

#: Columns of the per-sample read statistics, in the order they are written.
STATISTICS = (
    "reads",
    "unmapped",
    "secondary",
    "supplementary",
    "qc_fail",
    "duplicate",
    "low_mapq",
    "used_reads",
    "fragments",
)

# One pass over the alignments: chromosome, start, end, then the targets it
# covers (row positions, starts and ends, sorted by start) and the length of the
# longest of them.
Window = tuple[str, int, int, list[int], list[int], list[int], int]


def find_alignment_files(paths: Iterable[str | Path]) -> list[Path]:
    """Expand directories into the BAM and CRAM files they hold (not recursively)."""
    files: list[Path] = []
    for path in map(Path, paths):
        if path.is_dir():
            found = sorted(
                p for p in path.iterdir() if p.is_file() and p.suffix.lower() in ALIGNMENT_SUFFIXES
            )
            if not found:
                log.warning("No BAM or CRAM file in %s", path)
            files.extend(found)
        elif path.is_file():
            if path.suffix.lower() not in ALIGNMENT_SUFFIXES:
                raise InputError(f"{path} is not a .bam or .cram file")
            files.append(path)
        else:
            raise InputError(f"{path}: no such file or directory")
    unique: list[Path] = []
    seen: set[Path] = set()
    for path in files:
        if path.resolve() not in seen:
            seen.add(path.resolve())
            unique.append(path)
    if not unique:
        raise InputError("no BAM or CRAM file to count")
    return unique


def make_windows(targets: pd.DataFrame, gap: int) -> list[Window]:
    """Group targets less than ``gap`` bases apart into windows read in one pass."""
    chroms = targets["chrom"].tolist()
    starts = targets["start"].tolist()
    ends = targets["end"].tolist()
    order = sorted(range(len(chroms)), key=lambda i: (chroms[i], starts[i], ends[i]))
    windows: list[Window] = []
    members: list[int] = []
    window_end = -1
    for row in order:
        if members and (chroms[row] != chroms[members[0]] or starts[row] > window_end + gap):
            windows.append(_window(members, chroms, starts, ends))
            members = []
        if not members:
            window_end = ends[row]
        members.append(row)
        window_end = max(window_end, ends[row])
    windows.append(_window(members, chroms, starts, ends))
    return windows


def _window(members: list[int], chroms: list[str], starts: list[int], ends: list[int]) -> Window:
    target_starts = [starts[row] for row in members]
    target_ends = [ends[row] for row in members]
    longest = max(e - s for s, e in zip(target_starts, target_ends, strict=True))
    return (
        chroms[members[0]],
        min(target_starts),
        max(target_ends),
        list(members),
        target_starts,
        target_ends,
        longest,
    )


def sample_name_from_file(path: Path) -> str:
    """File name without its .bam or .cram extension."""
    if path.suffix.lower() in ALIGNMENT_SUFFIXES:
        return path.name[: -len(path.suffix)]
    return path.name


def _sample_name_from_read_groups(header: dict[str, Any], path: Path) -> str:
    samples = {group.get("SM") for group in header.get("RG", [])} - {None}
    if len(samples) != 1:
        found = ", ".join(sorted(samples)) or "none"
        raise InputError(
            f"{path}: expected one sample name (SM) in the read groups, found {found}; "
            "name samples after their files instead (--sample-names file)"
        )
    return samples.pop()


def _inspect(
    path: Path, contigs: Sequence[str], reference: Path | None, source: SampleNameSource
) -> str:
    """Check that a file can be counted and return its sample name."""
    import pysam

    if path.suffix.lower() == ".cram" and reference is None:
        raise InputError(f"{path}: reading CRAM files needs the reference genome (--reference)")
    try:
        alignments = pysam.AlignmentFile(
            str(path), reference_filename=None if reference is None else str(reference)
        )
    except (OSError, ValueError) as exc:
        raise InputError(f"cannot open {path}: {exc}") from None
    with alignments:
        if not alignments.has_index():
            raise InputError(f"{path} has no index: create it with 'samtools index {path}'")
        available = set(alignments.references)
        missing = [contig for contig in contigs if contig not in available]
        if missing:
            raise InputError(missing_contigs_message(missing, available, str(path)))
        if source == "rg":
            return _sample_name_from_read_groups(alignments.header.to_dict(), path)
    return sample_name_from_file(path)


def _best_target(overlaps: dict[int, int]) -> int:
    """Target with the largest overlap; the leftmost one on ties."""
    return max(overlaps, key=lambda target: (overlaps[target], -target))


def count_file(
    path: str,
    reference: str | None,
    windows: Sequence[Window],
    n_targets: int,
    config: CountConfig,
) -> tuple[np.ndarray, dict[str, int]]:
    """Count the fragments of one file in each target.

    Returns:
        The counts, in target-table row order, and the read statistics: reads
        seen in the windows; among them, reads left out as unmapped, secondary,
        supplementary, QC-failed (each read is assigned the first of these
        reasons), primary reads flagged as duplicates (left out unless
        ``config.include_duplicates``), reads under ``config.min_mapq``; reads
        that overlap a target; and fragments counted.
    """
    import pysam

    counts = np.zeros(n_targets, dtype=np.int64)
    reads = unmapped = secondary = supplementary = qc_fail = 0
    duplicate = low_mapq = used_reads = fragments = 0
    keep_duplicates = config.include_duplicates
    min_mapq = config.min_mapq
    best = config.assign == "best"

    with pysam.AlignmentFile(path, reference_filename=reference) as alignments:
        for chrom, start, end, rows, target_starts, target_ends, longest in windows:
            hits: dict[str, dict[int, int]] = {}
            for read in alignments.fetch(chrom, start, end):
                reads += 1
                flag = read.flag
                if flag & FLAG_UNMAPPED:
                    unmapped += 1
                    continue
                if flag & FLAG_SECONDARY:
                    secondary += 1
                    continue
                if flag & FLAG_SUPPLEMENTARY:
                    supplementary += 1
                    continue
                if flag & FLAG_QC_FAIL:
                    qc_fail += 1
                    continue
                if flag & FLAG_DUPLICATE:
                    duplicate += 1
                    if not keep_duplicates:
                        continue
                if read.mapping_quality < min_mapq:
                    low_mapq += 1
                    continue
                read_start = read.reference_start
                read_end = read.reference_end
                if read_end is None:
                    continue
                # Targets that can overlap the read start after read_start - longest
                # and before read_end.
                first = bisect_right(target_starts, read_start - longest)
                last = bisect_left(target_starts, read_end)
                overlaps = None
                for k in range(first, last):
                    overlap = min(read_end, target_ends[k]) - max(read_start, target_starts[k])
                    if overlap > 0:
                        if overlaps is None:
                            overlaps = hits.setdefault(read.query_name, {})
                        overlaps[k] = overlaps.get(k, 0) + overlap
                if overlaps is not None:
                    used_reads += 1
            fragments += len(hits)
            for overlaps in hits.values():
                if best:
                    counts[rows[_best_target(overlaps)]] += 1
                else:
                    for k in overlaps:
                        counts[rows[k]] += 1

    statistics = (
        reads,
        unmapped,
        secondary,
        supplementary,
        qc_fail,
        duplicate,
        low_mapq,
        used_reads,
        fragments,
    )
    return counts, dict(zip(STATISTICS, statistics, strict=True))


def count_alignments(
    files: Sequence[str | Path],
    targets: pd.DataFrame,
    config: CountConfig | None = None,
    *,
    reference: str | Path | None = None,
    processes: int = 1,
) -> tuple[RunCounts, pd.DataFrame]:
    """Count fragments per target in BAM or CRAM files, one sample per file.

    Every file is checked (index, contig names, sample name) before any is
    counted, so that an error in the last file does not come after hours of work.

    Args:
        files: Indexed BAM or CRAM files.
        targets: Target table.
        config: Counting parameters.
        reference: Reference genome (FASTA), needed for CRAM files.
        processes: Number of files counted in parallel.

    Returns:
        The counts, and one row of read statistics per sample (see
        :func:`count_file`) with the fraction of primary reads flagged as
        duplicates.
    """
    config = config or CountConfig()
    validate_targets(targets)
    paths = [Path(f) for f in files]
    if not paths:
        raise InputError("no BAM or CRAM file to count")
    if processes < 1:
        raise InputError(f"processes must be >= 1, got {processes}")
    reference_path = None if reference is None else Path(reference)
    contigs = sorted(set(targets["chrom"]), key=chrom_sort_key)
    names = [_inspect(path, contigs, reference_path, config.sample_names) for path in paths]
    duplicated = sorted({name for name in names if names.count(name) > 1})
    if duplicated:
        raise InputError(f"several files have the sample name {', '.join(duplicated[:5])}")

    windows = make_windows(targets, config.window_gap)
    log.info(
        "Counting fragments in %d targets for %d samples (%d processes)",
        len(targets),
        len(paths),
        min(processes, len(paths)),
    )
    jobs = [
        (str(path), None if reference_path is None else str(reference_path), windows, len(targets))
        for path in paths
    ]
    results: dict[int, tuple[np.ndarray, dict[str, int]]] = {}
    if processes > 1 and len(jobs) > 1:
        # "spawn" rather than "fork": forking a process that already runs threads
        # (BLAS, HTSlib) can deadlock the child.
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(min(processes, len(jobs)), mp_context=context) as pool:
            futures = {pool.submit(count_file, *job, config): i for i, job in enumerate(jobs)}
            for done, future in enumerate(as_completed(futures), start=1):
                i = futures[future]
                results[i] = future.result()
                log.info("Counted %s (%d/%d)", names[i], done, len(jobs))
    else:
        for i, job in enumerate(jobs):
            results[i] = count_file(*job, config)
            log.info("Counted %s (%d/%d)", names[i], i + 1, len(jobs))

    ordered = [results[i] for i in range(len(jobs))]
    counts = pd.DataFrame(
        np.column_stack([result[0] for result in ordered]), index=targets.index, columns=names
    )
    statistics = pd.DataFrame(
        [result[1] for result in ordered], index=pd.Index(names, name="sample")
    )
    statistics.insert(0, "file", [str(path) for path in paths])
    primary = statistics["reads"] - statistics[
        ["unmapped", "secondary", "supplementary", "qc_fail"]
    ].sum(axis=1)
    statistics["duplicate_fraction"] = (
        statistics["duplicate"] / primary.where(primary > 0)
    ).fillna(0.0)
    _warn_about(statistics, config)
    return RunCounts(targets, counts), statistics


def _warn_about(statistics: pd.DataFrame, config: CountConfig) -> None:
    if not config.include_duplicates:
        flagged = statistics.index[statistics["duplicate_fraction"] > 0.5].tolist()
        if flagged:
            log.warning(
                "More than half of the reads are flagged as duplicates in %d sample(s) (%s). "
                "Amplicon reads share their start positions, so duplicate marking flags most "
                "of them: for amplicon libraries, use --include-duplicates.",
                len(flagged),
                ", ".join(flagged[:5]),
            )
    empty = statistics.index[statistics["fragments"] == 0].tolist()
    if empty:
        log.warning("No fragment counted in %s", ", ".join(empty[:5]))
