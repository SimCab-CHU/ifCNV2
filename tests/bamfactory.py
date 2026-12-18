"""Small BAM, CRAM, FASTA and BED files built on the fly with pysam."""

from __future__ import annotations

import random
from collections.abc import Iterable, Sequence
from pathlib import Path

import pysam

CONTIGS = (("chr1", 10_000), ("chr2", 10_000))

# Targets of the toy panel. T2 and T3 overlap (tiled amplicons).
TOY_BED = """\
track name=toy
chr1\t100\t200\tGENE1_T1
chr1\t300\t400\tGENE2_T2
chr1\t350\t450\tGENE2_T3
chr1\t5000\t5100\tGENE3_T4
chr2\t100\t200\tGENE4_T5
"""


def make_read(
    name: str,
    contig: int,
    start: int,
    length: int = 50,
    *,
    flag: int = 0,
    mapq: int = 60,
) -> pysam.AlignedSegment:
    """An alignment of ``length`` matched bases at ``start`` (0-based)."""
    read = pysam.AlignedSegment()
    read.query_name = name
    read.flag = flag
    read.reference_id = contig
    read.reference_start = start
    read.mapping_quality = mapq
    read.query_sequence = "A" * length
    read.query_qualities = pysam.qualitystring_to_array("I" * length)
    if not flag & 0x4:
        read.cigarstring = f"{length}M"
    return read


def toy_reads() -> list[pysam.AlignedSegment]:
    """Reads whose expected counts are spelled out in test_bamcount.py."""
    return [
        make_read("pairA", 0, 110, flag=0x1 | 0x2 | 0x40),
        make_read("pairA", 0, 140, flag=0x1 | 0x2 | 0x80),
        make_read("single", 0, 150),
        make_read("dup", 0, 120, flag=0x400),
        make_read("secondary", 0, 120, flag=0x100),
        make_read("supplementary", 0, 120, flag=0x800),
        make_read("qcfail", 0, 120, flag=0x200),
        make_read("lowq", 0, 130, mapq=10),
        make_read("unmapped", 0, 100, flag=0x4),
        make_read("span", 0, 370, 60),  # T2 by 30 bases, T3 by 60
        make_read("tie", 0, 345, 60),  # T2 and T3 by 55 bases each
        make_read("off", 0, 240),  # between T1 and T2
        make_read("far", 0, 5050),
        make_read("chr2", 1, 150),
    ]


def write_bam(
    path: Path,
    reads: Iterable[pysam.AlignedSegment],
    *,
    sample: str | None = "S1",
    contigs: Sequence[tuple[str, int]] = CONTIGS,
    index: bool = True,
    reference: Path | None = None,
) -> Path:
    """Write reads sorted by position, as BAM or (with ``reference``) CRAM."""
    header: dict = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": length} for name, length in contigs],
    }
    if sample is not None:
        header["RG"] = [{"ID": "rg1", "SM": sample}]
    ordered = sorted(reads, key=lambda read: (read.reference_id, read.reference_start))
    mode = "wb" if reference is None else "wc"
    extra = {} if reference is None else {"reference_filename": str(reference)}
    with pysam.AlignmentFile(str(path), mode, header=header, **extra) as handle:
        for read in ordered:
            handle.write(read)
    if index:
        pysam.index(str(path))
    return path


def write_fasta(path: Path, contigs: Sequence[tuple[str, int]] = CONTIGS, seed: int = 1) -> Path:
    rng = random.Random(seed)
    with path.open("w") as handle:
        for name, length in contigs:
            sequence = "".join(rng.choice("ACGT") for _ in range(length))
            handle.write(f">{name}\n")
            for i in range(0, length, 60):
                handle.write(sequence[i : i + 60] + "\n")
    pysam.faidx(str(path))
    return path
