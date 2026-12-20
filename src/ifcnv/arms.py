"""Chromosome arms of the human genome, and which of them a panel covers.

The p arm of a chromosome runs from its start to its centromere, the q arm
from the centromere to its end. The centromere of each chromosome is the
boundary between its two ``acen`` bands (p11 and q11) in the cytoBand table of
the UCSC Genome Browser (Raney et al. 2024), for hg19 (GRCh37) and hg38
(GRCh38); the length of a chromosome is the end of its last band.

An arm is covered by a panel when its targets span more than ``min_coverage``
of its length, as ASCETS requires before calling an arm (its breadth of
coverage, 0.5 by default; Spurr et al. 2021), and come from at least two
blocks (genes): with one block, the test of the arm would be the test of that
gene. The calls test the level of the covered arms (``ifcnv.call``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from ifcnv.errors import InputError

#: Position of the centromere (start of the q11 acen band, 0-based) and length
#: of each chromosome, from the UCSC cytoBand tables.
CHROMOSOMES: dict[str, dict[str, tuple[int, int]]] = {
    "hg19": {
        "1": (125_000_000, 249_250_621),
        "2": (93_300_000, 243_199_373),
        "3": (91_000_000, 198_022_430),
        "4": (50_400_000, 191_154_276),
        "5": (48_400_000, 180_915_260),
        "6": (61_000_000, 171_115_067),
        "7": (59_900_000, 159_138_663),
        "8": (45_600_000, 146_364_022),
        "9": (49_000_000, 141_213_431),
        "10": (40_200_000, 135_534_747),
        "11": (53_700_000, 135_006_516),
        "12": (35_800_000, 133_851_895),
        "13": (17_900_000, 115_169_878),
        "14": (17_600_000, 107_349_540),
        "15": (19_000_000, 102_531_392),
        "16": (36_600_000, 90_354_753),
        "17": (24_000_000, 81_195_210),
        "18": (17_200_000, 78_077_248),
        "19": (26_500_000, 59_128_983),
        "20": (27_500_000, 63_025_520),
        "21": (13_200_000, 48_129_895),
        "22": (14_700_000, 51_304_566),
        "X": (60_600_000, 155_270_560),
        "Y": (12_500_000, 59_373_566),
    },
    "hg38": {
        "1": (123_400_000, 248_956_422),
        "2": (93_900_000, 242_193_529),
        "3": (90_900_000, 198_295_559),
        "4": (50_000_000, 190_214_555),
        "5": (48_800_000, 181_538_259),
        "6": (59_800_000, 170_805_979),
        "7": (60_100_000, 159_345_973),
        "8": (45_200_000, 145_138_636),
        "9": (43_000_000, 138_394_717),
        "10": (39_800_000, 133_797_422),
        "11": (53_400_000, 135_086_622),
        "12": (35_500_000, 133_275_309),
        "13": (17_700_000, 114_364_328),
        "14": (17_200_000, 107_043_718),
        "15": (19_000_000, 101_991_189),
        "16": (36_800_000, 90_338_345),
        "17": (25_100_000, 83_257_441),
        "18": (18_500_000, 80_373_285),
        "19": (26_200_000, 58_617_616),
        "20": (28_100_000, 64_444_167),
        "21": (12_000_000, 46_709_983),
        "22": (15_000_000, 50_818_468),
        "X": (61_000_000, 156_040_895),
        "Y": (10_400_000, 57_227_415),
    },
}

#: Names accepted for each genome build.
GENOME_NAMES = {"hg19": "hg19", "grch37": "hg19", "hg38": "hg38", "grch38": "hg38"}

ARM_COLUMNS = (
    "arm",
    "chrom",
    "arm_start",
    "arm_end",
    "first",
    "last",
    "targets",
    "blocks",
    "coverage",
    "covered",
)


def genome_build(name: str) -> str:
    """``hg19`` or ``hg38``, from one of the names in ``GENOME_NAMES`` (any case)."""
    build = GENOME_NAMES.get(str(name).strip().lower())
    if build is None:
        raise InputError(
            f"unknown genome {name!r}: use one of {', '.join(sorted(set(GENOME_NAMES)))}"
        )
    return build


def _chromosome_key(chrom: str) -> str:
    core = chrom[3:] if chrom[:3].lower() == "chr" else chrom
    return core.upper() if core.upper() in ("X", "Y") else core


@dataclass(frozen=True)
class Arms:
    """The arms of a target table.

    Attributes:
        label: Arm of each target (``1p``, ``7q``...; empty for contigs other
            than 1-22, X and Y). A target belongs to the p arm when it starts
            before the centromere, so that each arm is a run of consecutive
            targets.
        table: One row per arm with targets, in genomic order, with the
            columns of ``ARM_COLUMNS``: ``arm_start`` and ``arm_end`` (the arm
            on the genome, 0-based, end excluded), ``first`` and ``last`` (its
            first and last targets, as rows of the target table), ``targets``,
            ``blocks`` (blocks with targets on the arm), ``coverage`` (the span
            of its targets over its length) and ``covered``.
    """

    label: np.ndarray
    table: pd.DataFrame


def target_arms(
    targets: pd.DataFrame, genome: str, blocks: np.ndarray, min_coverage: float = 0.5
) -> Arms:
    """Arm of each target, and the arms covered by the targets (module doc).

    Args:
        targets: Target table, in genomic order.
        genome: Genome build (:func:`genome_build`).
        blocks: Block of each target (``ifcnv.segment.target_blocks``).
        min_coverage: An arm is covered when its targets span more than this
            share of its length, and come from at least two blocks.
    """
    chromosomes = CHROMOSOMES[genome_build(genome)]
    chrom = targets["chrom"].astype(str).to_numpy()
    starts = targets["start"].to_numpy(dtype=np.int64)
    ends = targets["end"].to_numpy(dtype=np.int64)
    blocks = np.asarray(blocks)
    label = np.full(len(targets), "", dtype=object)
    rows = []
    for name in pd.unique(chrom):
        key = _chromosome_key(str(name))
        if key not in chromosomes:
            continue
        centromere, length = chromosomes[key]
        on = np.flatnonzero(chrom == name)
        p_arm = starts[on] < centromere
        for arm, mask, arm_start, arm_end in (
            ("p", p_arm, 0, centromere),
            ("q", ~p_arm, centromere, length),
        ):
            members = on[mask]
            label[members] = f"{key}{arm}"
            if not len(members):
                continue
            first, last = int(members[0]), int(members[-1])
            span = max(int(ends[last]) - int(starts[first]), 0)
            n_blocks = len(np.unique(blocks[members]))
            coverage = span / (arm_end - arm_start) if arm_end > arm_start else 0.0
            rows.append(
                {
                    "arm": f"{key}{arm}",
                    "chrom": str(name),
                    "arm_start": arm_start,
                    "arm_end": arm_end,
                    "first": first,
                    "last": last,
                    "targets": last - first + 1,
                    "blocks": n_blocks,
                    "coverage": coverage,
                    "covered": bool(coverage > min_coverage and n_blocks >= 2),
                }
            )
    table = pd.DataFrame(rows, columns=list(ARM_COLUMNS))
    return Arms(label=label, table=table)
