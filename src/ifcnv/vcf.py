"""VCF 4.4 files of the calls, one per sample.

Each call is a symbolic ``<DEL>`` or ``<DUP>`` allele with ``SVCLAIM=D``: a
claim on abundance (read depth), not on the adjacency of breakends. ``POS`` is
the base before the first target of the call and ``END`` the last base of its
last target (``END = POS + SVLEN``). Breakpoints lie somewhere between targets,
hence ``IMPRECISE`` and the intervals ``CIPOS`` and ``CIEND``, which reach the
neighbouring targets. The copy number is in ``FORMAT/CN``, with its 95 %
confidence interval in ``CICN``; the germline profile adds ``CNQ``, the phred
probability that the integer copy number is wrong. There is no ``GT``: a
depth-based call does not tell which haplotype is changed. Flags that put a
call in doubt are its filters. Reference: the VCF 4.4 specification
(https://samtools.github.io/hts-specs/VCFv4.4.pdf), sections 1.4 and 5.
"""

from __future__ import annotations

import datetime
import math
from collections.abc import Callable, Mapping
from pathlib import Path

import numpy as np
import pandas as pd

from ifcnv import __version__
from ifcnv.call import FILTER_FLAGS
from ifcnv.targets import chrom_sort_key

#: Highest QUAL and CNQ written.
MAX_PHRED = 999.0

_FILTER_DESCRIPTIONS = {
    "noisy": "Noise factor of the sample above the limit",
    "hypervariable": "Most targets of the call are hypervariable",
    "recurrent": "Calls of the same type overlap this one in several samples",
    "baseline": "The baseline of the sample covers less than the minimal share of its targets",
    "unstable": "The baseline of the sample did not converge",
    "uncentred": "No baseline: the level is tested against the centre of the normalisation",
}


def phred(probability: float) -> float:
    """-10 log10(probability), capped at ``MAX_PHRED``."""
    if not probability > 0:
        return MAX_PHRED
    return min(MAX_PHRED, -10 * math.log10(probability))


def _number(value: float, digits: int = 3) -> str:
    if not math.isfinite(value):
        return "."
    return f"{value:.{digits}f}".rstrip("0").rstrip(".") if digits else str(round(value))


def header(
    sample: str,
    contigs: Mapping[str, int | None],
    profile: str,
    reference: str | None = None,
) -> list[str]:
    """Meta-information lines and the column header of a sample's VCF."""
    lines = [
        "##fileformat=VCFv4.4",
        f"##fileDate={datetime.date.today():%Y%m%d}",
        f"##source=ifCNV {__version__}",
    ]
    if reference:
        lines.append(f"##reference={reference}")
    for contig, length in contigs.items():
        size = "" if length is None else f",length={length}"
        lines.append(f"##contig=<ID={contig}{size}>")
    lines += [
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=DUP,Description="Duplication">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the longest '
        'variant described in this record">',
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of structural variant">',
        '##INFO=<ID=SVCLAIM,Number=A,Type=String,Description="Claim made by the structural '
        "variant call. Valid values are D, J, DJ for abundance, adjacency and both "
        'respectively">',
        '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">',
        '##INFO=<ID=CIPOS,Number=.,Type=Integer,Description="Confidence interval around POS '
        'for symbolic structural variants">',
        '##INFO=<ID=CIEND,Number=.,Type=Integer,Description="Confidence interval around END '
        'for symbolic structural variants">',
        '##INFO=<ID=LOG2,Number=1,Type=Float,Description="log2 ratio against the baseline '
        'of the sample">',
        '##INFO=<ID=SE,Number=1,Type=Float,Description="Standard error of LOG2">',
        '##INFO=<ID=TARGETS,Number=1,Type=Integer,Description="Number of targets">',
        '##INFO=<ID=GENES,Number=.,Type=String,Description="Genes (regions of the target names)">',
        '##INFO=<ID=ARM,Number=.,Type=String,Description="Chromosome arms of the call">',
        '##INFO=<ID=EXONS,Number=.,Type=String,Description="First and last exons, per gene">',
        '##INFO=<ID=SOURCE,Number=1,Type=String,Description="Test that made the call: gene '
        "(level of whole genes), segment (level of pieces of genes, between breakpoints), "
        'arm (level of a chromosome arm) or target (single target)">',
        '##INFO=<ID=CLASS,Number=1,Type=String,Description="Copy-number class">',
        '##INFO=<ID=FLAGS,Number=.,Type=String,Description="Flags of the call">',
    ]
    for flag in FILTER_FLAGS:
        lines.append(f'##FILTER=<ID={flag},Description="{_FILTER_DESCRIPTIONS[flag]}">')
    lines += [
        '##FORMAT=<ID=CN,Number=1,Type=Float,Description="Copy number">',
        '##FORMAT=<ID=CICN,Number=2,Type=Float,Description="Confidence interval around copy '
        'number">',
    ]
    if profile == "germline":
        lines.append(
            '##FORMAT=<ID=CNQ,Number=1,Type=Float,Description="Copy number genotype quality">'
        )
    lines.append(
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample])
    )
    return lines


def records(
    calls: pd.DataFrame,
    targets: pd.DataFrame,
    profile: str,
    contigs: Mapping[str, int | None] | None = None,
    reference_base: Callable[[str, int], str] | None = None,
) -> list[str]:
    """Data lines of the calls of one sample, in genomic order."""
    contigs = contigs or {}
    lines = []
    by_chrom = {
        chrom: (group["start"].to_numpy(), group["end"].to_numpy())
        for chrom, group in targets.groupby("chrom", sort=False)
    }
    ordered = calls.assign(_key=[chrom_sort_key(c) for c in calls["chrom"]]).sort_values(
        ["_key", "start", "end"], kind="stable"
    )
    for call in ordered.to_dict("records"):
        chrom, start, end = str(call["chrom"]), int(call["start"]), int(call["end"])
        starts, ends = by_chrom[chrom]
        before = np.flatnonzero(ends <= start)
        after = np.flatnonzero(starts >= end)
        # The breakpoints lie between the call's outer targets and their
        # neighbours (or the end of the chromosome).
        lower = start - (int(ends[before[-1]]) if len(before) else 0)
        if len(after):
            upper: int | None = int(starts[after[0]]) - end
        else:
            length = contigs.get(chrom)
            upper = None if length is None else int(length) - end
        position = start
        ref = "N" if reference_base is None or position < 1 else reference_base(chrom, position)
        flags = [flag for flag in str(call["flags"] or "").split(",") if flag]
        filters = [flag for flag in flags if flag in FILTER_FLAGS]
        info = [
            f"END={end}",
            f"SVLEN={end - start}",
            "SVCLAIM=D",
            "IMPRECISE",
            f"CIPOS={-lower},0",
            # Without CIEND, a reader would take CIPOS for it: write it, with a
            # missing upper bound when the length of the contig is unknown.
            f"CIEND=0,{'.' if upper is None else upper}",
        ]
        info += [
            f"LOG2={_number(call['log2_ratio'], 4)}",
            f"SE={_number(call['se'], 4)}",
            f"TARGETS={int(call['targets'])}",
        ]
        for key, column in (("GENES", "genes"), ("ARM", "arm"), ("EXONS", "exons")):
            value = call.get(column)
            if isinstance(value, str) and value:
                info.append(f"{key}={value}")
        info += [f"SOURCE={call['source']}", f"CLASS={call['class']}"]
        if flags:
            info.append(f"FLAGS={','.join(flags)}")
        keys = ["CN", "CICN"]
        values = [
            _number(call["copy_number"], 2),
            f"{_number(call['copy_number_low'], 2)},{_number(call['copy_number_high'], 2)}",
        ]
        if profile == "germline":
            keys.append("CNQ")
            values.append(_number(phred(1 - float(call["cn_probability"])), 1))
        lines.append(
            "\t".join(
                [
                    chrom,
                    str(position),
                    ".",
                    ref,
                    f"<{call['type']}>",
                    _number(phred(float(call["p_adjusted"])), 1),
                    ";".join(filters) if filters else "PASS",
                    ";".join(info),
                    ":".join(keys),
                    ":".join(values),
                ]
            )
        )
    return lines


def write_vcf(
    calls: pd.DataFrame,
    sample: str,
    targets: pd.DataFrame,
    path: str | Path,
    *,
    profile: str,
    contigs: Mapping[str, int | None],
    reference: str | None = None,
    reference_base: Callable[[str, int], str] | None = None,
) -> None:
    """Write the VCF file of one sample (its calls may be none)."""
    own = calls[calls["sample"] == sample]
    lines = header(sample, contigs, profile, reference)
    lines += records(own, targets, profile, contigs, reference_base)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
