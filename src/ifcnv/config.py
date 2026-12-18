"""Parameters of each ifCNV stage.

Each stage takes one frozen dataclass. The command-line interface builds them
from its options and the provenance file records them, so that every output can
be traced back to the parameters that produced it. Defaults are justified in
``docs/design.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from ifcnv.errors import InputError

AssignMode = Literal["overlap", "best"]
SampleNameSource = Literal["file", "rg"]


@dataclass(frozen=True)
class TargetConfig:
    """How target names map to regions (genes, exons...).

    The region of a target is field ``region_field`` of its name split on
    ``region_sep``: with the defaults, ``BRCA2_E2_amp1`` belongs to ``BRCA2``.
    A name with too few fields is its own region. Regions are compared exactly,
    never as prefixes.
    """

    region_sep: str = "_"
    region_field: int = 0

    def __post_init__(self) -> None:
        if not self.region_sep:
            raise InputError("the region separator must not be empty")


@dataclass(frozen=True)
class CountConfig:
    """How fragments are counted in BAM/CRAM files.

    Attributes:
        min_mapq: Alignments with a lower mapping quality are ignored. Use 0 to
            count every alignment, as bedtools multicov does by default.
        include_duplicates: Also count alignments flagged as duplicates
            (SAM flag 0x400); needed for amplicon libraries whose duplicates
            were marked.
        assign: ``"overlap"`` counts a fragment in every target it overlaps;
            ``"best"`` counts it once, in the target it overlaps most.
        window_gap: Targets less than this many bases apart are read in one
            pass; a fragment whose mates fall in two passes is seen twice.
        sample_names: Name each sample after its file (``"file"``) or after the
            ``SM`` field of its read groups (``"rg"``).
    """

    min_mapq: int = 20
    include_duplicates: bool = False
    assign: AssignMode = "overlap"
    window_gap: int = 1000
    sample_names: SampleNameSource = "file"

    def __post_init__(self) -> None:
        if self.min_mapq < 0:
            raise InputError(f"min_mapq must be >= 0, got {self.min_mapq}")
        if self.assign not in ("overlap", "best"):
            raise InputError(f"assign must be 'overlap' or 'best', got {self.assign!r}")
        if self.window_gap < 0:
            raise InputError(f"window_gap must be >= 0, got {self.window_gap}")
        if self.sample_names not in ("file", "rg"):
            raise InputError(f"sample_names must be 'file' or 'rg', got {self.sample_names!r}")
