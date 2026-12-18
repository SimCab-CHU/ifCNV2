"""Parameters of each ifCNV stage.

Each stage takes one frozen dataclass. The command-line interface builds them
from its options and the provenance file records them, so that every output can
be traced back to the parameters that produced it. Defaults are justified in
``docs/design.md``.
"""

from __future__ import annotations

import re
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


@dataclass(frozen=True)
class QCConfig:
    """Which targets and samples enter the analysis.

    Attributes:
        min_target_median: Targets whose median count, over the samples that
            pass, is lower are left out.
        min_sample_median: Samples whose median count, over the targets not
            excluded by name, is lower are left out.
        exclude_samples: Regular expression; samples whose name contains a
            match are left out (controls, blanks...).
        exclude_targets: Regular expression; targets whose name contains a
            match are left out (MSI markers, SNP probes...).
    """

    min_target_median: float = 20.0
    min_sample_median: float = 20.0
    exclude_samples: str | None = None
    exclude_targets: str | None = None

    def __post_init__(self) -> None:
        if self.min_target_median < 0 or self.min_sample_median < 0:
            raise InputError("count thresholds must be >= 0")
        for pattern in (self.exclude_samples, self.exclude_targets):
            if pattern is not None:
                try:
                    re.compile(pattern)
                except re.error as exc:
                    raise InputError(f"invalid regular expression {pattern!r}: {exc}") from None


@dataclass(frozen=True)
class NormalizeConfig:
    """How counts become log2 depths comparable across samples.

    Attributes:
        pseudocount: Added to every count before the logarithm.
        gc_correction: Remove the GC trend of each sample, when the targets
            have a GC content.
        gc_window: Width of the rolling median along GC content, as a fraction
            of the targets used for the fit.
        gc_min_window: Narrowest rolling window, in targets; with fewer targets
            than this, the GC correction is skipped.
    """

    pseudocount: float = 0.5
    gc_correction: bool = True
    gc_window: float = 0.1
    gc_min_window: int = 15

    def __post_init__(self) -> None:
        if self.pseudocount <= 0:
            raise InputError(f"pseudocount must be > 0, got {self.pseudocount}")
        if not 0 < self.gc_window <= 1:
            raise InputError(f"gc_window must be in (0, 1], got {self.gc_window}")
        if self.gc_min_window < 3:
            raise InputError(f"gc_min_window must be >= 3, got {self.gc_min_window}")
