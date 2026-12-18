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


@dataclass(frozen=True)
class PonConfig:
    """How the intra-run panel of normals (PoN) is chosen.

    Attributes:
        seed: Seed of the Isolation Forest, the only random step of the run.
        threshold: Samples whose anomaly score is above this value are left out
            of the PoN. 0.5 is the boundary that Liu et al. (2008) give between
            normal instances and possible anomalies.
        n_trees: Number of trees of the forest.
        clip_quantile: Each feature is raised to this quantile of the run, so
            that a sample can only look anomalous by being worse than most.
        max_iterations: The PoN is re-selected against its own reference until
            it no longer changes, or this many times.
        max_segment_length: Longest run of consecutive targets in the segment
            score.
    """

    seed: int = 0
    threshold: float = 0.5
    n_trees: int = 500
    clip_quantile: float = 0.75
    max_iterations: int = 3
    max_segment_length: int = 50

    def __post_init__(self) -> None:
        if not 0 < self.threshold < 1:
            raise InputError(f"the PoN threshold must be in (0, 1), got {self.threshold}")
        if self.n_trees < 1:
            raise InputError(f"n_trees must be >= 1, got {self.n_trees}")
        if not 0 <= self.clip_quantile < 1:
            raise InputError(f"clip_quantile must be in [0, 1), got {self.clip_quantile}")
        if self.max_iterations < 1:
            raise InputError(f"max_iterations must be >= 1, got {self.max_iterations}")
        if self.max_segment_length < 1:
            raise InputError(f"max_segment_length must be >= 1, got {self.max_segment_length}")


@dataclass(frozen=True)
class NoiseConfig:
    """How the noise of each log2 ratio is estimated.

    Attributes:
        trim: A PoN member's ratio more than this many robust standard
            deviations from the target's median is left out of the target's
            variance (an undetected CNV, or a failed amplicon, in that member).
        own_variance_p: A target whose variance exceeds the prior with an
            upper-tail p-value below this keeps its own variance instead of
            being moderated towards the prior; 0 moderates every target.
        hypervariable_q: Targets whose Benjamini-Hochberg q-value, for the same
            test, is below this are reported as hypervariable.
        trend_window: Width of the running median of the log variance along
            depth, as a fraction of the autosomal targets.
        trend_min_window: Narrowest window, in targets; with fewer autosomal
            targets, variances are not moderated.
        iterations: Alternations between target variances and sample factors.
    """

    trim: float = 5.0
    own_variance_p: float = 0.05
    hypervariable_q: float = 0.05
    trend_window: float = 0.1
    trend_min_window: int = 15
    iterations: int = 3

    def __post_init__(self) -> None:
        if self.trim <= 0:
            raise InputError(f"trim must be > 0, got {self.trim}")
        if not 0 <= self.own_variance_p < 1:
            raise InputError(f"own_variance_p must be in [0, 1), got {self.own_variance_p}")
        if not 0 < self.hypervariable_q < 1:
            raise InputError(f"hypervariable_q must be in (0, 1), got {self.hypervariable_q}")
        if not 0 < self.trend_window <= 1:
            raise InputError(f"trend_window must be in (0, 1], got {self.trend_window}")
        if self.trend_min_window < 3:
            raise InputError(f"trend_min_window must be >= 3, got {self.trend_min_window}")
        if self.iterations < 1:
            raise InputError(f"iterations must be >= 1, got {self.iterations}")
