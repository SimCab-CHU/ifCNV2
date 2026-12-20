"""Parameters of each ifCNV stage.

Each stage takes one frozen dataclass. The command-line interface builds them
from its options and the provenance file records them, so that every output can
be traced back to the parameters that produced it. Defaults are justified in
``docs/design.md``.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from typing import Literal

from ifcnv.errors import InputError

AssignMode = Literal["overlap", "best"]
SampleNameSource = Literal["file", "rg"]
Profile = Literal["germline", "somatic"]

#: The error rate of a sample is split between the breakpoints within genes,
#: the levels of genes and segments, and single targets (``ifcnv.call``); a
#: fourth part goes to the levels of chromosome arms when the panel covers one.
ALPHA_PARTS = 3

#: Fewest simulated profiles above the breakpoint penalty.
MIN_EXCEEDANCES = 5


@dataclass(frozen=True)
class TargetConfig:
    """How target names map to regions (genes, exons...).

    The region of a target is field ``region_field`` of its name split on
    ``region_sep``: with the defaults, ``BRCA2_E2_amp1`` belongs to ``BRCA2``.
    A name with too few fields is its own region. Regions are compared exactly,
    never as prefixes. When ``exon_field`` is set, that field of the name is
    the target's exon, which calls report (``E2`` above, with field 1).
    """

    region_sep: str = "_"
    region_field: int = 0
    exon_field: int | None = None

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
        seed: Seed of the Isolation Forest.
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


@dataclass(frozen=True)
class SegmentConfig:
    """How the profile of each sample is cut into segments.

    Attributes:
        alpha: Probability that a sample without CNV, whose noise follows the
            model, gets at least one breakpoint. It sets the penalty of a
            breakpoint, and so the smallest change that can be detected.
        simulations: Profiles without CNV simulated to calibrate the penalty.
            The cost grows with the square of the number of targets per
            gene.
        seed: Seed of the simulations.
        correlation_gaps: Gaps between neighbouring targets, in bases, that cut
            their pairs into distance classes for the correlation; a gap below
            the first value means that the targets overlap.
        min_class_pairs: Fewest autosomal pairs in a distance class; a smaller
            class is merged with the next one.
        min_pair_members: Fewest PoN members with which the correlation of a
            pair is estimated on its own (shrunk towards its class); with
            fewer, every pair gets its class value.
        clip: z-scores are clipped at +-clip when correlations are estimated.
        max_rho: Largest correlation between neighbouring targets.
        block_gap: Blocks are genes (runs of targets with the same region);
            targets without a gene at least this many bases apart belong to
            different blocks. Each block carries its own offset, the noise of
            different blocks is independent, and segments never span two
            blocks.
        min_block_targets: Fewest targets of a block for it to enter the
            estimate of the offset variance.
        min_within_sd: Smallest share of a target's standard deviation that is
            left to the noise within its block once the offset is taken out.
        offset_prior_df: Degrees of freedom of the prior of the offset variances
            of blocks (scaled inverse chi-squared): None estimates them with
            the scale, by marginal likelihood over the blocks; ``math.inf``
            gives every block the same variance.
        min_offset_blocks: With fewer blocks entering the estimate, every block
            gets the same offset variance.
        selection_correction: Estimate a factor of the offset variances for the
            samples outside the PoN, which the selection of the PoN may have
            left out for their larger offsets. Off by default: those samples
            are also the ones that carry CNVs of whole genes, which the factor
            cannot tell from offsets (``docs/design.md``, section 9).
        min_selection_pairs: Fewest block means of samples outside the PoN with
            which that factor is estimated; with fewer, it is 1.
    """

    alpha: float = 0.05
    simulations: int = 1000
    seed: int = 0
    correlation_gaps: tuple[int, ...] = (0, 200, 1000, 10_000, 100_000)
    min_class_pairs: int = 20
    min_pair_members: int = 5
    clip: float = 4.0
    max_rho: float = 0.98
    block_gap: int = 100_000
    min_block_targets: int = 5
    min_within_sd: float = 0.5
    offset_prior_df: float | None = None
    min_offset_blocks: int = 3
    selection_correction: bool = False
    min_selection_pairs: int = 20

    def __post_init__(self) -> None:
        if not 0 < self.alpha < 1:
            raise InputError(f"alpha must be in (0, 1), got {self.alpha}")
        if self.simulations * self.alpha < MIN_EXCEEDANCES:
            raise InputError(
                f"{self.simulations} simulations are too few for alpha = {self.alpha}: "
                f"use at least {_simulations_needed(self.alpha)}"
            )
        gaps = self.correlation_gaps
        if not gaps or any(b <= a for a, b in zip(gaps[:-1], gaps[1:], strict=True)):
            raise InputError(f"correlation_gaps must increase strictly, got {gaps}")
        if self.min_class_pairs < 1:
            raise InputError(f"min_class_pairs must be >= 1, got {self.min_class_pairs}")
        if self.min_pair_members < 4:
            raise InputError(f"min_pair_members must be >= 4, got {self.min_pair_members}")
        if self.clip <= 0:
            raise InputError(f"clip must be > 0, got {self.clip}")
        if not 0 <= self.max_rho < 1:
            raise InputError(f"max_rho must be in [0, 1), got {self.max_rho}")
        if self.block_gap <= 0:
            raise InputError(f"block_gap must be > 0, got {self.block_gap}")
        if self.min_block_targets < 2:
            raise InputError(f"min_block_targets must be >= 2, got {self.min_block_targets}")
        if not 0 < self.min_within_sd <= 1:
            raise InputError(f"min_within_sd must be in (0, 1], got {self.min_within_sd}")
        if self.offset_prior_df is not None and not self.offset_prior_df > 0:
            raise InputError(f"offset_prior_df must be > 0, got {self.offset_prior_df}")
        if self.min_offset_blocks < 1:
            raise InputError(f"min_offset_blocks must be >= 1, got {self.min_offset_blocks}")
        if self.min_selection_pairs < 1:
            raise InputError(f"min_selection_pairs must be >= 1, got {self.min_selection_pairs}")


@dataclass(frozen=True)
class CallConfig:
    """How segments and single targets become copy-number calls.

    Attributes:
        profile: ``"germline"`` gives each call an integer copy number;
            ``"somatic"`` gives it a class from log2 thresholds, after an
            optional correction for the purity of the sample.
        alpha: Probability that a sample without CNV, whose noise follows the
            model, gets at least one call. It is split in equal parts
            (Bonferroni): the breakpoints within genes, the levels of genes
            and segments, single targets, and, when some arm is covered, the
            levels of chromosome arms.
        thresholds: Somatic profile: upper bounds of the log2 ratio (after the
            purity correction) of a deep deletion, a loss, a neutral level and a
            gain; above the last one, an amplification. CNVkit's defaults.
        max_copies: Germline profile: the highest copy number told apart;
            higher ones are reported as this value.
        intermediate_copies: Germline profile: a call whose copy number is
            further than this from the nearest integer, with a confidence
            interval that excludes that integer, is flagged ``intermediate``
            (mosaicism, or a wrong baseline).
        min_neutral_share: A sample whose baseline (its neutral autosomal
            targets) covers less than this share of its autosomal targets is
            flagged ``baseline``.
        max_noise_factor: Calls of samples whose noise factor is higher are
            flagged ``noisy``.
        recurrent_samples: A call overlapped by calls of the same type in at
            least this many samples, its own included, is flagged ``recurrent``.
        max_iterations: Most passes of the recentring of a sample.
        min_contrast_members: Fewest PoN members with which the variance of
            the gene offsets of a contrast is measured; with fewer, the offset
            model of the segmentation gives it.
        lod_level: Germline profile: probability of a call at which the limit
            of detection of each exon is given (``ifcnv.lod``).
        genome: Genome build of the targets (``hg19`` or ``hg38``), which
            places the centromeres; None: no test of chromosome arms.
        min_arm_coverage: An arm is tested when its targets span more than
            this share of its length, and come from at least two genes
            (``ifcnv.arms``).
    """

    profile: Profile = "germline"
    alpha: float = 0.05
    thresholds: tuple[float, float, float, float] = (-1.1, -0.25, 0.2, 0.7)
    max_copies: int = 6
    intermediate_copies: float = 0.25
    min_neutral_share: float = 0.5
    max_noise_factor: float = 2.0
    recurrent_samples: int = 3
    max_iterations: int = 10
    min_contrast_members: int = 5
    lod_level: float = 0.95
    genome: str | None = None
    min_arm_coverage: float = 0.5

    def __post_init__(self) -> None:
        from ifcnv.arms import genome_build

        if self.genome is not None:
            object.__setattr__(self, "genome", genome_build(self.genome))
        if not 0 <= self.min_arm_coverage < 1:
            raise InputError(f"min_arm_coverage must be in [0, 1), got {self.min_arm_coverage}")
        if self.profile not in ("germline", "somatic"):
            raise InputError(f"profile must be 'germline' or 'somatic', got {self.profile!r}")
        if not 0 < self.alpha < 1:
            raise InputError(f"alpha must be in (0, 1), got {self.alpha}")
        thresholds = tuple(self.thresholds)
        if len(thresholds) != 4 or any(
            b <= a for a, b in zip(thresholds[:-1], thresholds[1:], strict=True)
        ):
            raise InputError(f"thresholds must be 4 increasing values, got {thresholds}")
        if not thresholds[1] < 0 < thresholds[2]:
            raise InputError(
                f"the neutral class must contain 0: thresholds[1] < 0 < thresholds[2], "
                f"got {thresholds}"
            )
        if self.max_copies < 3:
            raise InputError(f"max_copies must be >= 3, got {self.max_copies}")
        if not 0 < self.intermediate_copies < 0.5:
            raise InputError(
                f"intermediate_copies must be in (0, 0.5), got {self.intermediate_copies}"
            )
        if not 0 <= self.min_neutral_share <= 1:
            raise InputError(f"min_neutral_share must be in [0, 1], got {self.min_neutral_share}")
        if self.max_noise_factor <= 0:
            raise InputError(f"max_noise_factor must be > 0, got {self.max_noise_factor}")
        if self.recurrent_samples < 2:
            raise InputError(f"recurrent_samples must be >= 2, got {self.recurrent_samples}")
        if self.max_iterations < 1:
            raise InputError(f"max_iterations must be >= 1, got {self.max_iterations}")
        if self.min_contrast_members < 3:
            raise InputError(f"min_contrast_members must be >= 3, got {self.min_contrast_members}")
        if not 0.5 <= self.lod_level < 1:
            raise InputError(f"lod_level must be in [0.5, 1), got {self.lod_level}")

    def segment_config(
        self, simulations: int | None = None, seed: int = 0, parts: int = ALPHA_PARTS
    ) -> SegmentConfig:
        """Settings of the segmentation of a call: the breakpoints get
        alpha / parts (``ifcnv.call.alpha_parts``), with enough simulated
        profiles to set that quantile (by default the default number, or more
        for a small alpha)."""
        level = self.alpha / parts
        needed = _simulations_needed(level)
        if simulations is None:
            simulations = max(SegmentConfig().simulations, needed)
        elif simulations < needed:
            raise InputError(
                f"{simulations} simulations are too few for alpha = {self.alpha} "
                f"(alpha / {parts} for the breakpoints): use at least {needed}"
            )
        return SegmentConfig(alpha=level, simulations=simulations, seed=seed)


def _simulations_needed(alpha: float) -> int:
    """Fewest simulated profiles with which the 1 - alpha quantile of their
    critical penalties has MIN_EXCEEDANCES profiles above it."""
    needed = math.ceil(MIN_EXCEEDANCES / alpha)
    while needed * alpha < MIN_EXCEEDANCES:  # rounding
        needed += 1
    return needed
