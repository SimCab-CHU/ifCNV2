# ifCNV 2: design notes

This document records the design decisions of ifCNV 2 and the evidence behind
each of them. A section is added when a stage is implemented; numbers in square
brackets refer to the [references](#references).

## 1. Why a version 2

ifCNV 0.2 [1] builds a panel of normals (PoN) from the run itself: an Isolation
Forest [2] selects the samples whose coverage profile looks normal, and every
target of every sample is then compared with them. Version 2 keeps this
principle, which removes the need for a historical reference set. It rewrites the
code around it and replaces the steps that an audit of ifCNV 0.2.2 (December
2026, on the example run of the 0.2 repository) found fragile:

| ifCNV 0.2.2 | Observed in the audit | ifCNV 2 |
|---|---|---|
| Each sample is scaled by its total count | A large amplification pulls the rest of the sample down: median log2 ratio outside the amplified region, -0.38 for sample N22D01242 | Median-of-ratios size factors [3] on autosomal targets |
| Isolation Forests without a fixed seed | Six identical runs (`-ct 0.2 -sT 50`) called N22D01242 at 4q12 three times | One seed for the run (`--seed`); 500 trees per forest; scores stable across seeds (section 7) |
| Target-level Isolation Forest with a fixed contamination *c* | 4, 20 and 78 of the 388 targets flagged in the same samples for *c* = 0.01, 0.05 and 0.2 | Robust per-target z-scores with a noise model |
| Regions matched by name prefix (`startswith`, unescaped regular expressions) | Region `13q13-BRCA2-E2` took 29 targets instead of 1 | Exact region keys; adjacency from genomic coordinates |
| Localisation score computed per region name | Order of targets ignored; no control of false positives | Scan for segments of consecutive targets, with an empirical null |
| `numpy.in1d` | Crash on NumPy 2.4 and later, where it was removed | Dependencies tested in CI, from the declared minimum to the latest |

## 2. Principles

- **Intra-run reference only.** No historical PoN. Consequence: a CNV carried by
  most samples of a run cannot be seen, because it becomes part of the reference.
- **Coordinates, not names.** Targets are ordered and grouped by their position;
  target names serve only for display and per-gene summaries.
- **Reproducible.** One random seed per run; every command writes a provenance
  file (version, parameters, inputs, dependency versions).
- **Explicit parameters.** Every threshold is a documented option whose default
  is justified here.
- **One module per stage, each with its tests.**

## 3. Pipeline

| Stage | Module | State |
|---|---|---|
| 0. Targets and counts | `targets`, `counts`, `bamcount` | done (section 5) |
| 1. Quality control and normalisation | `qc`, `normalize` | done (section 6) |
| 2. Intra-run PoN: multivariate Isolation Forest on per-sample features [2] | `pon` | done (section 7) |
| 3. Noise model: per-target variance moderated by empirical Bayes [4] | `noise` | done (section 8) |
| 4. Segmentation of consecutive targets: optimal partitioning [26] under a Gauss-Markov model of the noise with gene offsets, penalty calibrated by simulation | `segment` | done (section 9) |
| 5. Calls and annotation; germline and somatic profiles | `call` | done (section 10) |
| 6. Self-contained HTML report | `report` | done (section 11) |

## 4. Packaging

- Python 3.11 or later. Python 3.10 reached its end of life in October 2026 [7],
  and NumPy 2.3 and pandas 3.0 already require Python 3.11 (`Requires-Python`
  in their PyPI metadata).
- PEP 621 metadata in `pyproject.toml` [8], built with hatchling; licence given
  as the SPDX expression `GPL-3.0-or-later`, as in ifCNV 0.2.
- The distribution keeps the name `ifCNV` (PyPI compares names after PEP 503
  normalisation [9]), so that version 2.0.0 can follow 0.2.x on PyPI. The import
  package is `ifcnv`, in lower case as PEP 8 recommends for packages [10]; the
  command is `ifcnv`.
- Continuous integration: ruff (lint and format), pytest on Python 3.11 to 3.14
  and on macOS, and one job with the oldest declared dependency versions
  (`ci/minimum-constraints.txt`). Warnings fail the tests, so that deprecations
  are seen before they become errors.

## 5. Targets and counts (stage 0)

### Target table

- BED intervals are 0-based with the end excluded [13]. Only the first four
  columns are read. A target without a name is named `chrom:start-end` with a
  1-based start, as genome browsers display it.
- Targets are sorted in genomic order (1 to 22, X, Y, M, then other contigs,
  with or without the `chr` prefix), because stage 4 looks for runs of
  consecutive targets. ifCNV 0.2 kept the order of the count matrix.
- The region of a target (gene, exon...) is one field of its name
  (`--region-sep`, `--region-field`; by default the text before the first `_`),
  compared exactly. ifCNV 0.2 matched regions as name prefixes, which made
  `13q13-BRCA2-E2` include `E20` to `E29` (section 1).
- Two targets may share a name (gene-level BED files repeat gene names); two
  targets may not share an interval.

### Fragment counting (`ifcnv count`)

- BAM and CRAM files are read with pysam, which wraps HTSlib [11, 12]. Each file
  needs an index. Before any counting, every file is checked: index, contig
  names (with a hint when they differ from the BED file by the `chr` prefix),
  and sample name. CRAM files need the reference genome (`--reference`).
- The unit is the fragment: a read pair is counted once per target, whichever
  of its mates overlap the target. Both mates sample the same DNA molecule, so
  counting reads would count one molecule once or twice depending on how its
  mates fall on the target.
- Reads that are unmapped, secondary, supplementary or failed quality checks
  (SAM flags 0x4, 0x100, 0x800, 0x200 [14]) are never counted.
- Mapping quality: MAPQ is -10 log10 of the probability that the mapping
  position is wrong [14], so the default `--min-mapq 20` drops reads placed with
  a probability of error above 1 %. Targets in duplicated regions of the genome
  lose reads; they are then caught by the count filter of stage 1, rather than
  called from misplaced reads. `--min-mapq 0` counts every alignment, as bedtools
  multicov (used by ifCNV 0.2) does by default [15].
- Duplicates (flag 0x400) are left out by default. Picard MarkDuplicates marks
  as duplicates the reads or pairs that share their 5' positions and
  orientation [16]; every read of an amplicon starts at a primer, so marking
  flags most of an amplicon library. `--include-duplicates` counts them, and
  `ifcnv count` warns when more than half of the primary reads of a sample are
  flagged.
- `--assign overlap` (default) counts a fragment in every target it overlaps, as
  bedtools multicov counts a read in every interval it overlaps [15].
  `--assign best` counts it once, in the target it overlaps most (the leftmost
  on ties), for tiled amplicons whose overlaps would otherwise share fragments.
- Targets less than 1 kb apart are read in one pass, and overlapping targets
  always share one. A pair whose mates fall in two passes is counted in each
  pass where it overlaps a target.
- Files are counted in parallel processes started with the `spawn` method:
  forking a process that runs threads can deadlock the child [17].
- Outputs: `counts.tsv` (coordinates, name, one column per sample),
  `count_stats.tsv` (per sample: reads seen near the targets, reads left out
  for each reason, reads overlapping a target, fragments counted, fraction of
  primary reads flagged as duplicates) and `provenance_count.json`.

### Count matrices

- ifCNV 2 matrices start with `chrom`, `start`, `end`, `name`; given a BED
  file, they are matched to it by coordinates.
- ifCNV 0.2 matrices (option `-rm`, target names in the first column) are read
  with the BED file they were made from and matched by name; the names must
  then be unique in both.
- Targets present on one side only are left out with a warning.
- Not supported: the per-BAM bedtools multicov files of ifCNV 0.2 option `-wC`.
  Count the BAM files again, or give a count matrix.

### ifCNV 0.2 options for this stage

| ifCNV 0.2 | ifCNV 2 |
|---|---|
| `-i` folder of BAM files | `ifcnv count -i`: files and/or folders, BAM or CRAM |
| `-b` | `-b` |
| `-o` | `-o`, an output directory |
| `-rm` (write the reads matrix) | always written: `counts.tsv` |
| `-s` (read a reads matrix) | `ifcnv call -c` (stage 1) |
| `-wC` (bedtools multicov files) | not supported |

## 6. Quality control and normalisation (stage 1)

`ifcnv call` reads a count matrix. This stage writes `qc_targets.tsv`,
`qc_samples.tsv` (with size factors), `log2_depth.tsv` and `provenance_call.json`.

### Quality control

Filters, in this order:

1. Names. `--exclude-samples` and `--exclude-targets` take a regular expression
   searched anywhere in the name. They replace the filters that ifCNV 0.2 applied
   to every run (targets whose name starts with MSI; samples whose name starts
   with TN, TP, HD or H2) and its options `-rS` and `-rT`, the latter of which
   kept the matching targets instead of removing them (audit).
2. Samples whose median count is below 20 (`--min-sample-median`).
3. Targets whose median count, over the samples left, is below 20
   (`--min-target-median`): a failed sample does not take good targets with it.

Why 20: for a Poisson count of mean λ, the standard deviation of log2(count) is
about 1 / (ln 2 √λ) (delta method), 0.32 at λ = 20. A one-copy loss in a diploid
region halves the count (log2 ratio -1): about three times that noise, in a
single target. ifCNV 0.2 kept targets with a mean of 10 (`-min`).

Every target and sample keeps its status (`pass` or the reason it was left
out), so that the report can list what was not analysed.

On the example run of the ifCNV 0.2 repository (388 targets, 32 samples), 10
samples are left out with median counts of 4 to 8, against 22 to 28,768 for
the others, and one target (NF1 exon 1, median 14).

### Size factors

The size factor of a sample is the median, over targets, of its count divided
by the target's geometric mean over the samples (median of ratios [3]).

- It resists CNVs. When a fraction ε of the targets carries a CNV of large
  effect, the median of a sample's ratios moves to the 1 / (2 (1 - ε)) quantile
  of the others: 0.57 standard deviations of the noise for ε = 0.3. Scaling by
  the total count shifts every unaltered target by -log2(1 + ε (r - 1)) for a
  copy ratio r: -0.93 for ε = 0.3 and r = 4 (both checked in
  `tests/test_normalize.py`).
- On the example run of ifCNV 0.2 (22 samples after quality control), the
  median log2 ratio of each sample to the median of the others is at most 0.52
  in absolute value with total-count scaling, as in ifCNV 0.2, and 0.09 with
  the median of ratios. For N22D01242 (4q12 amplified, 61 targets, median log2
  ratio +1.83), it is -0.40 and -0.09 outside 4q12.
- Only autosomal targets are used: the copy number of X and Y differs between
  samples by design, and that of the mitochondrial genome varies widely.
- Targets with a zero count in any sample are left out of the estimate, their
  geometric mean being zero.
- The calling stage removes the residual shift (a fraction of the noise) by
  centring each sample on its targets outside significant segments
  (section 10).

### log2 depth

`log2((count + 0.5) / size factor)`. The pseudocount of 0.5, as in voom [18],
keeps zero counts (homozygous deletions) finite.

### GC correction (optional)

With `--fasta`, the GC fraction of each target is computed and each sample's GC
trend is removed (`--no-gc-correction` turns this off).

- GC bias differs between samples, so it must be corrected sample by sample,
  and it is the GC content of the whole fragment that matters most [19]. The
  GC content of the target is used as a proxy; adding flanks to approach the
  fragment is a possible refinement for capture panels.
- Residuals are measured against the run: log2 depth minus the target's median
  over the samples. A rolling median of the residuals ordered by GC content
  (window: 10 % of the autosomal targets, at least 15) gives the trend, which
  is interpolated at every target, centred so as not to change the size
  factor, and subtracted.
- CNVkit fits its rolling median to each sample's own log2 depths, before the
  reference is subtracted [20]. Fitting against the run keeps only the part of
  the bias that differs between samples, the only part that survives the
  comparison with a reference built from the same run, and the efficiency of
  each target, which all samples share, no longer adds variance to the fit.
- A rolling median resists CNVs that cover less than half of a window. A CNV
  made of many targets of similar GC content could still bend the curve: the
  largest correction is logged, and the correction can be turned off. In the
  simulated tumour panel (section 13), the amplification of ERBB2, 27 GC-rich
  targets that make up 27 % of the window around each of them, lost 12 % of
  its shift to the correction.

### ifCNV 0.2 options for this stage

| ifCNV 0.2 | ifCNV 2 |
|---|---|
| `-s` (reads matrix) | `ifcnv call -c` |
| `-min` (mean count per target, default 10) | `--min-target-median` (median, default 20) |
| (none) | `--min-sample-median` (default 20) |
| `-rS` | `--exclude-samples` |
| `-rT` (kept the matching targets) | `--exclude-targets` (removes them) |
| fixed filters: targets `^MSI`, samples `^TN`, `^TP`, `^HD`, `^H2` | none: use the two patterns |

## 7. Panel of normals (stage 2)

`ifcnv call` continues with the selection of the panel of normals (PoN). It
adds `pon.tsv` (features, anomaly score, PoN membership and X
dosage group of each sample) and `log2_ratio.tsv` (log2 depth minus the PoN
reference, for every target and sample).

### Why select a PoN when the reference is a median

The reference of a target is the median of its log2 depth over the PoN. A
median resists a minority of CNV carriers, but not entirely: with k carriers of
a gain among m samples, it moves to the m / (2 (m - k)) quantile of the
others, 0.2 standard deviations of the noise for k = 3 and m = 22. The shift is
small at one target but the same over the whole region the carriers share, and
a segment statistic adds it up: 0.2 √61 ≈ 1.6 standard deviations over the 61
targets of 4q12 in the example run. Carriers and noisy samples would also
inflate the per-target variance of the noise model (stage 3). Leaving them out
removes both effects; ifCNV 0.2 made the same choice [1].

### Features

Each sample is compared with the leave-one-out median of the current PoN (at
first, every sample): a member is compared with the other members only, so
that its own CNVs do not pull its reference. Only autosomal targets are used.
Three features of the resulting log2 ratios describe how far a sample is from a
normal profile:

- **Noise**: 1.4826 × median |difference between consecutive targets| / √2,
  over pairs of targets on the same chromosome. For independent noise of
  standard deviation σ, the difference has standard deviation σ√2, and
  1.4826 × the median absolute value is a consistent estimate of the standard
  deviation of normal data [21]. A CNV shifts both targets of a pair and leaves
  their difference unchanged, except at its two ends, so the estimate ignores
  CNVs.
- **Segment score**: the largest |sum of z| / √L over runs of L ≤ 50
  consecutive targets of a chromosome, where z is the ratio minus its median,
  divided by the noise. It is the statistic of a mean shift over a run of known
  variance, as in circular binary segmentation [5] when the run is short
  relative to the chromosome. A single target scores |z|; a run of L targets
  shifted by d noise units scores about d √L.
- **Autocorrelation**: the lag-1 correlation of consecutive z-scores on a
  chromosome. Large CNVs and wavy profiles raise it.

A prototype with three more features (the 1st and 99th percentiles of z and the
fraction of |z| > 3) missed noisy samples and single-target deletions in
simulations: those features repeat what noise and segment score already
measure, and an isolation tree picks the feature of each split at random [2],
so that redundant features take splits away from the informative ones.

### Transforms

- Noise and segment score are log-transformed. Their values span orders of
  magnitude (in the example run, segment scores from 11 to 172), and an
  isolation tree draws each split point uniformly between the extremes of the
  node [2]: on the raw scale, one extreme value would leave the other samples
  unresolved.
- Each feature is then raised to its 75th percentile over the run (clipped from
  below). A sample can only look anomalous by being worse than most: without
  this, a sample much cleaner than the others is isolated as fast as a noisy one
  (`test_anomaly_scores_flag_worse_samples_only`).

### Scores, threshold and passes

- The anomaly score is that of Liu *et al.* [2], s = 2^(-E(h)/c(n)), between 0
  and 1: scores close to 1 mark anomalies, scores much smaller than 0.5 normal
  instances, and when every score is close to 0.5 the sample has no distinct
  anomaly. scikit-learn returns the opposite of this score [22]. Samples
  scoring above 0.5 (`--pon-threshold`) are left out of the PoN. This is the
  boundary that scikit-learn's `contamination="auto"`, the default of ifCNV 0.2,
  also uses [22].
- The forest has 500 trees, and its seed (`--seed`) is the only random step of
  the analysis. On the example run, across seeds 0 to 9, the standard deviation
  of any sample's score is at most 0.010 and the PoN is the same. ifCNV 0.2 set
  no seed (section 1).
- After a pass, the ratios are recomputed against the new PoN and the samples
  scored again, until the PoN no longer changes (at most 3 passes).
- At least half of the samples, and at least 3, stay in the PoN: when fewer
  score below the threshold, the samples with the lowest scores are kept. A
  median over fewer samples than that would follow the carriers.

### Simulations

`benchmarks/pon_simulation.py` simulates runs of n samples (Poisson counts, 300
targets on 10 chromosomes, sample depths from 0.5 to 2). In each abnormal run,
eight samples differ from the others; each abnormal run has a null twin without
them. Fraction of each kind of sample left out of the PoN, over 20 replicates:

| | n = 12 | n = 24 | n = 48 |
|---|---|---|---|
| amplification x4, 20 targets | 1.00 | 1.00 | 1.00 |
| deletion x0.5, 3 targets | 0.00 | 1.00 | 1.00 |
| deletion x0.5, 1 target | 0.00 | 1.00 | 1.00 |
| gain x1.5, 30 targets | 1.00 | 1.00 | 1.00 |
| extra noise, sd 0.3 | 1.00 | 1.00 | 1.00 |
| extra noise, sd 0.15 | 0.90 | 1.00 | 1.00 |
| shallow, depth x0.03 | 0.85 | 1.00 | 1.00 |
| homozygous deletion, 5 targets | 1.00 | 1.00 | 1.00 |
| normal samples (abnormal run) | 0.00 | 0.02 | 0.02 |
| normal samples (null run) | 0.39 | 0.29 | 0.25 |
| PoN size (abnormal run) | 6.25 | 15.75 | 39.10 |
| PoN size (null run) | 7.35 | 17.10 | 36.05 |

- From 24 samples, every abnormal sample is left out. With 12 samples, 8 of
  them abnormal, the minimum PoN size (6) keeps the two least abnormal: the
  single-copy deletions of 1 and 3 targets.
- The scores are relative to the run. When no sample is abnormal, those at the
  edge of the spread score just above 0.5 and are left out: a quarter to a third
  of a null run.
- That costs little. The sample median of m values from a normal distribution
  has variance π σ² / (2 m) asymptotically (1 / (4 m f²), with f = 1 / (σ √(2π))
  the density at the median), so a ratio has standard deviation
  σ √(1 + π / (2 m)) against a PoN of m other samples. With 24 samples, that
  is 1.034 σ against the 23 others and 1.048 σ against 16 (a PoN of 17, as in
  the null runs). `tests/test_pon.py` checks this factor on simulated ratios.
- Time, with 3 passes: 0.75 s per simulated run of 300 targets, 1.9 s for 96
  samples and 5,000 targets, 10.6 s for 384 samples and 20,000 targets. Each
  leave-one-out median is read from a single sort of each row: leaving out the
  value of rank r shifts the ranks above r by one. For 384 samples and 20,000
  targets this takes 0.96 s, against about 67 s for one median per sample.

### X and Y

- Samples are grouped by X dosage: the median, over X targets, of their log2
  depth minus the run median. When the largest gap between sorted values
  reaches 0.5 (half the log2 ratio between one and two copies), the samples
  above it form the group `high` and those below it the group `low`. The groups
  describe the observed dosage, not a declared sex.
- X and Y targets are compared within the group: with its PoN members, or with
  all its samples when it has fewer than two members. A sample alone in its
  group gets no X or Y ratio, with a warning.
- A change of a whole X in one sample moves that sample to the other group and
  is not seen; changes of part of X are. The calling stage tests X and Y
  against the baseline of each sample, with the ploidy of its group
  (section 10).

### Example run of ifCNV 0.2

Of the 22 samples that pass quality control, 13 form the PoN after 2 passes.
The 9 left out are listed below, with the strongest run of consecutive targets
behind their segment score (median log2 ratio over the run). The noise of the
PoN members ranges from 0.063 to 0.140.

| Sample | Score | Reason | ifCNV 0.2 outputs |
|---|---|---|---|
| N22D01242 | 0.67 | segment score 172: KIT and PDGFRA (4q12) +1.86, PTEN -2.68 | 4q12 and 10q23 |
| D22D01243T | 0.64 | segment score 64: 50 targets of BRCA2 exon 11, +0.88 | none |
| X22D00867 | 0.60 | noise 0.57 (median count 22) | none |
| N22D01235 | 0.58 | segment score 117: KIT +1.25 and PDGFRA +1.48; PTEN -0.66, BRCA2 -0.64 | none |
| P22D01262 | 0.58 | segment score 133: 4q12 +1.37 | 4q12 |
| X22D00876 | 0.58 | noise 0.51 (median count 44) | none |
| P22D01234 | 0.56 | noise 0.27 | none |
| D22D01255T | 0.55 | segment score 57: one target, BRCA2 exon 2, -4.97 | none |
| P22D01258 | 0.51 | segment score 30: 14 targets from PDGFRA exon 15 to KIT exon 4, -0.49 | none |

The "ifCNV 0.2 outputs" column lists the reports in `examples/output_chromArm`
of the ifCNV 0.2 repository. Whether N22D01235 and D22D01243T carry the changes
seen here is not known; they are listed as signals for the calling stage, not
as calls.

The coordinates of this example are made up from the row order (the matrix has
none), and there is no GC correction (no reference genome). In these real
data, the PoN members have a median lag-1 autocorrelation of 0.57 and a median
segment score of 18, against about 0 and 3 to 4.5 for independent noise in
`tests/test_pon.py`: neighbouring targets are positively correlated. The PoN
selection compares samples with each other and is not affected, but the
segmentation must allow for this correlation (sections 8 and 9).

### ifCNV 0.2 options for this stage

| ifCNV 0.2 | ifCNV 2 |
|---|---|
| two one-dimensional forests, on the 99th and 1st percentiles of each sample's counts divided by its mean count | one forest on three features of the log2 ratios to the PoN, repeated until the PoN is stable |
| `-cs` (contamination, default `auto`, i.e. a score threshold of 0.5) | `--pon-threshold` (default 0.5) |
| no seed | `--seed` (default 0) |

## 8. Noise model (stage 3)

`ifcnv call` continues with the noise model. It adds
`noise_targets.tsv` (the noise of each target), `z_score.tsv` (every log2 ratio
divided by its standard deviation) and a `noise_factor` column to `pon.tsv`;
`provenance_call.json` records the prior degrees of freedom and the
correlation between neighbouring z-scores under `results`.

### Model

Where a sample carries no CNV, the log2 ratio of target t in sample j is taken
as normal with mean 0 and standard deviation sd_t × k_j: a target term times a
sample term, the model of limma's array weights [24]. The z-score is the ratio
divided by sd_t × k_j.

### Target variance

- It is the variance of the PoN members' ratios at the target, each divided by
  its sample factor. Members are the samples without a detected change, and
  their ratios already carry the noise of the reference, since each member is
  compared with the other members.
- A member's ratio more than 5 robust standard deviations (1.4826 × MAD) from
  the target's median is left out, as an undetected CNV or a failed amplicon in
  that member. The MAD of a dozen values varies, so the rule also removes valid
  values: on normal data, 2.8 % of targets lose one with 12 members, 1.0 % with
  24 and 0.45 % with 40.
- A member is tested against the variance of the other members
  (leave-one-out), never against one that includes its own ratio. A change
  that a member carries enters the variance it would be tested against: the
  deviation of one value from the mean of n values is at most (n − 1)/√n
  times their standard deviation (Samuelson's inequality [49]), 4.0 for 18
  members, below the Bonferroni threshold of the calls (5.2 for 240 targets
  and 6.3 for 2,000, with 17 degrees of freedom). Below the trimming
  threshold, a change of a member was masked [51]: in simulated runs
  (section 12), the members whose CNV made the target keep its own variance
  found 7 % of their exon-sized CNVs where 58 % were predicted, against 65 %
  (63 % predicted) for the samples outside the PoN; with the leave-one-out
  estimates of this section and section 9, they find 57 % (56 % predicted;
  `benchmarks/lod_simulation.py`, part 5).
  The standard remedy is the externally studentized residual [50]: for each
  member, the trimmed variance of the others, (Σ − n/(n − 1)(x − m)²) /
  (n − 2) for a value x kept among n of mean m, on n − 2 degrees of freedom
  (a trimmed value leaves the variance as it is). The trimming is decided
  once on the whole row, whose median and MAD barely move without one value.
  Each member's variance is moderated as below, with the same prior and
  the same rule for its own variance. `noise_targets.tsv` gives the variance
  of all the members, which the samples outside the PoN are tested against.

### Moderation by empirical Bayes

- With 13 members, a sample variance has 12 degrees of freedom and a relative
  standard deviation of √(2/12) = 41 %. Following Smyth [4], s_t² given σ_t²
  is σ_t² χ²(d) / d and 1/σ_t² has the prior χ²(d0) / (d0 s0²); the
  posterior mean of σ_t² is (d0 s0² + d s_t²) / (d0 + d), and s_t² / s0²
  follows F(d, d0).
- The prior s0² follows the depth of the target, as in limma-trend [18]: a
  running median of log s_t² along the members' median log2 depth (window: 10 %
  of the autosomal targets), which gives log s0² plus the median of log F.
- Smyth estimates d0 from the mean and variance of log s_t² [4]. A few
  hypervariable targets inflate that variance and so deflate d0, which
  Phipson *et al.* address by robust estimation [23]. Here d0 is the value for
  which the MAD of log F(d, d0) equals the MAD of log s_t² around the running
  median, so that such targets move neither the prior nor d0.
- Moderation pulls a hypervariable target's variance down, which inflates its
  z-scores. Phipson *et al.* make the prior less informative for outlying
  genes [23]; the simpler rule here: a target whose variance exceeds the prior
  with an upper-tail p-value below 0.05 keeps its own variance. That leaves
  5 % of ordinary targets unmoderated, always with a larger variance than the
  moderated one, which is conservative.
- Targets with a Benjamini-Hochberg [25] q-value below 0.05 for the same test
  are reported as `hypervariable`. Nothing else depends on this flag.
- With fewer than 15 autosomal targets, no prior is fitted and each target
  keeps its own variance, with a warning.

### Sample factors

k_j is the noise of the sample's ratios divided by sd_t, estimated from
differences between neighbouring targets (as for the PoN, section 7) and
divided by the median over the PoN members. Target variances and sample
factors depend on each other; they are estimated in turn, three times,
starting from factors of 1.

### X and Y

X and Y targets have one row per X dosage group in `noise_targets.tsv`. The
variance comes from the members of the group, and the prior is read at the
group's depth: the X targets of the `low` group get the prior of a target with
half the depth.

### Simulations

`benchmarks/noise_simulation.py` simulates runs of Poisson counts over 600
targets whose extra-Poisson noise differs from target to target; 5 % of the
targets are hypervariable (three times the noise) and 3 % fail in a random
quarter of the samples (dropout). Standard deviation of the z-scores, over 10
replicates (no sample carries a CNV):

| n | Targets | All moderated | Default |
|---|---|---|---|
| 12 | ordinary | 0.959 | 0.950 |
| 12 | hypervariable | 1.311 | 1.111 |
| 24 | ordinary | 0.987 | 0.983 |
| 24 | hypervariable | 1.173 | 1.024 |
| 48 | ordinary | 0.993 | 0.989 |
| 48 | hypervariable | 1.095 | 1.001 |

### Target quality control: no Isolation Forest

Version 2 was to flag unreliable targets with an Isolation Forest over target
features. The benchmark scores targets on three features of the PoN members
(log variance over prior, fraction of members trimmed, depth), each clipped
from below at its 75th percentile as for the PoN. Fraction of targets flagged,
over 10 replicates, in runs without bad targets and, for the bad targets, in
their twins:

| n | Targets | Forest > 0.5 | Forest > 0.6 | Forest > 0.65 | q < 0.05 | p < 0.05 (own variance) |
|---|---|---|---|---|---|---|
| 12 | ordinary, run without bad targets | 0.150 | 0.060 | 0.028 | 0.000 | 0.045 |
| 12 | hypervariable | 0.657 | 0.260 | 0.121 | 0.100 | 0.655 |
| 12 | dropout | 0.830 | 0.569 | 0.400 | 0.146 | 0.637 |
| 24 | ordinary, run without bad targets | 0.138 | 0.056 | 0.032 | 0.000 | 0.058 |
| 24 | hypervariable | 0.823 | 0.288 | 0.145 | 0.185 | 0.846 |
| 24 | dropout | 0.971 | 0.735 | 0.560 | 0.247 | 0.629 |
| 48 | ordinary, run without bad targets | 0.147 | 0.051 | 0.025 | 0.000 | 0.047 |
| 48 | hypervariable | 0.807 | 0.283 | 0.126 | 0.516 | 0.937 |
| 48 | dropout | 1.000 | 0.794 | 0.604 | 0.564 | 0.756 |

The forest's scores are relative to the run: some targets are always in its
tail. At the 0.5 threshold used for the PoN, it flags 14 to 15 % of the targets
of a run without bad targets; at 0.65, still 2.5 to 3 %, while catching only
12 to 15 % of hypervariable targets. Leaving a sample out of the PoN costs
little (section 7), but a flagged target would leave the analysis, and the
exons it covers with it. In this version, no target is removed at this stage:
the noise model protects itself from hypervariable targets (own variance),
and reports them (q < 0.05). Recurrent single-target events, the signature of
dropouts, are flagged by the calling stage (`recurrent`, section 10).

### Example run of ifCNV 0.2

- The prior has 5.7 degrees of freedom; 10 of 387 targets keep their own
  variance and none is hypervariable. Median standard deviations: 0.24 (raw),
  0.23 (prior), 0.24 (used); the prior goes from 0.18 to 0.34 along depth.
- 8 targets have a trimmed member: KIT M4, two amplicons of KIT exon 17, BRCA2
  exon 3, and two amplicons each of NF1 exons 15 and 43.
- Sample factors: 0.66 to 1.52 for 19 samples; 3.25 for P22D01234, 6.58 and
  6.69 for the shallow X22D00867 and X22D00876, whose z-scores are divided
  accordingly.
- The z-scores of the PoN members have a standard deviation of 0.989, but those
  of neighbouring targets correlate at 0.64. Under such a correlation, a sum
  of z over a run of targets varies much more than its length suggests: the
  segmentation (stage 4) must take it into account.

### ifCNV 0.2 options for this stage

ifCNV 0.2 has no noise model. In each aberrant sample, a one-dimensional
Isolation Forest over the log2 ratios of its targets (relative to the mean of
the normal samples), with a contamination parameter (`-ct`, default 0.05),
flags targets, and a localisation score (`-sT`) summarises them per region.
Version 2 replaces both with z-scores and the segmentation of the next stage.

## 9. Segmentation (stage 4)

`ifcnv call` continues with the segmentation, gene by gene: breakpoints are
searched within genes only. It adds
`segments.tsv` (the segments of every sample), `correlation.tsv` (the
correlation between the noise of each pair of neighbouring targets),
`offsets.tsv` (the offset variance of each gene) and two columns to
`pon.tsv`: `breakpoints` and `residual_autocorrelation`. Under `results`,
`provenance_call.json` records the correlation of each distance class, the
prior of the gene offsets, the penalty of a breakpoint and the number of PoN
members with a breakpoint.

### Why the correlation between neighbouring targets matters

CBS judges a candidate segment against a null distribution obtained by
permuting the values [5, 6]: the targets are taken as exchangeable. Coverage
noise is not. Microarray data already showed waves of correlated noise along
the genome [30, 31]. In the example run, the z-scores of neighbouring targets
of the PoN members correlate at 0.83 within an exon (250 pairs of amplicons)
and at 0.29 between neighbouring exons (133 pairs).

The variance of the standardised mean of L consecutive targets, over all
windows within a gene and the 13 PoN members, is 1 when the model of the noise
is right:

| L | Windows | Independent targets | Markov chain, one ρ per distance class | Markov chain, ρ per pair |
|---|---|---|---|---|
| 2 | 4966 | 1.60 | 0.98 | 0.95 |
| 4 | 4836 | 2.40 | 0.98 | 0.91 |
| 8 | 4576 | 3.39 | 1.10 | 0.99 |
| 12 | 4316 | 4.31 | 1.26 | 1.13 |
| 20 | 3796 | 5.88 | 1.51 | 1.36 |

Under independence, a run of 20 targets of a PoN member carries a standardised
mean whose standard deviation is √5.88 = 2.4 instead of 1: counting targets
overstates the evidence of a change. A Gauss-Markov chain (each target
correlates with the next at ρ, and with targets further away at the product of
the ρ between them) removes most of the excess. Most, not all: what remains at
12 to 20 targets comes from gene offsets (below).

### Model

- The log2 ratio of a sample at target t is x_t = λ_t + o_b + e_t: its level
  λ, constant along a segment; an offset o_b shared by all the targets of
  block b; and noise e_t. Blocks are genes: runs of consecutive targets of
  one chromosome with the same region, read from the target names
  (`--region-field`, section 4). Targets whose name gives no region (a
  backbone, intergenic targets) form blocks of targets less than 100 kb
  apart (`block_gap`). The offsets are independent between blocks
  and samples, with a variance τ_b² of each block, the same in every sample
  (below). Within a block, the noise is a Gauss-Markov chain: standard
  deviations σ_t, and correlation ρ_t between target t and target t + 1, so
  that targets further apart correlate at the product of the ρ between them.
  The noise of different blocks is independent.
- Within a block, the precision matrix of the chain is tridiagonal. With
  u_t = x_t / σ_t, the whitened values w_t = (u_t − ρ u_{t−1}) / √(1 − ρ²) and
  the whitened design c_t = (1/σ_t − ρ/σ_{t−1}) / √(1 − ρ²) give, for a run of
  consecutive targets, the generalised least squares (GLS) mean
  m = Σcw / Σcc, its precision Σcc and its residual sum of squares
  RSS = Σw² − (Σcw)² / Σcc. The first target of a run uses u and 1/σ. All
  sums come from cumulative sums, so the statistics of any run cost O(1).
- Breakpoints are searched within genes only: a segment never spans two
  blocks, and each block of each sample is partitioned on its own. A segment
  absorbs the offset of its block in its level: its cost is its RSS and its
  level m. Its level is tested against the baseline of its sample, with the
  offset in its variance, 1/Σcc + τ_b² (section 10).
- Levels that span several blocks (the baseline of a sample, the level of a
  chromosome arm: section 10) have one level λ, around which the means m_i of
  their parts (their targets in block i, of precision cc_i) vary by their
  offsets. The covariance of a part is its chain's plus τ_i²11'; by the
  Sherman-Morrison formula [34], the GLS quadratic form splits into
  Σ RSS_i + Σ ω_i (m_i − λ̂)², with ω_i = 1 / (1/cc_i + τ_i²),
  λ̂ = Σ ω_i m_i / Σ ω_i and Var(λ̂) = 1 / Σ ω_i. These are the weights of a
  random-effects meta-analysis [35]: a part counts for at most 1/τ_i², however
  many targets it has.
- Segments are independent given the breakpoints. Within a block, the chain
  is cut at each breakpoint, which raises the log-determinant of the
  covariance by −log(1 − ρ²); each segment takes the offset of the block for
  itself. The cost of a partition is the sum of the costs of its segments,
  plus those terms and a penalty β per breakpoint.
- The partition of least cost is found exactly by optimal partitioning [26],
  in O(n_b²) per block of n_b targets, vectorised over the samples. PELT's
  pruning [27] needs a constant K such that cutting a segment never raises its
  cost by more than K. Here, cutting the chain replaces the conditional
  likelihood of the target after the cut by its marginal one, which can raise
  the cost by any amount.
- Chakar *et al.* segment a series whose noise is an AR(1) process by
  decorrelating it with a robust estimate of the autocorrelation, then
  running dynamic programming [28]. The model here is the same idea with one
  ρ per pair of neighbours, since the distance between targets varies along a
  panel, and with the offsets of genes.

### Genes, not chromosomes

Until commit 17a67be, the segmentation cut whole chromosomes, and a segment
could span several blocks; blocks were runs of targets less than 100 kb
apart. It now cuts genes only, for three reasons:

- A panel reports genes and exons, and measures nothing between two genes. A
  breakpoint between them says that their levels differ, which the test of
  each gene against the baseline of its sample says too (section 10); a
  segment over several genes asserts a change of the DNA between them that
  the panel does not see.
- Blocks defined by a distance depend on the design. In the simulated tumour
  panel (section 13), CDKN2A and CDKN2B, 11.6 kb apart, were one block, while
  ALK (introns of 148 to 202 kb between its first five exons) was four
  blocks, and the first exon of EGFR (123 kb from the second) a block of its
  own.
- The cost is quadratic in the length of what is partitioned: per gene, the
  calibration of the penalty and the segmentation are 10 to 40 times faster
  on panels of genes of 25 targets (below).

What is lost: a change over several genes, too weak in each gene to be
called, is no longer pooled by one segment. When the panel covers a
chromosome arm, the test of the arm pools it (section 10); otherwise
nothing does. In the simulated tumour panel, a gain of chromosome 7 (66
targets in 3 genes) was found in 34 % of the runs, and is found in 1 %
(section 13).

### Correlation of each pair of neighbours

- Pairs of neighbours are grouped by the gap between the targets: overlap
  (negative gap), 0-200, 200-1000, 1000-10000, 10000-100000 and 100000 bases
  or more. Going from the shortest gaps up, a class with fewer than 20
  autosomal pairs is merged with the next.
- The correlation of a class is the Pearson correlation of the members'
  z-scores, clipped at ±4, pooled over its autosomal pairs. Each pair also
  gets its own correlation r over the m members. On Fisher's scale, atanh r
  has a sampling variance of 1/(m − 3) [32]; the spread of the true values
  between the pairs of a class is what the observed variance exceeds it by.
  Each pair's value is shrunk towards its class by the usual normal-normal
  empirical Bayes weight [33], spread² / (spread² + 1/(m − 3)). With fewer
  than 5 members, every pair gets its class value. These values are kept in
  [0, 0.98], and are 0 between chromosomes. They are correlations of the
  z-scores, which include the offsets: the ρ of the chain follows from them
  once τ is known (next section).
- A member is segmented with the correlations of the other members
  (leave-one-out), for the reason given in section 8: a change of a member
  that spans a pair of neighbours raises their correlation, which then
  explains the change away as correlated noise. In simulated runs (section
  12), with the leave-one-out variance of section 8 alone, the segments of
  the members held 20.5 % of their exon-sized CNVs of three targets, against
  57.7 % for the samples outside the PoN; with the correlations of the same
  run without CNV, 36.4 %. For each member, r is computed over the
  m − 1 others (one pass of cumulative sums: the sums of the run minus the
  member's terms), shrunk towards the same class value with the weight
  spread² / (spread² + 1/(m − 4)), and turned into the ρ of the chain as
  below. The samples outside the PoN keep the values of all the members.
  The penalty (below) is calibrated with the latter; the members' values
  differ from them by their sampling error.
- One value per class is not enough. In the example run, 8 of the 13 PoN
  members have breakpoints with class values (6 when the offsets were
  ignored), mostly at pairs where the members' correlation is far below the
  class: NF1 exon 21 STA101815-STA100846 (r = −0.40, 3 members) and BRCA2
  exon 11 STA100562-STA100563 (r = −0.02, 2 members), both within an exon.
  With values per pair (shrinkage weights 0.92 within exons, 0.74 for the
  other pairs), 2 members have breakpoints.
- A robust estimate of the correlation [29] was tried first, before the
  offsets were modelled. On these data it follows the majority of the pairs
  rather than their mean (0.836 against 0.638 for Pearson, all pairs pooled;
  0.943 against 0.833 within exons) and over-corrected: all 13 members had
  breakpoints.
- `correlation.tsv` lists every pair: the gap, the distance class, the
  members' correlation (`members_r`), its shrunk value (`shrunk`) and the
  correlation of the noise within blocks used by the chain (`rho`, 0 between
  blocks), all computed over every member.

### Gene offsets

- Beyond a few targets, the levels of the PoN members vary more than the
  Markov chain predicts (table above, L = 12 and 20): whole genes move, hence
  the offsets of the model. Each block b has its own offset variance τ_b².
- The noise model (section 8) gives each target a standard deviation s_t for
  a sample of noise factor 1, estimated from the members' log2 ratios divided
  by their factors k_j, offsets included. The noise within a block scales
  with k_j and the offset does not, so s_t² = σ_t² + c τ_b², with c the mean of
  1/k_j² over the members. In member j, the noise within the block has
  standard deviation k_j σ_t, with σ_t = √(s_t² − c τ_b²) but at least s_t / 2
  (`min_within_sd`). Two neighbours of one block whose z-scores correlate at
  r (`shrunk`) have noise correlated at
  ρ = (r − mean_j[τ_b² / (S S')]) / mean_j[k_j² σ σ' / (S S')], with S = k_j s_t,
  kept in [0, 0.98]; ρ = 0 between blocks. The previous version took
  σ_t = √(s_t² − τ²) in every member: it gave the members of small k_j too
  much noise within blocks, and those of large k_j too little.
- For a given τ_b², the log2 ratios x of the block in member j are Gaussian,
  of covariance S_j + τ_b² 11', S_j being that of the chain. With the sums of
  the whitened chain, cc = 1'S_j⁻¹1, cw = 1'S_j⁻¹x and ww = x'S_j⁻¹x, the
  matrix determinant lemma and the Sherman-Morrison formula [34] give their
  log-likelihood in O(n) per block:
  −½ [log det(2π S_j) + log(1 + τ_b² cc) + ww − τ_b² cw² / (1 + τ_b² cc)].
  It is computed on a grid of log τ_b² (from 10⁻⁶ to 1, step 0.25), σ_t and ρ
  being recomputed at every point, summed over the members and interpolated
  by cubic splines (step 0.01). This is the maximum likelihood of a variance
  component [36]: the offset adds τ_b² to the covariance of every pair of
  targets of the block, whatever their distance, while the chain's decays
  with it, so the distant pairs tell the offset from the noise.
- The τ_b² of the blocks share a scaled inverse χ² prior (d0 degrees of
  freedom, scale s0²), as the variances of genes do in limma [4]. d0 and s0²
  maximise the marginal likelihood of the blocks of at least 5 autosomal
  targets (`min_block_targets`), each block's likelihood being integrated
  over the prior on the grid (empirical Bayes [33]), and every block gets
  the posterior mean of its τ_b². With fewer than 3 such blocks
  (`min_offset_blocks`), all the blocks get one τ² (d0 = ∞, which the option
  `offset_prior_df` also sets); blocks without any member get the prior
  median.
- A member whose block carries a CNV would inflate τ_b. Its GLS mean m of the
  block, of variance v + τ_b² under the model (v from the chain), is left out
  of the block's likelihood when m² / (v + τ_b²) exceeds the 0.999 quantile
  of χ² with one degree of freedom: first against a robust estimate of each
  block (the τ_b² at which the median of m² / (v + τ_b²) over the members
  equals that of χ²), then against the posterior mean, until the members left
  out no longer change.
- Two other estimators were tried. The median of m² / (v + τ²) over all the
  blocks (previous version) cannot give the blocks different variances. The
  likelihood of the block means alone shrinks the offsets when the mean is
  the GLS one: its weights come from the noise model fitted on the same
  members, and favour the targets whose noise happens to cancel their gene's
  offset. In simulated runs (n = 48, τ = 0.15), the regression of the
  members' GLS means on their true offsets had a slope of 0.75 (0.90 for the
  mean with equal weights), and τ̂ was 0.12. With equal weights, it is less
  precise than the full likelihood: over 3 simulated runs per scenario, the
  root mean square of log(τ̂_b / τ_g), each block on its own, was 0.24 and
  0.14 against 0.14 and 0.08 for τ = 0.15 (n = 24 and 48), 0.33 and 0.19
  against 0.19 and 0.11 for τ = 0.07, and about the same (0.25 to 0.36) with
  τ_g spread over the genes.
- The level of a segment is tested against 0, not against the rest of its gene:
  a CNV elsewhere in the gene would bias the contrast.
- Samples outside the PoN (option `selection_correction`, off by default).
  The Isolation Forest keeps out of the PoN the samples whose genes move most:
  in simulated runs, the true offsets of the samples outside the PoN without
  CNV had 1.0 to 1.6 times the variance of the members' (4 runs for each of
  τ = 0.07 and 0.15, n = 24 and 48). The option gives those samples an
  offset variance γ τ_b², γ ≥ 1 being estimated by maximum likelihood from
  their GLS block means: the means beyond the members' 0.999 bound above are
  left out, and the others taken as normal truncated at that bound [37]. A
  bound that moved with γ would let the CNVs raise γ, which would then keep
  them in. In the example run, γ = 13 (35 means). The samples outside the
  PoN carry CNVs of whole genes at every scale (below), and within the bound
  the mean of their m² / (v + τ_b²) is 2.32, against 0.99 under the members'
  model truncated at the bound. With γ = 13, the t of the whole-gene segments of
  those samples fall 3-fold: BRCA2 at −0.66 in N22D01235 goes from t = −9.0 to
  |t| < 3, NF1 at −0.33 in D22D01243T from −4.6 to |t| < 3, and PTEN at −0.60
  in N22D01235 from −3.2 to |t| < 3. These are the samples most likely to
  carry CNVs, and γ cannot tell their CNVs from larger offsets: the option is
  off by default.

### Penalty

- β is calibrated by simulation, so that a sample without CNV whose noise
  follows the model gets at least one breakpoint within a gene with
  probability α/F (F = 3, or 4 when the panel covers a chromosome arm; 0.05/3
  by default: section 10). Profiles without CNV are drawn block by block from
  the chain, with the ρ of the run and the standard deviations σ_t of a
  sample of factor 1; their offsets do not matter, since a segment absorbs
  the offset of its block. A sample's factor k_j scales its noise within
  blocks: β hardly depends on it. For each profile, the critical penalty is
  the largest gain per breakpoint of a partition of one of its blocks with
  one or two breakpoints. β is the 1 − α/F quantile of the critical
  penalties of 1000 profiles (`--simulations`).
- A null profile whose best partition has three breakpoints or more, while no
  partition with one or two beats the whole gene, is missed. On profiles
  drawn from the model fitted to simulated runs, the fraction that gets a
  breakpoint with the penalty of the run is 0.036 to 0.054 for α = 0.05, and
  0.007 to 0.018 for α = 0.01 (one run per n and τ, 4000 profiles each;
  benchmark below, part 1).
- Cost grows with the square of the number of targets per gene. On
  synthetic panels of genes of 25 targets, the calibration takes 0.2 s for
  1000 targets on 5 chromosomes and 1.0 s for 4992 on 24 (1000 profiles),
  and 1.0 s for 19992 on 24 (200 profiles); segmenting 96 samples takes
  0.02, 0.11 and 0.47 s. Segmenting whole chromosomes (commit 17a67be) took
  2.3, 11.2 and 39.2 s, and 0.15, 0.86 and 14.4 s, on the same machine.
  Fitting the gene offsets takes 0.1 s for 1000 targets in 40 genes (30
  members), 0.7 s for 4992 in 199 (60 members) and 2.9 s for 19992 in 799,
  of which 1.1 s for the prior, with the analytic gradient of its marginal
  likelihood (the whole fit takes 5.6 s with finite differences).
- In the example run, β = 15.4 for α = 0.05 (17.9 for α = 0.01). A segment
  of one target inside a gene needs two breakpoints, so roughly
  |T| > √(2β) = 5.5, where T is the deviation of that target in units of its
  standard deviation given its neighbours, which is smaller than its own
  standard deviation when they are correlated (√β = 3.9 at the end of a
  gene). A heterozygous deletion of one amplicon whose noise is 0.24 (log2),
  between uncorrelated neighbours, is a deviation of 4.2: it will usually be
  missed. The calling stage tests single targets (section 10).

### Outputs

- `segments.tsv`: one row per segment: `sample`, `chrom`, `start` and `end`
  (of its first and last targets), `first_target`, `last_target`, `gene`
  (the region of its block; empty for targets without a gene), `targets`,
  `n_eff` (the number of independent targets it is worth,
  1 + Σ(1 − ρ)/(1 + ρ) over its pairs of neighbours, with the ρ of the
  chain), `log2_ratio` (GLS level), `se` (its standard error, the offset of
  its block included: √(1/Σcc + τ_b²)) and `t`. Each segment lies within one
  block.
- `offsets.tsv`: one row per block: `chrom`, `start` and `end`,
  `first_target`, `last_target`, `gene`, `targets`, `fitted` (whether it entered the
  prior), `members` (the members whose data entered its likelihood),
  `outliers` (the members left out), `tau_own` (the maximum likelihood
  estimate of its offset's standard deviation, from the block alone) and
  `tau` (the posterior mean of τ_b², as a standard deviation).
- `provenance_call.json` records the prior (`offset_prior_df`,
  `offset_prior_sd`) and γ (`offset_factor_outside_pon`, 1 when the option is
  off).
- `pon.tsv`: `breakpoints` (within genes), and `residual_autocorrelation`, the correlation
  between the whitened residuals of neighbouring targets within segments
  (near 0 when the correlation model fits the sample). It is only reported.
- `correlation.tsv`: above.

### Simulations

`benchmarks/segment_simulation.py` simulates amplicon panels of 599 targets
on 10 chromosomes: 15 genes of 8 to 20 exons, 1 to 4 overlapping amplicons per
exon. Counts are Poisson; the extra-Poisson noise follows a Gauss-Markov chain
along each gene, with ρ = 0.85 between overlapping amplicons (but 0 for 10 % of
those pairs), 0.3 between exons and 0 between genes. Each gene g of each
sample carries an offset of standard deviation τ_g = τ exp(a Z_g − a²), Z_g
standard normal, so that the mean of τ_g² is τ²: a = 0 gives every gene the
same τ, a = 0.5 spreads them (τ_g from about 0.05 to 0.3 for τ = 0.15). Half
of the samples carry one CNV of 1, 2, 5 or 20 targets inside a gene, a loss
(log2 −1) or a gain (log2 0.58). Each run is segmented six ways: ρ = 0
everywhere (independent), one ρ per class (class), the default (ρ per pair,
τ_b per gene; pair), the default with one τ for all genes (common τ), with
the factor γ outside the PoN (selection), and at α = 0.01. The version of
commit 17a67be, which segmented whole chromosomes, segmented the same runs
(same seeds); both use the leave-one-out estimates of sections 8 and 9 for
the PoN members.

Fraction of the samples without CNV that get at least one breakpoint (10
runs per row; samples without CNV per row: 60, 120 and 240 for n = 12, 24
and 48):

| n | τ | a | Independent | Class | Pair | Common τ | Selection | Pair, α = 0.01 | Pair, 17a67be | Pair, α = 0.01, 17a67be |
|---|---|---|---|---|---|---|---|---|---|---|
| 12 | 0 | 0 | 0.767 | 0.233 | 0.250 | 0.250 | 0.250 | 0.100 | 0.300 | 0.133 |
| 12 | 0.07 | 0 | 0.783 | 0.233 | 0.200 | 0.200 | 0.200 | 0.100 | 0.200 | 0.133 |
| 12 | 0.15 | 0 | 0.750 | 0.217 | 0.167 | 0.217 | 0.167 | 0.100 | 0.200 | 0.083 |
| 12 | 0.15 | 0.5 | 0.717 | 0.283 | 0.250 | 0.267 | 0.250 | 0.133 | 0.333 | 0.133 |
| 24 | 0 | 0 | 0.892 | 0.267 | 0.192 | 0.192 | 0.192 | 0.092 | 0.225 | 0.117 |
| 24 | 0.07 | 0 | 0.833 | 0.233 | 0.150 | 0.167 | 0.150 | 0.050 | 0.150 | 0.067 |
| 24 | 0.15 | 0 | 0.742 | 0.300 | 0.217 | 0.233 | 0.217 | 0.100 | 0.267 | 0.108 |
| 24 | 0.15 | 0.5 | 0.767 | 0.258 | 0.200 | 0.200 | 0.200 | 0.092 | 0.258 | 0.133 |
| 48 | 0 | 0 | 0.863 | 0.233 | 0.167 | 0.167 | 0.167 | 0.046 | 0.179 | 0.058 |
| 48 | 0.07 | 0 | 0.746 | 0.212 | 0.133 | 0.146 | 0.133 | 0.075 | 0.158 | 0.075 |
| 48 | 0.15 | 0 | 0.750 | 0.225 | 0.158 | 0.167 | 0.158 | 0.075 | 0.167 | 0.075 |
| 48 | 0.15 | 0.5 | 0.754 | 0.212 | 0.150 | 0.142 | 0.150 | 0.029 | 0.163 | 0.050 |

Over the 420 samples without CNV of each scenario, with the default at
α = 0.05: 18.6 % get a breakpoint for τ = 0, 14.8 % for τ = 0.07, 17.6 % for
τ = 0.15 and 17.9 % for τ = 0.15 spread over the genes (17a67be: 20.9, 16.2,
20.0 and 21.4 %). At α = 0.01: 6.7, 7.1, 8.6 and 6.2 % (17a67be: 8.6, 8.1,
8.6 and 8.6 %). The breakpoints exceed α 3 to 4 times at α = 0.05 and 6 to 9
times at α = 0.01. With independent targets, 72 to 89 % of the samples get a
breakpoint; with one ρ per class, 21 to 30 %: the pairs whose correlation is
0 look like breakpoints. Before the leave-one-out estimates of commit
ebbc6c1, 2.5 to 22 % of the samples without CNV got a breakpoint at
α = 0.05: a member's own ratios entered the variances and
correlations of its chain, which hid its deviations (section 12).

On profiles drawn from the fitted model (part 1 of the benchmark, 4000
profiles per run), the fraction with a breakpoint is 0.036 to 0.054 for
α = 0.05 and 0.007 to 0.018 for α = 0.01 (17a67be: 0.047 to 0.071 and 0.009
to 0.018): the penalty is right for the model, and the excess on the
simulated runs is a gap between the model and the runs (next section).

Where those breakpoints fall (default, α = 0.05, all runs): with whole
chromosomes, 429 of 439 were inside genes and 10 between two genes. Within
genes, by the number of targets between the breakpoint and the nearer end of
its gene, 22 of the 367 breakpoints are 1 target from the end, 13 are 2, 79
are 3 to 5 and 253 are 6 or more: the excess is not an edge effect.

Standard deviation of t over the whole genes of the samples without CNV (1
when t is calibrated); `pair, no offset` leaves τ_b out of the standard
error:

| n | τ | a | Independent | Class | Pair | Common τ | Selection | Pair, α = 0.01 | Pair, no offset |
|---|---|---|---|---|---|---|---|---|---|
| 12 | 0 | 0 | 1.07 | 1.03 | 1.02 | 1.02 | 1.02 | 1.02 | 1.05 |
| 12 | 0.07 | 0 | 1.03 | 1.05 | 1.02 | 1.04 | 0.98 | 1.03 | 2.18 |
| 12 | 0.15 | 0 | 1.05 | 1.06 | 1.05 | 1.06 | 0.99 | 1.05 | 4.02 |
| 12 | 0.15 | 0.5 | 1.13 | 1.20 | 1.23 | 1.34 | 1.15 | 1.22 | 3.70 |
| 24 | 0 | 0 | 1.11 | 1.05 | 1.05 | 1.05 | 1.04 | 1.05 | 1.12 |
| 24 | 0.07 | 0 | 1.15 | 1.11 | 1.08 | 1.09 | 1.06 | 1.08 | 2.35 |
| 24 | 0.15 | 0 | 1.05 | 1.06 | 1.05 | 1.06 | 1.00 | 1.05 | 4.31 |
| 24 | 0.15 | 0.5 | 1.18 | 1.17 | 1.17 | 1.30 | 1.09 | 1.17 | 4.04 |
| 48 | 0 | 0 | 1.06 | 1.00 | 1.00 | 1.01 | 1.00 | 1.01 | 1.07 |
| 48 | 0.07 | 0 | 1.08 | 1.06 | 1.05 | 1.06 | 1.03 | 1.04 | 2.39 |
| 48 | 0.15 | 0 | 1.06 | 1.06 | 1.04 | 1.06 | 1.01 | 1.04 | 4.49 |
| 48 | 0.15 | 0.5 | 1.09 | 1.09 | 1.09 | 1.28 | 1.04 | 1.09 | 3.68 |

t is close to calibrated across whole genes (1.00 to 1.08 when the genes
share one τ, 1.09 to 1.23 when τ is spread; 17a67be, over the chromosomes of
one gene: 1.01 to 1.09 and 1.09 to 1.38). When the genes have different τ_g,
one τ for all of them leaves t too large (1.28 to 1.34). Without τ_b in the
standard error, t would be 2.2 to 4.5 times too large. These are the t of the
segmentation, against 0; the calls test the levels against the baseline of
each sample, with Student's t (section 10).

The offset standard deviation of each gene against its true τ_g: mean and
standard deviation of log(τ̂_g / τ_g) over the 15 genes and 10 runs (the
same for both versions):

| n | τ | a | Pair: mean | Pair: sd | Common τ: mean | Common τ: sd |
|---|---|---|---|---|---|---|
| 12 | 0.07 | 0 | −0.079 | 0.174 | −0.075 | 0.139 |
| 12 | 0.15 | 0 | −0.050 | 0.090 | −0.056 | 0.077 |
| 12 | 0.15 | 0.5 | −0.089 | 0.493 | −0.139 | 0.560 |
| 24 | 0.07 | 0 | −0.120 | 0.072 | −0.119 | 0.040 |
| 24 | 0.15 | 0 | −0.069 | 0.094 | −0.075 | 0.082 |
| 24 | 0.15 | 0.5 | −0.093 | 0.336 | −0.159 | 0.449 |
| 48 | 0.07 | 0 | −0.089 | 0.095 | −0.100 | 0.054 |
| 48 | 0.15 | 0 | −0.086 | 0.068 | −0.098 | 0.034 |
| 48 | 0.15 | 0.5 | −0.068 | 0.280 | −0.198 | 0.532 |

τ_g is 5 to 11 % too small on average. When the genes share one τ, a τ per
gene costs some precision (standard deviation of the log error 0.07 to 0.17,
against 0.03 to 0.14 with one τ); when they do not, it gains (0.28 to 0.49,
against 0.45 to 0.56) and removes the bias of one τ (−0.07 to −0.09, against
−0.14 to −0.20).

CNVs found (a segment with a reciprocal overlap of at least 50 % and the same
sign), in runs without gene offsets:

| Targets | Change | Independent | Class | Pair | Pair, α = 0.01 | Pair, exact bounds | Pair, median \|t\| | Pair, 17a67be |
|---|---|---|---|---|---|---|---|---|
| 1 | gain | 0.18 | 0.36 | 0.40 | 0.24 | 0.40 | 4.6 | 0.44 |
| 1 | loss | 0.72 | 0.82 | 0.88 | 0.77 | 0.87 | 6.7 | 0.88 |
| 2 | gain | 0.36 | 0.38 | 0.46 | 0.36 | 0.46 | 5.1 | 0.54 |
| 2 | loss | 1.00 | 1.00 | 1.00 | 0.98 | 0.98 | 8.2 | 1.00 |
| 5 | gain | 0.93 | 0.88 | 0.90 | 0.85 | 0.70 | 6.8 | 0.90 |
| 5 | loss | 1.00 | 1.00 | 1.00 | 1.00 | 0.98 | 10.5 | 1.00 |
| 20 | gain | 1.00 | 1.00 | 1.00 | 1.00 | 0.88 | 12.4 | 1.00 |
| 20 | loss | 0.98 | 1.00 | 1.00 | 1.00 | 0.92 | 21.7 | 1.00 |

40 to 60 CNVs per row (gains of 5 and 20 targets only occur with n = 24 and 48).

With ρ per pair at α = 0.05, losses (log2 −1) are found 88 % of the time when
they cover one target, always from two targets on; gains (log2 0.58) 40 % of
the time for one target, 46 % for two, 90 % for five and always for 20. The
bounds are exact for most CNVs found. Modelling the correlation helps short
events among correlated neighbours: a deviation that the neighbours do not
share is unlikely under the chain, so one-target losses are found 88 % of the
time against 72 % with independent targets. Independent targets find about
as many gains of five targets (93 % against 90 %), but at the price of a
breakpoint in 72 to 89 % of the samples without CNV. Whole chromosomes
(17a67be) found a few more gains of one or two targets (0.44 and 0.54), along
with more breakpoints in the samples without CNV.

CNVs found by the default at α = 0.05, by scenario (τ, a):

| Targets | Change | 0, 0 | 0.07, 0 | 0.15, 0 | 0.15, 0.5 | 0.15, 0 (17a67be) |
|---|---|---|---|---|---|---|
| 1 | gain | 0.40 | 0.28 | 0.22 | 0.22 | 0.24 |
| 1 | loss | 0.88 | 0.90 | 0.88 | 0.85 | 0.92 |
| 2 | gain | 0.46 | 0.52 | 0.46 | 0.54 | 0.48 |
| 2 | loss | 1.00 | 0.97 | 0.98 | 0.95 | 0.98 |
| 5 | gain | 0.90 | 0.93 | 0.72 | 0.78 | 0.72 |
| 5 | loss | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 20 | gain | 1.00 | 1.00 | 0.97 | 1.00 | 0.95 |
| 20 | loss | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

Sensitivity still falls as τ grows, although a CNV inside a gene is judged
against the rest of its gene, where the offset cancels: the gains of one
target, 0.40 for τ = 0, are found 22 % of the time for τ = 0.15, and those of
5 targets, 0.90, 72 % of the time. These are the CNVs that the segmentation
finds; the calls add the single-target test (section 10).

### What the offsets leave

- The noise within genes comes from a difference. σ_t² = s_t² − c τ_b², and
  the ρ of the chain is the z-scores' correlation minus the offsets' share.
  When τ_b² is as large as the noise, small errors of τ̂_b move ρ a lot: for
  one noise factor, dρ/dτ_b² = −s²(1 − r) / σ⁴, with r the z-scores'
  correlation. Between the exons of two simulated runs with τ = 0.15 and
  n = 48 (medians: s² = 0.041 and 0.044, σ² = 0.022, r = 0.57 and 0.58),
  10 % more τ̂² takes ρ from 0.21 and 0.22 to 0.12 and 0.15 (about 0.2 for
  the simulated noise, Poisson included). A chain that is too weakly
  correlated makes the contrasts within a
  gene look stronger than they are, hence the breakpoints inside genes. With
  τ̂_b² multiplied by 0.8 (ρ recomputed), the samples without CNV with a
  breakpoint fell from 9.7 to 1.4 % (n = 24) and from 12.5 to 4.2 % (n = 48;
  6 runs each, τ = 0.15), before the leave-one-out estimates. In runs
  simulated the same way, the differences between neighbours, where the
  offset cancels, have the variance the model predicts (observed over
  predicted, 0.89 to 0.98): the gap is at longer range. The version before
  commit 6b418c9 underestimated τ, which left part of the offsets in σ_t and
  ρ and hid the gap, at the cost of t too large across whole genes. The
  leave-one-out estimates of commit ebbc6c1 widened it: a member's chain no
  longer includes its own ratios, and 15 to 19 % of the samples without CNV
  get a breakpoint at α = 0.05 (above), all inside genes now that
  breakpoints are searched there only. The tests of the levels, with
  Student's t, keep the calls of genes and pieces of genes well below
  (section 10). To close the gap, the noise within genes could be estimated
  from contrasts in which the offset cancels (deviations of the targets from
  their gene's mean in each member), instead of by difference.
- A gene with CNVs in several members gets a large τ_b, which hides them.
  In the example run, τ_PTEN = 0.103, against 0.052 to 0.079 for the other
  genes; the members' PTEN levels include +0.65 (E22D01256T, called at 3
  copies), −0.50 (M22D01252), −0.36 (N22D01248) and +0.24 (P22D01247), of
  which one is left out at the 0.999 bound. Whether the others are CNVs or a
  gene that moves more than the others cannot be told from this run.
- Offsets taken as independent. In the example run, the means of the 5 genes
  over the 13 members correlate from −0.81 (BRCA2 and NF1) to 0.64 (KIT and
  NF1); with 13 members, |r| > 0.55 has a probability below 5 % for
  independent genes (Fisher's z [32]). BRCA2 and NF1 hold 304 of the 387
  targets, so they set the median of ratios of the normalisation [3]: when
  one moves up in a sample, the normalisation moves the other down, which may
  explain their correlation. For the segmentation, only genes of the
  same chromosome matter: PDGFRA and KIT correlate at 0.42. Offsets that
  move together make a breakpoint between them rarer, and the t of a segment
  over both larger, than the model says.
- Within genes, the halves and the quarters of the genes of the members
  differ less than the chain predicts: the median of d² / Var(d), with the
  exact variance of the difference under the chain (the offset cancels), is
  0.89 and 0.63 times that of χ² with one degree of freedom (65 and 195
  differences; 0.78 and 0.56 with the chain of the z-scores). In the example
  run, the model overstates the noise within genes at these scales, unlike
  in the simulations.

### Example run of ifCNV 0.2

The run has no BED file: the coordinates were rebuilt from the target names
(overlapping amplicons 100 bp apart, exons 3 kb apart, genes 1 Mb apart), so
the distance classes are approximate. Each of the 5 genes is a block. "Was"
gives the values of the segmentation of whole chromosomes (commit 17a67be),
with the same other stages.

- Correlation of the z-scores: 0.83 for the class `overlap` (the amplicons of
  an exon; 250 pairs, spread 1.09 on Fisher's scale, weight 0.92), 0.30 for
  the other pairs (133 pairs, weight 0.74). β = 15.4, was 14.8.
- Offsets: τ_b = 0.079 for PDGFRA, 0.069 for KIT, 0.103 for PTEN, 0.072 for
  BRCA2 and 0.052 for NF1 (0.090, 0.071, 0.130, 0.072 and 0.047 from each
  block alone); prior with d0 = 7.7 degrees of freedom and s0 = 0.067. One
  member is left out of PTEN, one of BRCA2.
- PoN members with a breakpoint: 7 of 13, as with whole chromosomes (2 before
  the leave-one-out estimates of section 8, with which each member is
  segmented against estimates that leave out its own ratios). Two cut out a
  loss: BRCA2 exons 2-3 in X22D01254 (3 targets, log2 −0.88, t = −5.2) and
  NF1 exons 15-18 in D22D01259T (8 targets, −0.37, t = −3.7). The five others
  cut a gene into pieces whose levels differ by 0.02 to 0.68 (BRCA2 in
  P22D01246: −0.12 and −0.14), the excess of breakpoints inside genes of the
  simulations (below).
- Whole genes: the gain of 4q12 is one segment per gene, where it was one
  segment over PDGFRA and KIT: PDGFRA at log2 2.01 (t = 18.1) and KIT at 1.83
  (20.6) in N22D01242, was 1.90 (27.4); 1.35 (12.7) and 1.41 (16.4) in
  P22D01262, was 1.39 (20.7); 1.41 (12.0) and 1.22 (13.2) in N22D01235, was
  1.29 (17.8). The calls of the two genes of N22D01242, both at 6 copies, are
  merged (section 10).
- Other segments with |t| ≥ 4: BRCA2 exon 2 lost in D22D01255T (one target,
  −4.97, t = −7.3), and in X22D00867, whose noise factor is 6.6, losses of
  BRCA2 exons 2-3 (−2.71, t = −4.2), exon 11 (two targets, −5.85, −6.4) and
  NF1 exon 43 (two targets, −4.60, −4.9). X22D00867 has 8 breakpoints: the
  calling stage flags the calls of such samples `noisy` (section 10).
  P22D01258 has 4.
- Residual autocorrelation: −0.10 to 0.16.

### ifCNV 0.2 options for this stage

ifCNV 0.2 has no segmentation: within an aberrant sample, a one-dimensional
Isolation Forest flags targets, and a localisation score (`-sT`) summarises
them per region. Version 2 replaces both with this stage. Its options:
`--alpha` (of which the breakpoints get a third or a quarter, section 10), `--simulations`
(number of simulated profiles) and `--seed` (shared with the Isolation
Forest).

## 10. Calls (stage 5)

`ifcnv call` now goes on to the calls. It adds `calls.tsv` (one row per
call), one VCF file per sample in `vcf/`, `genes.tsv` (the level of every
gene of every sample), `samples.tsv` (the baseline, the tests and the flags of
each sample), with `--genome`, `arms.tsv` (the test of every covered
chromosome arm of every sample) and, to `segments.tsv`, the test of each
segment against the baseline of its sample (`log2_recentred`,
`se_recentred`, `t_recentred`, `df_recentred`, `offset_members`,
`p_adjusted`, `significant`). The option
`--profile` (`germline` or `somatic`) is required. Under `results`,
`provenance_call.json` records the number of calls, of samples with a call
and of PoN members with a call.

### Error rate of a sample

A laboratory reports each sample on its own: the error that matters is a
call in a sample without CNV, whose probability is set by `--alpha` (0.05 by
default). It is split in F equal parts (Bonferroni [38]): F = 3, or 4 when
the panel covers a chromosome arm (below).

- breakpoints: the penalty of the segmentation gives a sample without CNV a
  breakpoint within a gene with probability α/F (section 9);
- levels of units: the units of a sample are its genes, whole, and the
  pieces of the genes in which it has a breakpoint. Each unit is tested
  against the baseline of the sample, with Bonferroni over its K units,
  p_adjusted = min(1, FKp);
- single targets: each target of a run of neutral targets is tested against
  the others, with Bonferroni over the n targets tested, p_adjusted =
  min(1, Fnp);
- arms, when the panel covers one: the level of each covered arm is tested
  against the baseline, with Bonferroni over the A arms tested in the
  sample, p_adjusted = min(1, FAp).

In a sample without CNV, the segmentation finds no breakpoint with
probability 1 − α/F. Its units are then its genes, fixed in advance, and
each family of tests makes a false call with probability α/F at most: a
false call has probability α at most. The argument holds under the noise
model of sections 8 and 9, estimated from the PoN members. The simulations
below check it on counts: a sample without CNV gets a call about twice as
often as α, because estimates of the model are taken as better known than
they are (the degrees of freedom of the variances of single targets, the
estimates behind the penalty). In runs of 48, the samples outside the PoN
get calls 1.7 to 1.8 times as often as the members: their gene offsets are
larger than those of the members the offset variances are estimated from.
In a sample with breakpoints, the pieces are chosen from the data that test
them, and their tests are optimistic [40]: `p_adjusted` then ranks the calls
of that sample rather than giving their error rate. The penalty needs at
least 5 simulated profiles above it: `--simulations` is 1000 by default, or
5F/α if that is more (1500 for α = 0.01 without arms, 2000 with).

The tests of a sample are few (a few segments, a few hundred targets), and
the error to avoid is a false call in a patient's report, not a share of
false calls over the run: hence a family-wise error rate rather than a false
discovery rate [25].

### Baseline

The median-of-ratios normalisation centres each sample on its median target
(section 6), which a large CNV moves (N22D01242: −0.09 outside 4q12). Each
sample is therefore centred again on its own neutral targets, as CNVkit's
`call --center` does [20, 41]:

- The baseline of a sample is the level (below) of its autosomal units that
  are neither significant nor on a significant arm.
- It is found by iteration. The first one leaves out the units that are
  significant against 0, by the t of section 9 with the same Bonferroni
  correction. Every unit and covered arm is tested against it, the baseline
  is computed again without the significant ones, and so on until they no
  longer change (`converged`; after 10 iterations, the flag `unstable`).
- `neutral_share` is the share of the autosomal targets of the sample that
  make its baseline. Below 0.5, the sample gets the flag `baseline`: most of
  its targets are in significant segments, and its copy numbers rest on the
  others.
- X and Y targets never enter the baseline; they are tested against it, with
  their own ploidy (below).
- A sample left without any autosomal neutral target is tested against 0
  (flag `uncentred`).

### Level of a unit

The level of a set of targets in a sample is the generalised least squares
(GLS) mean of the model of section 9. In each block b, the part of the set
has the GLS mean cw_b/cc_b, whose noise has the variance 1/cc_b, and the
offset of the block adds τ_b². The parts are weighted by
ω_b = 1/(1/cc_b + τ_b²), scaled to sum to 1. A unit S (or an arm, or units
merged into a call) is compared with the baseline B by the contrast
L = level(S) − level(B). Its variance is the
noise of both levels plus v, the variance of d′o: o are the offsets of the
blocks and d the differences between the weights of the blocks in S and in
B.

- v is measured on the PoN members, the tested sample left out. Applied to
  their GLS means over whole blocks, whose noise is small, the weights d give
  d′o_i plus a known noise N_i; v is the maximum likelihood estimate under
  L_i ~ N(0, N_i + v). The offset model would give v = Σ d_b² τ_b². Its τ_b²,
  however, are variances of log2 ratios, and the ratios of a sample share its
  size factor, so that the offsets of its blocks are correlated (a large gene
  moves the median). Measured on the members, v keeps these correlations.
- A member with a CNV in S or B would inflate v. Members beyond the 99.9 %
  quantile of their distribution are left out, in one pass, under a starting
  value of v: the larger of a robust estimate (the median of L_i², divided by
  0.455, the median of χ²₁, minus the median noise) and the model's
  Σ d_b² τ_b². A first version trimmed again with each new estimate. When the
  start was low by chance, that dropped legitimate members and biased v
  down: in `benchmarks/offset_variance_simulation.py`
  (10 to 40 members), the false calls of one level test reached 1.17 to 2.11
  times the nominal rate, against 0.90 to 1.02 with one pass from the model's
  value, and 0.97 to 1.19 from half of it. With offsets small against the
  noise (v = 0.0005, noise 0.0008), all are conservative (0.43 to 0.46).
- With fewer than 5 members, before or after the trimming, v is the model's.
- L is tested with Student's t. Its degrees of freedom combine those of v and
  those of the noise variance N (Satterthwaite [39]):
  df = (N + v)² / (N²/df_N + 1/(2I)), I being the Fisher information of v.
- The variance of each target is estimated on df_t degrees of freedom: those
  of its PoN members plus those of the prior (section 8; 12 + 5.7 for most
  targets of the example run), one fewer for a member, whose own ratio is
  left out. The GLS mean of a part weighs target t by
  c_t = (S⁻¹1)_t / 1′S⁻¹1, and its noise variance changes by c_t times the
  relative change of the variance of target t (the weights minimise it:
  envelope theorem). Hence df_N = 1/Σ c_t²/df_t: df_t for one target, more
  for a long part, and the parts of the blocks add up as in Satterthwaite's
  formula. Under the chain, S⁻¹1 has two terms per target, and these sums
  come from cumulative sums.
- A whole gene, whose variance is mostly offset, gets about as many degrees
  of freedom as there are members (median 12 in the example run, with 13
  members); a piece of one target, about as many as its target (12 and 20
  for the two of the example run, whose targets have 17.7); a longer piece,
  more. Strongly correlated neighbours of unequal noise can give some
  targets negative GLS weights, and a piece fewer degrees of freedom than
  any of its targets (with weights of one sign, df_N is at least the
  smallest df_t): the noise variance of six targets of BRCA2 in P22D01257,
  whose targets have 16.7, has 3.8 (5.7 for the contrast, with the offset
  variance), and that of three targets of BRCA2 in X22D00867, 2.3 (2.5).

### Chromosome arms

A change of a whole chromosome arm moves all its genes by the same amount,
often too little for any of them alone: a gain of one copy in 40 % of the
cells is a log2 ratio of log2(1.2) = 0.26, and the gain of chromosome 7 of
section 13 is found from its genes in 1 % of the runs. Its genes together
carry more evidence. With `--genome hg19` or `--genome hg38`, the calls
also test the level of the arms that the panel covers (`ifcnv.arms`). The
panels of a few dozen genes cover none: the targets of the tumour panel of
section 13 span at most 38 % of an arm (19p; 7q, 24 %), those of a panel
of 31 genes of amyotrophic lateral sclerosis at most 31 % (5q). A panel
with a backbone of probes spread along the chromosomes covers its arms.

- The arms come from the cytoBand tables of the UCSC Genome Browser [62]:
  the p arm of a chromosome runs from its start to its centromere, the start
  of its q11 band, and the q arm from there to its end. A target belongs to
  the arm on which it starts, so that each arm is a run of consecutive
  targets.
- An arm is covered when its targets span more than half of its length
  (`min_arm_coverage`, as the minimum breadth of coverage of ASCETS, 0.5 by
  default [63]) and come from at least two genes: with one gene, the test of
  the arm would be that of the gene.
- The level of an arm is that of its units that are not significant, when
  they come from two genes or more, against the baseline without the arm.
  A focal change, significant on its own, stays out of the level of its arm:
  an amplified EGFR does not make chromosome 7p gained.
- The arms take a fourth part of α (F = 4), with Bonferroni over the arms
  tested in the sample; the other parts shrink from α/3 to α/4. A panel
  that covers no arm keeps F = 3. The arms are found from the targets and
  the genome alone, before the segmentation, whose penalty needs F.
- A significant arm leaves the baseline, as a significant unit does, and
  the baseline is found again.
- `arms.tsv` gives the test of every covered arm of every sample: its span
  and coverage, its units (all and significant), the targets and genes of
  its level, the level against the baseline, its standard error, t,
  degrees of freedom and `p_adjusted`, and whether it is significant.

### Single targets

The segmentation misses most changes of one target: one amplicon needs a
deviation above √(2β) ≈ 5 times its standard deviation given its neighbours
(section 9). Single targets are therefore tested apart, within each run of
targets of one block outside significant units. Under the chain of the
noise model, x = μ1 + δe_i + noise for target i of the run. The GLS estimate
of δ with μ free is e_i′Mx / e_i′Me_i, with M = Q − Q11′Q/1′Q1 and Q the
inverse covariance of the run, and its variance is 1/e_i′Me_i. The offset
of the block is in μ and cancels. The whitening of the chain has two
non-zero terms per column, so that all the targets of a run cost O(n). Runs
of one target are not tested.

The estimate over its standard error is compared with Student's t on the
degrees of freedom of the target's variance (df_t, above). A target is
called when min(1, Fnp) < α, n being the number of targets tested in the
sample, and its state is not neutral (flag `single_target`). Bonferroni puts
the threshold far in the tail, where the uncertainty of an estimated
variance matters most: for 600 targets and α = 0.05, |z| > 4.19 under the
normal distribution, |t| > 5.40 with 20 degrees of freedom. A first version
used the normal distribution: in simulated runs of 12 samples, 8 to 21 % of
the samples without CNV then had a false single-target call at α = 0.05,
against at most α/3 = 1.7 % with Student's t (below).

No Isolation Forest is used here. `benchmarks/single_target_forest.py`
compares both on the same input, standard normal residuals of 387 targets
(the example run), whose variances are known:

- One forest fitted on the residuals of a whole run (22 samples) cannot be
  calibrated: its score rises with |z| up to the largest value it was fitted
  on (3.9), then stays at 0.758 for every |z| from 3.5 to 12. A change at 4
  standard deviations and one at 12 get the same score.
- One forest per sample, as ifCNV 0.2 fits, can be calibrated by simulation:
  its threshold is the 1 − α/3 quantile of the highest score of a sample
  without CNV. It then finds fewer changes than the z-test at the same error
  rate, with the settings of ifCNV 0.2 (100 trees of 256 targets) as with
  500 trees of all the targets. The table gives the fraction of samples in
  which one target of expected residual −d is called (150 simulated samples
  per cell for the forests; exact for the z-test). One heterozygous deletion
  of an amplicon of noise 0.24 between uncorrelated neighbours is a residual
  of about 4.2 (section 9).

| d | 3.5 | 4 | 4.5 | 5 | 6 |
|---|---|---|---|---|---|
| Forest, 100 trees of 256 targets | 0.16 | 0.37 | 0.50 | 0.67 | 0.87 |
| Forest, 500 trees of all the targets | 0.18 | 0.38 | 0.43 | 0.65 | 0.91 |
| z-test, \|z\| > 4.09 | 0.28 | 0.46 | 0.66 | 0.82 | 0.97 |

A forest per sample also costs 0.07 to 0.35 s, and its calibration 400 fits
per run. The isolation score ranks the targets of a sample; the residual of
the noise model ranks them too, and has the known null distribution that the
error rate needs.

### States

Germline profile:

- The copy number is P·2^m, m being the level against the baseline and P = 2,
  or 1 for X and Y in the samples of the low X group (section 7).
- `cn` is the nearest integer: 0 below 0.5 copies, at most 6 (`max_copies`,
  which stands for 6 copies or more). `cn_probability` is the probability that
  the true copy number rounds to `cn`, under a flat prior on the log2 level;
  `copy_number_low` and `copy_number_high` give the 95 % interval.
- `intermediate`: below 6 copies, more than 0.25 copies from `cn`, with a 95 %
  interval that excludes it. A mosaic or subclonal change, a change of part
  of the unit, or a wrong baseline.
- The state is `deep_deletion` (cn 0), `loss` (cn < P), `neutral` (cn = P,
  not intermediate), `gain` (cn < 2P) or `amplification`. An intermediate
  change with cn = P is a loss or a gain by its sign. Neutral units and
  arms are not called.

Somatic profile, with an optional purity per sample (`--purity`: a TSV file
with the columns `sample` and `purity`, in (0, 1]; samples not listed get 1):

- A fraction p of tumour cells of ratio r, and 1 − p of normal cells, give
  2^m = pr + (1 − p): the ratio of the tumour cells is r = (2^m − (1 − p))/p,
  as with CNVkit's `call --purity` [41].
- The class comes from thresholds on log2(r) (`--thresholds`, CNVkit's
  defaults −1.1, −0.25, 0.2 and 0.7 [41], which its documentation describes
  as safe for a tumour purity of at least 30 %): up to the first,
  `deep_deletion`; up to the second, `loss`; up to the third, `neutral`; up to
  the fourth, `gain`; above, `amplification`.
- `copy_number` is P·max(r, 0); `cn` is left empty.

### Merging, genes and annotation

- Adjacent called units of a chromosome in the same state (germline: the
  same cn; somatic: the same class) are merged and tested again as one set,
  as are the two arms of a chromosome. Their `p_adjusted` is the largest of
  their parts. The calls of genes stay beside the call of their arm.
- `source` says which test made the call: `gene` (whole genes), `segment`
  (pieces of genes, between breakpoints, perhaps merged with whole genes),
  `arm` or `target` (a single target).
- `genes` and `exons` come from the target names (`--region-field`,
  `--exon-field`): the first and last exon of each gene of the call. With
  `--annotation`, a BED file whose fourth column names features,
  `annotation` lists the features that overlap the call (beyond 20, the
  first and the last).
- `genes.tsv` gives the level of every gene (the targets of one region) of
  every sample against its final baseline, called or not.

### Flags and filters

A sample's flags go on all its calls: `noisy` (a noise factor above
`--max-noise-factor`, 2 by default), `pon_member`, `unstable` and `baseline`.
A call can add `uncentred`, `intermediate`, `single_target`, `hypervariable`
(more than half of its targets are hypervariable, section 8) and `recurrent`:
at least `--recurrent-samples` samples (3) carry a call of the same type
that overlaps it by at least 50 % of the targets of each, the reciprocal
overlap used to match CNV calls [42]. A recurrent call can be an artefact
repeated across samples, such as an allele dropout under a primer [43, 44],
a common CNV, or a recurrent change. `noisy`, `hypervariable`, `recurrent`,
`baseline`, `unstable` and `uncentred` are the filters of the VCF files: a
call without any of them passes.

### VCF files

One file per sample in `vcf/` (`--no-vcf` to skip them), in VCF 4.4
[45, 46]:

- `<DEL>` or `<DUP>`, with `SVCLAIM=D`: a claim on the depth, not on the
  breakpoints. POS is the base before the first target (its BED start), END
  the last base of the last target, and SVLEN = END − POS.
- `IMPRECISE`, with `CIPOS` and `CIEND` reaching the neighbouring targets:
  the breakpoints lie somewhere between them and the call.
- QUAL is −10 log10(p_adjusted), at most 999.
- INFO: `LOG2`, `SE`, `TARGETS`, `GENES`, `ARM` (the arms of its targets,
  with `--genome`), `EXONS`, `SOURCE` (gene, segment, arm or target),
  `CLASS`, `FLAGS`.
- FORMAT: `CN`, `CICN` (the 95 % interval) and, germline profile, `CNQ`
  (−10 log10(1 − cn_probability)). No GT, which a copy number does not give.
- REF is N, or the reference base with `--fasta`, which also gives the
  lengths of the contigs.

### Simulations

`benchmarks/call_simulation.py` runs the whole pipeline, as `ifcnv call
--profile germline` does, on the simulated panels of section 9: 599
amplicons in 15 genes on 10 chromosomes, with correlated noise along genes
and gene offsets of standard deviation τ = 0, 0.07 or 0.15 (the same in
every gene, or spread between genes: τ_b = τe^(0.5Z − 0.25)). Half of the
samples carry one CNV: 1, 2, 3, 5 or 10 targets inside a gene, or a whole
gene, lost (log2 −1) or gained (+0.58). There are 20 runs per scenario and
run size (12, 24 and 48 samples). The panel covers no chromosome arm
(F = 3). The table compares the calls with those of commit 17a67be, which
segmented whole chromosomes and tested their segments (same runs).

Samples without CNV with a breakpoint or a call (all scenarios):

| Samples | α | Breakpoint, PoN members | Call, PoN members | Breakpoint, outside the PoN | Call, outside the PoN | Call, all | Call, all, 17a67be |
|---|---|---|---|---|---|---|---|
| 12 | 0.05 | 0.165 | 0.097 | 0.117 | 0.086 | 0.094 | 0.100 |
| 12 | 0.01 | 0.080 | 0.043 | 0.055 | 0.039 | 0.042 | 0.031 |
| 24 | 0.05 | 0.100 | 0.107 | 0.067 | 0.129 | 0.111 | 0.101 |
| 24 | 0.01 | 0.055 | 0.040 | 0.012 | 0.031 | 0.038 | 0.034 |
| 48 | 0.05 | 0.075 | 0.081 | 0.056 | 0.140 | 0.089 | 0.091 |
| 48 | 0.01 | 0.038 | 0.034 | 0.028 | 0.060 | 0.037 | 0.033 |

- A sample without CNV gets a call about twice as often as α: 0.089 to
  0.111 at α = 0.05 and 0.037 to 0.042 at α = 0.01 (17a67be: 0.091 to 0.101
  and 0.031 to 0.034). The PoN members and the samples outside the PoN get
  calls at similar rates in runs of 12 and 24 samples; outside the PoN, 1.7
  to 1.8 times as often in runs of 48. Before the leave-one-out estimates of
  sections 8 and 9, the members got a call at 0.005 to 0.043, and the
  samples outside the PoN at 0.055 to 0.215 (4 to 9 times α): a member's own
  ratios entered the variances and correlations it was tested against,
  which hid its chance deviations along with its CNVs (section 12).
- About half of the calls come from single targets, whose share is α/3
  (0.017 at α = 0.05): 0.034 to 0.063 of the members and 0.016 to 0.040 of
  the samples outside the PoN get one, and 0.079 to 0.096 of all the
  samples when every gene has τ = 0.15. The variance of a target is
  moderated with a prior fitted on the variances of the members' ratios,
  which include the gene offsets; the noise within genes, which the
  single-target test uses, is what remains once the offset variance is
  subtracted (section 9). An offset shared by the targets of a gene makes
  their total variances alike, and the prior's degrees of freedom d0 grow
  with τ: in runs of 24 samples without CNV
  (`benchmarks/single_target_tail.py`, 10 runs per τ), 7 to 16 at τ = 0,
  14 to 22 at τ = 0.07 and 22 to 94 at τ = 0.15. The noise within genes does
  not become more alike, so its variances get too many degrees of freedom:
  the p-values of the single-target tests below 10⁻⁴ are 1.3 to 2.3 times
  as many as expected at τ ≤ 0.07 and 3.4 to 5.6 times at τ = 0.15. With
  the degrees of freedom of the target's own variance (n − 2 for a member,
  n − 1 otherwise), they are 0.7 to 1.8 times as many. Fitting the prior on
  the noise within genes (the deviations from the gene's mean, in which the
  offset cancels) would correct it; it is not implemented.
- Genes and pieces of genes: 0.032 to 0.062 of the members and 0.070 to
  0.104 of the samples outside the PoN get a call at α = 0.05. The members'
  breakpoints exceed α/3 by 4.5 to 9.9 times at α = 0.05 (1.6 to 3.2 times
  before the leave-one-out estimates): the penalty is calibrated on profiles
  drawn from the fitted model, whose estimates it takes as exact, while each
  member is now segmented with estimates that leave out its own ratios
  (section 9, What the offsets leave). The tests of the levels, with
  Student's t, keep the calls well below the breakpoints.
- On the whole genes of the samples without CNV, the sum of t² over its
  expectation df/(df − 2) is 0.89 to 1.04 for the members and 1.3 to 1.9
  outside the PoN when τ > 0 (without offsets, 0.68 to 0.92: an offset
  variance estimated at 0 or above is then conservative), as with whole
  chromosomes. The samples
  outside the PoN are those that the Isolation Forest left out (section 7),
  among them those whose gene offsets chance made large, and the offset
  variances are estimated on the members. Estimating them on all the
  samples (robustly), a factor of the offsets outside the PoN (section 9,
  off by default), or a calibration of their tests that simulates the
  selection would address it; none is implemented. Calls outside the PoN
  carry no flag: these samples are where CNVs are expected, as in ifCNV
  0.2, which calls the aberrant samples only.

CNVs found (a call of the right type that overlaps the CNV by at least 50 %
of the targets of each), all scenarios and run sizes:

| CNV | Loss, α = 0.05 | Loss, α = 0.01 | Gain, α = 0.05 | Gain, α = 0.01 | Loss, α = 0.05, 17a67be | Gain, α = 0.05, 17a67be |
|---|---|---|---|---|---|---|
| 1 target | 0.92 | 0.88 | 0.48 | 0.36 | 0.93 | 0.48 |
| 2 targets | 0.95 | 0.91 | 0.35 | 0.24 | 0.95 | 0.36 |
| 3 targets | 0.92 | 0.89 | 0.47 | 0.35 | 0.93 | 0.49 |
| 5 targets | 0.97 | 0.94 | 0.60 | 0.50 | 0.97 | 0.63 |
| 10 targets | 0.98 | 0.97 | 0.75 | 0.61 | 0.98 | 0.77 |
| Whole gene | 0.97 | 0.94 | 0.81 | 0.71 | 0.95 | 0.72 |

- The whole genes are found more often than with whole chromosomes (gains
  0.81 against 0.72 at α = 0.05, 0.71 against 0.64 at α = 0.01): a gene is
  now a unit, tested whether or not the segmentation puts breakpoints at its
  ends. The CNVs inside genes are found about as often (within 0.03).

- Before the leave-one-out estimates, at α = 0.05, losses of 1 to 3
  targets were found in 49 to 81 % of the runs of 12 and 24 samples and in
  84 to 91 % of the runs of 48; gains of 1 to 3 targets in 10 to 29 % and 28
  to 38 %.
- Gains are found less often than losses: log2(3/2) = 0.58 is 58 % of the
  shift of a loss. In small runs, the variances of the targets have fewer
  degrees of freedom, and Student's t raises the thresholds.
- Gene offsets as large as the change hide it: a whole-gene gain is found in
  all the runs at τ ≤ 0.07, and in 56 % at τ = 0.15 in every gene (69 % when
  τ is spread between genes), where the gain is 3.9 standard deviations of
  an offset (17a67be: 31 and 61 %).
- At α = 0.05, 4 to 18 % of the samples with a CNV also get a call
  elsewhere (5 to 19 % with whole chromosomes, 2 to 14 % before the
  leave-one-out estimates).
- A run of 48 samples takes about 1.7 s: 1.0 s for the normalisation, the
  PoN and the noise model, 0.3 s for the segmentation and 0.3 s for the
  calls (17a67be: 2.3 s, with 0.8 s for the segmentation and 0.5 s for the
  calls). Both were measured while other benchmarks ran on the same
  machine.

### Example run of ifCNV 0.2

The command takes about 3 s from the count matrix to the VCF files, the
limits of detection (section 12) included. It makes 24 calls in 13 of the 22
samples; 10 pass the filters (with whole chromosomes, commit 17a67be: 23
calls, 9 passing).

- The changes that ifCNV 0.2 reports (`examples/output_chromArm`) are
  called: 4q12 (PDGFRA and KIT, 61 targets) amplified in N22D01242 (log2
  1.96, 7.8 copies: cn 6, "6 or more"; the two genes, both at cn 6, make one
  call) and in P22D01262 (PDGFRA 1.45, 5.5 copies, cn 5; KIT 1.51, 5.7
  copies, cn 6: two calls), and PTEN lost on both copies in N22D01242
  (−2.53, 0.35 copies). N22D01235 also carries the 4q12 amplification
  (PDGFRA 1.34, 5.1 copies; KIT 1.16, 4.5 copies), with a loss of BRCA2
  (−0.72, 1.2 copies).
- The three KIT calls are `recurrent`. The PDGFRA calls of N22D01235 and
  P22D01262 are not: their 27 targets are less than half of the 61 of the
  merged call of N22D01242, which the reciprocal overlap requires. With
  whole chromosomes, the three calls spanned both genes and were all
  recurrent.
- N22D01235 is flagged `baseline`: its baseline rests on PTEN and NF1, 48 %
  of its autosomal targets, each tested against the other. Its loss of PTEN
  (−0.77, 1.2 copies), called with whole chromosomes, is not called: with
  PDGFRA and KIT apart, the sample has five units instead of four, and
  p_adjusted is 0.051 instead of 0.040. D22D01243T, whose baseline rests on
  64 % of its autosomal targets, has a gain of BRCA2 (0.95, 3.9 copies).
- Short changes: BRCA2 exon 2 lost on both copies in D22D01255T (one target,
  −5.00) and BRCA2 exons 19-20 lost in P22D01258 (3 targets, −0.83). The
  loss of PTEN exon 1 in P22D01258 (one target, −0.76), called with the
  normal distribution, is not called with Student's t.
- PoN members with a call, 5 of 13: D22D01253T (BRCA2, +0.58, 3.0 copies),
  X22D01254 (BRCA2 exons 2-3, 3 targets, −0.93), D22D01259T (NF1 exons
  15-18, 8 targets, −0.37, 1.5 copies, `intermediate`), E22D01256T (PTEN,
  22 targets, +0.65, 3.1 copies) and P22D01257 (BRCA2 exon 27, one target,
  −0.66, `intermediate`). The last two come with the leave-one-out
  estimates of sections 8 and 9: E22D01256T's PTEN was at t = 2.9 while its
  own ratios entered its variances and correlations.
- The three noisy samples, of noise factors 3.3 to 6.7, have 9 calls, all
  `noisy`: P22D01234 1 and X22D00867 8, among which four single targets of
  BRCA2 exon 11, from −6.78 to +6.78, and a gain of NF1 exons 11-42 (97
  targets, +1.13).

The true copy numbers of these samples are not known: agreeing with ifCNV
0.2 is not a validation.

### ifCNV 0.2 options for this stage

ifCNV 0.2 reports the regions of aberrant samples whose localisation score is
above `-sT` (10), from the targets that a one-dimensional Isolation Forest of
contamination `-ct` (0.05) flags; `-sv` saves them. Version 2 replaces them
with `--alpha`, `--profile`, `--purity`, `--thresholds`,
`--max-noise-factor`, `--recurrent-samples`, `--annotation`,
`--exon-field` and `--vcf`.

## 11. Report (stage 6)

`ifcnv call` writes `report.html` (`--no-report` to skip it). The report
shows the results of the run for review. It computes nothing: every value
comes from the stages above, and the TSV and VCF files remain the outputs to
keep and to parse.

### One file, no network

ifCNV 0.2 writes `run.html` and one page per CNV, each with plotly.js
embedded, next to a copied `ressources` folder: 13 MB for the three CNVs of
its example (`examples/output_chromArm`, 3.7 MB per CNV page). Version 2
writes one file that carries its data and its code, and draws its charts on
HTML canvas elements, without a library. It makes no network request, so it
opens offline, can be attached to a record or archived with the run, and
does not depend on a server that may change.

| Run | Samples | Targets | Size | Opened in |
|---|---|---|---|---|
| Small synthetic run: 4 chromosomes, 12 genes of 10 targets | 16 | 120 | 0.30 MB | 0.08 s |
| Example run of ifCNV 0.2 | 32 (22 analysed) | 388 (387 analysed) | 0.55 MB | 0.11 s |
| Large synthetic run: 22 autosomes, genes of 20 targets | 48 | 20,000 | 11.7 MB | 0.3 s |

Times measured in headless Chromium (Playwright), the only browser the
report has been tested in. With 20,000 targets, changing sample redraws both
charts in about 10 ms. The size grows with samples × targets, about 12 bytes
per target and sample: log2 ratios are rounded to 3 decimals and z-scores to
1 in the page only. The table of limits of detection (section 12) adds about
115 bytes per exon and sample, up to 100,000 rows (about 12 MB); past them,
it is left to `lod.tsv`, and the page gives the number of exons of each
sample in each status: so for the large synthetic run, whose table has
960,000 rows.

The data are embedded as JSON in a `<script type="application/json">`
element, with `<`, `>` and `&` written as `\u003c`, `\u003e` and `\u0026`.
The HTML standard restricts the sequences `<!--`, `<script` and `</script`
in the text of a script element and advises escaping them [47]; with this
escaping, no sample or target name can end the element. The page inserts
names as text (`textContent`), never as HTML [48]. `tests/test_report.py`
checks both, and that the page refers to no external resource.

### Content

- **Summary**: samples and targets analysed, size of the panel of normals,
  calls and how many pass the filters.
- **Calls**: one row per call, sortable, filtered by sample, by PASS and by
  text (gene, exon, flag). The columns needed to read a call come first, so
  that they stay in view on a narrow screen. Selecting a call shows its
  sample and its region.
- **Profile of a sample**: the log2 ratio of each target against the
  baseline of the sample (section 10), in genomic order, with its units
  (genes and pieces of genes, sections 9 and 10) and the calls. The vertical scale is the same for every
  sample, −2 to 1.5 in the germline profile and −2.5 to 2.5 in the somatic
  profile, so that profiles compare from one sample to the next. It widens
  to the levels of the calls of the sample, up to −4 and 3, so that an
  amplification or a loss of both copies keeps its height; values beyond
  the scale are drawn as triangles at the edge. In the germline profile,
  dashed lines mark one and three copies (log2 ratios −1 and
  log2(3/2) = 0.58).
- **Limits of detection** (germline profile, section 12): for the selected
  sample, the exons that are neither negative nor in a call (or all of them),
  with the power and the limit of detection of a deletion and of a
  duplication, the likelihood ratio, the status and what limits the power.
  Selecting an exon shows its region. Past 100,000 rows in the run, only the
  number of exons in each status.
- **Region**: the genes of the selected call, or of a target clicked in the
  profile, with 3 targets on each side (at most 400 targets), in every sample
  of the run: the sample as a thick line, the other samples as thin grey
  lines. A change specific to the sample stands apart from the variation of
  the run at these targets.
- **Quality control**: status, counts, membership of the panel of normals,
  anomaly score, noise factor and calls of each sample; targets left out;
  hypervariable targets.
- **Run**: version, command line, input files with their SHA-256, panel of
  normals, priors, breakpoint penalty and settings, from
  `provenance_call.json`.

Losses are red and gains blue. Colour is never the only cue: the table and
the title of a chart name the change, and the values of each point are in
its tooltip. The calls that do not pass the filters are drawn lighter, with
hollow points. Each chart has a table of its values (segments of the sample,
values of the region) and answers the keyboard: the arrow keys move from
target to target (with Shift, by 10), Enter shows the gene of a target in
the profile, Escape hides the values. The page follows the light or dark
colour scheme of the system.

### Limits

- The profile draws every target of the sample: 20,000 targets remain
  readable as a cloud, but single-target changes are then easier to find in
  the table of calls than in the chart.
- The report has been tested in Chromium only.

## 12. Limits of detection (per exon)

`ifcnv call` writes `lod.tsv` in the germline profile (`--no-lod` to skip
it; `--lod-level`, 0.95 by default) and adds four columns to `samples.tsv`:
`lod_units` (exons evaluated), `negative_del` and `negative_dup` (exons
negative for that change) and `suggestive` (exons whose level favours a
change). Nothing is refitted: every term comes from the noise model, the
segmentation and the calls of the run.

### Question

A sample without a call at an exon says nothing by itself: the exon may be
normal, or carry a change that the run could not see. For each sample and
each exon, the module gives the probability that a heterozygous deletion or
duplication of that exon alone (P − 1 or P + 1 copies, P being the normal
copy number) is called, and the limit of detection: the copy number called
with probability 95 %, in the sense of the limit of detection of clinical
chemistry [52]. These are probabilities before the observation; the
likelihood ratio below reads the observed level.

### Exons

An exon is a run of consecutive targets with the same chromosome, region
(gene), exon (`--exon-field`) and block (section 9). A target whose name
gives no exon is a unit of its own.

### The two routes of a call

A change of the exon is called by either route of section 10.

- **Single target.** In the piece of quiet targets that holds target i of
  the exon, the estimate of its shift, e_i′Mx / e_i′Me_i (section 10), has
  mean d g_i when every target of the exon E is shifted by d, with
  g_i = e_i′M1_E / e_i′Me_i: the other targets of the exon, shifted too and
  correlated with i, absorb part of the shift. Q being tridiagonal, g_i only
  involves the neighbours of i within E. The target is called when the
  estimate exceeds q times its estimated standard error, q being the
  Bonferroni quantile of Student's t of section 10, and the bound of the
  neutral band. The variance being estimated on df_t degrees of freedom,
  the probability is averaged over 32 nodes of its χ² distribution (the
  midpoints of classes of equal probability). The exon is called by this
  route when one of its targets is: the most likely one is counted.
- **Breakpoints, then the level.** The piece [S, T] of its gene that holds
  the exon [a, b] (the whole gene, when the sample has no breakpoint in it)
  is cut into [S, a − 1], [a, b] and [b + 1, T]: k = 0, 1 or 2 breakpoints
  (none for a gene of one exon, one for an exon at an end of its gene), each
  costing β plus its cut cost (section 9). On the profile of a unit shift of
  the exon, without noise, the three pieces cost nothing, and the gain of
  −2 log likelihood is the cost λ of [S, T] on that profile: the exon
  against its neighbours, the offset of the gene cancelled. A shift d gives
  the gain a noncentral χ² distribution with k degrees of freedom and
  noncentrality d²λ, which must exceed kβ plus the cut costs. The level of
  the exon is then tested against the baseline of the sample (section 10),
  with the variance of the offsets, Bonferroni over the units of the sample
  plus the k new ones, and the neutral band. The test of the level of an arm
  is not counted: it leaves out the units changed on their own.

The power is the larger of the two probabilities, a lower bound of their
union. The limit of detection is found by bisection on the log2 shift (30
steps), between 0 and log2(6/P) for a gain (`max_copies`) or −3 for a loss
(the floor of a loss of every copy, below which a target keeps only its
pseudocount); it is "not reached" when even that extreme is not called
with probability 95 %. `limit_del` and `limit_dup` say which route bounds
the power: `target`, `breakpoint` (the segmentation) or `level` (the test of
the level).

### Likelihood ratio

After the observation, `log10_lr_del` and `log10_lr_dup` compare the
observed level of the exon against the baseline of the sample (its GLS
mean, standard error and degrees of freedom from the level test of
section 10) under the normal copy number and under the change: the log10
ratio of the two Student's t densities. Positive values favour the normal
copy number. The level is read against the baseline, not against the other
exons of the gene: within a whole-gene change that was not called, an exon
would look normal against its neighbours.

### Status

Each exon gets, for each change, the first status that applies:

| Status | Condition |
|---|---|
| `call` | a call of the sample overlaps the exon |
| `suggestive` | the level favours the change at least 10 to 1 (log10 LR < −1) |
| `low_power` | the power is below `--lod-level` |
| `ambiguous` | the normal copy number is not favoured 10 to 1 (log10 LR < 1) |
| `negative` | otherwise: the change would have been called with probability 95 %, and the level favours the normal copy number |

`suggestive` is not a call: by chance, the level of an exon favours a change
10 to 1 with probability at most 1.6 % for each change. With z the level and
δ the change, both in standard errors, the log10 ratio is
(δ²/2 − zδ)/ln 10 (normal approximation), below −1 when
z > δ/2 + ln 10/δ, which is at least √(2 ln 10) = 2.15. In the example run
of ifCNV 0.2, 0.6 % of the exons outside calls are suggestive of a deletion
and 0.8 % of a duplication.

### Computation

The level tests of all the exons of a sample are computed at once: each
exon leaves the baseline, the sums of the blocks of the baseline are
updated from cumulative sums of its runs of targets, and the variances of
the offsets are fitted for all the exons together. They agree with the
tests of one exon at a time (`tests/test_call.py`). The bisection evaluates
both routes for every exon at each of its 30 steps, at 32 nodes. For 48
samples × 20,000 targets (960,000 exons), the limits of detection take
about 120 s (about 1,000 s one exon at a time), against about 250 s for the
stages before them.

### Calibration

`benchmarks/lod_simulation.py` simulates runs of 24 samples: 6 chromosomes
of 4 genes of 10 exons, of 1 or 3 targets each; Gaussian log2 depths with a
noise of standard deviation 0.15 or 0.25, correlated at 0.6 between
neighbouring targets of a gene, and gene offsets of standard deviation
0.04. Each replicate draws a run without CNV, then the same run (the same
noise) with 4 CNVs in 4 samples, all deletions (log2 −1) or all
duplications (log2 0.585) of one copy of one exon. The power predicted on
the run without CNV is compared with the detection in the run with the
CNVs: a call of the right type of that sample overlapping the exon. 40
replicates of each exon size, noise and change: 1,280 exons.

| Targets per exon | Change | Predicted | Detected | Predicted, 17a67be | Detected, 17a67be |
|---|---|---|---|---|---|
| 1 | Deletion | 0.864 | 0.853 | 0.865 | 0.853 |
| 1 | Duplication | 0.434 | 0.422 | 0.434 | 0.413 |
| 3 | Deletion | 0.763 | 0.809 | 0.716 | 0.741 |
| 3 | Duplication | 0.239 | 0.269 | 0.199 | 0.216 |

| Predicted power | Mean predicted | Detected | Exons |
|---|---|---|---|
| 0 to 0.2 | 0.062 | 0.116 | 319 |
| 0.2 to 0.5 | 0.374 | 0.433 | 208 |
| 0.5 to 0.8 | 0.648 | 0.638 | 271 |
| 0.8 to 0.9 | 0.850 | 0.842 | 101 |
| 0.9 to 0.95 | 0.919 | 0.800 | 40 |
| 0.95 to 0.99 | 0.969 | 0.920 | 25 |
| 0.99 to 1 | 0.999 | 0.991 | 316 |

- On average, the prediction holds for single-target exons (within 0.02 of
  the fraction detected) and is slightly low for exons of 3 targets (0.763
  against 0.809 for deletions, 0.239 against 0.269 for duplications): the
  route of breakpoints, which bounds most of them, finds more than predicted
  (0.461 detected against 0.388 between 0.2 and 0.5). The gap between the
  model and the runs that gives the samples without CNV more breakpoints
  than the penalty allows (section 9) may explain it. Split by membership in the PoN, the largest gap is that of the
  deletions of 3 targets outside the PoN: 0.730 predicted, 0.802 detected,
  over 96 exons (1.8 standard errors of the fraction detected). With whole
  chromosomes (commit 17a67be), the exons of 3 targets were found less often
  (0.741 and 0.216), and predicted lower (0.716 and 0.199).
- By membership in the PoN of the run with the CNVs (part 5): the members
  whose CNV made a target of the exon keep its own variance found 62 % of
  these CNVs, with 59 % predicted (286 exons; 7 % before the leave-one-out
  estimates, section 8); the other members 43 % (47 % predicted, 431
  exons); the samples outside the PoN 69 % (65 % predicted, 563 exons).
- Of the exons predicted at 95 % or more, 98.6 % were detected (341
  exons).
- The predicted power is too steep: too low below 0.5 (0.062 against 0.116
  detected below 0.2), too high between 0.9 and 0.99 (0.919 against 0.800
  between 0.9 and 0.95). 153 of the 166 exons predicted between 0.8 and
  0.99 are bounded by the route of single targets. A statistic more
  dispersed than the model assumes gives this shape. The power treats the
  factor k_j of the sample as exact; it is estimated from the MAD of the
  differences between neighbouring targets, whose Gaussian efficiency of
  37 % [21] gives a relative standard error of about 1/√(0.74 m) for m
  differences (0.075 for 240). In these runs, where every target has the
  same noise, k_j is the likely cause; on real panels, the prior degrees of
  freedom d0 of the target variances, which the gene offsets inflate
  (section 10), add to it.
- No exon with a missed CNV got the status `negative` (part 6, statuses
  read from the run with the CNVs, as for a real sample): of the 108 missed
  deletions, 87 were `suggestive`, 20 `low_power` and 1 `ambiguous`; of the
  419 missed duplications, 254, 164 and 1. Every CNV found had the status
  `call`.
- In the runs without CNV, 1.3 to 1.8 % of the PoN members and 1.4 to
  4.9 % of the other samples got a call (α = 0.05).

### Limits

- The routes are counted alone: the power is a lower bound of their union.
- The gain of the breakpoints follows a noncentral χ² only approximately:
  the partition is optimised, not tested at the true breakpoints.
- The probabilities use the noise model of the run, and take its estimates
  as exact. A noise that the model does not see, such as a correlated noise
  specific to one sample, makes them optimistic; so do the uncertainty of
  k_j and the inflated d0 near the threshold of the single-target route
  (above).
- Germline profile only. In the somatic profile, the limit would be a
  minimum purity per state; it is not implemented yet.

## 13. Simulated tumour panel (somatic profile)

`benchmarks/tumour_panel_simulation.py` tests the somatic profile on a
simulated panel of 30 cancer genes with one target per coding exon. Each run
has 24 tumour samples with known copy-number changes. `ifcnv call --profile
somatic` is run on each run three times: without purity, with a purity
estimated as a pathologist would, and with the exact purity (a ceiling, not
a use case). ifCNV 0.2 [1] and CNVkit [20] are run on the same counts
(`benchmarks/cnvkit_tumour_panel.py`). The full report, with every table,
the supplementary analyses (`benchmarks/tumour_panel_analysis.py`,
`benchmarks/cnvkit_operating_point.py`, `benchmarks/cnvkit_segments.py`,
`benchmarks/cbs_short_changes.R`) and how to reproduce them, is
`docs/tumour_panel_report.md`; that of commit 17a67be, which segmented
whole chromosomes, is `docs/tumour_panel_report_17a67be.md`. The outputs of
the scripts are in `benchmarks/results/tumour_panel/` (those of 17a67be in
its folder `17a67be/`).

### Panel

- 30 genes on 14 chromosomes: NRAS, ALK, IDH1, CTNNB1, PIK3CA, FGFR3, KIT,
  PDGFRA, BRAF, EGFR, MET, FGFR1, MYC, CDKN2A, CDKN2B, MTAP, FGFR2, PTEN,
  CCND1, CDK4, KRAS, MDM2, BRCA2, RB1, BRCA1, ERBB2, TP53, SMAD4, LDLR and
  STK11.
- One target per coding exon of a reference RefSeq transcript per gene,
  padded by 20 bp on each side; exons are numbered from the 5' end of the
  transcript. CDKN2A also gets the first exon of ARF (exon 1β, NM_058195),
  so that a deletion of the whole gene covers both of its products. The
  transcripts are meant to be MANE Select [54]; they have not been checked
  against a MANE release.
- 438 targets: 109 to 273 bp (10th to 90th centiles; median 170), up to
  4,972 bp (exon 11 of BRCA2); GC 0.35 to 0.63 (10th to 90th centiles),
  from 0.22 to 0.77.
- `benchmarks/data/make_tumour_panel.py` made
  `benchmarks/data/tumour_panel_hg38.tsv` from the UCSC RefSeq table and
  the sequence of hg38, as copied by Illumina iGenomes [55]. It needs the
  network; the benchmark only reads the table.
- In 9p21, MTAP ends 106 kb before CDKN2A, and CDKN2B starts 12 kb after
  it. Each gene is a block (section 9); with the 100 kb rule of the version
  of commit 17a67be, MTAP was one block and CDKN2A with CDKN2B another. The
  exons of CDKN2A and CDKN2B are rich in GC (0.68 to
  0.74, except exon 3 of CDKN2A, 0.50).
- MTAP, CDKN2A and CDKN2B are the only genes of the panel on chromosome 9,
  and BRAF, EGFR and MET the only ones on chromosome 7: for the panel, a
  change of all three is a change of the whole chromosome.
- The targets span at most 38 % of a chromosome arm (19p; 7q, 24 %): the
  panel covers no arm, and α is split in 3 parts (section 10).

### Counts

The count of target *t* in sample *j* is Poisson with mean
D_j w_t 2^(s_tj) R_tj / Σ_t w_t (a Poisson-lognormal model [53]):

- D_j, the reads of the sample: lognormal, 5,253 reads per target (median)
  and a coefficient of variation of 1.03 between samples;
- w_t = (length_t + 150) e^(ε_t), ε_t ~ N(0, 0.65²): the capture
  efficiency of the target;
- s_tj = k_j (o_gj + σ_t u_tj) + b_j(gc_t), in log2 units:
  - o_gj ~ N(0, τ_g²), the offset of gene g in sample j, with τ_g
    lognormal (median 0.072, log-SD 0.4);
  - u_tj a Gaussian AR(1) series of unit variance along the targets of a
    gene, with a correlation of 0.64 between neighbours;
  - σ_t, the noise of the target: lognormal (median 0.237, log-SD 0.29);
  - k_j, the noise factor: e^(N(0, 0.1²)) for 21 samples, and between 2
    and 3 (uniform) for 3 samples of each run;
  - b_j(gc) = −c_j (gc − m_j)², c_j ~ U(1, 6), m_j ~ U(0.40, 0.55): a
    unimodal GC curve that differs between samples [19];
- R_tj = ((1 − p_j) C_normal + p_j C_tumour) / 2, the ratio set by the copy
  numbers of the normal and tumour cells and the purity p_j.

These values were measured on the example run of ifCNV 0.2 (sections 8 and
9). On the first simulated run, ifCNV 2 estimates a target noise of 0.256
(median), against 0.255 simulated: the noise of a target across samples
includes the offset of its gene, √(σ_t² + τ_g²) (σ_t alone: 0.233). It
estimates noise factors of 0.88 to 1.77 (10th to 90th centiles; 0.84 to
3.08 in the example run) and a correlation of 0.57 between neighbouring
targets of a gene, net of the gene offsets (0.64 simulated; 0.57 over the
100 runs). The PoN has 16 members (13 to 18 over the 100 runs).
`--fasta` is given a genome of N in which each target holds random bases
with its GC, at its coordinates, so that ifCNV 2 corrects GC as it would on
hg38.

`--noise-scale 0.5` halves σ_t and τ_g; the noise factors and the GC curves
stay as they are.

### Purity

The 24 purities of a run are evenly spaced from 0.20 to 0.70 and shuffled.

| Condition | `--purity` |
|---|---|
| No purity | not given: ifCNV 2 takes a purity of 1 |
| Pathologist | purity + N(0, 0.30²), rounded to 10 %, kept within 10-90 % |
| Exact | the simulated purity |

Nine pathologists estimated the tumour cell percentage of 47 lung tumours in
classes of 0-5 %, 6-10 %, 11-20 % and so on: the mean absolute deviation from
the count was 2.0 classes, and 33 % of the estimates were off by at least 3
classes [56]. An SD of 0.30 gives the same on these purities: 2.0 classes and
33 % (0.25 gives 1.8 and 26 %).

### Events

Thirteen events, each in its own sample of each run, so that 11 samples
carry none:

| Event | Origin | Copies in the cells that carry it | Targets |
|---|---|---|---|
| CDKN2A homozygous deletion | somatic | 0 | 4 |
| MTAP, CDKN2A and CDKN2B homozygous deletion | somatic | 0 | 14 |
| EGFR amplification | somatic | 10 | 28 |
| MET amplification | somatic | 6 | 20 |
| BRCA2 deletion of 2 consecutive exons | germline | 1 | 2 |
| BRCA2 deletion of 2 consecutive exons | somatic | 1 | 2 |
| LDLR gain of 1 exon | germline | 3 | 1 |
| LDLR gain of 1 exon | somatic | 3 | 1 |
| EGFR amplification with EGFRvIII | somatic | 10; exons 2 to 7: 4 | 28 |
| Chromosome 7 gain | somatic | 3 | 66 (BRAF, EGFR, MET) |
| 3p loss | somatic | 1 | 14 (CTNNB1) |
| ERBB2 amplification, subclonal | somatic | 8, in half of the tumour cells | 27 |
| PTEN heterozygous deletion | somatic | 1 | 9 |

- The exons of BRCA2 and LDLR are drawn at each run.
- 9p21: CDKN2A can be deleted without MTAP, and MTAP is often co-deleted.
  In Ewing sarcomas, CDKN2A was deleted on both copies in 4 of 42 tumours,
  with MTAP in 3 [57]. MTAP is lost on both copies in about 15 % of
  cancers, and with CDKN2A in 98 % of the MTAP-lost non-small-cell lung
  cancers [58].
- EGFRvIII deletes exons 2 to 7 and is frequent in tumours with an EGFR
  amplification [59].
- Changes of whole chromosomes or arms are found in most cancers, and the
  loss of 3p in squamous cancers [60]. CTNNB1 is the only gene of the panel
  on 3p.
- Germline changes are in every cell; somatic ones in the tumour cells only.
- In a sample of purity p, a somatic change to C copies has the level
  log2(1 + p(C − 2)/2), with C = 5 on average for ERBB2:

| Change | p = 0.20 | p = 0.45 | p = 0.70 |
|---|---|---|---|
| Homozygous deletion | −0.32 | −0.86 | −1.74 |
| EGFR, 10 copies | 0.85 | 1.49 | 1.93 |
| MET, 6 copies | 0.49 | 0.93 | 1.26 |
| ERBB2, subclonal | 0.38 | 0.74 | 1.04 |
| Loss of one copy | −0.15 | −0.37 | −0.62 |
| Gain of one copy | 0.14 | 0.29 | 0.43 |

  Germline changes are at −1 and +0.58 whatever the purity.

### Scoring

- A true change is a run of consecutive targets changed in one direction.
  EGFR with EGFRvIII is one change of 28 gained targets.
- A change is found when `PASS` calls (calls without a flag that becomes a
  VCF filter) of its direction, in its sample, cover at least half of its
  targets. Its class and copy number are those of the call that covers most
  of it.
- A `PASS` call that covers no true change of its direction is a false call.
- ifCNV 0.2 reports genes: its call covers every target of the gene, and a
  ratio above 1 is a gain. It is imported from its source, with its
  plotting modules (plotly, pybedtools), which its detection does not use,
  replaced by empty modules, and `np.in1d`, removed from recent NumPy,
  mapped to `np.isin`. It runs with the defaults of its command line:
  contamination `auto` for samples, 0.05 for targets, score threshold 10,
  mode `fast`.
- 100 runs at the calibrated noise and 100 at half of it, seed 1.

### Results

Changes found (`PASS`), over 100 runs. At the calibrated noise, the three
purity conditions find the same changes but for one run of EGFR, of EGFR
with EGFRvIII and of the gain of chromosome 7. At half noise, they differ by
the neutral band of the classes and by the `recurrent` filter (below). The
columns 17a67be give the version of that commit, which segmented whole
chromosomes (section 9), on the same runs.

| Event | Targets | ifCNV 2 | by purity: 0.20-0.37, 0.37-0.54, 0.54-0.70 | 17a67be | ifCNV 0.2 | ifCNV 2, half noise, without / with the pathologist's purity | 17a67be, half noise | ifCNV 0.2, half noise |
|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 37 % | 4, 24, 75 % | 34 % | 18 % | 75 % | 77 % | 37 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 14 | 54 % | 12, 66, 82 % | 72 % | 22 % | 78 % | 85 % | 43 % |
| EGFR amplification | 28 | 84 % | 78, 88, 89 % | 88 % | 61 % | 64 / 61 % | 86 % | 82 % |
| MET amplification | 20 | 76 % | 69, 76, 82 % | 60 % | 33 % | 87 / 88 % | 88 % | 53 % |
| BRCA2 deletion, germline | 2 | 41 % | 53, 37, 32 % | 43 % | 0 % | 85 % | 85 % | 0 % |
| BRCA2 deletion, somatic | 2 | 1 % | 0, 0, 2 % | 1 % | 0 % | 19 % | 20 % | 0 % |
| LDLR gain, germline | 1 | 8 % | 11, 3, 10 % | 9 % | 0 % | 71 % | 71 % | 0 % |
| LDLR gain, somatic | 1 | 0 % | 0, 0, 0 % | 0 % | 0 % | 7 % | 7 % | 0 % |
| EGFR amplification with EGFRvIII | 28 | 80 % | 76, 89, 75 % | 87 % | 47 % | 76 / 66 % | 89 / 88 % | 78 % |
| Chromosome 7 gain | 66 | 1 % | 0, 0, 3 % | 34 % | 0 % | 34 / 26 % | 61 / 75 % | 0 % |
| 3p loss | 14 | 9 % | 3, 0, 23 % | 8 % | 2 % | 49 % | 42 / 45 % | 5 % |
| ERBB2 amplification, subclonal | 27 | 58 % | 40, 48, 79 % | 38 % | 14 % | 79 % | 73 / 77 % | 39 % |
| PTEN heterozygous deletion | 9 | 6 % | 0, 8, 11 % | 4 % | 3 % | 34 % | 28 / 31 % | 6 % |

Class of the changes found, at the calibrated noise (number found in
brackets; germline changes: loss for one copy, gain for three). The gain of
chromosome 7 was found in one run.

| Event | True class | Without purity | Pathologist | Exact |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 76 % (37) | 100 % | 100 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | deep_deletion | 48 % (54) | 93 % | 100 % |
| EGFR amplification | amplification | 99 % (84) | 100 % | 100 % |
| MET amplification | amplification | 79 % (76) | 99 % | 100 % |
| ERBB2 amplification, subclonal | amplification | 55 % (58) | 93 % | 100 % |
| 3p loss | loss | 100 % (9) | 33 % | 11 % |
| PTEN heterozygous deletion | loss | 100 % (6) | 50 % | 0 % |
| BRCA2 deletion, germline | loss | 66 % (41) | 7 % | 0 % |
| LDLR gain, germline | gain | 12 % (8) | 0 % | 0 % |

Median absolute error of the copy number, at the calibrated noise (true
copy number of the tumour cells):

| Event | True | Without purity | Pathologist | Exact |
|---|---|---|---|---|
| Homozygous deletions | 0 | 0.78-0.94 | 0.00-0.08 | 0.00 |
| EGFR amplification | 10 | 4.43 | 3.47 | 0.64 |
| MET amplification | 6 | 2.22 | 1.51 | 0.50 |
| ERBB2 amplification, subclonal | 5 | 1.69 | 1.01 | 0.54 |

False `PASS` calls per sample (all 24 samples of each run):

| | ifCNV 2, without purity | ifCNV 2, pathologist | ifCNV 2, exact | 17a67be, the three conditions | ifCNV 0.2 |
|---|---|---|---|---|---|
| Calibrated noise | 0.047 | 0.047 | 0.047 | 0.059, 0.059, 0.059 | 0.019 |
| Half noise | 0.047 | 0.049 | 0.049 | 0.048, 0.055, 0.056 | 0.007 |
| Classed `deep_deletion` or `amplification`, calibrated noise | 42 % | 84 % | 99 % | 34, 79, 89 % | |
| Classed `deep_deletion` or `amplification`, half noise | 11 % | 70 % | 69 % | 9, 61, 64 % | |

A run takes about 2.3 s with ifCNV 2 (2.1 s at half noise) and 1.1 s with
ifCNV 0.2 (median, one CPU; 2.7 s with 17a67be, measured in another
session).

### What the simulation shows

**Detection follows the shift of the level.** The purity sets the shift of
a somatic change, and the noise sets what can be seen of it.

- EGFR at 10 copies fell in a sample without raised noise in 87 runs. It
  was found in 82, and flagged `recurrent` in the other 5 (below). In the 13
  runs where it fell in one of the 3 noisy samples, it was found in 1, 11
  were flagged `noisy`, and 1 was missed. MET at 6 copies was found in 76 of
  its 87 samples without raised noise.
- A homozygous deletion at a purity of 0.20 shifts the level by −0.32, as
  a loss of one copy at a purity of 0.40. In 4 targets (CDKN2A alone), it is
  found in 4 % of the runs below a purity of 0.37 and 75 % above 0.54; in
  14 targets (with MTAP and CDKN2B), in 12 % and 82 %.
- Somatic changes of one copy over 1 to 14 targets are found in 0 to 9 %
  of the runs at the calibrated noise, and in 7 to 49 % at half noise; the
  gain of chromosome 7 (66 targets) in 1 %, and 26 to 34 % at half noise.
  Germline changes, at −1 and +0.58, are found in 41 % (BRCA2, two exons)
  and 8 % (LDLR, one exon), and in 85 % and 71 % at half noise.

**Genes as units: focal changes gain, changes of several genes lose.**
Each gene is a unit of the calls, tested as a whole, and the segmentation
only cuts genes into pieces (sections 9 and 10). With 17a67be, segments
were found along whole chromosomes and tested; a short change that the
segmentation did not cut out was diluted in a longer segment.

- CDKN2A alone (4 targets) is a unit with its own bounds in every run (24 %
  of the runs with 17a67be), and MET in 98 % (its segment went beyond MET in
  47 runs with 17a67be, and reached BRAF and EGFR in 40). MET is found in
  76 % of the runs (60 % with 17a67be), and in 69 % below a purity of 0.37
  (25 %); ERBB2 in 58 % (38 %).
- Above a purity of 0.54, in samples without raised noise, CDKN2A is still
  missed in 5 runs of 31 (6 with 17a67be). The *t* of the gene was −3.3 to
  −7.2. In three, it was above −4.3, the threshold of Bonferroni over 30
  units at α/3, with 16 to 17 degrees of freedom. In the other two (*t* of
  −7.2 and −4.7), the test had 4.2 and 8.6 degrees of freedom, and needed
  |*t*| above 9.4 and 5.3. In run 23, the variance of the test is 0.034,
  and the variance of the gene's offset, measured on the PoN members
  (section 10), makes 95 % of its sampling variance: the standard error of
  that estimate is 0.023, two thirds of the variance of the test. That part
  is the same in every sample, so the degrees of freedom fall with the noise
  of the sample: 4.2 for a standard error of 0.18 at CDKN2A, 9.8 for 0.24,
  and 13 to 25 for 0.26 to 0.32 (run 23).
- Changes of several genes are now found gene by gene. The deletion of
  MTAP, CDKN2A and CDKN2B (14 targets) is three units, of 8, 4 and 2
  targets, each tested alone; adjacent units in the same state are merged
  only once each is called (section 10). It is found in 54 % of the runs
  (72 % with 17a67be), and in 12 % below a purity of 0.37 (41 %). The gain
  of chromosome 7, whose three genes carry a level of 0.14 to 0.43, is
  found in 1 % (34 %). The panel covers no arm (section 10), so no test
  gathers the evidence of several genes; a test of the levels of the genes
  of a chromosome together would, and is not implemented.
- The two exons of BRCA2 get a piece of their own in 46 % of the runs, as
  with 17a67be (86 % at half noise).
- EGFRvIII: the segmentation cuts EGFR after exon 7 in 62 % of the runs
  and also before exon 2 in 27 % (61 % and 11 % with 17a67be; 96 % and 78 %
  at half noise). The single target of exon 1 is hard to cut out.
- Genes are fixed before the data are seen, so the test of a gene's level
  is valid as it stands, unlike that of a piece chosen by the segmentation
  [40]. The diagnostic of 17a67be, tests of the levels of `genes.tsv` with
  Bonferroni over the 30 genes at α/4, now finds the changes of the calls
  (CDKN2A in 35 % of the runs against 37 %, MET 77 % against 76 %, ERBB2
  56 % against 58 %), but for EGFR (89 % against 83 %), where it ignores
  the `recurrent` filter. It makes 0.007 false gene calls per sample (15 in
  the 2,133 samples whose estimated noise factor is 2 or less).

**Purity changes the class and the copy number, not the calls.** Purity
enters neither the segmentation nor the tests: the same units and levels
are tested in the three conditions. It converts the level into the copy
number of the tumour cells and its class.

- Without purity, the copy number is that of the mixture: EGFR at 10 copies
  is reported with a median error of 4.43 copies, and 48 % of the 9p21
  deletions of MTAP, CDKN2A and CDKN2B are classed `deep_deletion`.
- With the pathologist's purity, 93 to 100 % of the homozygous deletions
  and amplifications get their class. The copies above 2 of a change are
  multiplied by p/p̂, the ratio of the true purity to its estimate: the
  copy number of a somatic change is 2 + p(C − 2)/p̂ (median error 3.47 for
  EGFR).
- The losses of one copy found at the calibrated noise are classed
  `deep_deletion` once corrected for purity: with the exact purity, 8 of
  the 9 losses of 3p found and the 6 losses of PTEN (17 of 49 and 13 of 34
  at half noise). At this noise, such a change is significant only when the
  noise adds to its shift, so the levels of the changes found overshoot
  their true levels, the winner's curse of tests of low power [64]; the
  correction for purity divides the excess by the purity.
- At half noise, changes of one copy at low purity can be significant with
  levels between −0.25 and 0.20, the neutral band of the classes (section
  10): their calls are dropped as neutral without purity, and kept as
  `gain` or `loss` with it. The kept gains of chromosome 7 make the EGFR
  amplifications `recurrent` (below): the gain of chromosome 7 is found in
  34 % of the runs without purity and 26 % with the pathologist's or the
  exact purity, and the EGFR amplification in 64, 61 and 57 %.

**Germline changes read as somatic.** The somatic profile corrects every
level for purity, as if every change were in the tumour cells only. A
germline deletion of one copy (level −1) then becomes 0 copies at purities
of 0.20 and 0.45, and 0.57 at 0.70; a germline gain of one copy (+0.58)
becomes 7.0, 4.2 and 3.4 copies. With the thresholds of the classes
(section 10), the deletion is classed `deep_deletion` at any purity below
0.94, and the gain `amplification` below 0.80. With the exact purity, all
the BRCA2 deletions found are classed `deep_deletion` (41 of 41; 85 of 85
at half noise), and all the LDLR gains found but 2 `amplification` (8 of
8; 69 of 71). With the pathologist's purity: 38 of 41 and 8 of 8 (79 of 85
and 64 of 71). Without purity, 66 % and 12 % get the class of their copy
number. For deletions, the trap leaves a trace: log2(1 − p) is the lowest
level a deletion of the tumour cells can give, and a level below it makes
the corrected copy number negative, which ifCNV 2 sets to 0. Below a purity
of 0.5, a germline deletion of one copy always does so. Gains have no such
bound.

**False calls.** 4 % of the samples get at least one false `PASS` call
(0.047 per sample; 0.059 with 17a67be), for α = 0.05; with ifCNV 0.2, 2 %
(0.019).

- 33 of the 113 false calls without purity come from single targets, 80
  from genes or pieces of genes of 1 to 29 targets (median 3). The 18 false
  calls of 15 targets or more each cover a whole gene, at levels of 0.37 to
  0.99 in absolute value (exact purity). Drawing again the hidden parts of
  their runs shows where they come from: their level correlates at 0.98
  with the mean of the simulated gene offsets and correlated noise over
  their targets, and at −0.02 with the GC curve of the sample. The noise is
  correlated along genes (0.64 between neighbours), so its mean over a gene
  varies more than that of independent targets would; 6 of the 18 are in
  samples simulated with a noise factor above 2 whose estimated factor
  stayed below 2.
- The 300 samples simulated with a noise factor of 2 to 3 get 11 false
  calls (0.037 each). Those whose factor is estimated above 2 are flagged
  `noisy`; the 35 samples whose estimate lies between 1.5 and 2 get 0.31
  false calls each, against 0.04 to 0.06 below 1.5. Their tests take a
  noise too low by the ratio of the true factor to its estimate.
- The PoN members, tested against estimates that leave them out (sections
  8 and 9), get 0.050 false calls each, the other samples 0.040 (0.065 and
  0.045 with 17a67be).
- Corrected for purity, a chance deviation is divided by the purity: with
  the exact purity, 99 % of the false calls are classed `deep_deletion` or
  `amplification` (|log2| 0.89 and 0.82 in median), against 42 % without
  purity. Their intervals of copy number do not set them apart: 70 % of
  the false `deep_deletion` calls have an upper bound below 1 copy, and
  90 % of the true ones. With the exact purity, 64 of the 221 `PASS` calls
  classed `deep_deletion` are false, and 47 of the 380 classed
  `amplification`. These shares depend on how often such changes occur:
  here, 2 homozygous deletions and 4 amplifications in 24 samples.

**Filters.** `noisy` removes the calls of samples whose estimated noise
factor is above 2: the 3 samples simulated with a factor of 2 to 3 hold
about one event in eight. `recurrent` (a call of the same type in 3
samples or more, with a reciprocal overlap of at least 50 %, section 10)
now removes EGFR amplifications. Three samples of each run gain EGFR: its
amplification, its amplification with EGFRvIII and the gain of chromosome
7, which genes as units call on EGFR alone or with one neighbour gene.
When all three are called, their calls match and are flagged `recurrent`.
At the calibrated noise, this removed 5 of the 87 EGFR amplifications of
samples without raised noise and 9 of the 89 with EGFRvIII (exact purity);
at half noise, where the gain of chromosome 7 is called more often, 30 and
27, and 16 gains of chromosome 7. With 17a67be, a call of the whole
chromosome (66 targets) did not match a call of the 28 targets of EGFR at
50 %, and the filter removed 1 or 2 EGFR amplifications in 100 runs. The
filter was meant for artefacts repeated across samples, such as an allele
dropout under a primer (section 10). In the somatic profile, it also
removes the recurrent changes of a tumour type: in a run of glioblastomas,
where EGFR is amplified in 30 % of tumours [61], about 7 samples of 24
would carry it, and their calls would be flagged `recurrent`.

**GC.** With `--fasta`, CDKN2A is found in 37 % of the runs, as without (a
rerun of the same runs without `--fasta`, exact purity); MET in 76 %
against 77 %; EGFR in 83 % against 79 %; ERBB2 in 58 % against 62 %; PTEN
in 6 % against 7 %. False calls: 0.047 against 0.044 per sample. The GC
correction does not explain the low detection of CDKN2A, whose exons are
rich in GC. It removes 0.089 in log2 (12 % of the expected shift) from the
targets of ERBB2 in the sample that carries its amplification, and nothing
on average in the other samples: the 27 GC-rich targets of ERBB2 make up
27 % (median) of the rolling window of the GC trend around each of them
(section 6), and move its median. The other changes lose 1 to 4 % of their
shift.

**ifCNV 0.2.** At the calibrated noise, ifCNV 2 finds more changes than
ifCNV 0.2 for every event but the somatic gain of one exon of LDLR and the
gain of chromosome 7, which neither finds (1 % with ifCNV 2): two to four
times as many homozygous deletions and amplifications of MET and ERBB2, and
germline changes of one or two exons that ifCNV 0.2 does not report. At
half noise, ifCNV 0.2 finds more EGFR amplifications (82 % of the runs
against 57 to 64 %; 78 % against 63 to 76 % with EGFRvIII): the misses of
ifCNV 2 are flagged `recurrent` (above) or `noisy`. ifCNV 0.2 makes two
fifths as many false calls at the calibrated noise (0.019 per sample) and
a seventh at half noise (0.007), with no control of their rate. It reports
genes with a ratio, without bounds within the gene, copy numbers or
classes.

**CNVkit.** CNVkit 0.9.14 [20] is run on the same counts, sample by sample
as `batch -m amplicon` runs it: one bin per target, a reference pooled from
the 24 tumours of the run (each sample in its own), `fix`, CBS [5, 6] at
α = 10⁻⁴, the `ci` filter and the threshold calls ("no purity"), or `call
-m clonal` with a purity [41], and `bintest` [65]. At its defaults, it finds
more of the somatic changes than ifCNV 2 (without purity: the 9p21
deletion in 95 % of the runs, MET in 90 %, ERBB2 in 79 %, the gain of
chromosome 7 in 50 %, the loss of 3p in 25 %), fewer of the germline
deletions of two BRCA2 exons (2 %, 19 % with `bintest`, against 41 %), and
makes 2.3 to 4.7 false calls per sample: its calls are segments whose level
passes fixed thresholds of log2, whatever the noise of the sample.

Its segmentation never sets CDKN2A apart from MTAP. CNVkit segments whole
chromosomes when they hold 101 bins or fewer (`by_arm` [65]), as every
chromosome of this panel does, and below 200 markers CBS takes the *p* of a
breakpoint from 10,000 permutations [6]. When k bins stand far from the
n − k others, a permutation gives about as large a statistic only if it
places the k bins next to each other on the circle of CBS, with
probability k!/((n − 1)···(n − k + 1)): a floor under the *p*, above α for
3 bins of the 11 of chromosome 9 (0.067) or 2 of the 46 of chromosome 13
(0.044), however large the change (`benchmarks/cbs_short_changes.R`). The
calls of CNVkit that find CDKN2A extend over MTAP in every run, and those
that find the losses of 3p and PTEN extend over the other gene of their
chromosome in 75 to 79 % of the runs.

At the false-call rate of ifCNV 2 (its calls kept when the *p* of their
segment passes a threshold chosen on the same runs;
`benchmarks/cnvkit_operating_point.py`), CNVkit finds the EGFR
amplifications (95 %, 97 % with EGFRvIII) and the gain of chromosome 7
(36 %) more often than ifCNV 2, and CDKN2A (0 %), the 9p21 deletion (8 %),
MET (68 %), ERBB2 (48 %) and the losses of 3p and PTEN (4 % and 0 %) less
often; it keeps none of the changes of one or two exons. At half noise, it
also finds MET (98 % against 88 %) and ERBB2 (81 % against 79 %) more
often. The comparison favours ifCNV 2 by its noise model, which is its own,
and by the absence of off-target bins, which CNVkit's hybrid-capture
protocol uses; it favours CNVkit by thresholds chosen on the runs they are
evaluated on.

**Limits of the simulation.** The noise model is that of ifCNV 2 itself
(Gaussian noise in log2, correlated along genes, with gene offsets), with
parameters measured on one run of ifCNV 0.2 captured by amplicons; real
tumour panels, captured by hybridisation and often from FFPE samples, may
differ. The tumour cells are diploid outside the simulated changes (no
whole-genome doubling), each sample carries at most one event, and the
purities are uniform between 0.20 and 0.70.

## 14. Simulated germline panel (germline profile)

`benchmarks/germline_panel_simulation.py` tests the germline profile on a
simulated panel of 31 ALS genes with one target per coding exon, built as
the tumour panel of section 13. Each run has 24 samples, 12 women and 12
men, and five kinds of change chosen to be hard to call. `ifcnv call
--profile germline` is run on each run, and ifCNV 0.2 [1] and CNVkit [20]
on the same counts (`benchmarks/cnvkit_germline_panel.py`). The full
report, with every table, the supplementary analyses
(`benchmarks/germline_panel_analysis.py`,
`benchmarks/cnvkit_operating_point.py`, `benchmarks/cnvkit_segments.py`)
and how to reproduce them, is `docs/germline_panel_report.md`. The outputs
of the scripts are in `benchmarks/results/germline_panel/`.

### Panel and changes

- The 27 genes that at least 6 of the 14 clinical ALS panels compared by
  Dilliott *et al.* include [66], and NEK1, ANXA11, KIF5A and C9orf72
  (`benchmarks/data/make_als_panel.py`): 445 targets on hg38, with the
  RefSeq table and genome of section 13 [55]. ANG has one coding exon, PFN1
  three, SOD1 and TARDBP five; UBQLN2, of one coding exon, is the only gene
  of chromosome X.
- The counts are those of section 13, with the noise of the example run of
  ifCNV 0.2, a copy number of 2 on the autosomes and on the X of women, 1
  on the X of men; a second series halves the target noise and the gene
  offsets.
- Fourteen kinds of change, each in 50 of the 140 runs: deletions of one
  copy of 10 exons of ALS2 (a reference), of the whole SOD1 and ANG, of one
  exon of TBK1, of the last two exons of KIF5A and of exon 1 of CHCHD10
  (GC 0.78); duplications of the whole SOD1 and PFN1, of one exon of OPTN
  and two of SPG11; a deletion of TARDBP in half of the cells; a deletion
  of three exons of VCP in a sample of noise factor 2.5; a deletion of two
  exons of SETX in three samples of the run; a deletion of UBQLN2 in a
  woman.

### What the simulation shows

**At the calibrated noise, most deletions are found, few duplications.**
ifCNV 2 finds the deletion of 10 exons in 92 % of the runs, those of one
or two exons within a gene in 36 to 60 %, that of the whole SOD1 in 58 %
and that of ANG in 8 %; the duplications in 4 to 8 %, the mosaic deletion
of TARDBP in 2 %, the deletion in a noisy sample and that of UBQLN2 never.
At half noise: 82 to 96 % for the deletions of one or two exons, 78 % for
ANG, 50 to 82 % for the duplications, 30 % for the mosaic.

**A change within a gene is found when the segmentation cuts it out.** Cut
out (its unit has exactly its bounds), the deletion of one TBK1 exon is
found in 92 % of the runs, the last two exons of KIF5A in 81 %, exon 1 of
CHCHD10 in 63 %; otherwise in 31 %, 0 % and 4 %, by the test of single
targets or by a larger unit. A change in the middle of a gene takes two
breakpoints, one at its end takes one, and each pays the penalty of section
9: the exon of TBK1 is cut out in 48 % of the runs, the last two exons of
KIF5A in 72 %, the duplications of one or two exons in 2 to 4 % (54 to 72 %
at half noise).

**Small genes are tested with few degrees of freedom.** The test of a
whole gene has 10.8 (one target) to 15.7 (16 targets or more) degrees of
freedom in median: the variance of the gene offsets is measured on the PoN
members (17 per run), section 10. The threshold of Bonferroni over the 31
units of a sample at α/3 rises from 3.5 with known variances to 4.3-4.8. A
deletion of one copy of ANG shifts its level by 3.4 standard errors (median),
that of SOD1 by 5.3; a duplication of 3 to 5 targets by 2.7 to 3.1.

**A change shared by PoN members raises its own noise.** The deletion of
SETX, in three samples of each run, is rarely set apart by the Isolation
Forest (2.2 of its 3 carriers are PoN members, on average). The variance of
a target is measured on the PoN members, each against the others (section
8): a carrier is tested against a variance that holds the deletions of the
other carriers in the PoN. The SD of the deleted targets grows from 0.30
with one carrier in the PoN to 0.44 with three, against 0.25 for the other
targets of SETX, and the deletion is found in 22 % and 3 % of the
carriers.
None of these targets is flagged `hypervariable`: two targets with excess
variance do not pass the Benjamini-Hochberg correction over the run. At
half noise, the deletion is found in 88 % of its carriers, but 111 of these
132 only by calls flagged `recurrent` (the three carriers' calls match),
which removes them (14 % `PASS`).

**`noisy` removes what a noisy sample shows.** The deletion of three VCP
exons in a sample of noise factor 2.5 is never found at the calibrated
noise; at half noise, in 42 % of the runs, always by calls flagged `noisy`.

**X with one target.** ifCNV 2 forms X dosage groups from three X targets
(section 7). With the one target of UBQLN2, all samples are compared: the
SD of the X target is that of a mixture of one and two copies
(0.64 in median over the runs, against 0.25 for the targets of the
autosomes), and the
deletion in a woman is never found (−0.44 in log2, 0.55 standard errors).

**The limits of detection predict what is found.** For the changes of one
exon, the mean probability of a call that `lod.tsv` gives at the changed
exon matches the share found within the sampling error at the calibrated
noise (5, 33 and 66 % found for 0.05, 0.33 and 0.66 predicted; section 12),
and is a little low between 0.5 and 0.95 at half noise (88 % found for
0.67, 97 % for 0.89). In the samples without a change
and without raised noise, 14 % of the exons of the autosomes reach 95 % for
a deletion of one copy, and none for a duplication (92 % and 28 % at half
noise).

**False calls.** 6 % of the samples get at least one false `PASS` call on
the autosomes (0.057 per sample; 0.055 at half noise), for α = 0.05; none
on X. ifCNV 0.2: 0.024 and 0.007.

**ifCNV 0.2** finds the changes of whole small genes, the deletion of SOD1
(32 % of the runs; 52 % at half noise) and the duplications of SOD1 (8 %;
22 %) and PFN1 (8 %; 18 %), and none of the others: its calls cover whole
genes.

**CNVkit.** CNVkit 0.9.14 [20] is run on the same counts as on the tumour
panel (section 13), with the thresholds its documentation suggests for
germline samples (−1.1, −0.4, +0.3 and +0.7 in log2) and a reference pooled
from the 24 samples of the run. No chromosome of this panel holds more than
101 bins (chromosome 2 has 96 after `fix`), so CNVkit segments each one
whole [65], and the floor of the permutation *p* of CBS (section 13) is 1
for one bin and 0.002 to 0.054 for two or three bins among 31 to 53: it
finds few of the changes of one to three exons within a gene (0 to 12 % of
the runs; 2 to 30 % with `bintest`). It finds the deletion of 10 exons of
ALS2 in 94 % of the runs, and the changes of the three genes that are alone
on their chromosome in this panel, which are their own segment: the
deletion and the duplication of SOD1 in 100 % and 84 %, the deletion of ANG
in 94 %, the mosaic deletion of TARDBP in 48 %. It makes 1.68 false calls
per sample on the autosomes (72 % of the samples with any; 5.7 per noisy
sample), 82 % of them over a whole chromosome. It infers the sex of each
sample from the one X target, wrongly for 20 % of the samples: the woman
with the deletion of UBQLN2 is taken for a man in 45 of the 50 runs, and
the deletion is found in 64 %, with the right copy number in 2 of the 32.
At the false-call rate of ifCNV 2 (*p* ≤ 1.7 × 10⁻⁷ or |log2| ≥ 1.095,
chosen on the same runs; `benchmarks/cnvkit_operating_point.py`), it finds
fewer of every change than ifCNV 2 but the deletions of ANG (36 % against
8 %) and in the noisy sample (4 % against 0 %). It was not run at half noise.

**Limits of the simulation.** The noise model is that of ifCNV 2 itself,
with the parameters of one run captured by amplicons; each run holds five
kinds of hard changes in 24 samples, far more than a routine run; the
changes are in coding exons only.

## References

1. Cabello-Aguilar S *et al.* ifCNV: A novel isolation-forest-based package to
   detect copy-number variations from various targeted NGS datasets. *Mol Ther
   Nucleic Acids* 2022;30:174-183. [doi:10.1016/j.omtn.2022.09.009](https://doi.org/10.1016/j.omtn.2022.09.009)
2. Liu FT, Ting KM, Zhou ZH. Isolation Forest. *Proc. IEEE ICDM* 2008:413-422.
   [doi:10.1109/ICDM.2008.17](https://doi.org/10.1109/ICDM.2008.17)
3. Anders S, Huber W. Differential expression analysis for sequence count data.
   *Genome Biol* 2010;11:R106. [doi:10.1186/gb-2010-11-10-r106](https://doi.org/10.1186/gb-2010-11-10-r106)
4. Smyth GK. Linear models and empirical Bayes methods for assessing
   differential expression in microarray experiments. *Stat Appl Genet Mol Biol*
   2004;3:Article3. [doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027)
5. Olshen AB, Venkatraman ES, Lucito R, Wigler M. Circular binary segmentation
   for the analysis of array-based DNA copy number data. *Biostatistics*
   2004;5:557-572. [doi:10.1093/biostatistics/kxh008](https://doi.org/10.1093/biostatistics/kxh008)
6. Venkatraman ES, Olshen AB. A faster circular binary segmentation algorithm
   for the analysis of array CGH data. *Bioinformatics* 2007;23:657-663.
   [doi:10.1093/bioinformatics/btl646](https://doi.org/10.1093/bioinformatics/btl646)
7. PEP 619, Python 3.10 release schedule. <https://peps.python.org/pep-0619/>
8. PEP 621, Storing project metadata in pyproject.toml. <https://peps.python.org/pep-0621/>
9. PEP 503, Simple Repository API (name normalisation). <https://peps.python.org/pep-0503/>
10. PEP 8, Style Guide for Python Code. <https://peps.python.org/pep-0008/>
11. Li H, Handsaker B, Wysoker A *et al.* The Sequence Alignment/Map format and
    SAMtools. *Bioinformatics* 2009;25:2078-2079.
    [doi:10.1093/bioinformatics/btp352](https://doi.org/10.1093/bioinformatics/btp352)
12. Bonfield JK, Marshall J, Danecek P *et al.* HTSlib: C library for
    reading/writing high-throughput sequencing data. *GigaScience* 2021;10:giab007.
    [doi:10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007)
13. UCSC Genome Browser, BED format. <https://genome.ucsc.edu/FAQ/FAQformat.html#format1>
14. Sequence Alignment/Map format specification (SAMv1), sections 1.4 (FLAG,
    MAPQ). <https://samtools.github.io/hts-specs/SAMv1.pdf>
15. bedtools multicov documentation. <https://bedtools.readthedocs.io/en/latest/content/tools/multicov.html>
16. Picard MarkDuplicates documentation. <https://broadinstitute.github.io/picard/command-line-overview.html#MarkDuplicates>
17. Python documentation, multiprocessing: contexts and start methods.
    <https://docs.python.org/3/library/multiprocessing.html#contexts-and-start-methods>
18. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model
    analysis tools for RNA-seq read counts. *Genome Biol* 2014;15:R29.
    [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29)
19. Benjamini Y, Speed TP. Summarizing and correcting the GC content bias in
    high-throughput sequencing. *Nucleic Acids Res* 2012;40:e72.
    [doi:10.1093/nar/gks001](https://doi.org/10.1093/nar/gks001)
20. Talevich E, Shain AH, Botton T, Bastian BC. CNVkit: genome-wide copy number
    detection and visualization from targeted DNA sequencing. *PLoS Comput Biol*
    2016;12:e1004873. [doi:10.1371/journal.pcbi.1004873](https://doi.org/10.1371/journal.pcbi.1004873)
21. Rousseeuw PJ, Croux C. Alternatives to the median absolute deviation. *J Am
    Stat Assoc* 1993;88:1273-1283.
    [doi:10.1080/01621459.1993.10476408](https://doi.org/10.1080/01621459.1993.10476408)
22. scikit-learn documentation, `sklearn.ensemble.IsolationForest`
    (`score_samples`, `contamination`, `offset_`).
    <https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.IsolationForest.html>
23. Phipson B, Lee S, Majewski IJ, Alexander WS, Smyth GK. Robust hyperparameter
    estimation protects against hypervariable genes and improves power to detect
    differential expression. *Ann Appl Stat* 2016;10:946-963.
    [doi:10.1214/16-AOAS920](https://doi.org/10.1214/16-AOAS920)
24. Ritchie ME, Diyagama D, Neilson J *et al.* Empirical array quality weights in
    the analysis of microarray data. *BMC Bioinformatics* 2006;7:261.
    [doi:10.1186/1471-2105-7-261](https://doi.org/10.1186/1471-2105-7-261)
25. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and
    powerful approach to multiple testing. *J R Stat Soc B* 1995;57:289-300.
    [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
26. Jackson B, Scargle JD, Barnes D *et al.* An algorithm for optimal partitioning
    of data on an interval. *IEEE Signal Process Lett* 2005;12:105-108.
    [doi:10.1109/LSP.2001.838216](https://doi.org/10.1109/LSP.2001.838216)
27. Killick R, Fearnhead P, Eckley IA. Optimal detection of changepoints with a
    linear computational cost. *J Am Stat Assoc* 2012;107:1590-1598.
    [doi:10.1080/01621459.2012.737745](https://doi.org/10.1080/01621459.2012.737745)
28. Chakar S, Lebarbier E, Lévy-Leduc C, Robin S. A robust approach for
    estimating change-points in the mean of an AR(1) process. *Bernoulli*
    2017;23:1408-1447. [doi:10.3150/15-BEJ782](https://doi.org/10.3150/15-BEJ782)
29. Gnanadesikan R, Kettenring JR. Robust estimates, residuals, and outlier
    detection with multiresponse data. *Biometrics* 1972;28:81-124.
    [doi:10.2307/2528963](https://doi.org/10.2307/2528963)
30. Marioni JC, Thorne NP, Valsesia A *et al.* Breaking the waves: improved
    detection of copy number variation from microarray-based comparative genomic
    hybridization. *Genome Biol* 2007;8:R228.
    [doi:10.1186/gb-2007-8-10-r228](https://doi.org/10.1186/gb-2007-8-10-r228)
31. Diskin SJ, Li M, Hou C *et al.* Adjustment of genomic waves in signal
    intensities from whole-genome SNP genotyping platforms. *Nucleic Acids Res*
    2008;36:e126. [doi:10.1093/nar/gkn556](https://doi.org/10.1093/nar/gkn556)
32. Fisher RA. On the "probable error" of a coefficient of correlation deduced
    from a small sample. *Metron* 1921;1:3-32.
    <https://digital.library.adelaide.edu.au/dspace/handle/2440/15169>
33. Efron B, Morris C. Data analysis using Stein's estimator and its
    generalizations. *J Am Stat Assoc* 1975;70:311-319.
    [doi:10.1080/01621459.1975.10479864](https://doi.org/10.1080/01621459.1975.10479864)
34. Sherman J, Morrison WJ. Adjustment of an inverse matrix corresponding to a
    change in one element of a given matrix. *Ann Math Stat* 1950;21:124-127.
    [doi:10.1214/aoms/1177729893](https://doi.org/10.1214/aoms/1177729893)
35. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin
    Trials* 1986;7:177-188.
    [doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456(86)90046-2)
36. Harville DA. Maximum likelihood approaches to variance component
    estimation and to related problems. *J Am Stat Assoc* 1977;72:320-338.
    [doi:10.1080/01621459.1977.10480998](https://doi.org/10.1080/01621459.1977.10480998)
37. Cohen AC. Estimating the mean and variance of normal populations from
    singly truncated and doubly truncated samples. *Ann Math Stat*
    1950;21:557-569. <https://projecteuclid.org/euclid.aoms/1177729751>
38. Dunn OJ. Multiple comparisons among means. *J Am Stat Assoc*
    1961;56:52-64.
39. Satterthwaite FE. An approximate distribution of estimates of variance
    components. *Biometrics Bulletin* 1946;2:110-114.
    [doi:10.2307/3002019](https://doi.org/10.2307/3002019)
40. Jewell S, Fearnhead P, Witten D. Testing for a change in mean after
    changepoint detection. *J R Stat Soc Series B Stat Methodol*
    2022;84:1082-1104.
    [doi:10.1111/rssb.12501](https://doi.org/10.1111/rssb.12501)
41. CNVkit documentation, `call`.
    <https://github.com/etal/cnvkit/blob/master/doc/pipeline.rst>
42. Pinto D, Darvishi K, Shi X *et al.* Comprehensive assessment of
    array-based platforms and calling algorithms for detection of copy number
    variants. *Nat Biotechnol* 2011;29:512-520.
    [doi:10.1038/nbt.1852](https://doi.org/10.1038/nbt.1852)
43. Coulet F, Pires F, Rouleau E *et al.* A one-step prescreening for point
    mutations and large rearrangement in BRCA1 and BRCA2 genes using
    quantitative polymerase chain reaction and high-resolution melting curve
    analysis. *Genet Test Mol Biomarkers* 2010;14:677-690.
    [doi:10.1089/gtmb.2009.0183](https://doi.org/10.1089/gtmb.2009.0183)
44. Tester DJ, Cronk LB, Carr JL *et al.* Allelic dropout in long QT syndrome
    genetic testing: a possible mechanism underlying false-negative results.
    *Heart Rhythm* 2006;3:815-821.
    [doi:10.1016/j.hrthm.2006.03.016](https://doi.org/10.1016/j.hrthm.2006.03.016)
45. Danecek P, Auton A, Abecasis G *et al.* The variant call format and
    VCFtools. *Bioinformatics* 2011;27:2156-2158.
    [doi:10.1093/bioinformatics/btr330](https://doi.org/10.1093/bioinformatics/btr330)
46. The Variant Call Format specification, version 4.4.
    <https://samtools.github.io/hts-specs/VCFv4.4.pdf>
47. WHATWG. HTML Living Standard, section "Restrictions for contents of
    `script` elements" (scripting).
    <https://html.spec.whatwg.org/multipage/scripting.html> (read in the
    source of the standard, <https://github.com/whatwg/html>).
48. OWASP Cheat Sheet Series. Cross Site Scripting Prevention Cheat Sheet,
    section "Safe Sinks".
    <https://cheatsheetseries.owasp.org/cheatsheets/Cross_Site_Scripting_Prevention_Cheat_Sheet.html>
    (read in its source, <https://github.com/OWASP/CheatSheetSeries>).
49. Samuelson PA. How deviant can you be? *J Am Stat Assoc*
    1968;63:1522-1525.
    [doi:10.2307/2285901](https://doi.org/10.2307/2285901)
50. Cook RD, Weisberg S. *Residuals and Influence in Regression.* New York:
    Chapman and Hall; 1982.
    <https://conservancy.umn.edu/items/128d305b-746c-4f3d-be1b-d0e37e7ff6e9>
51. Davies L, Gather U. The identification of multiple outliers. *J Am Stat
    Assoc* 1993;88:782-792.
    <https://research.tue.nl/en/publications/the-identification-of-multiple-outliers/>
52. Armbruster DA, Pry T. Limit of blank, limit of detection and limit of
    quantitation. *Clin Biochem Rev* 2008;29 Suppl 1:S49-S52.
    [PubMed 18852857](https://pubmed.ncbi.nlm.nih.gov/18852857/)
53. Aitchison J, Ho CH. The multivariate Poisson-log normal distribution.
    *Biometrika* 1989;76:643-653.
    [doi:10.1093/biomet/76.4.643](https://doi.org/10.1093/biomet/76.4.643)
54. Morales J, Pujar S, Loveland JE *et al.* A joint NCBI and EMBL-EBI
    transcript set for clinical genomics and research. *Nature*
    2022;604:310-315.
    [doi:10.1038/s41586-022-04558-8](https://doi.org/10.1038/s41586-022-04558-8)
55. Illumina iGenomes, *Homo sapiens* UCSC hg38: RefSeq table
    (<https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/Annotation/Genes/refFlat.txt.gz>)
    and genome sequence
    (<https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa>),
    copies of 2017.
56. Smits AJJ, Kummer JA, de Bruin PC *et al.* The estimation of tumor cell
    percentage for molecular testing by pathologists is not accurate. *Mod
    Pathol* 2014;27:168-174.
    [doi:10.1038/modpathol.2013.134](https://doi.org/10.1038/modpathol.2013.134)
57. Brownhill SC, Taylor C, Burchill SA. Chromosome 9p21 gene copy number and
    prognostic significance of p16 in ESFT. *Br J Cancer* 2007;96:1914-1923.
    [doi:10.1038/sj.bjc.6603819](https://doi.org/10.1038/sj.bjc.6603819)
58. Aldea M, Lenahan SM, Locquet M-A *et al.* MTAP loss is frequent in
    oncogene-driven NSCLC and may confer sensitivity to combined PRMT5
    inhibitors and targeted therapies. *Ann Oncol* 2026;37:946-959.
    [doi:10.1016/j.annonc.2026.03.001](https://doi.org/10.1016/j.annonc.2026.03.001)
59. Gan HK, Cvrljevic AN, Johns TG. The epidermal growth factor receptor
    variant III (EGFRvIII): where wild things are altered. *FEBS J*
    2013;280:5350-5370.
    [doi:10.1111/febs.12393](https://doi.org/10.1111/febs.12393)
60. Taylor AM, Shih J, Ha G *et al.* Genomic and functional approaches to
    understanding cancer aneuploidy. *Cancer Cell* 2018;33:676-689.e3.
    [doi:10.1016/j.ccell.2018.03.007](https://doi.org/10.1016/j.ccell.2018.03.007)
61. Lee M, Kang SY, Suh YL. Genetic alterations of epidermal growth factor
    receptor in glioblastoma: the usefulness of immunohistochemistry. *Appl
    Immunohistochem Mol Morphol* 2019;27:589-598.
    [doi:10.1097/PAI.0000000000000669](https://doi.org/10.1097/PAI.0000000000000669)
62. Raney BJ, Barber GP, Benet-Pagès A *et al.* The UCSC Genome Browser
    database: 2024 update. *Nucleic Acids Res* 2024;52:D1082-D1088.
    [doi:10.1093/nar/gkad987](https://doi.org/10.1093/nar/gkad987)
63. Spurr LF, Touat M, Taylor AM *et al.* Quantification of aneuploidy in
    targeted sequencing data using ASCETS. *Bioinformatics*
    2021;37:2461-2463.
    [doi:10.1093/bioinformatics/btaa980](https://doi.org/10.1093/bioinformatics/btaa980);
    minimum breadth of coverage in its README
    (<https://github.com/beroukhim-lab/ascets>).
64. Zöllner S, Pritchard JK. Overcoming the winner's curse: estimating
    penetrance parameters from case-control data. *Am J Hum Genet*
    2007;80:605-615.
    [doi:10.1086/512821](https://doi.org/10.1086/512821)
65. CNVkit 0.9.14, source code: `batch_run_sample` and the defaults of
    `batch` (<https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/batch.py>),
    the bins dropped by `fix`
    (<https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/fix.py>,
    <https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/params.py>), `bintest`
    (<https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/bintest.py>) and
    `by_arm` (<https://github.com/etal/cnvkit/blob/v0.9.14/skgenome/gary.py>);
    the inference of sex: `verify_sample_sex`
    (<https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/cmdutil.py>), `guess_xx`
    (<https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/cnary.py>) and
    `infer_sexes` (<https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/reference.py>).
66. Dilliott AA, Al Nasser A, Elnagheeb M *et al.* Clinical testing panels for
    ALS: global distribution, consistency, and challenges. *Amyotroph Lateral
    Scler Frontotemporal Degener* 2023;24:420-435.
    [doi:10.1080/21678421.2023.2173015](https://doi.org/10.1080/21678421.2023.2173015)
