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
  largest correction is logged, and the correction can be turned off.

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

`ifcnv call` continues with the segmentation. It adds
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
  block b; and noise e_t. Blocks are runs of targets less than 100 kb apart
  (`block_gap`): roughly, genes. The offsets are independent between blocks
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
- A segment within one block absorbs the offset of its block in its level:
  its cost is its RSS and its level m. The level is tested against 0, so the
  offset adds to its variance: 1/Σcc + τ_b².
- A segment that spans several blocks has one level λ, around which the means
  m_i of its parts (its targets in block i, of precision cc_i) vary by their
  offsets. The covariance of a part is its chain's plus τ_i²11'; by the
  Sherman-Morrison formula [34], the GLS quadratic form of the segment splits
  into Σ RSS_i + Σ ω_i (m_i − λ̂)², with ω_i = 1 / (1/cc_i + τ_i²),
  λ̂ = Σ ω_i m_i / Σ ω_i and Var(λ̂) = 1 / Σ ω_i. These are the weights of a
  random-effects meta-analysis [35]: a part counts for at most 1/τ_i², however
  many targets it has. With the statistics of whole blocks summed
  cumulatively, and those of the partial blocks at both ends of a segment
  kept for every target, the cost of any segment is still O(1).
- That cost leaves out the log-determinant of the offsets,
  Σ log(1 + τ_i² cc_i). Cutting a segment at the boundary between two blocks
  then gains (m_1 − m_2)² / (1/ω_1 + 1/ω_2), which follows χ² with one degree
  of freedom without CNV. With the log-determinant, boundaries between genes
  would be cheaper places for a breakpoint than pairs of targets within
  genes, for the same step.
- Segments are independent given the breakpoints. Within a block, the chain
  is cut at each breakpoint, which raises the log-determinant of the
  covariance by −log(1 − ρ²); a segment that ends inside a block takes the
  offset of that block for itself, and so does the next segment. The cost of
  a partition is the sum of the costs of its segments, plus those terms and a
  penalty β per breakpoint.
- The partition of least cost is found exactly by optimal partitioning [26],
  in O(n²) per chromosome of n targets, vectorised over the samples. PELT's
  pruning [27] needs a constant K such that cutting a segment never raises its
  cost by more than K. Here, cutting the chain replaces the conditional
  likelihood of the target after the cut by its marginal one, which can raise
  the cost by any amount.
- Chakar *et al.* segment a series whose noise is an AR(1) process by
  decorrelating it with a robust estimate of the autocorrelation, then
  running dynamic programming [28]. The model here is the same idea with one
  ρ per pair of neighbours, since the distance between targets varies along a
  panel, and with the offsets of genes.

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
  blocks).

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
  follows the model gets at least one breakpoint with probability α (α/3 of
  the option `--alpha` of `ifcnv call`, 0.05/3 by default: section 10). Profiles without CNV are drawn from
  the model: an offset of variance τ_b² per block, plus the chain within
  blocks, with the ρ of the run and the standard deviations σ_t of a sample
  of factor 1. A sample's factor k_j scales its noise within blocks, not its
  offsets: β hardly depends on it. For each profile, the critical penalty is the largest gain per
  breakpoint of a partition with one or two breakpoints over the whole
  chromosome, maximised over the chromosomes. β is the 1 − α quantile of the
  critical penalties of 1000 profiles (`--simulations`).
- A null profile whose best partition has three breakpoints or more, while no
  partition with one or two beats the whole chain, is missed. On profiles
  drawn from the model fitted to simulated runs, offsets included, the
  fraction that gets a breakpoint with the penalty of the run is 0.044 to
  0.069 for α = 0.05, and 0.008 to 0.015 for α = 0.01 (one run per n and τ,
  4000 profiles each; benchmark below, part 1).
- Cost grows with the square of the number of targets per chromosome. With
  1000 profiles and genes of 25 targets, the calibration takes 2 s for 1000
  targets on 5 chromosomes and 10 s for 4992 targets on 24 (208 per
  chromosome), where segmenting 96 samples takes 0.7 s. With 833 targets per
  chromosome (19992 in all), 200 profiles take 45 s and the 96 samples 19 s.
  Without blocks, on the same machine: 2 s, 12 s, 0.4 s, 26 s and 7 s.
  Fitting the gene offsets takes 0.1 s for 1000 targets in 40 genes (30
  members), 0.7 s for 4992 in 199 (60 members) and 2.9 s for 19992 in 799,
  of which 1.1 s for the prior, with the analytic gradient of its marginal
  likelihood (the whole fit takes 5.6 s with finite differences).
- In the example run, β = 12.9 for α = 0.05 (16.0 for α = 0.01). A segment of
  one target inside a chromosome needs two breakpoints, so roughly
  |T| > √(2β) = 5.1, where T is the deviation of that target in units of its
  standard deviation given its neighbours, which is smaller than its own
  standard deviation when they are correlated (√β = 3.6 at the end of a
  chromosome). A heterozygous deletion of one amplicon whose noise is 0.24
  (log2), between uncorrelated neighbours, is a deviation of 4.2: it will
  usually be missed. The calling stage tests single targets (section 10).

### Outputs

- `segments.tsv`: one row per segment: `sample`, `chrom`, `start` and `end`
  (of its first and last targets), `first_target`, `last_target`, `targets`,
  `n_eff` (the number of independent targets it is worth,
  1 + Σ(1 − ρ)/(1 + ρ) over its pairs of neighbours, with the ρ of the
  chain), `log2_ratio` (GLS level), `se` (its standard error, offsets
  included: √(1/Σcc + τ_b²) within a block, √(1/Σω) across blocks) and `t`.
- `offsets.tsv`: one row per block: `chrom`, `start` and `end`,
  `first_target`, `last_target`, `targets`, `fitted` (whether it entered the
  prior), `members` (the members whose data entered its likelihood),
  `outliers` (the members left out), `tau_own` (the maximum likelihood
  estimate of its offset's standard deviation, from the block alone) and
  `tau` (the posterior mean of τ_b², as a standard deviation).
- `provenance_call.json` records the prior (`offset_prior_df`,
  `offset_prior_sd`) and γ (`offset_factor_outside_pon`, 1 when the option is
  off).
- `pon.tsv`: `breakpoints`, and `residual_autocorrelation`, the correlation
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
the factor γ outside the PoN (selection), and at α = 0.01. The previous
version of this stage (commit 6b418c9: one τ, from the median of
m² / (v + τ²), and σ_t = √(s_t² − τ²) whatever k_j) segmented the same runs
for a = 0.

Fraction of the samples without CNV that get at least one breakpoint (10
runs per row; samples without CNV per row: 60, 120 and 240 for n = 12, 24
and 48):

| n | τ | a | Independent | Class | Pair | Common τ | Selection | Pair, α = 0.01 | Pair, 6b418c9 |
|---|---|---|---|---|---|---|---|---|---|
| 12 | 0 | 0 | 0.683 | 0.167 | 0.100 | 0.100 | 0.100 | 0.050 | 0.100 |
| 12 | 0.07 | 0 | 0.783 | 0.217 | 0.167 | 0.183 | 0.167 | 0.133 | 0.150 |
| 12 | 0.15 | 0 | 0.750 | 0.167 | 0.083 | 0.133 | 0.083 | 0.033 | 0.083 |
| 12 | 0.15 | 0.5 | 0.817 | 0.300 | 0.217 | 0.217 | 0.217 | 0.083 | |
| 24 | 0 | 0 | 0.800 | 0.142 | 0.025 | 0.025 | 0.025 | 0.008 | 0.042 |
| 24 | 0.07 | 0 | 0.817 | 0.125 | 0.058 | 0.050 | 0.058 | 0.025 | 0.042 |
| 24 | 0.15 | 0 | 0.792 | 0.292 | 0.158 | 0.175 | 0.158 | 0.067 | 0.083 |
| 24 | 0.15 | 0.5 | 0.817 | 0.267 | 0.158 | 0.158 | 0.150 | 0.100 | |
| 48 | 0 | 0 | 0.771 | 0.113 | 0.058 | 0.058 | 0.058 | 0.021 | 0.054 |
| 48 | 0.07 | 0 | 0.779 | 0.188 | 0.083 | 0.092 | 0.083 | 0.037 | 0.083 |
| 48 | 0.15 | 0 | 0.783 | 0.200 | 0.092 | 0.092 | 0.096 | 0.037 | 0.083 |
| 48 | 0.15 | 0.5 | 0.800 | 0.183 | 0.092 | 0.113 | 0.079 | 0.013 | |

Over the 420 samples without CNV of each scenario, with the default at
α = 0.05: 5.5 % get a breakpoint for τ = 0, 8.8 % for τ = 0.07, 11.0 % for
τ = 0.15 and 12.9 % for τ = 0.15 spread over the genes (6b418c9: 5.7, 8.1
and 8.3 %). At α = 0.01: 2.1, 4.7, 4.5 and 4.8 %. With independent targets,
68 to 82 % of the samples get a breakpoint; with one ρ per class, 11 to
30 %: the pairs whose correlation is 0 look like breakpoints. The excess
over α grows with τ; it comes from inside the genes (next table and
below).

Where those breakpoints fall (default, α = 0.05, all runs of each scenario):

| τ | a | Between two genes | Inside genes | Between two genes, 6b418c9 | Inside genes, 6b418c9 |
|---|---|---|---|---|---|
| 0 | 0 | 0 | 29 | 0 | 28 |
| 0.07 | 0 | 0 | 45 | 3 | 37 |
| 0.15 | 0 | 1 | 57 | 3 | 51 |
| 0.15 | 0.5 | 4 | 73 | | |

Standard deviation of t over the segments that span a whole chromosome in
samples without CNV (1 when t is calibrated): chromosomes of one gene, and,
for the default, chromosomes of two genes; `pair, no offset` leaves τ_b out
of the standard error of the one-gene segments:

| n | τ | a | Independent | Class | Pair | Common τ | Selection | Pair, no offset | Pair, two genes | Pair, 6b418c9 |
|---|---|---|---|---|---|---|---|---|---|---|
| 12 | 0 | 0 | 0.76 | 0.89 | 0.84 | 0.85 | 0.83 | 0.92 | 0.80 | 0.90 |
| 12 | 0.07 | 0 | 0.77 | 0.82 | 0.79 | 0.79 | 0.77 | 2.22 | 0.69 | 1.17 |
| 12 | 0.15 | 0 | 0.95 | 0.99 | 0.97 | 1.00 | 0.93 | 4.27 | 0.85 | 1.25 |
| 12 | 0.15 | 0.5 | 1.02 | 1.12 | 1.08 | 1.27 | 1.03 | 4.33 | 0.88 | |
| 24 | 0 | 0 | 0.91 | 0.91 | 0.88 | 0.88 | 0.88 | 0.96 | 0.83 | 0.93 |
| 24 | 0.07 | 0 | 0.95 | 0.92 | 0.87 | 0.86 | 0.86 | 2.17 | 0.84 | 1.04 |
| 24 | 0.15 | 0 | 0.99 | 1.02 | 0.99 | 1.00 | 0.94 | 4.51 | 0.91 | 1.13 |
| 24 | 0.15 | 0.5 | 1.07 | 1.04 | 1.01 | 1.09 | 0.94 | 3.90 | 0.94 | |
| 48 | 0 | 0 | 0.94 | 0.94 | 0.91 | 0.92 | 0.91 | 0.99 | 0.91 | 0.97 |
| 48 | 0.07 | 0 | 0.98 | 0.98 | 0.94 | 0.96 | 0.94 | 2.36 | 0.88 | 1.03 |
| 48 | 0.15 | 0 | 0.98 | 0.99 | 0.97 | 0.99 | 0.94 | 4.42 | 0.92 | 1.05 |
| 48 | 0.15 | 0.5 | 1.01 | 1.01 | 0.99 | 1.15 | 0.95 | 3.62 | 0.95 | |

t is now calibrated within a gene (0.79 to 1.08, against 0.90 to 1.25 for
6b418c9, whose τ was too small), and slightly conservative across two genes
(0.69 to 0.95). When the genes have different τ_g, one τ for all of them
leaves t too large (1.09 to 1.27). Without τ_b in the standard error, t would
be 2 to 4.5 times too large.

The offset standard deviation of each gene against its true τ_g: mean and
standard deviation of log(τ̂_g / τ_g) over the 15 genes and 10 runs:

| n | τ | a | Pair: mean | Pair: sd | Common τ: mean | Common τ: sd |
|---|---|---|---|---|---|---|
| 12 | 0.07 | 0 | 0.152 | 0.106 | 0.145 | 0.073 |
| 12 | 0.15 | 0 | 0.004 | 0.095 | −0.023 | 0.067 |
| 12 | 0.15 | 0.5 | 0.068 | 0.467 | −0.013 | 0.543 |
| 24 | 0.07 | 0 | 0.014 | 0.069 | 0.013 | 0.035 |
| 24 | 0.15 | 0 | −0.038 | 0.088 | −0.050 | 0.073 |
| 24 | 0.15 | 0.5 | −0.015 | 0.341 | −0.110 | 0.448 |
| 48 | 0.07 | 0 | −0.015 | 0.091 | −0.022 | 0.047 |
| 48 | 0.15 | 0 | −0.066 | 0.067 | −0.084 | 0.031 |
| 48 | 0.15 | 0.5 | −0.012 | 0.288 | −0.144 | 0.531 |

τ_g is estimated within 7 % on average from n = 24 on (15 % too large for
n = 12 and τ = 0.07). When the genes share one τ, a τ per gene costs some
precision (standard deviation of the log error 0.07 to 0.11, against 0.03 to
0.07 with one τ); when they do not, it gains (0.29 to 0.47, against 0.45 to
0.54). The estimate of 6b418c9 was 15 to 23 % too small for τ = 0.15 (0.115 to
0.127).

CNVs found (a segment with a reciprocal overlap of at least 50 % and the same
sign), in runs without gene offsets:

| Targets | Change | Independent | Class | Pair | Pair, α = 0.01 | Pair, exact bounds | Pair, median \|t\| |
|---|---|---|---|---|---|---|---|
| 1 | gain | 0.12 | 0.28 | 0.24 | 0.16 | 0.24 | 5.5 |
| 1 | loss | 0.62 | 0.73 | 0.72 | 0.67 | 0.70 | 7.0 |
| 2 | gain | 0.22 | 0.28 | 0.30 | 0.18 | 0.30 | 5.5 |
| 2 | loss | 1.00 | 1.00 | 1.00 | 0.98 | 0.98 | 8.3 |
| 5 | gain | 0.95 | 0.85 | 0.75 | 0.65 | 0.65 | 6.7 |
| 5 | loss | 1.00 | 1.00 | 1.00 | 1.00 | 0.98 | 10.7 |
| 20 | gain | 1.00 | 1.00 | 1.00 | 1.00 | 0.85 | 12.3 |
| 20 | loss | 0.98 | 1.00 | 1.00 | 1.00 | 0.92 | 21.4 |

40 to 60 CNVs per row (gains of 5 and 20 targets only occur with n = 24 and 48).

With ρ per pair at α = 0.05, losses (log2 −1) are found 72 % of the time when
they cover one target, always from two targets on; gains (log2 0.58) 24 % of
the time for one target, 30 % for two, 75 % for five and always for 20. The
bounds are exact for most CNVs found. Modelling the correlation helps short
events among correlated neighbours: a deviation that the neighbours do not
share is unlikely under the chain, so one-target losses are found 72 % of the
time against 62 % with independent targets. Independent targets find more
gains of five targets (95 % against 75 %), but at the price of a breakpoint in
68 to 82 % of the samples without CNV.

CNVs found by the default at α = 0.05, by scenario (τ, a):

| Targets | Change | 0, 0 | 0.07, 0 | 0.15, 0 | 0.15, 0.5 | 0.15, 0 (6b418c9) |
|---|---|---|---|---|---|---|
| 1 | gain | 0.24 | 0.16 | 0.08 | 0.08 | 0.08 |
| 1 | loss | 0.72 | 0.73 | 0.62 | 0.57 | 0.57 |
| 2 | gain | 0.30 | 0.34 | 0.18 | 0.28 | 0.18 |
| 2 | loss | 1.00 | 0.82 | 0.82 | 0.78 | 0.78 |
| 5 | gain | 0.75 | 0.82 | 0.42 | 0.62 | 0.33 |
| 5 | loss | 1.00 | 1.00 | 0.98 | 0.95 | 0.98 |
| 20 | gain | 1.00 | 1.00 | 0.95 | 0.95 | 0.93 |
| 20 | loss | 1.00 | 1.00 | 1.00 | 0.98 | 1.00 |

Sensitivity is that of 6b418c9 or better (gains of 5 targets for τ = 0.15:
0.42 against 0.33), partly thanks to the excess of breakpoints inside genes
(below). It still falls as τ grows, although a CNV inside a gene is judged
against the rest of its gene, where the offset cancels: the gains of 5
targets, 0.75 for τ = 0, are found 42 % of the time for τ = 0.15.

On profiles drawn from the fitted model (part 1 of the benchmark, 4000
profiles per run), the fraction with a breakpoint is 0.047 to 0.068 for
α = 0.05 and 0.008 to 0.017 for α = 0.01: the penalty is right for the model.
The excess on the simulated runs is a gap between the model and the runs.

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
  breakpoint fall from 9.7 to 1.4 % (n = 24) and from 12.5 to 4.2 % (n = 48;
  6 runs each, τ = 0.15). In runs simulated the same way, the differences
  between neighbours, where the offset cancels, have the variance the model
  predicts (observed over predicted, 0.89 to 0.98): the gap is at longer
  range. The previous version underestimated τ, which left part of the
  offsets in σ_t and ρ and hid the gap, at the cost of t too large across
  whole genes. To close it, the noise within genes could be estimated from
  contrasts in which the offset cancels (deviations of the targets from
  their gene's mean in each member), instead of by difference.
- A gene with CNVs in several members gets a large τ_b, which hides them.
  In the example run, τ_PTEN = 0.169, against 0.064 to 0.091 for the other
  genes; the members' PTEN levels include +0.54 (E22D01256T), −0.39
  (M22D01252) and +0.22 (X22D01254), none left out at the 0.999 bound
  under τ = 0.169. Whether they are CNVs or a gene that moves more than the
  others cannot be told from this run.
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
gives the values of the previous version (6b418c9: one τ = 0.053 for all
genes).

- Correlation of the z-scores: 0.83 for the class `overlap` (the amplicons of
  an exon; 250 pairs, spread 1.09 on Fisher's scale, weight 0.92), 0.29 for
  the other pairs (133 pairs, weight 0.74). The noise within blocks
  correlates at 0.81 within exons and 0.28 between them (means over the
  pairs). β = 13.0, was 12.9.
- Offsets: τ_b = 0.091 for PDGFRA, 0.089 for KIT, 0.169 for PTEN, 0.065 for
  BRCA2 and 0.064 for NF1 (0.101, 0.098, 0.179, 0.063 and 0.065 from each
  block alone); prior with d0 = 4.5 degrees of freedom and s0 = 0.077. One
  member is left out of BRCA2: D22D01253T, whose BRCA2 is at +0.32.
- PoN members with a breakpoint: 2 of 13, as before. X22D01254 has a loss of BRCA2
  exons 2-3 (3 targets, log2 −0.95, t = −8.9) and D22D01259T a loss of NF1
  exon 15 (2 targets, −0.82, t = −5.1) and of NF1 exons 43-44 (5 targets,
  −0.38, t = −4.3), where X22D00867 has a deep loss of two targets (−4.60): a
  site to watch for recurrent dropouts.
- Whole genes: chr4 (PDGFRA to KIT, 61 targets) gained in N22D01242 (log2
  1.91, t = 24.7, was 30.7), P22D01262 (1.39, 18.4, was 23.7) and N22D01235
  (1.30, 16.2, was 19.6); BRCA2 lost in N22D01235 (−0.66, −9.0, was −10.1)
  and gained in D22D01243T (0.75, 10.1, was 11.3); NF1 lost in D22D01243T
  (−0.33, −4.6, was −5.2); PTEN lost in N22D01235 (−0.60, −3.2, was −4.3);
  BRCA2 at +0.32 in D22D01253T, a member (4.4, was 4.9). The t now follow each
  gene's τ: PTEN, whose τ is the largest, loses the most.
- PTEN in N22D01242 is cut in two: exons 1-5 at −2.95 (t = −14.3) and 6-9 at
  −2.34 (−12.1); it was one segment at −2.58 (−19.9). Since τ_PTEN is large,
  less of the targets' variance is left to the noise within PTEN, whose
  contrasts weigh more: P22D01258 also gets PTEN exon 1 apart (one target,
  −0.60, t = −2.5).
- Other segments with |t| ≥ 4: BRCA2 exon 2 lost in D22D01255T (one target,
  −4.97, t = −7.3), and in X22D00867, whose noise factor is 6.6, losses of
  BRCA2 exons 2-3 (−2.70, t = −4.3), exon 11 (−5.85, −6.3) and NF1 exon 43
  (−4.60, −5.0). X22D00867 has 12 breakpoints, was 9: the calling stage
  flags the calls of such samples `noisy` (section 10). P22D01258 has 7, was 6.
- Residual autocorrelation: −0.10 to 0.15, was −0.11 to 0.13.

### ifCNV 0.2 options for this stage

ifCNV 0.2 has no segmentation: within an aberrant sample, a one-dimensional
Isolation Forest flags targets, and a localisation score (`-sT`) summarises
them per region. Version 2 replaces both with this stage. Its options:
`--alpha` (of which the breakpoints get a third, section 10), `--simulations`
(number of simulated profiles) and `--seed` (shared with the Isolation
Forest).

## 10. Calls (stage 5)

`ifcnv call` now goes on to the calls. It adds `calls.tsv` (one row per
call), one VCF file per sample in `vcf/`, `genes.tsv` (the level of every
gene of every sample), `samples.tsv` (the baseline, the tests and the flags of
each sample) and, to `segments.tsv`, the test of each segment against the
baseline of its sample (`log2_recentred`, `se_recentred`, `t_recentred`,
`df_recentred`, `offset_members`, `p_adjusted`, `significant`). The option
`--profile` (`germline` or `somatic`) is required. Under `results`,
`provenance_call.json` records the number of calls, of samples with a call
and of PoN members with a call.

### Error rate of a sample

A laboratory reports each sample on its own: the error that matters is a
call in a sample without CNV, whose probability is set by `--alpha` (0.05 by
default). It is split in three equal parts (Bonferroni [38]):

- breakpoints: the penalty of the segmentation gives a sample without CNV a
  breakpoint with probability α/3 (section 9);
- levels of segments: each segment is tested against the baseline of its
  sample, with Bonferroni over its K segments, p_adjusted = min(1, 3Kp);
- single targets: each target of a run of neutral targets is tested against
  the others, with Bonferroni over the n targets tested, p_adjusted =
  min(1, 3np).

In a sample without CNV, the segmentation finds no breakpoint with
probability 1 − α/3. Its segments are then its chromosomes, fixed in
advance, and each family of tests makes a false call with probability α/3 at
most: a false call has probability α at most. The argument holds under the
noise model of sections 8 and 9, estimated from the PoN members. The
simulations below check it on counts: it holds for the PoN members, but not
for the samples outside the PoN, whose gene offsets are larger than those of
the members it is estimated from.
In a sample with breakpoints, the segments are chosen from the data that
test them, and their tests are optimistic [40]: `p_adjusted` then ranks the
calls of that sample rather than giving their error rate. The penalty needs
at least 5 simulated profiles above it: `--simulations` is 1000 by default,
or 15/α if that is more (1500 for α = 0.01).

The tests of a sample are few (a few segments, a few hundred targets), and
the error to avoid is a false call in a patient's report, not a share of
false calls over the run: hence a family-wise error rate rather than a false
discovery rate [25].

### Baseline

The median-of-ratios normalisation centres each sample on its median target
(section 6), which a large CNV moves (N22D01242: −0.09 outside 4q12). Each
sample is therefore centred again on its own neutral targets, as CNVkit's
`call --center` does [20, 41]:

- The baseline of a sample is the level (below) of its autosomal targets
  outside significant segments.
- It is found by iteration. The first one leaves out the segments that are
  significant against 0, by the t of section 9 with the same Bonferroni
  correction. Every segment is tested against it, the baseline is computed
  again without the significant segments, and so on until they no longer
  change (`converged`; after 10 iterations, the flag `unstable`).
- `neutral_share` is the share of the autosomal targets of the sample that
  make its baseline. Below 0.5, the sample gets the flag `baseline`: most of
  its targets are in significant segments, and its copy numbers rest on the
  others.
- X and Y targets never enter the baseline; they are tested against it, with
  their own ploidy (below).
- A sample left without any autosomal neutral target is tested against 0
  (flag `uncentred`).

### Level of a segment

The level of a set of targets in a sample is the generalised least squares
(GLS) mean of the model of section 9. In each block b, the part of the set
has the GLS mean cw_b/cc_b, whose noise has the variance 1/cc_b, and the
offset of the block adds τ_b². The parts are weighted by
ω_b = 1/(1/cc_b + τ_b²), scaled to sum to 1. A segment S is compared with
the baseline B by the contrast L = level(S) − level(B). Its variance is the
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
  targets of the example run). The GLS mean of a part weighs target t by
  c_t = (S⁻¹1)_t / 1′S⁻¹1, and its noise variance changes by c_t times the
  relative change of the variance of target t (the weights minimise it:
  envelope theorem). Hence df_N = 1/Σ c_t²/df_t: df_t for one target, more
  for a long part, and the parts of the blocks add up as in Satterthwaite's
  formula. Under the chain, S⁻¹1 has two terms per target, and these sums
  come from cumulative sums.
- A whole gene, whose variance is mostly offset, gets about as many degrees
  of freedom as there are members (median 12 in the example run, with 13
  members); a segment of one target, about as many as its target (12 and 19
  for the two of the example run, whose targets have 17.7); a longer
  segment, more. Strongly correlated neighbours of unequal noise can give
  some targets negative GLS weights, and a segment fewer degrees of freedom
  than any of its targets: 4.5 for three targets of BRCA2 in X22D01254, 22
  for fifteen targets of NF1 in X22D00876.

### Single targets

The segmentation misses most changes of one target: one amplicon needs a
deviation above √(2β) ≈ 5 times its standard deviation given its neighbours
(section 9). Single targets are therefore tested apart, within each run of
targets of one block outside significant segments. Under the chain of the
noise model, x = μ1 + δe_i + noise for target i of the run. The GLS estimate
of δ with μ free is e_i′Mx / e_i′Me_i, with M = Q − Q11′Q/1′Q1 and Q the
inverse covariance of the run, and its variance is 1/e_i′Me_i. The offset
of the block is in μ and cancels. The whitening of the chain has two
non-zero terms per column, so that all the targets of a run cost O(n). Runs
of one target are not tested.

The estimate over its standard error is compared with Student's t on the
degrees of freedom of the target's variance (df_t, above). A target is
called when min(1, 3np) < α, n being the number of targets tested in the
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
  of the segment, or a wrong baseline.
- The state is `deep_deletion` (cn 0), `loss` (cn < P), `neutral` (cn = P,
  not intermediate), `gain` (cn < 2P) or `amplification`. An intermediate
  change with cn = P is a loss or a gain by its sign. Neutral segments are
  not called.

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

- Adjacent called segments in the same state (germline: the same cn;
  somatic: the same class) are merged and tested again as one set. Their
  `p_adjusted` is the largest of their parts.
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
- INFO: `LOG2`, `SE`, `TARGETS`, `GENES`, `EXONS`, `SOURCE` (segment or
  target), `CLASS`, `FLAGS`.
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
run size (12, 24 and 48 samples).

Samples without CNV with a breakpoint or a call (all scenarios):

| Samples | α | Breakpoint, PoN members | Call, PoN members | Breakpoint, outside the PoN | Call, outside the PoN | Call, all |
|---|---|---|---|---|---|---|
| 12 | 0.05 | 0.054 | 0.043 | 0.312 | 0.195 | 0.084 |
| 12 | 0.01 | 0.026 | 0.014 | 0.156 | 0.078 | 0.031 |
| 24 | 0.05 | 0.030 | 0.028 | 0.160 | 0.215 | 0.060 |
| 24 | 0.01 | 0.008 | 0.011 | 0.055 | 0.055 | 0.018 |
| 48 | 0.05 | 0.026 | 0.022 | 0.096 | 0.196 | 0.045 |
| 48 | 0.01 | 0.008 | 0.005 | 0.036 | 0.092 | 0.016 |

- The PoN members get a call at the rate α or below (0.014 for 0.01 in runs
  of 12, within one standard error of it). Their breakpoints exceed α/3, by
  1.6 to 3.2 times at α = 0.05 and 2.4 to 7.8 times at α = 0.01, more in
  small runs: the penalty is calibrated on profiles drawn from the fitted
  model, whose estimates (from the members of the run) they take as exact.
  The tests of the levels keep the calls of the members below α; their
  single-target calls stay within their share (0.003 to 0.008).
- The samples outside the PoN (13 to 27 % of the samples without CNV) get a
  call 4 to 9 times as often as α, from segments and single targets alike.
  The PoN is chosen on the same data: the Isolation Forest leaves out the
  samples whose noise, segment score or autocorrelation stand out (section
  7), and a gene offset or a target that chance made large raises the
  segment score. The members, on which the noise model and the offset
  variances are estimated, are the samples where chance did not; the others
  are tested against them. On the whole genes of the samples without CNV,
  the sum of t² over its expectation df/(df − 2) is 0.89 to 1.04 for the
  members and 1.5 to 2.5 outside the PoN when τ > 0 (without offsets, 0.56
  to 0.91: an offset variance estimated at 0 or above is then
  conservative).
- Over all the samples, the rate is near α in runs of 48 samples at
  α = 0.05 (0.045), above it in smaller runs and at α = 0.01. Estimating the
  offset variances on all the samples (robustly), a factor of the offsets of
  the samples outside the PoN (section 9, off by default), or a calibration
  of their tests that simulates the selection would address it; none is
  implemented. Calls outside the PoN carry no flag: these samples are where
  CNVs are expected, as in ifCNV 0.2, which calls the aberrant samples only.

CNVs found at α = 0.05 (a call of the right type that overlaps the CNV by at
least 50 % of the targets of each), all scenarios:

| CNV | Loss, runs of 12 and 24 | Loss, runs of 48 | Gain, runs of 12 and 24 | Gain, runs of 48 |
|---|---|---|---|---|
| 1 target | 0.49 | 0.84 | 0.22 | 0.32 |
| 2 targets | 0.68 | 0.84 | 0.10 | 0.28 |
| 3 targets | 0.81 | 0.91 | 0.29 | 0.38 |
| 5 targets | 0.91 | 0.96 | 0.38 | 0.56 |
| 10 targets | 0.98 | 0.98 | 0.67 | 0.83 |
| Whole gene | 0.96 | 0.97 | 0.68 | 0.74 |

- Losses of one copy are found from one target in runs of 48 samples; gains
  need more targets. In small runs, the variances of the targets have fewer
  degrees of freedom, and Student's t raises the thresholds.
- Gene offsets as large as the change hide it: a whole-gene gain is found in
  95 to 100 % of the runs at τ ≤ 0.07, and in 27 % (runs of 12 and 24) and
  38 % (runs of 48) at τ = 0.15 in every gene, where the gain is 3.9
  standard deviations of an offset.
- At α = 0.05, 2 to 14 % of the samples with a CNV also get a call
  elsewhere.
- A run of 48 samples takes about 2 s: 1.0 s for the normalisation, the PoN
  and the noise model, 0.5 s for the segmentation and 0.5 s for the calls.

### Example run of ifCNV 0.2

The command takes 3 s from the count matrix to the VCF files. It makes 21
calls in 12 of the 22 samples; 6 pass the filters.

- The changes that ifCNV 0.2 reports (`examples/output_chromArm`) are
  called: 4q12 (PDGFRA and KIT, 61 targets) amplified in N22D01242 (log2
  1.97, 7.9 copies: cn 6, "6 or more") and in P22D01262 (1.49, 5.6 copies),
  and PTEN lost on both copies in N22D01242 (−2.51, 0.35 copies; the two
  segments of section 9 merged). N22D01235 also carries the 4q12
  amplification (1.13, 4.4 copies), with losses of PTEN (−0.77, 1.2 copies)
  and BRCA2 (−0.83, 1.1 copies). The three 4q12 calls are `recurrent`.
- N22D01235 and D22D01243T are flagged `baseline`: their baselines rest on 42
  % and 21 % of their autosomal targets. D22D01243T has a gain of BRCA2
  (0.77, 3.4 copies) and an intermediate loss of NF1 (−0.32, 1.6 copies).
- Short changes: BRCA2 exon 2 lost on both copies in D22D01255T (one target,
  −5.00) and BRCA2 exons 19-20 lost in P22D01258 (3 targets, −0.82). The
  loss of PTEN exon 1 in P22D01258 (one target, −0.76), called with the
  normal distribution, is not called with Student's t.
- PoN members with a call, 3 of 13: D22D01253T (BRCA2, +0.48, 2.8 copies),
  X22D01254 (BRCA2 exons 2-3, 3 targets, −0.98) and D22D01259T (NF1 exon 15,
  2 targets, −0.83). E22D01256T, whose PTEN is at +0.54 (t = 2.9, 14 degrees
  of freedom), is not called.
- The three noisy samples, of noise factors 3.3 to 6.7, have 8 calls, all
  `noisy`: P22D01234 1, X22D00876 1 and X22D00867 6, among which four
  single targets of BRCA2 exon 11, from −6.65 to +6.72.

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
| Small synthetic run: 4 chromosomes, 12 genes of 10 targets | 16 | 120 | 0.09 MB | 0.08 s |
| Example run of ifCNV 0.2 | 32 (22 analysed) | 388 (387 analysed) | 0.19 MB | 0.09 s |
| Large synthetic run: 22 autosomes, genes of 20 targets | 48 | 20,000 | 11.7 MB | 0.3 s |

Times measured in headless Chromium (Playwright), the only browser the
report has been tested in. With 20,000 targets, changing sample redraws both
charts in about 10 ms. The size grows with samples × targets, about 12 bytes
per target and sample: log2 ratios are rounded to 3 decimals and z-scores to
1 in the page only.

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
  baseline of the sample (section 10), in genomic order, with the segments
  (section 9) and the calls. The vertical scale is the same for every
  sample, −2 to 1.5 in the germline profile and −2.5 to 2.5 in the somatic
  profile, so that profiles compare from one sample to the next. It widens
  to the levels of the calls of the sample, up to −4 and 3, so that an
  amplification or a loss of both copies keeps its height; values beyond
  the scale are drawn as triangles at the edge. In the germline profile,
  dashed lines mark one and three copies (log2 ratios −1 and
  log2(3/2) = 0.58).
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
