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
| 4. Segmentation of consecutive targets (CBS family [5, 6]), empirical null | `segment` | planned |
| 5. Calls and annotation; germline and somatic profiles | `call` | planned |
| 6. Self-contained HTML report | `report` | planned |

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
- The residual shift (a fraction of the noise) is for the calling stage to
  remove, by centring each sample on its targets outside called segments.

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

`ifcnv call` now continues with the selection of the panel of normals (PoN) and
stops after it. It adds `pon.tsv` (features, anomaly score, PoN membership and X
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
  is not seen; changes of part of X are. Y targets in samples without a Y, and
  Y calls in general, are left to the calling stage.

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

`ifcnv call` now continues with the noise model and stops after it. It adds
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
dropouts, are left to the calling stage.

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
