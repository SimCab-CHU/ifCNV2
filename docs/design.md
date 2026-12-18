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
| Isolation Forests without a fixed seed | Six identical runs (`-ct 0.2 -sT 50`) called N22D01242 at 4q12 three times | One seed for the run; consensus over several forests |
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
| 2. Intra-run PoN: multivariate Isolation Forest on per-sample features [2] | `pon` | planned |
| 3. Noise model: per-target variance moderated by empirical Bayes [4] | `noise` | planned |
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

`ifcnv call` reads a count matrix and, in this development version, stops after
this stage. It writes `qc_targets.tsv`, `qc_samples.tsv` (with size factors),
`log2_depth.tsv` and `provenance_call.json`.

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
