# ifCNV 2: methods (draft for the manuscript)

This draft gathers what the Methods section of the ifCNV 2 paper needs: the
model, every formula and default, the reasons for them with their
references, the simulation designs and the analyses still to run. It
describes version 2.0.0.dev0 (commit `f600b60`). Every formula was checked
against the code. The design notes, `docs/design.md`, hold the full
evidence; they are cited as D§*n* (section *n*).

Sections 3 and 11 adapt two framework notes written for this project, one on
single-exon duplications in germline exomes and one on somatic copy-number
alterations, to the model of ifCNV 2. Their numbers were recomputed: they
hold, except one threshold (z* = 5.16, not 5.0, for 2 × 10⁵ tests at
α = 0.05). `benchmarks/detection_limits.py` reproduces every number of
those two sections.

Markers:

- **[to do]**: an analysis not yet run;
- **[not implemented]**: part of the framework that ifCNV 2 does not
  implement (section 17 lists the proposals).

References are cited by author and year, and listed at the end.

## Contents

1. [Overview](#1-overview)
2. [Notation](#2-notation)
3. [Statistical framework](#3-statistical-framework)
4. [Input data and fragment counting](#4-input-data-and-fragment-counting)
5. [Quality control and normalisation](#5-quality-control-and-normalisation)
6. [Intra-run panel of normals](#6-intra-run-panel-of-normals)
7. [Noise model](#7-noise-model)
8. [Segmentation](#8-segmentation)
9. [Calls](#9-calls)
10. [Report](#10-report)
11. [Detection limits of ifCNV 2](#11-detection-limits-of-ifcnv-2)
12. [Simulation studies](#12-simulation-studies)
13. [Validation](#13-validation)
14. [Implementation and reproducibility](#14-implementation-and-reproducibility)
15. [Parameters](#15-parameters)
16. [Limitations](#16-limitations)
17. [Open points before submission](#17-open-points-before-submission)
18. [References](#18-references)

## 1. Overview

ifCNV 2 detects copy-number variants (CNVs) in targeted sequencing data,
from amplicon or hybrid-capture panels, without an external reference. It
keeps the principle of ifCNV (Cabello-Aguilar *et al.* 2022): each run
builds its own reference from its samples, using those that an Isolation
Forest (Liu *et al.* 2008) finds normal. Everything else is new:

| Stage | Command, module | What it does | Main outputs |
|---|---|---|---|
| 0 | `ifcnv count`; `targets`, `bamcount` | Fragments overlapping each target, from BAM or CRAM files | `counts.tsv`, `count_stats.tsv` |
| 1 | `ifcnv call`; `qc`, `normalize` | Count filters; median-of-ratios size factors; optional GC correction | `qc_*.tsv`, `log2_depth.tsv` |
| 2 | `pon` | Intra-run panel of normals (PoN): multivariate Isolation Forest, repeated until stable | `pon.tsv`, `log2_ratio.tsv` |
| 3 | `noise` | Per-target variance on the PoN, moderated by empirical Bayes along depth; per-sample noise factor | `noise_targets.tsv`, `z_score.tsv` |
| 4 | `segment` | Optimal partitioning under a Gauss-Markov model of the noise with gene offsets; penalty calibrated by simulation | `segments.tsv`, `correlation.tsv`, `offsets.tsv` |
| 5 | `call` | Tests of units (genes and pieces of genes), single targets and chromosome arms against each sample's baseline, with a family-wise error rate per sample; copy numbers or classes; flags | `calls.tsv`, `vcf/`, `genes.tsv`, `samples.tsv` |
| 6 | `report` | Self-contained HTML report | `report.html` |

Each command writes a provenance file (`provenance_count.json`,
`provenance_call.json`): version, command line, parameters, SHA-256 of the
inputs, versions of the dependencies and the run's fitted values.

Principles (D§2): the reference comes from the run only; targets are
ordered and grouped by coordinates, names serve for display; one random
seed per run; every threshold is an option with a documented default.

## 2. Notation

| Symbol | Meaning |
|---|---|
| *t*, *j*, *b* | target (in genomic order), sample, block: a gene (for targets without a gene name, a run of targets less than 100 kb apart) |
| *y*<sub>*tj*</sub> | fragment count |
| *f*<sub>*j*</sub> | size factor |
| *d*<sub>*tj*</sub> | log2 depth, log2((*y* + 0.5) / *f*) |
| *x*<sub>*tj*</sub> | log2 ratio: depth minus the PoN reference |
| *s*<sub>*t*</sub> | standard deviation of target *t* for a sample of noise factor 1 (noise model, offsets included) |
| *k*<sub>*j*</sub> | noise factor of sample *j* (median 1 over the PoN) |
| *σ*<sub>*t*</sub>, *ρ*<sub>*t*</sub> | standard deviation of the noise within blocks; correlation of the noise of targets *t* and *t* + 1 |
| *o*<sub>*bj*</sub>, *τ*<sub>*b*</sub> | offset of block *b* in sample *j*; its standard deviation |
| *n*<sub>eff</sub> | effective number of independent targets of a run of targets |
| *β* | penalty of a breakpoint |
| *α* | probability that a sample without CNV gets a call (`--alpha`) |
| *n*, *K*, *A* | single targets, units (genes and pieces of genes) and chromosome arms tested in a sample |
| *λ* | expected count of a target (count model, section 3) |
| *φ* | dispersion of the counts (natural-log scale) |
| Δ | expected log2 change of a CNV |
| *P* | ploidy of a target in a sample (2; 1 for X and Y in the low X group) |
| *c*, *p*, *ψ* | copy number; purity; tumour ploidy |
| *γ*, *z*<sub>*γ*</sub> | power; Φ⁻¹(*γ*) (1.28 for *γ* = 0.9) |

The framework notes use *ρ* for purity and *τ* for the raw technical bias.
Here *ρ* is the correlation of neighbours and *τ* the gene offset, as in the
code; purity is *p*.

## 3. Statistical framework

### 3.1 Counts and the variance of a log2 ratio

Given its mean, the count of target *t* in sample *j* is Poisson:

$$y_{tj} \sim \mathrm{Poisson}(\lambda_{tj}), \qquad \lambda_{tj} = N_j \, \pi_t \, \frac{c_{tj}}{2} \, e^{\varepsilon_{tj}}$$

*N*<sub>*j*</sub> is the depth of the sample, *π*<sub>*t*</sub> the
efficiency of the target (capture or amplification), *c* the copy number,
and *ε* a technical factor of variance *φ*<sub>*t*</sub>. The squared
coefficient of variation of such counts is about 1/*λ* + *φ*, and the
standard deviation of a log count about that coefficient of variation (Law
*et al.* 2014); this is the negative binomial model of read counts
(McCarthy *et al.* 2012), used for exome CNVs by CANOES (Backenroth *et al.*
2014). On the log2 scale:

$$\mathrm{Var}(\log_2 y_{tj}) \approx \frac{1/\lambda_{tj} + \varphi_t}{(\ln 2)^2} = \frac{2.081}{\lambda_{tj}} + 2.081\,\varphi_t$$

A log2 ratio subtracts a reference. For a median of *m* PoN samples, the
reference adds about π/(2*m*) times a sample's variance (D§7). So:

$$\mathrm{Var}(x_{tj}) \approx \left(\frac{2.081}{\lambda_{tj}} + \sigma^2_{\mathrm{tech},t}\right)\left(1 + \frac{\pi}{2m}\right), \qquad \sigma^2_{\mathrm{tech},t} = 2.081\,\varphi_t$$

Two consequences:

- Depth acts on the first term only. For a fixed σ<sub>tech</sub>, the z of a
  change reaches 90 % of its value at infinite depth when
  *λ* ≥ 8.87 / σ²<sub>tech</sub> (from 2.081/*λ* = σ²(1/0.9² − 1)). Beyond
  that, deeper sequencing barely helps. The number of reads, not their
  length, sets the resolution of counting methods (Xie and Tammi 2009).
- At *λ* = 20 the counting term alone has a standard deviation of 0.32:
  hence the default count filter (section 5.1).

ifCNV 2 does not separate the two terms. The variance *s*²<sub>*t*</sub> is
measured on the ratios of the PoN members, each compared with the others, so
it contains both terms and the reference's share. Its prior follows depth,
as in limma-trend (Law *et al.* 2014), which takes up the 1/*λ* dependence
(section 7).

Amplicon libraries are counted with their duplicates
(`--include-duplicates`). Their reads then outnumber the independent
molecules, and 2.081/*λ* computed from reads understates the counting noise.
The measured *s*<sub>*t*</sub> does not rely on that assumption.
**[to do]** Report, per target, the share of the variance that counting
explains, 2.081 / (*λ̄*<sub>*t*</sub> *s*²<sub>*t*</sub>), in amplicon and
capture runs (section 13.4).

### 3.2 Independent and correlated noise

The variance of the mean of *L* consecutive targets behaves as
σ²(*L*) = σ²<sub>ind</sub>/*L* + σ²<sub>corr</sub>: the independent part
averages out, the shared part does not. ifCNV 2 models both (section 8):

- **Short range.** A Gauss-Markov chain, with correlation *ρ*<sub>*t*</sub>
  between neighbours. With equal standard deviations σ, the generalised
  least squares (GLS) mean of *L* targets has variance
  σ²/*n*<sub>eff</sub>, where
  *n*<sub>eff</sub> = 1 + Σ (1 − *ρ*<sub>*t*</sub>)/(1 + *ρ*<sub>*t*</sub>)
  over its pairs. For a constant *ρ* this is exact: the precision of the
  GLS mean is (*L* − (*L* − 2)*ρ*)/((1 + *ρ*)σ²). `segments.tsv` reports
  *n*<sub>eff</sub> for every unit.
- **Long range.** The gene offsets *o*<sub>*bj*</sub>, of variance
  τ²<sub>*b*</sub>, are shared by all the targets of block *b*: they are
  the floor σ²<sub>corr</sub> within a gene.

For *L* targets inside gene *b* of sample *j*, with σ̄ the typical noise
within the gene:

$$\mathrm{Var}(\text{mean}) \approx \frac{k_j^2\,\bar\sigma^2}{n_{\mathrm{eff}}(L)} + \tau_b^2$$

Evidence (D§9). In the PoN members of the example run, standardised means
of *L* consecutive targets have variances of 1.60 (*L* = 2) to 5.88
(*L* = 20) if the targets are taken as independent. Under the chain, they
are 0.95 to 1.36; the excess left at *L* ≥ 12 is the offsets.

Overlapping amplicons are nearly redundant. Within exons, the noise of the
example run correlates at *ρ* = 0.81: two or four overlapping amplicons are
worth 1.10 or 1.31 independent targets. An exon covered by several
amplicons is therefore worth about one independent measurement. Between
exons (*ρ* = 0.28), ten targets are worth 6.1.

Differences between neighbours see the independent part only. The median
absolute difference between neighbours, divided by
√2 Φ⁻¹(0.75) = 0.954, estimates σ for independent Gaussian noise (the
consistency constant of the MAD, Rousseeuw and Croux 1993). A difference
removes what neighbours share, offsets and slow waves included. The noise
feature of the PoN and the noise factor *k*<sub>*j*</sub> are this estimator,
1.4826 × median |Δ| / √2. They are blind to the correlated part, which enters
in two other ways:

- through τ<sub>*b*</sub>, fitted on the PoN members and shared by every
  sample;
- through two features of the PoN selection, the segment score and the
  lag-1 autocorrelation (section 6).

**[not implemented]** A per-sample measure of the correlated part
(sections 16 and 17).

### 3.3 Thresholds and multiple testing

For *M* two-sided tests at a family-wise error α, Bonferroni (Dunn 1961)
gives the threshold *z*\* = Φ⁻¹(1 − α/(2*M*)): 3.89 for *M* = 500 and 5.16
for *M* = 2 × 10⁵, at α = 0.05.

ifCNV 2 sets the error per sample, since the error that matters is a false
call in one patient's report, and splits α in *F* equal parts: *F* = 3,
or 4 when the panel covers a chromosome arm (section 9.1):

- **Single targets:** *M* = *n* targets tested, share α/*F*, so
  *q*<sub>1</sub> = *t*<sup>−1</sup><sub>df</sub>(1 − α/(2*Fn*)).
- **Levels of units:** *M* = *K* units (genes, and pieces of genes), so
  *q*<sub>*K*</sub> = *t*<sup>−1</sup><sub>df</sub>(1 − α/(2*FK*)).
- **Breakpoints within genes:** a penalty *β* calibrated by simulation
  (section 8.7). An event that needs *k* breakpoints (0, 1 or 2) must reach
  roughly *Z*² > *kβ*.
- **Arms**, when the panel covers one: *M* = *A* arms, so
  *q*<sub>*A*</sub> = *t*<sup>−1</sup><sub>df</sub>(1 − α/(2*FA*)).

The variances are estimated on few samples, so the tests use Student's *t*,
whose tail moves *q*<sub>1</sub> far out (Table 1). This is the price of an
intra-run reference: the degrees of freedom of a target's variance are those
of its PoN members, plus those of the prior (section 7.6).

**Table 1.** Single-target threshold *q*<sub>1</sub> at α = 0.05 (*F* = 3).

| Targets tested *n* | df 12 | df 20 | df 40 | Known variances |
|---|---|---|---|---|
| 300 | 6.07 | 5.09 | 4.51 | 4.03 |
| 600 | 6.54 | 5.40 | 4.73 | 4.19 |
| 1000 | 6.89 | 5.62 | 4.89 | 4.31 |
| 5000 | 8.09 | 6.36 | 5.40 | 4.65 |
| 20000 | 9.24 | 7.02 | 5.82 | 4.93 |

Testing only a virtual panel, a subset of genes chosen before the analysis,
would lower *M* and so the thresholds. **[not implemented]**

### 3.4 Detection limits

Let SE be the standard error of an estimated change and Δ its expected log2
value. With known variances, the power is about Φ(|Δ|/SE − *q*). With
estimated variances, it is the probability that a noncentral *t* with df
degrees of freedom and noncentrality |Δ|/SE exceeds *q* in absolute value.
A power *γ* therefore requires:

$$\mathrm{SE} \le \frac{|\Delta|}{q + z_\gamma}$$

Germline changes:

| Change | Δ |
|---|---|
| One-copy loss | −1 |
| One-copy gain | log2(3/2) = 0.585 |
| Loss of both copies | −∞ in theory; the pseudocount bounds it |
| X or Y in the low X group (*P* = 1): loss, gain | −∞, +1 |

With SE² = *a*/*n*<sub>eff</sub> + τ²<sub>*b*</sub> (section 3.2), the
condition holds from

$$n_{\mathrm{eff}} \ge \frac{a\,(q + z_\gamma)^2}{\Delta^2 - (q + z_\gamma)^2\,\tau_b^2}$$

and never when τ<sub>*b*</sub> ≥ |Δ|/(*q* + *z*<sub>*γ*</sub>). Above that
floor, no depth and no length of event gives power *γ* in gene *b*: the
gene offset plays the part of σ<sub>corr</sub>.

**Table 2.** Largest standard error at which one target with a one-copy
change is found with power 0.5 or 0.9, with known variances (α = 0.05).

| Targets tested *n* | *q*<sub>1</sub> | Loss, 0.5 | Loss, 0.9 | Gain, 0.5 | Gain, 0.9 |
|---|---|---|---|---|---|
| 300 | 4.03 | 0.248 | 0.188 | 0.145 | 0.110 |
| 600 | 4.19 | 0.239 | 0.183 | 0.140 | 0.107 |
| 1000 | 4.31 | 0.232 | 0.179 | 0.136 | 0.105 |
| 5000 | 4.65 | 0.215 | 0.169 | 0.126 | 0.099 |
| 20000 | 4.93 | 0.203 | 0.161 | 0.119 | 0.094 |

### 3.5 Somatic samples

Mix a fraction *p* of tumour cells, with *c* copies in a tumour of ploidy
*ψ*, with normal diploid cells. The ratio is

$$r = \frac{p\,c + 2(1-p)}{p\,\psi + 2(1-p)}, \qquad \Delta = \log_2\!\left(1 + \frac{p\,(c-2)}{2}\right) \text{ for } \psi = 2,$$

as in the purity and ploidy models of ASCAT and ABSOLUTE (Van Loo *et al.*
2010; Carter *et al.* 2012). Four consequences:

- **Purity shrinks the effects.** At *p* = 0.3, a one-copy loss is
  Δ = −0.234, a quarter of its germline value.
- **Detection needs no purity; copy numbers do.** A test of Δ = 0 is valid
  at any purity. The copy number, *c* = 2 + 2(*r* − 1)/*p*, carries the
  error of *p*: for *r* = 1.9, a purity of 0.2, 0.25, 0.3 or 0.4 gives 11.0,
  9.2, 8.0 or 6.5 copies.
- **Depth alone does not separate purity from ploidy.** Different pairs of
  *p* and *ψ* explain the same profile, and allelic information resolves
  them (Li and Xie 2014; Shen and Seshan 2016). A copy-neutral loss of
  heterozygosity has *r* = 1 at any purity and depth: depth cannot see it.
- **Minimum purity.** Detection with power *γ*, at standard error SE and
  threshold *q*, needs:

$$p_{\min} = \frac{2\left(2^{(q+z_\gamma)\,\mathrm{SE}} - 1\right)}{c - 2} \;\;(c > 2), \qquad p_{\min} = \frac{2\left(1 - 2^{-(q+z_\gamma)\,\mathrm{SE}}\right)}{2 - c} \;\;(c < 2)$$

What ifCNV 2 does with this (somatic profile, section 9.7):

- it tests Δ = 0 without purity;
- it corrects the ratio for a given purity, *r* = (2<sup>*m*</sup> − (1 − *p*))/*p*,
  which assumes *ψ* = 2, as CNVkit's `call --purity` does (Talevich *et al.*
  2016; CNVkit documentation);
- it classes log2 *r* with CNVkit's thresholds.

It reads no allelic data. So it gives no absolute copy number, does not see
copy-neutral loss of heterozygosity, and does not carry the uncertainty of
*p* into its intervals (section 16).

### 3.6 Correspondence with ifCNV 2

| Framework | ifCNV 2 | Section |
|---|---|---|
| Count unique fragments, not reads | Fragments counted once; duplicates left out by default, kept for amplicons | 4 |
| Leave out targets with *λ* < 20 | Median count ≥ 20 | 5.1 |
| Never put the tested sample in its own reference | Leave-one-out reference for PoN members | 6.1 |
| Shrink per-target variances towards a trend | Empirical Bayes, prior along depth | 7.3 |
| Check the correlation of neighbouring residuals | Correlation per pair of neighbours; Gauss-Markov chain | 8.2 |
| Correlated floor σ<sub>corr</sub> | Gene offsets τ<sub>*b*</sub>, in the standard error of every level test | 8.4, 9.3 |
| Calibrate the threshold, do not postulate it | Penalty calibrated on profiles simulated from the fitted model; full pipeline run on simulated counts | 8.7, 12 |
| σ<sub>ind</sub> from differences between neighbours (MAPD) | PoN noise feature and *k*<sub>*j*</sub> (the same estimator) | 6.2, 7.5 |
| σ<sub>corr</sub> per sample (variogram) | **[not implemented]**: τ<sub>*b*</sub> is shared by the samples | 16 |
| Virtual panel | **[not implemented]** | 17 |
| Resolution map; minimum purity | **[not implemented]**: formulas in section 11 | 11 |
| Copy number from purity | Purity correction; *p* taken as exact | 9.7 |
| Allelic channel (BAF, logOR) | **[not implemented]** | 16 |

## 4. Input data and fragment counting

`ifcnv count -i <BAM/CRAM files or folders> -b <BED> -o <dir>` (D§5).

- **Targets.** BED intervals, 0-based with the end excluded (UCSC BED
  format); the first four columns are read. Targets are sorted in genomic
  order: 1 to 22, X, Y, M, then the other contigs, with or without the
  `chr` prefix. The region of a target (gene, exon) is one field of its name
  (`--region-sep`, `--region-field`, `--exon-field`), compared exactly.
- **Reading.** pysam, which wraps HTSlib (Li *et al.* 2009; Bonfield *et
  al.* 2021). Each file needs an index. Before counting, every file is
  checked for its index, contig names and sample name. CRAM files need the
  reference (`--reference`). Samples are named after their file or after the
  SM field of their read groups (`--sample-names`).
- **Unit.** The fragment: a read pair counts once per target, whichever of
  its mates overlap it.
- **Reads never counted:** unmapped, secondary, supplementary, or failing
  quality checks (SAM flags 0x4, 0x100, 0x800, 0x200; SAMv1 specification).
- **Mapping quality** at least 20 (`--min-mapq`): reads placed with a
  probability of error above 1 % are dropped.
- **Duplicates** (flag 0x400) are left out by default. Every read of an
  amplicon starts at a primer, so duplicate marking (Picard MarkDuplicates)
  flags most of an amplicon library: `--include-duplicates` keeps them, and
  `ifcnv count` warns when more than half of a sample's primary reads are
  flagged.
- **Assignment.** By default a fragment counts in every target it overlaps,
  as bedtools multicov counts reads (`--assign overlap`). With
  `--assign best`, it counts once, in the target it overlaps most, the
  leftmost on ties: for tiled amplicons.
- **Execution.** Targets less than 1 kb apart are read in one pass. Files are
  counted in parallel (`-p`), in processes started with `spawn`, since
  forking a process that runs threads can deadlock (Python documentation).
- **Outputs.** `counts.tsv`: coordinates, name and one column per sample.
  `count_stats.tsv`: reads seen, reads left out for each reason, fragments
  counted, duplicate fraction.
- **Other matrices.** `ifcnv call` also reads ifCNV 0.2 count matrices,
  matched to their BED file by name.

## 5. Quality control and normalisation

### 5.1 Filters (D§6)

Applied in this order:

1. `--exclude-samples` and `--exclude-targets`: regular expressions searched
   anywhere in the name.
2. Samples whose median count is below 20 (`--min-sample-median`).
3. Targets whose median count over the remaining samples is below 20
   (`--min-target-median`). A failed sample does not take good targets with
   it.

Rationale: for a Poisson count of mean λ, the standard deviation of
log2 *y* is about 1/(ln 2 √λ) (delta method), 0.32 at λ = 20. A one-copy
loss (−1) is then about three times that noise in a single target.

### 5.2 Size factors

The size factor of a sample is its median of ratios (Anders and Huber 2010),
over the autosomal targets with no zero count:

$$f_j = \operatorname*{median}_{t} \frac{y_{tj}}{\left(\prod_{i} y_{ti}\right)^{1/m}}$$

where *m* is the number of samples. When a fraction ε of the targets carries
a CNV of large effect, this median moves to the 1/(2(1 − ε)) quantile of the
others: 0.57 standard deviations of the noise for ε = 0.3. A total-count
scaling would instead shift every unaltered target by
−log2(1 + ε(*r* − 1)): −0.93 for ε = 0.3 and a ratio *r* = 4 (D§6). Sex
chromosomes and the mitochondrial genome are left out.

### 5.3 log2 depth

$$d_{tj} = \log_2\frac{y_{tj} + 0.5}{f_j}$$

The pseudocount of 0.5, as in voom (Law *et al.* 2014), keeps
homozygous deletions finite.

### 5.4 GC correction (optional, `--fasta`)

GC bias differs between samples and depends mostly on the GC content of the
whole fragment (Benjamini and Speed 2012); the GC fraction of the target
serves as a proxy.

1. The residual of a target is its log2 depth minus its median over the run,
   *e*<sub>*tj*</sub> = *d*<sub>*tj*</sub> − median<sub>*i*</sub> *d*<sub>*ti*</sub>.
2. A running median of the residuals, ordered by GC content, gives the trend
   *g*<sub>*j*</sub>. The window is centred and narrows at both ends; it
   holds min(*T*, max(15, round(0.1 *T*))) points, *T* being the number of
   autosomal targets with a GC value. Targets with the same GC value get the
   mean of their running medians.
3. The trend is interpolated linearly at every target, centred so that its
   median over the fitted targets is 0 (the size factor does not change),
   and subtracted.
4. With fewer than 15 such targets, no correction is made.

CNVkit fits the trend to each sample's own depths (Talevich *et al.* 2016).
Fitting it against the run keeps only the part of the bias that differs
between samples, the only part a reference from the same run does not
remove.

## 6. Intra-run panel of normals

### 6.1 Reference and ratios (D§7)

The reference of target *t* is the median of its log2 depth over the PoN
members. A member is compared with the other members only, so that its own
CNVs do not pull its reference:

$$x_{tj} = d_{tj} - \operatorname*{median}_{i \in \mathrm{PoN},\, i \ne j} d_{ti}$$

At the first pass, every sample is a member. The leave-one-out medians come
from one sort of each row.

Why select a PoN when the reference is a median: with *k* carriers of a
gain among *m* samples, the median moves to the *m*/(2(*m* − *k*)) quantile
of the others, 0.2 standard deviations for *k* = 3 and *m* = 22. That shift
is the same along the whole region the carriers share, so a segment adds it
up: 0.2 √61 ≈ 1.6 standard deviations over the 61 targets of 4q12 in the
example run. Carriers and noisy samples would also inflate the variances of
the noise model.

### 6.2 Features

Three features of each sample's ratios, on autosomal targets:

- **Noise**, over pairs of consecutive targets on the same chromosome
  (consistent for independent Gaussian noise; Rousseeuw and Croux 1993):

$$\nu_j = 1.4826 \cdot \operatorname{median}_t \lvert x_{t+1,j} - x_{tj} \rvert / \sqrt{2}$$

- **Segment score**, with *z*<sub>*tj*</sub> = (*x*<sub>*tj*</sub> − median<sub>*t*</sub> *x*<sub>*tj*</sub>)/ν<sub>*j*</sub>,
  over runs of 1 to 50 consecutive targets of a chromosome. This is the
  statistic of a mean shift in a run of known variance, as in circular
  binary segmentation (Olshen *et al.* 2004):

$$S_j = \max_{a \le b,\; b-a < 50} \frac{\left\lvert \sum_{t=a}^{b} z_{tj} \right\rvert}{\sqrt{b-a+1}}$$

- **Autocorrelation**: the lag-1 correlation of consecutive *z*-scores on a
  chromosome.

Three more features were tried in a prototype: the 1st and 99th
percentiles of *z* and the fraction of |*z*| > 3. They repeat the
information of the first two, and an isolation tree picks the feature of
each split at random, so redundant features take splits from the
informative ones. With them, the prototype missed noisy samples and
single-target deletions (D§7).

### 6.3 Transforms

- Noise and segment score are log-transformed: their values span orders of
  magnitude, and an isolation tree draws its split points uniformly between
  the extremes of a node (Liu *et al.* 2008).
- Each feature is then raised to its 75th percentile over the run (clipped
  from below). A sample can look anomalous only by being worse than most;
  without this, a sample much cleaner than the others would be isolated as
  fast as a noisy one.

### 6.4 Forest, score and passes

- An Isolation Forest of 500 trees (scikit-learn; other settings at their
  defaults, so each tree sees min(256, *m*) samples), seeded by `--seed`
  (default 0). The seed is the only random step of the analysis.
- The anomaly score is *s* = 2<sup>−E(*h*)/*c*(ψ)</sup> (Liu *et al.* 2008),
  the opposite of scikit-learn's `score_samples`. Samples scoring above 0.5
  (`--pon-threshold`) leave the PoN. 0.5 is also the boundary of
  scikit-learn's `contamination="auto"`, the default of ifCNV 0.2.
- After each pass, the ratios are recomputed against the new PoN and the
  samples scored again, until the PoN no longer changes (at most 3 passes).
- At least max(3, ⌈*m*/2⌉) samples stay in the PoN: when fewer score below
  the threshold, the lowest scores are kept. A median of fewer samples would
  follow the carriers.
- On the example run, across seeds 0 to 9, no sample's score varies by more
  than 0.010 (standard deviation), and the PoN is always the same.

### 6.5 X and Y

The X dosage of a sample is the median, over X targets, of its log2 depth
minus the run's median. When the largest gap between the sorted values
reaches 0.5, the samples above it form the group `high` and those below it
the group `low`. X and Y targets are compared within their group, with its
members (or all its samples when it has fewer than two members). Ploidy is
then *P* = 1 for X and Y in the `low` group and 2 elsewhere.

### 6.6 Cost of a smaller PoN

The median of *m* normal values has variance πσ²/(2*m*) asymptotically. A
ratio therefore has standard deviation σ √(1 + π/(2*m*)) against a PoN of
*m* other samples: 1.034 σ for *m* = 23, and 1.048 σ for *m* = 16.

## 7. Noise model

### 7.1 Model (D§8)

Without CNV, *x*<sub>*tj*</sub> ~ N(0, *s*²<sub>*t*</sub> *k*²<sub>*j*</sub>):
a target term times a sample term, as in limma's array weights (Ritchie *et
al.* 2006). The *z*-score is *x*<sub>*tj*</sub>/(*s*<sub>*t*</sub>*k*<sub>*j*</sub>).

### 7.2 Target variance

The variance of target *t* is that of the PoN members' ratios, each divided
by its sample factor. Values more than 5 robust standard deviations
(1.4826 × MAD) from the target's median are left out, as undetected CNVs or
failed amplicons.

**A member is tested against the other members.** A change that a PoN
member carries would otherwise enter the variance it is tested against. One
value deviates from the mean of *n* values by at most (*n* − 1)/√*n* of
their standard deviation (Samuelson 1968): 4.0 for 18 members, below the
Bonferroni thresholds of section 9 (5.2 for 240 targets and 6.3 for 2,000,
with 17 degrees of freedom). Such changes are masked (Davies and Gather
1993). Each member is tested against the trimmed variance of the others, as
an externally studentized residual (Cook and Weisberg 1982):

$$s^2_{t,(j)} = \frac{\sum_i (x_i - m)^2 - \frac{n}{n-1}(x_j - m)^2}{n - 2}$$

for a value *x*<sub>*j*</sub> kept among *n* values of mean *m*, on *n* − 2
degrees of freedom; a trimmed value leaves the variance as it is. The
trimming is decided once on the whole row. Moderation (7.3) and the rule of
7.4 apply to each member's variance, with the same prior. The samples
outside the PoN are tested against the variance of all the members.

### 7.3 Moderation by empirical Bayes

Following Smyth (2004), *s*²<sub>*t*</sub> given σ²<sub>*t*</sub> is
σ²<sub>*t*</sub> χ²<sub>*d*</sub>/*d*, and 1/σ²<sub>*t*</sub> has a prior
χ²<sub>*d*0</sub>/(*d*<sub>0</sub>*s*²<sub>0</sub>). The moderated variance is

$$\tilde s^2_t = \frac{d_0\,s_0^2 + d\,s_t^2}{d_0 + d}$$

and *s*²<sub>*t*</sub>/*s*²<sub>0</sub> follows *F*(*d*, *d*<sub>0</sub>).

- **The prior follows depth**, as in limma-trend (Law *et al.* 2014). A
  running median of log *s*²<sub>*t*</sub> along the members' median log2
  depth (window: 10 % of the autosomal targets, at least 15) gives
  log *s*²<sub>0</sub> plus the median of log *F*(*d*, *d*<sub>0</sub>).
- ***d*<sub>0</sub> is estimated robustly.** It is the value for which the
  MAD of log *F*(*d*, *d*<sub>0</sub>) equals the MAD of log *s*²<sub>*t*</sub>
  around the running median. Hypervariable targets then move neither the
  prior nor *d*<sub>0</sub>, as in the robust estimation of Phipson *et al.*
  (2016).
- **With fewer than 15 autosomal targets**, no prior is fitted.

### 7.4 Hypervariable targets

Moderation pulls a hypervariable target's variance down, which inflates its
*z*-scores. Two rules guard against this:

- A target whose variance exceeds the prior with an upper-tail *F* p-value
  below 0.05 keeps its own variance. That leaves 5 % of ordinary targets
  unmoderated, always with a larger variance: a conservative choice.
- A Benjamini-Hochberg *q* below 0.05 (Benjamini and Hochberg 1995) on the
  same test flags the target `hypervariable` (reported only).

No Isolation Forest is used on targets. Its scores are relative to the run:
at the 0.5 threshold, it flagged 14 to 15 % of the targets of runs without
bad targets, and at 0.65 still 2.5 to 3 %, while finding only 12 to 15 % of
hypervariable targets (D§8).

### 7.5 Sample factors

*k*<sub>*j*</sub> is 1.4826 × median |difference between neighbours| / √2
of the ratios divided by *s*<sub>*t*</sub>, divided by its median over the
PoN members. Target variances and sample factors depend on each other; they
are estimated in turn, three times, starting from *k*<sub>*j*</sub> = 1.

### 7.6 Degrees of freedom

A target's standard deviation has df<sub>*t*</sub> = *d* (members − 1) when
it keeps its own variance, and *d* + *d*<sub>0</sub> when moderated; for a
member, *d* = members − 2 (7.2). These degrees of freedom, one value per
target and sample, enter every test of section 9.

### 7.7 X and Y

X and Y targets get one variance per X group, from that group's members,
with the prior read at the group's depth.

## 8. Segmentation

### 8.1 Model (D§9)

$$x_{t} = \mu_t + o_{b(t)} + e_t$$

- *μ*<sub>*t*</sub> is the level, constant along a segment.
- *o*<sub>*b*</sub> ~ N(0, τ²<sub>*b*</sub>) is the offset of block *b*. It is
  independent between blocks and samples, and its variance is the same in
  every sample.
- *e* is a Gauss-Markov chain within blocks, independent between blocks. In
  sample *j*, its standard deviations are *k*<sub>*j*</sub>σ<sub>*t*</sub>,
  and *ρ*<sub>*t*</sub> is the correlation of targets *t* and *t* + 1;
  targets further apart correlate at the product of the *ρ* between them.

Blocks are genes: runs of consecutive targets of one chromosome with the
same region, read from the target names (`--region-field`). Targets whose
name gives no region (a backbone, intergenic targets) form blocks of
targets less than 100 kb apart. Breakpoints are searched within blocks
only: each block of each sample is partitioned on its own, and a segment
absorbs the offset of its block in its level. A panel measures nothing
between two genes, and the test of each gene against the baseline of its
sample (section 9) says whether their levels differ. Until commit 17a67be,
whole chromosomes were partitioned and a segment could span several blocks;
per gene, the calibration of the penalty and the segmentation are 10 to 40
times faster on panels of genes of 25 targets (D§9). What is lost: a change
of several genes, too weak in each gene to be called, is no longer pooled by
one segment, unless the panel covers its chromosome arm (section 9.11).
ifCNV 0.2 judged runs of targets by permutation, as circular binary segmentation
does (Olshen *et al.* 2004; Venkatraman and Olshen 2007), which takes them as
exchangeable. Coverage noise is not exchangeable: microarrays already
showed waves of correlated noise along the genome (Marioni *et al.* 2007;
Diskin *et al.* 2008).

### 8.2 Correlation of each pair of neighbours

- **Distance classes.** Pairs are grouped by the gap between the two
  targets: overlap, 0-200, 200-1000, 1000-10,000, 10,000-100,000 and
  100,000 bases or more. From the shortest gaps up, a class with fewer than
  20 autosomal pairs is merged with the next.
- **Class value.** The Pearson correlation of the members' *z*-scores,
  clipped at ±4, pooled over the class.
- **Pair value.** Each pair also has its own correlation *r* over its *m*
  members. On Fisher's scale, atanh *r* has a sampling variance of
  1/(*m* − 3) (Fisher 1921). It is shrunk towards its class with the
  normal-normal empirical Bayes weight (Efron and Morris 1975):

$$w = \frac{\delta^2}{\delta^2 + 1/(m-3)}$$

  δ² being the spread of the true values between the pairs of the class.
- With fewer than 5 members, a pair gets its class value. Values are kept in
  [0, 0.98], and are 0 between chromosomes.
- **A member is segmented with the correlations of the other members.** A
  change of a member that spans a pair raises the correlation of the pair,
  which then explains the change away as correlated noise. For each member,
  *r* is computed over the *m* − 1 others and shrunk towards the same class
  value, with *m* − 4 in place of *m* − 3. The samples outside the PoN use
  the values of all the members, and so does the calibration of the penalty
  (8.7).

These correlations are those of *z*-scores, which contain the offsets. The
*ρ* of the chain follows from them once τ is known (section 8.3).

### 8.3 Gene offsets

**Noise within a block.** *s*<sub>*t*</sub> includes the offset, which does
not scale with *k*<sub>*j*</sub>. Hence
*s*²<sub>*t*</sub> = σ²<sub>*t*</sub> + *c̄* τ²<sub>*b*</sub>, with *c̄* the
mean of 1/*k*²<sub>*j*</sub> over the members, and

$$\sigma_t = \max\left(\sqrt{s_t^2 - \bar c\,\tau_b^2},\; s_t/2\right)$$

Two neighbours whose *z*-scores correlate at *r* have noise correlated at

$$\rho = \frac{r - \operatorname{mean}_j\!\left[\tau_b^2/(S S')\right]}{\operatorname{mean}_j\!\left[k_j^2\,\sigma\sigma'/(S S')\right]}, \qquad S = k_j s_t,\; S' = k_j s_{t+1},$$

kept in [0, 0.98]; *ρ* = 0 between blocks.

**Likelihood of τ<sub>*b*</sub>.** In member *j*, the ratios of block *b* are
Gaussian with covariance *S*<sub>*j*</sub> + τ²<sub>*b*</sub>**11**′,
*S*<sub>*j*</sub> being that of the chain. With
*cc* = **1**′*S*<sub>*j*</sub><sup>−1</sup>**1**,
*cw* = **1**′*S*<sub>*j*</sub><sup>−1</sup>*x* and
*ww* = *x*′*S*<sub>*j*</sub><sup>−1</sup>*x*, the matrix determinant lemma
and the Sherman-Morrison formula (Sherman and Morrison 1950) give

$$\ell_{bj}(\tau^2) = -\tfrac12\left[\log\det(2\pi S_j) + \log(1 + \tau^2 cc) + ww - \frac{\tau^2\,cw^2}{1 + \tau^2 cc}\right]$$

in O(*n*) per block. It is evaluated on a grid of log τ² from 10⁻⁶ to 1,
with σ<sub>*t*</sub> and *ρ* recomputed at each point. It is summed over the
members and interpolated by cubic splines (step 0.01). This is the maximum
likelihood of a variance component (Harville 1977): the offset adds τ² to
the covariance of every pair of targets of the block, whatever their
distance, while the chain's covariance decays with it, so distant pairs
separate offset from noise.

**Prior.** The τ²<sub>*b*</sub> share a scaled inverse χ² prior (*d*<sub>0</sub>,
*s*²<sub>0</sub>), as the variances of genes do in limma (Smyth 2004).

- *d*<sub>0</sub> and *s*²<sub>0</sub> maximise the marginal likelihood of
  the blocks of at least 5 autosomal targets, each block's likelihood being
  integrated over the prior on the grid (empirical Bayes; Efron and Morris
  1975).
- Each block gets the posterior mean of its τ²<sub>*b*</sub>.
- With fewer than 3 such blocks, one τ² is shared by all blocks.
- Blocks without members get the prior median.

**Outlying members.** A member whose block carries a CNV would inflate
τ<sub>*b*</sub>. Its GLS mean *m* over the block, of variance *v* + τ²<sub>*b*</sub>,
leaves the block's likelihood when *m*²/(*v* + τ²<sub>*b*</sub>) exceeds the
0.999 quantile of χ²<sub>1</sub> (10.83). The bound uses first a robust
estimate (the τ² at which the median of *m*²/(*v* + τ²) equals that of
χ²<sub>1</sub>), then the posterior mean, until the set left out no longer
changes.

Alternatives were tried (D§9). One τ for all genes, from a median, could not
give genes different variances. The likelihood of the GLS block means alone
shrank the offsets: the regression of estimated on true offsets had a slope
of 0.75.

### 8.4 Cost of a segment

**Within one block.** With *u*<sub>*t*</sub> = *x*<sub>*t*</sub>/σ<sub>*t*</sub>,
whitening gives

$$w_t = \frac{u_t - \rho_{t-1} u_{t-1}}{\sqrt{1-\rho_{t-1}^2}}, \qquad c_t = \frac{1/\sigma_t - \rho_{t-1}/\sigma_{t-1}}{\sqrt{1-\rho_{t-1}^2}}$$

with *w* = *u* and *c* = 1/σ for the first target of a run. A run then has
GLS mean *m* = Σ*cw*/Σ*cc*, precision Σ*cc* and residual sum of squares
RSS = Σ*w*² − (Σ*cw*)²/Σ*cc*. These are cumulative sums, so any run costs
O(1). A segment within one block takes the offset of its block into its
level; its cost is its RSS.

**Across blocks.** A segment that spans several blocks has one level *μ*.
Around it, the means *m*<sub>*i*</sub> of its parts (precision
*cc*<sub>*i*</sub>) vary by their offsets. By the Sherman-Morrison formula,
the GLS quadratic form splits into

$$\sum_i \mathrm{RSS}_i + \sum_i \omega_i (m_i - \hat\mu)^2, \qquad \omega_i = \frac{1}{1/cc_i + \tau_i^2}, \quad \hat\mu = \frac{\sum_i \omega_i m_i}{\sum_i \omega_i}, \quad \mathrm{Var}(\hat\mu) = \frac{1}{\sum_i \omega_i}$$

These are the weights of a random-effects meta-analysis (DerSimonian and
Laird 1986): a part counts for at most 1/τ²<sub>*i*</sub>, however many
targets it has. The log-determinant of the offsets is left out of the cost:
with it, boundaries between genes would be cheaper places for a breakpoint
than pairs within genes, for the same step.

**Cost of a partition.** It is the sum of its segments' costs, plus
−log(1 − *ρ*²<sub>*t*</sub>) for each breakpoint inside a block (cutting the
chain raises the log-determinant by this amount), plus *β* per breakpoint.

### 8.5 Optimal partitioning

The partition of least cost is found exactly by optimal partitioning
(Jackson *et al.* 2005), in O(*n*<sub>*b*</sub>²) per block of
*n*<sub>*b*</sub> targets, vectorised over samples. PELT's pruning (Killick *et al.* 2012) does not
apply: it needs a bound on how much cutting a segment can raise its cost,
and cutting the chain replaces a conditional likelihood by a marginal one,
which can raise it by any amount. Chakar *et al.* (2017) segment an AR(1)
series after decorrelating it. The model here applies the same idea with one
*ρ* per pair of neighbours and with gene offsets.

### 8.6 Outputs

`segments.tsv` gives, for each unit of each sample (a gene, or a piece of
a gene between breakpoints):

- its first and last targets and its gene;
- *n*<sub>eff</sub>;
- its GLS level;
- its standard error, the offset of its block included:
  √(1/Σ*cc* + τ²<sub>*b*</sub>);
- *t*;
- its test against the baseline of the sample (section 9): level, standard
  error, *t*, degrees of freedom, *p*<sub>adj</sub> and significance.

`correlation.tsv` and `offsets.tsv` give the fitted *ρ* and τ<sub>*b*</sub>.
In `pon.tsv`, the correlation between neighbouring whitened residuals is
reported per sample (near 0 when the model fits).

### 8.7 Penalty

*β* is set so that a sample without CNV, whose noise follows the model, gets
a breakpoint within a gene with probability α/*F*:

1. Draw *S* profiles from the fitted model: an offset N(0, τ²<sub>*b*</sub>)
   per block, plus the chain with the run's *ρ* and the σ<sub>*t*</sub> of a
   sample of factor 1; the offsets do not matter, since a segment absorbs
   the offset of its block. *S* = max(1000, ⌈5*F*/α⌉), so that at least 5
   profiles lie above the quantile.
2. For each profile, compute its critical penalty: the largest gain per
   breakpoint of a partition of one of its blocks with one or two
   breakpoints.
3. *β* is the (1 − α/*F*) quantile of the critical penalties.

A null profile whose best partition has three or more breakpoints, while
none with one or two beats the whole gene, is missed. On profiles drawn
from models fitted to simulated runs, the share that gets a breakpoint is
0.036 to 0.054 when *β* is calibrated at α = 0.05, and 0.007 to 0.018 at
α = 0.01 (D§9).

In the example run (full pipeline, α = 0.05), *β* = 15.4. An event
inside a gene needs two breakpoints, roughly |*Z*| > √(2*β*) = 5.5;
one at an end of its gene needs one, |*Z*| > √*β* = 3.9. A change of a
whole gene needs none: it is tested as a unit (section 9). *Z* is the deviation
in units of its standard error given the neighbours.

## 9. Calls

### 9.1 Error rate per sample (D§10)

`--alpha` (0.05) is the probability that a sample without CNV gets a call.
It is split in *F* equal parts (Bonferroni; Dunn 1961), *F* = 3, or 4 when
the panel covers a chromosome arm (section 9.11):

| Family | Error | Rule |
|---|---|---|
| Breakpoints within genes | α/*F* | penalty *β* (section 8.7) |
| Levels of units | α/*F* | *p*<sub>adj</sub> = min(1, *FKp*), *K* units of the sample |
| Single targets | α/*F* | *p*<sub>adj</sub> = min(1, *Fnp*), *n* targets tested |
| Arms (when covered) | α/*F* | *p*<sub>adj</sub> = min(1, *FAp*), *A* arms tested |

The units of a sample are its genes, whole, and the pieces of the genes in
which it has a breakpoint. The argument: in a sample without CNV, the
segmentation finds no breakpoint with probability 1 − α/*F*. Its units are
then its genes, fixed in advance, and each family of tests makes a false
call with probability at most α/*F*.

When a sample has breakpoints, its pieces are chosen from the data that
test them, so their tests are optimistic (Jewell *et al.* 2022):
*p*<sub>adj</sub> then ranks that sample's calls rather than giving their
error rate. A family-wise rate is used, not a false discovery rate
(Benjamini and Hochberg 1995), because the tests of one sample are few and
the error to avoid is a false call in a report.

### 9.2 Baseline

The median-of-ratios centres each sample on its median target, which a
large CNV moves. Each sample is therefore centred again on its own neutral
targets, as CNVkit's `call --center` does (Talevich *et al.* 2016; CNVkit
documentation):

- The baseline is the GLS level (section 9.3) of the sample's autosomal
  units that are neither significant nor on a significant arm.
- It is found by iteration. The first pass leaves out the units
  significant against 0. Every unit and covered arm is then tested against
  the baseline, and the baseline recomputed without the significant ones,
  until these no longer change (at most 10 iterations; flag `unstable`
  otherwise).
- `neutral_share` is the share of autosomal targets in the baseline. Below
  0.5, the sample is flagged `baseline`.
- X and Y never enter the baseline; they are tested against it with their
  own ploidy.
- A sample without neutral autosomal targets is tested against 0 (flag
  `uncentred`).

### 9.3 Level of a unit and contrast

The level of a set of targets is the GLS mean of section 8.4. In each block,
the part of the set has mean *cw*<sub>*b*</sub>/*cc*<sub>*b*</sub>, weighted
by ω<sub>*b*</sub> = 1/(1/*cc*<sub>*b*</sub> + τ²<sub>*b*</sub>), with the
weights scaled to sum to 1. A unit *S* (or an arm, or units merged into a
call) is compared with the baseline *B* by the contrast

$$L = \hat\mu(S) - \hat\mu(B), \qquad \mathrm{Var}(L) = N_S + N_B + v$$

where *N* is the noise of each level and *v* the variance of **d**′**o**: **o**
holds the blocks' offsets and **d** the differences between the blocks'
weights in *S* and in *B*. The level of a piece of a gene is tested against
the baseline, not against the rest of its gene, since a CNV elsewhere in the
gene would bias such a contrast (D§9).

### 9.4 Variance of the offsets

*v* is measured on the PoN members, the tested sample left out:

- Applied to their GLS means over whole blocks, whose noise is small, the
  weights **d** give *L*<sub>*i*</sub> = **d**′**o**<sub>*i*</sub> plus a
  known noise *N*<sub>*i*</sub>. *v* is the maximum likelihood estimate under
  *L*<sub>*i*</sub> ~ N(0, *N*<sub>*i*</sub> + *v*).
- The offset model alone would give *v* = Σ *d*²<sub>*b*</sub> τ²<sub>*b*</sub>.
  Measured on the members, *v* also keeps the correlation between the
  offsets of genes that the normalisation creates: a large gene moves the
  median.
- Members beyond the 99.9 % quantile of their distribution are left out, in
  one pass. The starting value is the larger of a robust estimate,
  median(*L*²)/0.455 − median(*N*) (0.455 being the median of
  χ²<sub>1</sub>), and the model's value. Trimming again with each new
  estimate biased *v* down: false calls reached 1.17 to 2.11 times the
  nominal rate, against 0.90 to 1.02 with one pass
  (`benchmarks/offset_variance_simulation.py`, D§10).
- With fewer than 5 members, before or after trimming, *v* is the model's.

### 9.5 Degrees of freedom

*L*/SE is compared with Student's *t*. Its degrees of freedom combine those
of the noise variance and of *v* (Satterthwaite 1946):

$$\mathrm{df} = \frac{(N + v)^2}{\sum_b V_b^2/\mathrm{df}_b + 1/(2I)}$$

*V*<sub>*b*</sub> is the noise variance of the part in block *b*, and *I* the
Fisher information of *v*. A GLS mean weighs target *t* by
*c*<sub>*t*</sub> = (*S*<sup>−1</sup>**1**)<sub>*t*</sub>/**1**′*S*<sup>−1</sup>**1**.
Its variance changes by *c*<sub>*t*</sub> times the relative change of the
variance of target *t* (the weights minimise it: envelope theorem). Hence
df<sub>*b*</sub> = 1/Σ<sub>*t*</sub>(*c*²<sub>*t*</sub>/df<sub>*t*</sub>).
The result is bounded to [1, 10⁶]; 10⁶ means known variances (normal
distribution).

### 9.6 Single targets

The segmentation misses most one-target changes, which need |*Z*| > √(2*β*).
Single targets are therefore tested apart:

- **Where.** Within each run of targets of one block outside significant
  units, of at least two targets, with no missing value.
- **Model.** For target *i* of the run, **x** = μ**1** + δ**e**<sub>*i*</sub>
  + noise, under the chain. With *Q* the inverse covariance of the run and
  *M* = *Q* − *Q***11**′*Q*/**1**′*Q***1**:

$$\hat\delta = \frac{e_i' M x}{e_i' M e_i}, \qquad \mathrm{Var}(\hat\delta) = \frac{1}{e_i' M e_i}$$

- **Offset.** The block's offset is in μ and cancels.
- **Cost.** The whitening has two non-zero terms per column, so all the
  targets of a run cost O(*n*).
- **Test.** δ̂/SE is compared with Student's *t* on df<sub>*t*</sub>.
  A target is called when min(1, *Fnp*) < α (*n* targets tested in the
  sample) and its state is not neutral; the call is flagged `single_target`.
- **Why Student's *t*.** In simulated runs of 12 samples, the normal
  distribution gave 8 to 21 % of the samples without CNV a false
  single-target call, against at most α/3 = 1.7 % with Student's *t* (D§10).
- **Why not an Isolation Forest.** An Isolation Forest per sample,
  calibrated to the same error rate, found fewer changes than this test,
  with the settings of ifCNV 0.2 (100 trees of 256 targets) as with 500
  trees of all the targets: 0.37 to 0.38 against 0.46 of the changes at 4
  standard deviations, 0.65 to 0.67 against 0.82 at 5. A forest fitted on a
  whole run cannot be calibrated: its score saturates at 0.758 from
  |*z*| = 3.5 to 12 (`benchmarks/single_target_forest.py`, D§10).

### 9.7 States

**Germline profile** (`--profile germline`). For a level *m* against the
baseline, with standard error *se*, *df* degrees of freedom and
*q* = *t*<sup>−1</sup><sub>df</sub>(0.975):

- copy number *P*·2<sup>*m*</sup>, with the 95 % interval
  *P*·2<sup>*m* ± *q*·se</sup>;
- `cn`, the nearest integer: 0 below 0.5 copies, at most 6
  (`max_copies`, for "6 or more");
- `cn_probability`, the probability that the true copy number rounds to
  `cn` under a flat prior on the log2 level:
  *F*<sub>df</sub>((*u* − *m*)/se) − *F*<sub>df</sub>((*l* − *m*)/se), with
  *l* = log2((cn − 0.5)/*P*) and *u* = log2((cn + 0.5)/*P*) (infinite at the
  ends of the range);
- `intermediate`: below 6 copies, more than 0.25 copies from `cn`, with a 95
  % interval that excludes `cn`. This covers a mosaic or subclonal change, a
  change of part of the unit, or a wrong baseline;
- the state: `deep_deletion` (cn 0), `loss` (cn < *P*), `neutral`,
  `gain` (cn < 2*P*) or `amplification`. An intermediate change with cn = *P*
  is a loss or a gain by its sign. Neutral units and arms are not called.

**Somatic profile** (`--profile somatic`). An optional purity per sample
(`--purity`; 1 otherwise) corrects the ratio,
*r* = (2<sup>*m*</sup> − (1 − *p*))/*p* (CNVkit documentation). log2 *r* is
then classed by `--thresholds`. The defaults are CNVkit's, which its
documentation describes as safe for a purity of at least 30 %:

| log2 *r* | Class |
|---|---|
| ≤ −1.1 | deep deletion |
| ≤ −0.25 | loss |
| ≤ 0.2 | neutral |
| ≤ 0.7 | gain |
| > 0.7 | amplification |

The copy number is *P*·max(*r*, 0), with an interval mapped through the same
correction; `cn` is left empty.

### 9.8 Merging and annotation

- Adjacent called units of a chromosome in the same state (germline: the
  same cn; somatic: the same class) are merged and tested again as one set,
  as are the two arms of a chromosome; their *p*<sub>adj</sub> is the
  largest of their parts. The calls of genes stay beside the call of their
  arm.
- `source` says which test made the call: `gene` (whole genes), `segment`
  (pieces of genes, perhaps merged with whole genes), `arm` or `target`.
- Genes and exons come from the target names. With `--annotation`, the
  names of the BED features that overlap a call are listed (beyond 20, the
  first and the last).
- `genes.tsv` gives the level of every gene of every sample against its
  final baseline, called or not.

### 9.9 Flags and filters

| Flag | Meaning | VCF filter |
|---|---|---|
| `noisy` | noise factor above 2 (`--max-noise-factor`) | yes |
| `hypervariable` | more than half of the call's targets are hypervariable | yes |
| `recurrent` | at least 3 samples (`--recurrent-samples`) carry a call of the same type with a reciprocal overlap of at least 50 % of the targets of each (Pinto *et al.* 2011): an artefact repeated across samples, such as an allele dropout under a primer (Tester *et al.* 2006; Coulet *et al.* 2010), a common CNV, or a recurrent change | yes |
| `baseline` | the baseline rests on less than half of the sample's autosomal targets | yes |
| `unstable` | the baseline did not converge in 10 iterations | yes |
| `uncentred` | no baseline: tested against 0 | yes |
| `pon_member` | the sample is in the PoN | no |
| `intermediate`, `single_target` | see above | no |

A call without any filter flag passes.

### 9.10 VCF files

One VCF 4.4 file per sample (Danecek *et al.* 2011; VCF specification):

- `<DEL>` or `<DUP>` with `SVCLAIM=D`, a claim on depth, not on
  breakpoints;
- POS is the base before the first target, END the last base of the last
  target, SVLEN = END − POS;
- `IMPRECISE`, with `CIPOS` and `CIEND` reaching the neighbouring targets;
- QUAL = −10 log10 *p*<sub>adj</sub> (at most 999);
- INFO: `LOG2`, `SE`, `TARGETS`, `GENES`, `EXONS`, `ARM`, `SOURCE` (gene,
  segment, arm or target), `CLASS`, `FLAGS`;
- FORMAT: `CN`, `CICN` and, germline, `CNQ` = −10 log10(1 − cn_probability).
  No GT, which a copy number does not give.

### 9.11 Chromosome arms (`--genome`)

A change of a whole arm in a fraction of the tumour cells shifts each gene
little (a gain of one copy in 40 % of the cells is log2(1.2) = 0.26); its
genes together carry more evidence. With `--genome hg19` or `hg38`:

- The arms come from the cytoBand tables of the UCSC Genome Browser (Raney
  *et al.* 2024): the p arm runs from the start of the chromosome to the
  start of its q11 band, the q arm from there to its end. A target belongs
  to the arm on which it starts.
- An arm is covered when its targets span more than half of its length
  (`min_arm_coverage`, as the minimum breadth of coverage of ASCETS, 0.5 by
  default; Spurr *et al.* 2021) and come from at least two genes.
- The level of an arm is the GLS level (9.3) of its units that are not
  significant, when they come from two genes or more, against the baseline
  without the arm: a focal change stays out of the level of its arm.
- The arms take a fourth part of α (*F* = 4), with Bonferroni over the *A*
  arms tested in the sample. They are found from the targets and the genome
  alone, before the segmentation, whose penalty needs *F*.
- A significant arm leaves the baseline (9.2). `arms.tsv` gives the test of
  every covered arm of every sample.

Panels of a few dozen genes cover no arm: the tumour panel of section 12
spans at most 38 % of an arm (19p), and a panel of 31 genes of amyotrophic
lateral sclerosis at most 31 % (5q). A panel with a backbone of probes
along the chromosomes covers its arms.

## 10. Report

`report.html` (D§11) is one file that holds its data (JSON) and its code,
and draws its charts on canvas without a library. It makes no network
request. It shows:

- the summary;
- the calls, sortable and filtered;
- the profile of each sample against its baseline, with segments and calls;
- each call's region across all the samples of the run;
- quality control;
- the provenance.

The report computes nothing: every value comes from the stages above. Names
are inserted as text, never as HTML, and the JSON is escaped so that no name
can close its script element (WHATWG HTML standard; OWASP). Size: 0.55 MB
for the example run, limits of detection included; 11.7 MB for 48 samples ×
20,000 targets, whose 960,000 rows of limits of detection are left to
`lod.tsv` (past 100,000 rows, the page gives the number of exons of each
sample in each status). `--no-report` skips it.

## 11. Detection limits of ifCNV 2

This section turns the framework of section 3 into the statistics that
ifCNV 2 computes. **[to do]**: compute it on the validation runs (section
13). The illustration below uses the fitted values of the example run.

### 11.1 Three statistics, three standard errors

| Statistic | Standard error | Does the gene offset cancel? |
|---|---|---|
| Single target (9.6) | SE<sub>1</sub> = 1/√(**e**<sub>*i*</sub>′*M***e**<sub>*i*</sub>) | yes |
| Breakpoints around an event inside a gene (8.4) | from the chain only (the offset goes into the levels) | yes |
| Breakpoints around a whole gene (8.4) | from the chain and τ<sub>*b*</sub> (weights ω) | no |
| Level test against the baseline (9.3) | √(*N*<sub>*S*</sub> + *N*<sub>*B*</sub> + *v*), *v* ≈ Σ *d*²<sub>*b*</sub> τ²<sub>*b*</sub> | no |

For an inner target of a long run with equal σ and *ρ*, the standard
deviation given both neighbours is
*k*<sub>*j*</sub>σ √((1 − *ρ*²)/(1 + *ρ*²)): 0.92 *k*σ for *ρ* = 0.28, but
0.46 *k*σ for *ρ* = 0.81. Correlated neighbours make a deviation of one
target easier to see. That is why an amplicon dropout, which its
overlapping neighbours do not share, stands out, while a real deletion of an
exon shifts all its amplicons together and becomes an event of several
targets.

### 11.2 Conditions for detection with power *γ*

With known variances (approximate):

- **Single target:** |Δ|/SE<sub>1</sub> ≥ *q*<sub>1</sub> + *z*<sub>*γ*</sub>.
- **Event of several targets** that needs *k* breakpoints (0 if it spans
  whole genes, 1 at an end of its gene, 2 inside one), two conditions:
  - |Δ|/SE<sub>seg</sub> ≥ √(*kβ*) + *z*<sub>*γ*</sub> (when *k* ≥ 1), and
  - |Δ|/SE<sub>level</sub> ≥ *q*<sub>*K*</sub> + *z*<sub>*γ*</sub>.
- **Floor:** SE<sub>level</sub> ≥ τ<sub>*b*</sub> (1 − *w*<sub>*b*</sub>),
  *w*<sub>*b*</sub> being the weight of gene *b* in the baseline. In a panel
  of many genes, if τ<sub>*b*</sub> > |Δ|/(*q*<sub>*K*</sub> + *z*<sub>*γ*</sub>),
  no event in gene *b* is detectable with power *γ*, whatever its length or
  depth.
- **Estimated variances:** with df degrees of freedom, the power is that
  of the noncentral *t* (section 3.4).

### 11.3 Per-exon limits of detection (`lod.tsv`, D§12)

For each sample and each exon (consecutive targets with the same gene and
exon, within one block), `ifcnv call` computes from the fitted model of the
run, germline profile:

- **Power** of a one-copy deletion and of a one-copy duplication of the exon
  alone (*P* − 1 and *P* + 1 copies), the larger of the probabilities of the
  two routes of a call (a lower bound of their union):
  - *single target*: the estimate of the shift of target *i* of exon *E*
    has mean *d g*<sub>*i*</sub>, with
    *g*<sub>*i*</sub> = **e**<sub>*i*</sub>′*M***1**<sub>*E*</sub>/**e**<sub>*i*</sub>′*M***e**<sub>*i*</sub>
    (the other targets of the exon absorb part of the shift), and standard
    error SE<sub>1</sub>; it must exceed *q*<sub>1</sub> times its estimated
    standard error and the neutral band, the probability being averaged
    over 32 nodes of the χ² distribution of the variance (df<sub>*t*</sub>);
  - *breakpoints, then the level*: cutting the piece of its gene that
    holds the exon (the whole gene, when the sample has no breakpoint in
    it) around the exon gains, in −2 log likelihood, a noncentral χ² with
    *k* degrees of freedom (*k* = 0, 1 or 2 breakpoints: none for a gene of
    one exon, one for an exon at an end of its gene) and noncentrality
    *d*²λ, λ being the cost of the piece on the profile of a unit shift of
    the exon, in which the offset of the gene cancels; it must exceed *kβ*
    plus the cut costs (8.4). The level of the exon is then tested against
    the baseline (9.3), with Bonferroni over the units of the sample plus
    *k*.
- **Limit of detection**: the copy number called with probability 0.95
  (`--lod-level`), by bisection on the log2 shift; "not reached" when even 6
  copies, or the loss of every copy, is not (Armbruster and Pry 2008).
- **Likelihood ratio** (log10) of the observed level of the exon against
  the baseline of the sample, normal copy number against the change
  (Student's *t* densities). The exon is read against the baseline, not
  against its neighbours: within a whole-gene change that was not called,
  an exon would look normal against its neighbours.
- **Status**, the first that applies: *call* (a call overlaps the exon),
  *suggestive* (the level favours the change at least 10 to 1), *low power*
  (power below 0.95), *ambiguous* (the normal copy number is not favoured
  10 to 1), *negative*. By chance, an exon is suggestive of a change with
  probability at most 1.6 % (normal approximation): the log10 ratio,
  (δ²/2 − *z*δ)/ln 10 for a level *z* and a change δ in standard errors, is
  below −1 only when *z* > δ/2 + ln 10/δ ≥ √(2 ln 10) = 2.15. In the example
  run, 0.6 % of the exons outside calls are suggestive of a deletion, 0.8 %
  of a duplication.

`samples.tsv` counts, per sample, the exons evaluated, negative for each
change, and suggestive. In simulations (section 12), the mean predicted
power is within 0.03 of the fraction detected, and 98.2 % of the exons
predicted at 0.95 or more are detected; near the threshold of the
single-target route, the predicted power is too steep (D§12).

A map per gene (the smallest number of consecutive targets detectable
everywhere in the gene, *L*<sub>min</sub>(*b*), and the genes under the
floor of 11.2) is not written. Its inputs are all in the outputs of `ifcnv
call`:

| Input | File |
|---|---|
| *s*<sub>*t*</sub>, df<sub>*t*</sub> | `noise_targets.tsv` |
| *ρ* | `correlation.tsv` |
| τ<sub>*b*</sub> | `offsets.tsv` |
| *k*<sub>*j*</sub> | `pon.tsv` |
| *β* | `provenance_call.json` |

The germline framework note proposes that map: a guaranteed resolution of
*L* consecutive targets (exons, in the note), gene by gene, with the list of
targets whose single change is not detectable. `lod.tsv` gives the
resolution of one exon in every sample.

### 11.4 Minimum purity (somatic)

Section 3.5 with the standard error of a whole-gene level, at least
τ<sub>*b*</sub>. With *q*<sub>*K*</sub> = 2.87 (*K* = 4 segments, known
variances) and *γ* = 0.9:

**Table 3.** Minimum purity for detection with power 0.9.

| SE (≈ τ<sub>*b*</sub>) | *c* = 0 | *c* = 1 | *c* = 3 | *c* = 4 | *c* = 6 | *c* = 8 |
|---|---|---|---|---|---|---|
| 0.064 | 0.17 | 0.34 | 0.40 | 0.20 | 0.10 | 0.07 |
| 0.09 | 0.23 | 0.46 | 0.59 | 0.30 | 0.15 | 0.10 |
| 0.169 | 0.38 | 0.77 | not reached | 0.63 | 0.31 | 0.21 |

Detection is one question; the class of a change is another. Between
the detection limit and the purity at which the copy-number interval
excludes the neighbouring class, a change is detected but not
quantified. The somatic framework note calls these two limits *s*<sub>2</sub>
(detection) and *s*<sub>1</sub> (copy number); *s*<sub>1</sub> > *s*<sub>2</sub>.
**[to do]** Compute both per gene on validation data.

### 11.5 Illustration: the example run of ifCNV 0.2

The example run has 387 targets in 5 genes on 4 chromosomes and 22 samples
after quality control. Its PoN has 13 members (D§7 to D§10).

- **Single targets.** In a sample without significant unit,
  *n* = 387 targets are tested, with df<sub>*t*</sub> = 12 + 5.7.
  The threshold is |*t*| > 5.38; it would be 4.09 with known variances.
- **Breakpoints.** With *β* = 15.4, an event within a gene needs
  |*Z*| > 3.9 (one breakpoint, at an end of the gene) or 5.5 (two).
- **Whole genes.**
  - Each gene is a unit: a change of a whole gene needs no breakpoint, and
    is tested at *q*<sub>*K*</sub> = 3.65 (*K* = 5 genes, df 12).
  - Taking SE = τ<sub>*b*</sub>, which gives an upper bound of the power
    (noncentral *t*, df 12):

| Gene | τ<sub>*b*</sub> | Power, one-copy loss | Power, one-copy gain |
|---|---|---|---|
| PDGFRA | 0.091 | 1.00 | 0.99 |
| KIT | 0.089 | 1.00 | 0.99 |
| PTEN | 0.169 | 0.97 | 0.47 |
| BRCA2 | 0.065 | 1.00 | 1.00 |
| NF1 | 0.064 | 1.00 | 1.00 |

  Power 0.9 needs τ<sub>*b*</sub> ≤ 0.193 for a loss and ≤ 0.113 for a
  gain. A whole-gene gain of PTEN is found about one time in two. Its τ is
  large, perhaps because some members carry PTEN changes (D§9).

The simulations measure power empirically (section 12, D§10): for example,
whole-gene gains are found in 100 % of runs at τ ≤ 0.07, and in 56 % at
τ = 0.15. That agrees with the floor: a gain of 0.585 at
τ = 0.15 is only 3.9 offset standard deviations, close to the threshold of a
level test before the noise of the targets is even added.

## 12. Simulation studies

All benchmarks are in `benchmarks/` and seeded. Results are in D§7 to D§10 and D§12 to D§14. The tumour and germline panels have their own reports, `docs/tumour_panel_report.md` and `docs/germline_panel_report.md`, with the outputs of their scripts in `benchmarks/results/`.

| Script | Design | Main results |
|---|---|---|
| `pon_simulation.py` | Poisson counts, 300 targets on 10 chromosomes, depths 0.5-2; *n* = 12, 24, 48; 8 abnormal samples per run (amplifications, deletions of 1-5 targets, gains, extra noise, shallow, homozygous deletions) and a null twin; 20 replicates | From *n* = 24, every abnormal sample leaves the PoN; normal samples left out: 0-2 % (abnormal runs), 25-39 % (null runs); the cost of a smaller PoN is √(1 + π/(2*m*)) |
| `noise_simulation.py` | 600 targets with target-specific extra-Poisson noise; 5 % hypervariable (3× noise), 3 % dropouts; 10 replicates | SD of *z*: 0.95-0.99 (ordinary targets), 1.00-1.11 for hypervariable targets with the own-variance rule (1.10-1.31 if all are moderated) |
| `segment_simulation.py` | 599 amplicons, 15 genes of 8-20 exons, 1-4 overlapping amplicons per exon; chain *ρ* 0.85 within exons (0 for 10 % of pairs), 0.3 between exons; offsets τ ∈ {0, 0.07, 0.15}, equal or spread between genes; CNVs of 1, 2, 5, 20 targets; 10 runs per scenario | Breakpoints within genes in samples without CNV (penalty calibrated at 0.05): 15-19 % with the fitted model, 3.6-5.4 % on profiles drawn from it, 72-89 % with independent targets; *t* of whole genes: SD 1.00-1.08 (shared τ), 1.09-1.23 (spread) |
| `call_simulation.py` | The whole of `ifcnv call --profile germline` on the panels above; CNVs of 1, 2, 3, 5, 10 targets or whole genes, loss or gain; 20 runs per scenario; *n* = 12, 24, 48 | Calls in samples without CNV, α = 0.05: PoN members 0.081-0.107; outside the PoN 0.086-0.140; all 0.089-0.111, a third to a half from single targets. Sensitivity in Table 4 |
| `offset_variance_simulation.py` | Level tests with *v* estimated on 10-40 members | One-pass trimming: 0.90-1.02 × nominal rate |
| `single_target_forest.py` | *z*-test against Isolation Forests, same error rate | Section 9.6 |
| `single_target_tail.py` | Runs of 24 samples without CNV on the panels above, τ ∈ {0, 0.07, 0.15}; 10 runs per τ | Prior degrees of freedom *d*<sub>0</sub>: 7-16 at τ = 0, 22-94 at τ = 0.15; single-target *p* < 10<sup>−4</sup>: 1.3-2.3 × expected at τ ≤ 0.07, 3.4-5.6 × at τ = 0.15; 0.7-1.8 × with the target's own degrees of freedom |
| `lod_simulation.py` | Runs of 24 samples: 6 chromosomes × 4 genes × 10 exons of 1 or 3 targets; Gaussian noise (SD 0.15 or 0.25, correlation 0.6 between neighbours, τ = 0.04); per run, 4 one-copy CNVs of one exon (all losses or all gains) against the same run without CNV; 40 runs per exon size, noise and change (1,280 exons) | Mean predicted power within 0.05 of the fraction detected; predicted ≥ 0.95: 98.6 % detected (341 exons); too steep near the single-target threshold (0.92 predicted, 0.80 detected between 0.9 and 0.95); PoN members whose CNV made a target keep its own variance: 62 % detected, 59 % predicted; no exon with a missed CNV `negative` (527: 341 `suggestive`, 184 `low_power`, 2 `ambiguous`) |
| `tumour_panel_simulation.py` | `ifcnv call --profile somatic` on runs of 24 tumour samples: 30 cancer genes, one target per coding exon (438 targets, hg38); Poisson-lognormal counts with the noise of the example run (σ 0.237, ρ 0.64, τ 0.072; 3 samples per run with a noise factor of 2-3; a GC curve per sample); 13 events, each in one sample (homozygous deletions of CDKN2A and of MTAP-CDKN2A-CDKN2B; amplifications of EGFR at 10 copies, with or without EGFRvIII, of MET at 6 and of ERBB2 in half of the tumour cells; deletions of 2 exons of BRCA2 and gains of 1 exon of LDLR, germline or somatic; gain of chromosome 7; losses of 3p and PTEN); purities 0.20-0.70, given as none, as a pathologist's estimate or exact; ifCNV 0.2 and CNVkit on the same counts; 100 runs at this noise and 100 at half of it | Table 5. False `PASS` calls: 0.047 per sample (ifCNV 0.2: 0.019); with a purity, 84-99 % of them are classed `deep_deletion` or `amplification`. Germline changes get somatic classes: with the exact purity, all the BRCA2 deletions found are `deep_deletion` and all the LDLR gains `amplification` |
| `germline_panel_simulation.py`, `germline_panel_analysis.py` | `ifcnv call --profile germline` on runs of 24 samples, 12 women and 12 men: 31 ALS genes, one target per coding exon (445 targets, hg38; UBQLN2, of one exon, the only gene of X); counts as for the tumour panel; 14 kinds of change chosen to be hard to call, 5 per run, each in 50 of the 140 runs (deletions of one copy of 10 exons of ALS2, of the whole SOD1 and ANG, of 1 exon of TBK1, of the last 2 exons of KIF5A, of exon 1 of CHCHD10 at GC 0.78; duplications of the whole SOD1 and PFN1, of 1 exon of OPTN, of 2 exons of SPG11; a deletion of TARDBP in half of the cells; a deletion of 3 exons of VCP in a sample of noise factor 2.5; a deletion of 2 exons of SETX in 3 samples of the run; a deletion of UBQLN2 in a woman); ifCNV 0.2 and CNVkit on the same counts; 140 runs at this noise and 140 at half of it | Table 6. False `PASS` calls: 0.057 per sample (ifCNV 0.2: 0.024). A change within a gene is found when the segmentation cuts it out; whole genes of few targets are tested with 11 to 16 degrees of freedom; a change shared by PoN members raises the variance it is tested against. Predicted limits of detection match the shares found |
| `cnvkit_tumour_panel.py`, `cnvkit_germline_panel.py`, `cnvkit_operating_point.py`, `cnvkit_segments.py`, `cbs_short_changes.R` | CNVkit 0.9.14 on the counts of both panels, as `batch -m amplicon` runs it: one bin per target, a reference pooled from the samples of the run, `fix`, CBS at α = 10<sup>−4</sup>, the `ci` filter, threshold calls (for the germline panel, the thresholds its documentation suggests for germline samples), with or without `bintest`; its calls kept at the false-call rate of ifCNV 2 by a threshold on the *p* or the level of their segment; CBS on simulated series to measure the floor of its permutation *p* | At its defaults, 2.3-4.7 false calls per sample on the tumour panel (0.6-4.3 at half noise) and 1.7-3.0 at the calibrated noise on the germline panel. Changes of one to three exons within a gene are not split off: the floor k!/((n − 1)···(n − k + 1)) of the permutation *p* lies above α. At the false-call rate of ifCNV 2, it finds fewer of most changes, more of the EGFR amplifications and of the gain of chromosome 7 (tumour), and of the deletion of ANG (germline) |

**Table 4.** CNVs found (a call of the right type with a reciprocal
overlap of at least 50 %), all offset scenarios and run sizes (*n* = 12, 24,
48; D§10).

| CNV | Loss, α = 0.05 | Loss, α = 0.01 | Gain, α = 0.05 | Gain, α = 0.01 |
|---|---|---|---|---|
| 1 target | 0.92 | 0.88 | 0.48 | 0.36 |
| 2 targets | 0.95 | 0.91 | 0.35 | 0.24 |
| 3 targets | 0.92 | 0.89 | 0.47 | 0.35 |
| 5 targets | 0.97 | 0.94 | 0.60 | 0.50 |
| 10 targets | 0.98 | 0.97 | 0.75 | 0.61 |
| Whole gene | 0.97 | 0.94 | 0.81 | 0.71 |


**Table 5.** Changes found in the simulated tumour panel (`PASS` calls of
the right direction over at least half of the change; 100 runs of 24
samples; D§13). Half noise: target noise and gene offsets halved; where
they differ, without / with the pathologist's purity.

| Change | Targets | ifCNV 2 | ifCNV 0.2 | ifCNV 2, half noise | ifCNV 0.2, half noise |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 0.37 | 0.18 | 0.75 | 0.37 |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 14 | 0.54 | 0.22 | 0.78 | 0.43 |
| EGFR amplification, 10 copies | 28 | 0.84 | 0.61 | 0.64 / 0.61 | 0.82 |
| EGFR amplification with EGFRvIII | 28 | 0.80 | 0.47 | 0.76 / 0.66 | 0.78 |
| MET amplification, 6 copies | 20 | 0.76 | 0.33 | 0.87 / 0.88 | 0.53 |
| ERBB2 amplification, subclonal | 27 | 0.58 | 0.14 | 0.79 | 0.39 |
| Chromosome 7 gain | 66 | 0.01 | 0 | 0.34 / 0.26 | 0 |
| 3p loss | 14 | 0.09 | 0.02 | 0.49 | 0.05 |
| PTEN heterozygous deletion | 9 | 0.06 | 0.03 | 0.34 | 0.06 |
| BRCA2 deletion of 2 exons, somatic | 2 | 0.01 | 0 | 0.19 | 0 |
| LDLR gain of 1 exon, somatic | 1 | 0 | 0 | 0.07 | 0 |
| BRCA2 deletion of 2 exons, germline | 2 | 0.41 | 0 | 0.85 | 0 |
| LDLR gain of 1 exon, germline | 1 | 0.08 | 0 | 0.71 | 0 |

At this noise, the three ways of giving the purity find nearly the same
changes: purity enters neither the segmentation nor the tests, only the
copy number and the class. With the pathologist's purity (the purity plus
an error of SD 0.30, rounded to 10 %, which reproduces the errors measured
by Smits *et al.* 2014), 93-100 % of the homozygous deletions and
amplifications found get their class, against 48-99 % without purity.

Genes are the units of the calls. CDKN2A and MET are tested on their own in
every run, and found more often than when whole chromosomes were segmented
(commit 17a67be: 0.34 and 0.60 of the runs), but changes of several genes
are tested gene by gene: the deletion of MTAP, CDKN2A and CDKN2B is found
in 0.54 of the runs (0.72), and the gain of chromosome 7 in 0.01 (0.34).
Three samples of each run gain EGFR (its amplification, with or without
EGFRvIII, and the gain of chromosome 7). When the three are called, the
filter `recurrent` removes them: 6 % of the EGFR amplifications outside the
noisy samples at this noise, 34 % at half noise (D§13).

**Table 6.** Changes found in the simulated germline panel (`PASS` calls of the right direction over at least half of the change; 140 runs of 24 samples, each kind of change in 50 runs; D§14). Half noise: target noise and gene offsets halved.

| Change | Targets | ifCNV 2 | ifCNV 0.2 | ifCNV 2, half noise | ifCNV 0.2, half noise |
|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 0.92 | 0 | 0.96 | 0 |
| SOD1 deletion, whole gene | 5 | 0.58 | 0.32 | 0.86 | 0.52 |
| SOD1 duplication, whole gene | 5 | 0.04 | 0.08 | 0.82 | 0.22 |
| PFN1 duplication, whole gene | 3 | 0.04 | 0.08 | 0.50 | 0.18 |
| ANG deletion, gene of one exon | 1 | 0.08 | 0 | 0.78 | 0 |
| TBK1 deletion of 1 exon | 1 | 0.60 | 0 | 0.90 | 0 |
| OPTN duplication of 1 exon | 1 | 0.08 | 0 | 0.62 | 0 |
| SPG11 duplication of 2 exons | 2 | 0.06 | 0 | 0.70 | 0 |
| KIF5A deletion of its last 2 exons | 2 | 0.58 | 0 | 0.96 | 0 |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 0.36 | 0 | 0.82 | 0.04 |
| TARDBP deletion in 50 % of cells | 5 | 0.02 | 0 | 0.30 | 0 |
| VCP deletion of 3 exons, noisy sample | 3 | 0 | 0 | 0 | 0 |
| SETX deletion of 2 exons, in 3 samples | 2 | 0.14 | 0 | 0.14 | 0 |
| UBQLN2 deletion in a woman (X) | 1 | 0 | 0 | 0 | 0 |
| False `PASS` calls per sample | | 0.057 | 0.024 | 0.055 | 0.007 |

A change of one or two exons within a gene is found when the segmentation cuts it out (the deletion of one TBK1 exon in 0.92 of the runs where it is cut out, 0.31 otherwise), and the segmentation cuts out the duplications of one or two exons in 0.02 to 0.04 of the runs at this noise. Whole genes of few targets are tested with few degrees of freedom (11 to 16, median), because the variance of the gene offsets is measured on the PoN members (17 per run): the Bonferroni threshold rises from 3.5 to 4.3-4.8. The deletion shared by three samples is tested against a variance that holds the deletions of the other carriers in the PoN; at half noise, where it is found, its calls match and `recurrent` removes them. With one X target, ifCNV 2 compares the X of women and men, and makes no call on X (D§14).

CNVkit, with the thresholds of its documentation for germline samples and a reference pooled from the run, finds the changes of the genes alone on their chromosome in this panel (SOD1, ANG, TARDBP: 0.48 to 1 of the runs) and the deletion of 10 exons (0.94), and few of the changes of one to three exons within a gene (0 to 0.12; 0.02 to 0.30 with `bintest`), with 1.68 false calls per sample. At the false-call rate of ifCNV 2, it finds fewer of every change but the deletion of ANG (0.36 against 0.08) and that of the noisy sample (0.04 against 0). CNVkit was not run at half noise.

The full pipeline takes about 1.7 s for a simulated run of 48 samples and
599 targets, without the limits of detection (2.3 s with commit 17a67be).
With commit 17a67be, a run of 48 samples × 20,000 targets took about 380 s:
about 250 s up to the calls, most of it in the segmentation of whole
chromosomes, and about 120 s for the limits of detection of the 960,000
exons. Segmenting genes is 30 times faster on such a panel (D§9); the run
is to be timed again. **[to do]**

## 13. Validation

**[to do]** Every subsection.

### 13.1 Datasets

- **ICR96 exon CNV validation series** (Mahamdallie *et al.* 2017): 96
  samples on the TruSight Cancer panel, with exon CNVs confirmed by MLPA.
- **In-house germline runs**, with MLPA or array confirmations (to be
  described: panels, sequencers, number of runs and samples, CNVs by size).
- **In-house somatic runs**, with orthogonal confirmation and pathologist
  cellularity (to be described).

### 13.2 In silico spike-ins (germline)

Insert known changes into real runs, then run the whole pipeline, as the
germline framework note proposes:

1. Choose a sample and a run of *L* consecutive targets where it carries no
   known CNV.
2. Losses: thin its counts binomially with probability 1/2. A thinned
   Poisson count stays Poisson, so the counting noise of the altered targets
   is right.
3. Gains: the design is open (section 17).
4. Measure the power by *L*, gene, target depth and run size. Compare it
   with the theoretical curve of section 11. A gap in either direction
   points to correlated noise the model lacks, or to variances that are too
   small (for example, the reference leaking into its own variance).

For amplicon libraries counted with their duplicates, reads outnumber the
independent molecules. Thinning *Y* reads with probability 1/2 raises their
squared coefficient of variation by 1/E(*Y*); halving *M* molecules raises it
by about 1/*M*, which is larger. The spike-ins could then overstate the
power. **[to do]** Check them against known deletions.

### 13.3 In silico dilutions (somatic)

As the somatic framework note proposes: mix, at the count level, a tumour
with a known change and a normal sample, at purities of 0.5, 0.25, 0.15,
0.10 and 0.05. Plot sensitivity against purity and compare it with
*p*<sub>min</sub> (section 11.4).

### 13.4 Replicates and variance decomposition

- The same control DNA, sequenced several times in one run and in several
  runs, separates the noise within a run from the noise between runs and
  between individuals.
- Since ifCNV 2's reference comes from the run, only the noise within the
  run, between individuals, enters its tests. The noise between runs is what
  a historical reference has to absorb.
- Report the share of counting noise per target (section 3.1).

### 13.5 Metrics and comparisons

- Sensitivity per CNV, by size (targets, exons) and type.
- False calls per sample without CNV: the quantity α controls.
- Positive predictive value, reported with the prevalence of each dataset,
  since it depends on it (Altman and Bland 1994).
- Comparisons with ifCNV 0.2 and published tools on the same runs: tools
  to choose, for example ExomeDepth (Plagnol *et al.* 2012), CNVkit
  (Talevich *et al.* 2016), GATK-gCNV (Babadi *et al.* 2023).

## 14. Implementation and reproducibility

- **Language and dependencies.** Python ≥ 3.11; NumPy ≥ 1.26, pandas
  ≥ 2.2.1, SciPy ≥ 1.10, scikit-learn ≥ 1.4, pysam ≥ 0.22 (D§4).
- **Licence.** GPL-3.0-or-later.
- **Tests.** 194 tests (pytest; warnings fail the tests).
- **Continuous integration** on Python 3.11 to 3.14 (Linux), macOS, and
  with the oldest declared versions of the dependencies.
- **Determinism.** One seed (`--seed`) sets the Isolation Forest and the
  simulated profiles; the same inputs and seed give the same outputs.
- **Provenance.** `provenance_*.json` records the version, the command
  line, every parameter, the SHA-256 of the inputs, the dependency versions
  and the fitted values: PoN, priors, penalty, numbers of calls.

## 15. Parameters

**Options.**

| Option | Default | Section |
|---|---|---|
| `count --min-mapq` | 20 | 4 |
| `count --include-duplicates` | off | 4 |
| `count --assign` | `overlap` | 4 |
| `count --sample-names` | `file` | 4 |
| `call --region-sep`, `--region-field`, `--exon-field` | `_`, 0, none | 4 |
| `call --min-sample-median`, `--min-target-median` | 20, 20 | 5.1 |
| `call --exclude-samples`, `--exclude-targets` | none | 5.1 |
| `call --fasta`; `--gc-correction` | none; on when `--fasta` is given | 5.4 |
| `call --pon-threshold` | 0.5 | 6.4 |
| `call --seed` | 0 | 6.4, 8.7 |
| `call --profile` | required | 9.7 |
| `call --alpha` | 0.05 | 9.1 |
| `call --simulations` | max(1000, 15/α) | 8.7 |
| `call --purity` | 1 per sample | 9.7 |
| `call --thresholds` | −1.1, −0.25, 0.2, 0.7 | 9.7 |
| `call --max-noise-factor` | 2 | 9.9 |
| `call --recurrent-samples` | 3 | 9.9 |
| `call --annotation` | none | 9.8 |
| `call --vcf`, `--report` (`--no-vcf`, `--no-report` to skip) | on | 9.10, 10 |

**Internal constants.**

| Constant | Value | Section |
|---|---|---|
| Pseudocount | 0.5 | 5.3 |
| GC window | 10 % of the targets, at least 15 | 5.4 |
| Trees; feature clipping; passes; longest run of the segment score | 500; 75th percentile; 3; 50 | 6 |
| Minimum PoN | max(3, ⌈*m*/2⌉) | 6.4 |
| X dosage gap | 0.5 | 6.5 |
| Trimming of target variances | 5 robust SD | 7.2 |
| Own variance; hypervariable | *p* < 0.05; *q* < 0.05 | 7.4 |
| Trend window | 10 %, at least 15 | 7.3 |
| Noise iterations | 3 | 7.5 |
| Distance classes | 0, 200, 1000, 10⁴, 10⁵ bp | 8.2 |
| Minimum pairs per class; members per pair | 20; 5 | 8.2 |
| *z* clipping; *ρ* range | ±4; [0, 0.98] | 8.2 |
| Block gap (targets without a gene name) | 100 kb | 8.1 |
| Minimum coverage of a chromosome arm (`--genome`) | 0.5 | 9.11 |
| σ<sub>*t*</sub> floor | *s*<sub>*t*</sub>/2 | 8.3 |
| τ² grid | 10⁻⁶ to 1, step 0.25 in log, splines at 0.01 | 8.3 |
| Blocks entering the prior | ≥ 5 targets; at least 3 blocks | 8.3 |
| Outlier bound | χ²<sub>1</sub>, 0.999 | 8.3, 9.4 |
| Baseline iterations; neutral share | 10; 0.5 | 9.2 |
| Members for *v* | 5 | 9.4 |
| Maximum copies; intermediate | 6; 0.25 copies | 9.7 |
| Reciprocal overlap (recurrent) | 50 % of the targets | 9.9 |

## 16. Limitations

- **Intra-run reference.** A CNV carried by most samples of a run becomes
  part of the reference and cannot be seen. A run needs at least 3 samples
  that pass quality control. Small runs give fewer degrees of freedom and
  higher thresholds (Table 1, Table 4).
- **False calls about twice α.** In simulations, a sample without CNV gets
  a call at 0.091-0.101 for α = 0.05 and 0.031-0.034 for α = 0.01 (D§10).
  - Half come from single targets: the prior of the variances is fitted on
    the members' total variances, which the shared gene offsets make alike
    (*d*<sub>0</sub> up to 94 at τ = 0.15), and the noise within genes gets
    too many degrees of freedom.
  - The penalty of the segmentation takes the estimates of the model as
    exact; the members' breakpoints within genes exceed α/3 by 4.5 to 10
    times, and the tests of the levels keep most of them from being calls.
  - Outside the PoN, the Isolation Forest leaves out the samples where
    chance made offsets large, and the offset variances are fitted on the
    others: in runs of 48, these samples get calls twice as often as the
    members.
- **Correlated noise per sample.** *k*<sub>*j*</sub> comes from differences
  between neighbours (the MAPD) and is blind to slow, correlated variation
  (section 3.2). τ<sub>*b*</sub> is fitted on the PoN and shared by every
  sample. A sample with more correlated noise than the PoN, such as an FFPE
  sample, has under-estimated standard errors for its units. In
  low-coverage whole genomes, prolonged formalin fixation creates short
  artefactual CNVs that none of the five tools benchmarked by Wang *et al.*
  (2025) could correct.
- **Noise within genes, obtained by subtraction.** σ²<sub>*t*</sub> =
  *s*²<sub>*t*</sub> − *c̄*τ²<sub>*b*</sub> is sensitive to errors in τ̂.
  When τ is large, the chain is then too weakly correlated, which explains
  the excess of breakpoints inside genes (D§9).
- **Gene offsets taken as independent.** The normalisation correlates them:
  in the example run, BRCA2 and NF1 correlate at −0.81 (D§9).
- **Somatic profile.**
  - It assumes *ψ* = 2.
  - Without allelic data, it gives no absolute copy number and no
    copy-neutral loss of heterozygosity (Li and Xie 2014; Shen and Seshan
    2016).
  - Purity is taken as exact. A pathologist's estimate is off by 2.0
    classes of 10 % on average (Smits *et al.* 2014), and the copies above
    2 of a change are then multiplied by the ratio of the true purity to
    its estimate (D§13).
  - A subclonal change behaves like a clonal one at lower purity.
  - Every change is corrected for purity as if it were somatic. A germline
    deletion of one copy is classed `deep_deletion` at any purity below
    0.94 (0 copies at 0.5 or less), and a germline gain of one copy
    `amplification` below 0.80 (D§13).
  - The correction divides chance deviations by the purity: in the
    simulated tumour panel, at the noise of the example run, 79-89 % of
    the false calls are classed `deep_deletion` or `amplification` when a
    purity is given (D§13).
  - `recurrent` filters a change carried by 3 samples of a run, which in a
    run of one tumour type can be a frequent somatic change: EGFR is
    amplified in 30 % of glioblastomas (Lee *et al.* 2019).
  - Neoplastic cell content and coverage also set the accuracy of CNV
    detection in FFPE tumours (Goris *et al.* 2026).
- **Changes of several genes.** Genes are tested one by one: a change of
  several genes, too weak in each to be called, is pooled only by the test
  of its chromosome arm, when the panel covers it. In the simulated tumour
  panel, which covers no arm, the gain of chromosome 7 was found in 1 % of
  the runs, against 34 % when whole chromosomes were segmented (D§13).
- **Degrees of freedom of small genes.** The variance of a gene's offset
  in a contrast is estimated on the PoN members, and its uncertainty sets
  the degrees of freedom of the test when the sample's own noise is low: a
  CDKN2A deletion at *t* = −7.2 had 4.2 degrees of freedom and was not
  called (D§13).
- **GC.** The GC content of the target is a proxy for that of the fragment.
  The rolling median of the GC trend follows a large change that makes up a
  good part of a range of GC: in the simulated tumour panel, the correction
  removed 12 % of the shift of an amplification of ERBB2 (27 GC-rich
  targets) (D§13).
- **Mappability.** No mappability filter beyond MAPQ; targets in duplicated
  regions lose reads and are caught by the count filter.
- **Limits of detection.** They take the estimates of the model as exact.
  Near the threshold of the single-target route, the predicted power is too
  steep (D§12): *k*<sub>*j*</sub> comes from the MAD of neighbour
  differences, whose Gaussian efficiency is 37 % (Rousseeuw and Croux 1993),
  a relative standard error of about 0.075 for 240 differences; on real
  panels, the inflated *d*<sub>0</sub> adds to it. They also share the
  blind spots of the model (correlated noise per sample).
- **Report.** Tested in Chromium only.

## 17. Open points before submission

1. Run the validation (section 13), including the spike-ins and dilutions.
2. Design the gain spike-ins (section 13.2). Adding counts drawn from the
   same target in other samples changes the noise of the altered targets;
   the choice is open.
3. Decide whether ifCNV 2 should also write a map per gene (section 11.3),
   or whether it stays an analysis of the paper; validate the per-exon
   limits of detection on the spike-ins.
4. Proposals from the framework notes, none implemented:
   - a virtual panel (genes to test, fewer tests, lower thresholds);
   - a per-sample measure of correlated noise (a variogram on neutral
     segments, or a per-sample factor of the offsets estimated on neutral
     genes after a first pass), used in the tests of that sample;
   - an interval of purity per sample, carried into the copy-number
     intervals.
5. Estimate the noise within genes from contrasts in which the offset
   cancels, instead of by subtraction (D§9), and fit the prior of its
   variances on them, which would give the single-target tests the right
   degrees of freedom (D§10).
6. Check the DOI of Jackson *et al.* (2005): the one recorded here could not
   be verified from this environment.
7. Segmentation within genes: done (sections 8 and 9). Open: a test that
   pools the levels of the genes of a chromosome when the panel covers no
   arm, and a prior on the variance of the offsets in a contrast, which
   would give the tests of small genes more degrees of freedom.
8. Somatic profile: flag the deletions whose level is below log2(1 − *p*),
   which the tumour cells alone cannot give (a germline deletion, or a
   purity under-estimated); decide whether `recurrent` stays a filter.
9. Flag, or test with more caution, the samples whose noise factor is
   estimated close to the `noisy` threshold: in the simulated tumour panel,
   the 35 samples whose factor is estimated between 1.5 and 2 get 0.31
   false calls each, against 0.04 to 0.06 below 1.5; fit the GC trend
   without the targets of outlying genes (D§13).
10. Comparison with CNVkit (Talevich *et al.* 2016) on the simulated
    panels: done (D§13, D§14). To do on the validation data (section
    13.5).
11. Check the transcripts of the simulated tumour panel against a MANE
    release (Morales *et al.* 2022).
12. Remove from the Methods what goes to Supplementary material (most of
    sections 11 and 12).
13. Germline profile (D§14): decide whether `recurrent` stays a filter for
    changes shared by relatives of a run or by a founder variant; estimate
    the variance of a target without the co-carriers of a call, or
    robustly; take the sex of each sample (declared, or inferred from
    reads of X and Y) when the panel has fewer than three X targets.

## 18. References

Verified in PubMed unless marked otherwise.

- Aitchison J, Ho CH. The multivariate Poisson-log normal distribution.
  *Biometrika* 1989;76:643-653.
  [doi:10.1093/biomet/76.4.643](https://doi.org/10.1093/biomet/76.4.643)
  (not in PubMed)
- Aldea M, Lenahan SM, Locquet M-A *et al.* MTAP loss is frequent in
  oncogene-driven NSCLC and may confer sensitivity to combined PRMT5
  inhibitors and targeted therapies. *Ann Oncol* 2026;37:946-959.
  [doi:10.1016/j.annonc.2026.03.001](https://doi.org/10.1016/j.annonc.2026.03.001)
- Altman DG, Bland JM. Diagnostic tests 2: predictive values. *BMJ*
  1994;309:102. [doi:10.1136/bmj.309.6947.102](https://doi.org/10.1136/bmj.309.6947.102)
- Anders S, Huber W. Differential expression analysis for sequence count
  data. *Genome Biol* 2010;11:R106. [doi:10.1186/gb-2010-11-10-r106](https://doi.org/10.1186/gb-2010-11-10-r106)
- Armbruster DA, Pry T. Limit of blank, limit of detection and limit of
  quantitation. *Clin Biochem Rev* 2008;29 Suppl 1:S49-S52.
  [PubMed 18852857](https://pubmed.ncbi.nlm.nih.gov/18852857/)
- Babadi M, Fu JM, Lee SK *et al.* GATK-gCNV enables the discovery of rare
  copy number variants from exome sequencing data. *Nat Genet*
  2023;55:1589-1597. [doi:10.1038/s41588-023-01449-0](https://doi.org/10.1038/s41588-023-01449-0)
- Backenroth D, Homsy J, Murillo LR *et al.* CANOES: detecting rare copy
  number variants from whole exome sequencing data. *Nucleic Acids Res*
  2014;42:e97. [doi:10.1093/nar/gku345](https://doi.org/10.1093/nar/gku345)
- Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical
  and powerful approach to multiple testing. *J R Stat Soc B*
  1995;57:289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
  (not in PubMed)
- Benjamini Y, Speed TP. Summarizing and correcting the GC content bias in
  high-throughput sequencing. *Nucleic Acids Res* 2012;40:e72.
  [doi:10.1093/nar/gks001](https://doi.org/10.1093/nar/gks001)
- Bonfield JK, Marshall J, Danecek P *et al.* HTSlib: C library for
  reading/writing high-throughput sequencing data. *GigaScience*
  2021;10:giab007. [doi:10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007)
- Brownhill SC, Taylor C, Burchill SA. Chromosome 9p21 gene copy number and
  prognostic significance of p16 in ESFT. *Br J Cancer* 2007;96:1914-1923.
  [doi:10.1038/sj.bjc.6603819](https://doi.org/10.1038/sj.bjc.6603819)
- Cabello-Aguilar S *et al.* ifCNV: a novel isolation-forest-based package
  to detect copy-number variations from various targeted NGS datasets. *Mol
  Ther Nucleic Acids* 2022;30:174-183. [doi:10.1016/j.omtn.2022.09.009](https://doi.org/10.1016/j.omtn.2022.09.009)
- Carter SL, Cibulskis K, Helman E *et al.* Absolute quantification of
  somatic DNA alterations in human cancer. *Nat Biotechnol* 2012;30:413-421.
  [doi:10.1038/nbt.2203](https://doi.org/10.1038/nbt.2203)
- Chakar S, Lebarbier E, Lévy-Leduc C, Robin S. A robust approach for
  estimating change-points in the mean of an AR(1) process. *Bernoulli*
  2017;23:1408-1447. [doi:10.3150/15-BEJ782](https://doi.org/10.3150/15-BEJ782)
  (not in PubMed)
- CNVkit documentation, `call`.
  <https://github.com/etal/cnvkit/blob/master/doc/pipeline.rst>
- Cook RD, Weisberg S. *Residuals and Influence in Regression.* New York:
  Chapman and Hall; 1982. Not in PubMed:
  <https://conservancy.umn.edu/items/128d305b-746c-4f3d-be1b-d0e37e7ff6e9>
- Coulet F, Pires F, Rouleau E *et al.* A one-step prescreening for point
  mutations and large rearrangement in BRCA1 and BRCA2 genes using
  quantitative polymerase chain reaction and high-resolution melting curve
  analysis. *Genet Test Mol Biomarkers* 2010;14:677-690.
  [doi:10.1089/gtmb.2009.0183](https://doi.org/10.1089/gtmb.2009.0183)
- Danecek P, Auton A, Abecasis G *et al.* The variant call format and
  VCFtools. *Bioinformatics* 2011;27:2156-2158.
  [doi:10.1093/bioinformatics/btr330](https://doi.org/10.1093/bioinformatics/btr330)
- Davies L, Gather U. The identification of multiple outliers. *J Am Stat
  Assoc* 1993;88:782-792. Not in PubMed:
  <https://research.tue.nl/en/publications/the-identification-of-multiple-outliers/>
- DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin
  Trials* 1986;7:177-188. [doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456(86)90046-2)
- Diskin SJ, Li M, Hou C *et al.* Adjustment of genomic waves in signal
  intensities from whole-genome SNP genotyping platforms. *Nucleic Acids
  Res* 2008;36:e126. [doi:10.1093/nar/gkn556](https://doi.org/10.1093/nar/gkn556)
- Dunn OJ. Multiple comparisons among means. *J Am Stat Assoc*
  1961;56:52-64. (not in PubMed; DOI not verified)
- Efron B, Morris C. Data analysis using Stein's estimator and its
  generalizations. *J Am Stat Assoc* 1975;70:311-319.
  [doi:10.1080/01621459.1975.10479864](https://doi.org/10.1080/01621459.1975.10479864)
  (not in PubMed)
- Fisher RA. On the "probable error" of a coefficient of correlation
  deduced from a small sample. *Metron* 1921;1:3-32.
  <https://digital.library.adelaide.edu.au/dspace/handle/2440/15169> (not in
  PubMed)
- Gan HK, Cvrljevic AN, Johns TG. The epidermal growth factor receptor
  variant III (EGFRvIII): where wild things are altered. *FEBS J*
  2013;280:5350-5370. [doi:10.1111/febs.12393](https://doi.org/10.1111/febs.12393)
- Goris H, Siozopoulou V, van Kempen LC *et al.* Crucial parameters for
  precise copy number variation detection in formalin-fixed
  paraffin-embedded solid cancer samples. *Mol Oncol* 2026;20:1270-1283.
  [doi:10.1002/1878-0261.70192](https://doi.org/10.1002/1878-0261.70192)
- Harville DA. Maximum likelihood approaches to variance component
  estimation and to related problems. *J Am Stat Assoc* 1977;72:320-338.
  [doi:10.1080/01621459.1977.10480998](https://doi.org/10.1080/01621459.1977.10480998)
  (not in PubMed)
- Illumina iGenomes, *Homo sapiens* UCSC hg38 (RefSeq table `refFlat.txt.gz`
  and `genome.fa`, copies of 2017).
  <https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/>
  (not in PubMed)
- Jackson B, Scargle JD, Barnes D *et al.* An algorithm for optimal
  partitioning of data on an interval. *IEEE Signal Process Lett*
  2005;12:105-108. (not in PubMed; the DOI recorded in `docs/design.md`,
  10.1109/LSP.2001.838216, is to be checked)
- Jewell S, Fearnhead P, Witten D. Testing for a change in mean after
  changepoint detection. *J R Stat Soc B* 2022;84:1082-1104.
  [doi:10.1111/rssb.12501](https://doi.org/10.1111/rssb.12501) (not in
  PubMed)
- Killick R, Fearnhead P, Eckley IA. Optimal detection of changepoints with
  a linear computational cost. *J Am Stat Assoc* 2012;107:1590-1598.
  [doi:10.1080/01621459.2012.737745](https://doi.org/10.1080/01621459.2012.737745)
  (not in PubMed)
- Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear
  model analysis tools for RNA-seq read counts. *Genome Biol* 2014;15:R29.
  [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29)
  (squared coefficient of variation 1/λ + φ and standard deviation of log
  counts: read in the full text, PMC4053721)
- Lee M, Kang SY, Suh YL. Genetic alterations of epidermal growth factor
  receptor in glioblastoma: the usefulness of immunohistochemistry. *Appl
  Immunohistochem Mol Morphol* 2019;27:589-598.
  [doi:10.1097/PAI.0000000000000669](https://doi.org/10.1097/PAI.0000000000000669)
- Li H, Handsaker B, Wysoker A *et al.* The Sequence Alignment/Map format
  and SAMtools. *Bioinformatics* 2009;25:2078-2079.
  [doi:10.1093/bioinformatics/btp352](https://doi.org/10.1093/bioinformatics/btp352)
- Li Y, Xie X. Deconvolving tumor purity and ploidy by integrating copy
  number alterations and loss of heterozygosity. *Bioinformatics*
  2014;30:2121-2129. [doi:10.1093/bioinformatics/btu174](https://doi.org/10.1093/bioinformatics/btu174)
- Liu FT, Ting KM, Zhou ZH. Isolation Forest. *Proc IEEE ICDM* 2008:413-422.
  [doi:10.1109/ICDM.2008.17](https://doi.org/10.1109/ICDM.2008.17) (not in
  PubMed)
- Mahamdallie S, Ruark E, Yost S *et al.* The ICR96 exon CNV validation
  series: a resource for orthogonal assessment of exon CNV calling in NGS
  data. *Wellcome Open Res* 2017;2:35.
  [doi:10.12688/wellcomeopenres.11689.1](https://doi.org/10.12688/wellcomeopenres.11689.1)
- Marioni JC, Thorne NP, Valsesia A *et al.* Breaking the waves: improved
  detection of copy number variation from microarray-based comparative
  genomic hybridization. *Genome Biol* 2007;8:R228.
  [doi:10.1186/gb-2007-8-10-r228](https://doi.org/10.1186/gb-2007-8-10-r228)
- McCarthy DJ, Chen Y, Smyth GK. Differential expression analysis of
  multifactor RNA-Seq experiments with respect to biological variation.
  *Nucleic Acids Res* 2012;40:4288-4297. [doi:10.1093/nar/gks042](https://doi.org/10.1093/nar/gks042)
- Morales J, Pujar S, Loveland JE *et al.* A joint NCBI and EMBL-EBI
  transcript set for clinical genomics and research. *Nature*
  2022;604:310-315.
  [doi:10.1038/s41586-022-04558-8](https://doi.org/10.1038/s41586-022-04558-8)
- Olshen AB, Venkatraman ES, Lucito R, Wigler M. Circular binary
  segmentation for the analysis of array-based DNA copy number data.
  *Biostatistics* 2004;5:557-572. [doi:10.1093/biostatistics/kxh008](https://doi.org/10.1093/biostatistics/kxh008)
- OWASP Cheat Sheet Series. Cross Site Scripting Prevention Cheat Sheet,
  section "Safe Sinks".
  <https://cheatsheetseries.owasp.org/cheatsheets/Cross_Site_Scripting_Prevention_Cheat_Sheet.html>
- Phipson B, Lee S, Majewski IJ, Alexander WS, Smyth GK. Robust
  hyperparameter estimation protects against hypervariable genes and
  improves power to detect differential expression. *Ann Appl Stat*
  2016;10:946-963. [doi:10.1214/16-AOAS920](https://doi.org/10.1214/16-AOAS920)
- Picard MarkDuplicates documentation.
  <https://broadinstitute.github.io/picard/command-line-overview.html#MarkDuplicates>
- Pinto D, Darvishi K, Shi X *et al.* Comprehensive assessment of
  array-based platforms and calling algorithms for detection of copy number
  variants. *Nat Biotechnol* 2011;29:512-520. [doi:10.1038/nbt.1852](https://doi.org/10.1038/nbt.1852)
- Plagnol V, Curtis J, Epstein M *et al.* A robust model for read count
  data in exome sequencing experiments and implications for copy number
  variant calling. *Bioinformatics* 2012;28:2747-2754.
  [doi:10.1093/bioinformatics/bts526](https://doi.org/10.1093/bioinformatics/bts526)
- Python documentation, multiprocessing: contexts and start methods.
  <https://docs.python.org/3/library/multiprocessing.html#contexts-and-start-methods>
- Ritchie ME, Diyagama D, Neilson J *et al.* Empirical array quality weights
  in the analysis of microarray data. *BMC Bioinformatics* 2006;7:261.
  [doi:10.1186/1471-2105-7-261](https://doi.org/10.1186/1471-2105-7-261)
- Rousseeuw PJ, Croux C. Alternatives to the median absolute deviation.
  *J Am Stat Assoc* 1993;88:1273-1283.
  [doi:10.1080/01621459.1993.10476408](https://doi.org/10.1080/01621459.1993.10476408)
  (not in PubMed)
- SAM/BAM format specification (SAMv1), section 1.4.
  <https://samtools.github.io/hts-specs/SAMv1.pdf>
- Samuelson PA. How deviant can you be? *J Am Stat Assoc* 1968;63:1522-1525.
  Not in PubMed. [doi:10.2307/2285901](https://doi.org/10.2307/2285901)
- Satterthwaite FE. An approximate distribution of estimates of variance
  components. *Biometrics Bulletin* 1946;2:110-114.
  [doi:10.2307/3002019](https://doi.org/10.2307/3002019)
- Shen R, Seshan VE. FACETS: allele-specific copy number and clonal
  heterogeneity analysis tool for high-throughput DNA sequencing. *Nucleic
  Acids Res* 2016;44:e131. [doi:10.1093/nar/gkw520](https://doi.org/10.1093/nar/gkw520)
- Sherman J, Morrison WJ. Adjustment of an inverse matrix corresponding to
  a change in one element of a given matrix. *Ann Math Stat*
  1950;21:124-127. [doi:10.1214/aoms/1177729893](https://doi.org/10.1214/aoms/1177729893)
  (not in PubMed)
- Smits AJJ, Kummer JA, de Bruin PC *et al.* The estimation of tumor cell
  percentage for molecular testing by pathologists is not accurate. *Mod
  Pathol* 2014;27:168-174.
  [doi:10.1038/modpathol.2013.134](https://doi.org/10.1038/modpathol.2013.134)
- Smyth GK. Linear models and empirical Bayes methods for assessing
  differential expression in microarray experiments. *Stat Appl Genet Mol
  Biol* 2004;3:Article3. [doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027)
- Talevich E, Shain AH, Botton T, Bastian BC. CNVkit: genome-wide copy
  number detection and visualization from targeted DNA sequencing. *PLoS
  Comput Biol* 2016;12:e1004873. [doi:10.1371/journal.pcbi.1004873](https://doi.org/10.1371/journal.pcbi.1004873)
- Taylor AM, Shih J, Ha G *et al.* Genomic and functional approaches to
  understanding cancer aneuploidy. *Cancer Cell* 2018;33:676-689.e3.
  [doi:10.1016/j.ccell.2018.03.007](https://doi.org/10.1016/j.ccell.2018.03.007)
- Tester DJ, Cronk LB, Carr JL *et al.* Allelic dropout in long QT syndrome
  genetic testing: a possible mechanism underlying false-negative results.
  *Heart Rhythm* 2006;3:815-821. [doi:10.1016/j.hrthm.2006.03.016](https://doi.org/10.1016/j.hrthm.2006.03.016)
- UCSC Genome Browser, BED format.
  <https://genome.ucsc.edu/FAQ/FAQformat.html#format1>
- Van Loo P, Nordgard SH, Lingjærde OC *et al.* Allele-specific copy number
  analysis of tumors. *Proc Natl Acad Sci USA* 2010;107:16910-16915.
  [doi:10.1073/pnas.1009843107](https://doi.org/10.1073/pnas.1009843107)
- Variant Call Format specification, version 4.4.
  <https://samtools.github.io/hts-specs/VCFv4.4.pdf>
- Venkatraman ES, Olshen AB. A faster circular binary segmentation
  algorithm for the analysis of array CGH data. *Bioinformatics*
  2007;23:657-663. [doi:10.1093/bioinformatics/btl646](https://doi.org/10.1093/bioinformatics/btl646)
- Wang N, Tao ZY, Wu T *et al.* Benchmarking copy number variation
  detection with low-coverage whole-genome sequencing. *Brief Bioinform*
  2025;26:bbaf514. [doi:10.1093/bib/bbaf514](https://doi.org/10.1093/bib/bbaf514)
- WHATWG. HTML Living Standard, "Restrictions for contents of script
  elements". <https://html.spec.whatwg.org/multipage/scripting.html>
- Xie C, Tammi MT. CNV-seq, a new method to detect copy number variation
  using high-throughput sequencing. *BMC Bioinformatics* 2009;10:80.
  [doi:10.1186/1471-2105-10-80](https://doi.org/10.1186/1471-2105-10-80)
