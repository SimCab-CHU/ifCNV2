# Simulated tumour panel: report of the benchmark of the somatic profile

> **Version.** This report gives the results of commit 17a67be, which
> segmented whole chromosomes. Genes are now the units of the segmentation
> and of the calls (D§9, D§10). The report of the current version, with a
> comparison with 17a67be and with CNVkit on the same runs, is
> [`docs/tumour_panel_report.md`](tumour_panel_report.md); the outputs of
> its scripts are in `benchmarks/results/tumour_panel/`, and those of
> 17a67be, from which every table here is copied, in
> `benchmarks/results/tumour_panel/17a67be/`.

This report gives the design, the results, their interpretation and the
reproduction of the benchmark of the somatic profile of ifCNV 2 on a
simulated tumour panel (`benchmarks/tumour_panel_simulation.py`). A summary
is in [`docs/design.md`, section 13](design.md#13-simulated-tumour-panel-somatic-profile)
(D§*n* below refers to section *n* of `docs/design.md`), and in Table 5 of
[`docs/methods.md`](methods.md). The outputs of the scripts, from which every
table here is copied, are in
[`benchmarks/results/tumour_panel/17a67be/`](../benchmarks/results/tumour_panel/17a67be/).

| | |
|---|---|
| ifCNV 2 | the package as of commit `c454988` (it has not changed since), with the benchmark scripts of the commit that adds this report |
| ifCNV 0.2 [1] | commit `cf11324` of its repository |
| Environment | Python 3.13.18, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, scikit-learn 1.10.0; Linux, 4 CPUs |
| Date | December 2026 |

## Contents

1. Summary
2. Question
3. Design
4. Results at the calibrated noise
5. Results at half noise
6. GC correction
7. Tests of gene levels (diagnostic)
8. Comparison with ifCNV 0.2
9. Interpretation
10. Limits
11. Next steps
12. Reproduction

## 1. Summary

- **Design.** 100 simulated runs of 24 tumour samples on a panel of 30
  cancer genes (438 targets, one per coding exon, hg38). Each run holds 13
  copy-number changes, one per sample, and purities from 0.20 to 0.70.
  ifCNV 2 (`--profile somatic`) is given no purity, a purity estimated as a
  pathologist would, or the exact purity; ifCNV 0.2 is run on the same
  counts. The noise is that of a real run, then half of it.
- **Detection follows the shift of the level**, set by the purity and the
  copy number, against the noise of the sample. At the calibrated noise, in
  samples without raised noise: EGFR at 10 copies is found in 86 of 87
  samples; the homozygous deletion of MTAP, CDKN2A and CDKN2B (14 targets)
  in 48 % of the samples of purity 0.20-0.37 and 97-100 % above; CDKN2A
  alone (4 targets) in 4 %, 20 % and 81 % of the three purity bins. Somatic
  changes of one copy over 1 to 14 targets are found in 0 to 8 % of the
  runs, 7 to 45 % at half noise.
- **Purity changes the class and the copy number, not the calls** (at the
  calibrated noise). With the pathologist's estimate, 88-100 % of the
  homozygous deletions and amplifications found get their class, against
  38-100 % without purity.
- **Germline changes are read as somatic.** With the exact purity, every
  germline deletion of BRCA2 found is classed `deep_deletion`, and every
  germline gain of LDLR `amplification`.
- **False calls.** 0.059 false `PASS` calls per sample, and 5.7 % of the
  samples with at least one, for α = 0.05; 0.065 per PoN member and 0.045
  per other sample. With a purity, 79-89 % of them are classed
  `deep_deletion` or `amplification`: with the exact purity, 73 of the 229
  `deep_deletion` calls are false.
- **Where they come from.** The level of the false segments of 15 targets
  or more follows the simulated gene offsets and correlated noise
  (r = 0.98), not the GC bias (r = 0.17). All the false calls of the 300
  noisy samples fall in the 33 whose estimated noise factor stayed at 2 or
  less: 0.36 per sample, against 0.061 in the samples without raised
  noise.
- **The segmentation dilutes focal changes.** Above a purity of 0.54, in
  samples without raised noise, CDKN2A is missed in 6 of 31 samples although
  its gene level has a *t* of −3.3 to −6.2. The segment that holds MET goes
  beyond MET in 47 runs of 100, and MET is then found in 17 % of them,
  against 98 % otherwise. Tests of the levels of the 30 genes would find
  CDKN2A in 55 % of the runs instead of 34 %, MET in 78 % instead of 60 %
  and ERBB2 in 56 % instead of 38 %, for 0.008 false gene calls per sample.
- **The GC correction absorbs part of a large GC-rich change**: 12 % of the
  shift of the ERBB2 amplification, whose 27 targets are a quarter of the
  rolling window at their GC. ERBB2 is found in 38 % of the runs with the
  correction and 46 % without.
- **ifCNV 0.2.** Over all purities, ifCNV 2 finds more of every event but
  the somatic gain of one LDLR exon, found by neither at the calibrated
  noise. ifCNV 0.2 finds more only of MET below a purity of 0.37 (31 %
  against 25 %) and, at half noise, of the EGFR amplifications above a
  purity of 0.54, in noisy samples that ifCNV 2 filters. ifCNV 2 makes three
  times as many false calls (0.059 against 0.019 per sample).

## 2. Question

The somatic profile of ifCNV 2 corrects the level of each call for the
purity of its sample and classes it with the thresholds of CNVkit [2] (D§10).
The benchmark asks:

- which copy-number changes of tumours it finds in a targeted panel, by
  purity, size of the change and noise of the sample;
- what a purity, exact or estimated as a pathologist would, changes in its
  classes and copy numbers;
- how many false calls it makes, of which kind, and why;
- how it compares with ifCNV 0.2 on the same counts.

Only a simulation gives the truth for every target of every sample. The
validation on real tumours, against orthogonal measures of copy number, is a
separate task.

## 3. Design

### 3.1 Panel

- 30 genes on 14 chromosomes, one target per coding exon of a reference
  RefSeq transcript, padded by 20 bp on each side; exons are numbered from
  the 5' end of the transcript. CDKN2A also gets the first exon of ARF (exon
  1β, NM_058195), so that a deletion of the whole gene covers both of its
  products. The transcripts are meant to be MANE Select [3]; they have not
  been checked against a MANE release.
- 438 targets: 109 to 273 bp (10th to 90th centiles; median 170), up to
  4,972 bp (exon 11 of BRCA2); GC 0.35 to 0.63 (10th to 90th centiles), from
  0.22 to 0.77.
- `benchmarks/data/make_tumour_panel.py` made
  `benchmarks/data/tumour_panel_hg38.tsv` from the UCSC RefSeq table and the
  sequence of hg38, as copied by Illumina iGenomes [4].
- In 9p21, MTAP ends 106 kb before CDKN2A, and CDKN2B starts 12 kb after it.
  MTAP, CDKN2A and CDKN2B are the only genes of the panel on chromosome 9;
  EGFR, MET and BRAF the only ones on chromosome 7.

| Gene | Chromosome | Transcript | Targets | GC (median) |
|---|---|---|---|---|
| NRAS | 1 | NM_002524 | 4 | 0.44 |
| ALK | 2 | NM_004304 | 29 | 0.55 |
| IDH1 | 2 | NM_005896 | 8 | 0.43 |
| CTNNB1 | 3p | NM_001904 | 14 | 0.45 |
| PIK3CA | 3q | NM_006218 | 20 | 0.37 |
| FGFR3 | 4 | NM_000142 | 17 | 0.67 |
| PDGFRA | 4 | NM_006206 | 22 | 0.48 |
| KIT | 4 | NM_000222 | 21 | 0.44 |
| EGFR | 7 | NM_005228 | 28 | 0.53 |
| MET | 7 | NM_000245 | 20 | 0.40 |
| BRAF | 7 | NM_004333 | 18 | 0.42 |
| FGFR1 | 8 | NM_023110 | 17 | 0.56 |
| MYC | 8 | NM_002467 | 3 | 0.50 |
| MTAP | 9 | NM_002451 | 8 | 0.45 |
| CDKN2A | 9 | NM_000077, NM_058195 | 4 | 0.69 |
| CDKN2B | 9 | NM_004936 | 2 | 0.72 |
| PTEN | 10 | NM_000314 | 9 | 0.37 |
| FGFR2 | 10 | NM_000141 | 17 | 0.49 |
| CCND1 | 11 | NM_053056 | 5 | 0.64 |
| KRAS | 12 | NM_004985 | 4 | 0.36 |
| CDK4 | 12 | NM_000075 | 7 | 0.50 |
| MDM2 | 12 | NM_002392 | 11 | 0.36 |
| BRCA2 | 13 | NM_000059 | 26 | 0.35 |
| RB1 | 13 | NM_000321 | 27 | 0.34 |
| TP53 | 17 | NM_000546 | 10 | 0.55 |
| ERBB2 | 17 | NM_004448 | 27 | 0.61 |
| BRCA1 | 17 | NM_007294 | 22 | 0.42 |
| SMAD4 | 18 | NM_005359 | 11 | 0.43 |
| STK11 | 19 | NM_000455 | 9 | 0.63 |
| LDLR | 19 | NM_000527 | 18 | 0.58 |

### 3.2 Counts

The count of target *t* in sample *j* is Poisson with mean
D_j w_t 2^(s_tj) R_tj / Σ_t w_t, a Poisson-lognormal model [5]:

- s_tj = k_j (o_gj + σ_t u_tj) + b_j(gc_t), in log2 units, where o_gj is
  the offset of gene *g* in sample *j*, u_tj a Gaussian AR(1) series of unit
  variance along the targets of a gene, σ_t the noise of the target, k_j
  the noise factor of the sample and b_j the GC curve of the sample;
- R_tj = ((1 − p_j) C_normal + p_j C_tumour) / 2, the ratio set by the copy
  numbers of the normal and tumour cells and the purity p_j.

| Parameter | Value | Source |
|---|---|---|
| Reads of the sample, D_j | lognormal: 5,253 reads per target (median), coefficient of variation 1.03 between samples | example run of ifCNV 0.2 (D§8, D§9) |
| Capture efficiency, w_t | (length_t + 150) e^(ε_t), ε_t ~ N(0, 0.65²) | example run |
| Noise of a target, σ_t | lognormal, median 0.237, log-SD 0.29 | example run |
| Gene offsets, o_gj | N(0, τ_g²), τ_g lognormal, median 0.072, log-SD 0.4 | example run |
| Correlation between neighbouring targets of a gene | 0.64 | example run |
| Noise factor, k_j | e^(N(0, 0.1²)) for 21 samples; U(2, 3) for 3 samples of each run | example run (factors of 0.84 to 3.08) |
| GC curve, b_j(gc) | −c_j (gc − m_j)², c_j ~ U(1, 6), m_j ~ U(0.40, 0.55) | chosen: a unimodal curve that differs between samples [6] |

On the first simulated run, ifCNV 2 estimates a target noise of 0.256
(median), against 0.255 simulated (the noise of a target across samples
includes the offset of its gene, √(σ_t² + τ_g²); σ_t alone: 0.233), noise
factors of 0.88 to 1.77 (10th to 90th centiles) and a correlation of 0.57
between neighbouring targets of a gene, net of the gene offsets (0.64
simulated; 0.57 over the 100 runs). The PoN has 16 members (13 to 18 over
the 100 runs).

`--fasta` is given a genome of N in which each target holds random bases
with its GC, at its coordinates, so that ifCNV 2 corrects GC as it would on
hg38. `--noise-scale 0.5` halves σ_t and τ_g; the noise factors and the GC
curves stay as they are.

### 3.3 Events

Thirteen events, each in its own sample of each run, so that 11 samples carry
none. Germline changes are in every cell, somatic ones in the tumour cells
only. The exons of BRCA2 and LDLR are drawn at each run.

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
| Chromosome 7 gain | somatic | 3 | 66 (EGFR, MET, BRAF) |
| 3p loss | somatic | 1 | 14 (CTNNB1) |
| ERBB2 amplification, subclonal | somatic | 8, in half of the tumour cells | 27 |
| PTEN heterozygous deletion | somatic | 1 | 9 |

- 9p21: CDKN2A can be deleted without MTAP, and MTAP is often co-deleted.
  In Ewing sarcomas, CDKN2A was deleted on both copies in 4 of 42 tumours,
  with MTAP in 3 [7]. MTAP is lost on both copies in about 15 % of cancers,
  and with CDKN2A in 98 % of the MTAP-lost non-small-cell lung cancers [8].
- EGFRvIII deletes exons 2 to 7 and is frequent in tumours with an EGFR
  amplification [9].
- Changes of whole chromosomes or arms are found in most cancers, and the
  loss of 3p in squamous cancers [10]. CTNNB1 is the only gene of the panel
  on 3p; for the panel, a change of EGFR, MET and BRAF is a change of the
  whole of chromosome 7.

In a sample of purity *p*, a somatic change to *C* copies gives the level
log2(1 + p(C − 2)/2), with C = 5 on average for ERBB2. Germline changes are
at −1 and +0.58 whatever the purity.

| Change | p = 0.20 | p = 0.45 | p = 0.70 |
|---|---|---|---|
| Homozygous deletion | −0.32 | −0.86 | −1.74 |
| EGFR, 10 copies | 0.85 | 1.49 | 1.93 |
| MET, 6 copies | 0.49 | 0.93 | 1.26 |
| ERBB2, subclonal | 0.38 | 0.74 | 1.04 |
| Loss of one copy | −0.15 | −0.37 | −0.62 |
| Gain of one copy | 0.14 | 0.29 | 0.43 |

### 3.4 Purity

The 24 purities of a run are evenly spaced from 0.20 to 0.70 and shuffled.

| Condition | `--purity` |
|---|---|
| No purity | not given: ifCNV 2 takes a purity of 1 |
| Pathologist | purity + N(0, 0.30²), rounded to 10 %, kept within 10-90 % |
| Exact | the simulated purity (a ceiling, not a use case) |

Nine pathologists estimated the tumour cell percentage of 47 lung tumours in
classes of 0-5 %, 6-10 %, 11-20 % and so on: the mean absolute deviation
from the count was 2.0 classes, and 33 % of the estimates were off by at
least 3 classes [11]. An SD of 0.30 gives the same on these purities: 2.0
classes and 33 % (0.25 gives 1.8 and 26 %).

### 3.5 Callers

ifCNV 2, for each run and each purity condition:

```text
ifcnv call -c counts.tsv -b targets.bed -o OUT --fasta panel_gc.fa.gz \
    --exon-field 1 --profile somatic --seed SEED [--purity purity.tsv] \
    --no-vcf --no-report --no-lod -q
```

All the other settings are the defaults: α = 0.05 per sample, shared by
Bonferroni between the breakpoints, the levels of the segments and the
single targets (D§10); the classes of the purity-corrected level at −1.1,
−0.25, 0.2 and 0.7 (CNVkit's thresholds [2], D§10); `noisy` above an
estimated noise factor of 2; `recurrent` for calls of the same type in 3
samples or more. One thread per process (`OMP_NUM_THREADS=1`).

ifCNV 0.2 is imported from its source, with its plotting modules (plotly,
pybedtools), which its detection does not use, replaced by empty modules,
and `np.in1d`, removed from recent NumPy, mapped to `np.isin`. It runs with
the defaults of its command line: contamination `auto` for samples, 0.05
for targets, score threshold 10, mode `fast`. It reports genes: its call
covers every target of the gene, and a ratio above 1 is a gain.

### 3.6 Scoring

- A true change is a run of consecutive targets changed in one direction.
  EGFR with EGFRvIII is one change of 28 gained targets.
- A change is found when `PASS` calls of its direction, in its sample, cover
  at least half of its targets. A `PASS` call has no flag that becomes a VCF
  filter (`noisy`, `hypervariable`, `recurrent`, `baseline`, `unstable`,
  `uncentred`). Its class and copy number are those of the call that covers
  most of it.
- *Isolated*: the segmentation has a segment with exactly the bounds of the
  change.
- A `PASS` call that covers no true change of its direction is a false call.
- *Noisy samples*: the 3 samples of each run simulated with a noise factor
  of 2 or more; *other samples*: the 21 others.
- Purity bins: 0.20-0.37, 0.37-0.54 and 0.54-0.70.

### 3.7 Series

| Series | Noise | GC correction | ifCNV 0.2 | Runs | Time (4 workers) |
|---|---|---|---|---|---|
| Calibrated noise | ×1 | yes | yes | 100 | 4.0 min |
| Half noise | ×0.5 | yes | yes | 100 | 4.1 min |
| No GC correction | ×1 | no | no | 100 | 3.3 min |

Run *r* is simulated from the seed [1, *r*] (NumPy's `default_rng`), and
ifCNV 2 gets `--seed 1+r`; ifCNV 0.2 draws from NumPy's global generator,
seeded with 1000 + *r*. The series without GC correction has the counts of
the calibrated series: it differs only by the absence of `--fasta`. The
half-noise series has the same draws (events, samples, purities, noise
factors), with the noise of targets and genes halved. A median
run takes 2.7-2.8 s with ifCNV 2 (each condition) and 1.1 s with ifCNV 0.2,
on one CPU.

## 4. Results at the calibrated noise

### 4.1 Changes found

Share of the 100 runs in which the change is found. The three purity
conditions find the same changes: purity enters neither the segmentation
nor the tests, only the copy number and the class.

| Event | Targets | no purity | pathologist's purity | exact purity | ifCNV 0.2 | Isolated |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 34 % | 34 % | 34 % | 18 % | 24 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 72 % | 72 % | 72 % | 22 % | 100 % |
| EGFR amplification, 10 copies | 28 | 88 % | 88 % | 88 % | 61 % | 87 % |
| MET amplification, 6 copies | 20 | 60 % | 60 % | 60 % | 33 % | 47 % |
| BRCA2 deletion of 2 exons, germline | 2 | 43 % | 43 % | 43 % | 0 % | 46 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 1 % | 1 % | 1 % | 0 % | 1 % |
| LDLR gain of 1 exon, germline | 1 | 9 % | 9 % | 9 % | 0 % | 5 % |
| LDLR gain of 1 exon, somatic | 1 | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 28 | 87 % | 87 % | 87 % | 47 % | see below |
| Chromosome 7 gain | 66 | 34 % | 34 % | 34 % | 0 % | 100 % |
| 3p loss (CTNNB1) | 14 | 8 % | 8 % | 8 % | 2 % | 3 % |
| ERBB2 amplification, subclonal | 27 | 38 % | 38 % | 38 % | 14 % | 19 % |
| PTEN heterozygous deletion | 9 | 4 % | 4 % | 4 % | 3 % | 5 % |

EGFR with EGFRvIII has no isolated segment of its own by construction; its
bounds are in section 4.6.

### 4.2 Samples with and without raised noise

Counts over runs (exact purity). *Filtered*: found only by calls with a flag
that becomes a VCF filter. *Carrier in the PoN*: share of the runs in which
the sample that carries the event is a member of the PoN.

| Event | other: n | other: found | other: filtered | other: missed | noisy: n | noisy: found | noisy: filtered | noisy: missed | carrier in the PoN |
|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 91 | 33 | 0 | 58 | 9 | 1 | 1 | 7 | 72 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 86 | 71 | 0 | 15 | 14 | 1 | 5 | 8 | 29 % |
| EGFR amplification, 10 copies | 87 | 86 | 1 | 0 | 13 | 2 | 7 | 4 | 0 % |
| MET amplification, 6 copies | 87 | 60 | 1 | 26 | 13 | 0 | 2 | 11 | 13 % |
| BRCA2 deletion of 2 exons, germline | 85 | 43 | 0 | 42 | 15 | 0 | 0 | 15 | 81 % |
| BRCA2 deletion of 2 exons, somatic | 90 | 1 | 0 | 89 | 10 | 0 | 0 | 10 | 85 % |
| LDLR gain of 1 exon, germline | 87 | 9 | 0 | 78 | 13 | 0 | 0 | 13 | 85 % |
| LDLR gain of 1 exon, somatic | 94 | 0 | 0 | 94 | 6 | 0 | 0 | 6 | 91 % |
| EGFR amplification with EGFRvIII | 89 | 87 | 1 | 1 | 11 | 0 | 9 | 2 | 1 % |
| Chromosome 7 gain | 88 | 34 | 1 | 53 | 12 | 0 | 3 | 9 | 63 % |
| 3p loss (CTNNB1) | 82 | 7 | 0 | 75 | 18 | 1 | 0 | 17 | 73 % |
| ERBB2 amplification, subclonal | 80 | 38 | 0 | 42 | 20 | 0 | 7 | 13 | 20 % |
| PTEN heterozygous deletion | 90 | 4 | 0 | 86 | 10 | 0 | 0 | 10 | 82 % |

- In the 3 noisy samples of a run, the events are flagged `noisy` or missed:
  of the 13 EGFR amplifications that fell in one, 2 were found, 7 filtered
  and 4 missed.
- The carriers of large changes (EGFR, MET, ERBB2, the deletion of MTAP,
  CDKN2A and CDKN2B) are seldom in the PoN: the Isolation Forest sets them
  apart (D§7). The carriers of small changes are in the PoN about as often
  as the other samples without raised noise (77 %); the noisy samples almost
  never are (0.3 %). The PoN holds 13 to 18 of the 24 samples.

### 4.3 Detection by purity, samples without raised noise

Share found by `PASS` calls (number of samples in brackets), exact purity;
the three conditions give the same table.

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 4 % (25) | 20 % (35) | 81 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 48 % (27) | 97 % (30) | 100 % (29) |
| EGFR amplification, 10 copies | 97 % (33) | 100 % (22) | 100 % (32) |
| MET amplification, 6 copies | 29 % (28) | 80 % (30) | 97 % (29) |
| BRCA2 deletion of 2 exons, germline | 56 % (32) | 50 % (24) | 45 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 0 % (35) | 3 % (34) |
| LDLR gain of 1 exon, germline | 12 % (34) | 7 % (28) | 12 % (25) |
| LDLR gain of 1 exon, somatic | 0 % (31) | 0 % (28) | 0 % (35) |
| EGFR amplification with EGFRvIII | 97 % (32) | 97 % (33) | 100 % (24) |
| Chromosome 7 gain | 11 % (38) | 33 % (21) | 79 % (29) |
| 3p loss (CTNNB1) | 3 % (29) | 0 % (25) | 21 % (28) |
| ERBB2 amplification, subclonal | 12 % (26) | 35 % (23) | 87 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 7 % (28) | 7 % (27) |

### 4.4 Classes and copy numbers

Share of the changes found whose class is that of their true copy number in
the tumour cells (germline changes: loss for one copy, gain for three);
number found in brackets.

| Event | True class | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 71 % (34) | 91 % (34) | 97 % (34) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 38 % (72) | 88 % (72) | 100 % (72) |
| EGFR amplification, 10 copies | amplification | 100 % (88) | 100 % (88) | 100 % (88) |
| MET amplification, 6 copies | amplification | 92 % (60) | 98 % (60) | 98 % (60) |
| BRCA2 deletion of 2 exons, germline | loss | 67 % (43) | 7 % (43) | 0 % (43) |
| BRCA2 deletion of 2 exons, somatic | loss | 100 % (1) | 0 % (1) | 0 % (1) |
| LDLR gain of 1 exon, germline | gain | 22 % (9) | 0 % (9) | 0 % (9) |
| LDLR gain of 1 exon, somatic | gain | – | – | – |
| EGFR amplification with EGFRvIII | amplification | 99 % (87) | 100 % (87) | 100 % (87) |
| Chromosome 7 gain | gain | 100 % (34) | 56 % (34) | 79 % (34) |
| 3p loss (CTNNB1) | loss | 100 % (8) | 50 % (8) | 62 % (8) |
| ERBB2 amplification, subclonal | amplification | 63 % (38) | 89 % (38) | 84 % (38) |
| PTEN heterozygous deletion | loss | 100 % (4) | 50 % (4) | 25 % (4) |

Median absolute error of the copy number of the call that covers most of the
change, against that of the tumour cells (of all cells for germline
changes):

| Event | True copy number | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.78 | 0.06 | 0.00 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 0.99 | 0.14 | 0.01 |
| EGFR amplification, 10 copies | 10 | 4.46 | 3.40 | 0.80 |
| MET amplification, 6 copies | 6 | 1.98 | 1.43 | 0.50 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.09 | 1.00 | 1.00 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.05 | 0.19 | 0.61 |
| LDLR gain of 1 exon, germline | 3 | 0.67 | 2.20 | 2.73 |
| LDLR gain of 1 exon, somatic | 3 | – | – | – |
| EGFR amplification with EGFRvIII | 10 | 5.10 | 3.93 | 1.62 |
| Chromosome 7 gain | 3 | 0.44 | 0.38 | 0.14 |
| 3p loss (CTNNB1) | 1 | 0.49 | 0.32 | 0.21 |
| ERBB2 amplification, subclonal | 5 | 1.48 | 1.07 | 0.62 |
| PTEN heterozygous deletion | 1 | 0.23 | 0.29 | 0.43 |

- Without purity, the copy number is that of the mixture: EGFR at 10 copies
  is reported at a median of 5.5 copies, and 38 % of the deletions of MTAP,
  CDKN2A and CDKN2B are classed `deep_deletion` (71 % of those of CDKN2A
  alone).
- With the pathologist's purity, the copies above 2 of a change are
  multiplied by p/p̂, the ratio of the true purity to its estimate: the copy
  number of a somatic change is 2 + p(C − 2)/p̂ (median error 3.40 for EGFR).
- The class of a change of one copy at low purity is the least reliable: a
  gain of chromosome 7 at a purity of 0.30 estimated at 0.10 becomes an
  amplification. With the pathologist's purity, 56 % of the gains of
  chromosome 7 and 50 % of the losses of 3p found get their class.

### 4.5 Germline changes in the somatic profile

Classes given to the germline changes found:

| Event | Condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 43 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 14 | 0 | 29 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 40 | 0 | 3 |
| LDLR gain of 1 exon, germline | exact | 9 | 0 | 0 | 0 |
| LDLR gain of 1 exon, germline | no purity | 7 | 0 | 2 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 9 | 0 | 0 | 0 |

The somatic profile corrects every level for purity, as if every change were
in the tumour cells only. A germline deletion of one copy (level −1) then
becomes 0 copies at purities of 0.20 and 0.45, and 0.57 at 0.70; a germline
gain of one copy (+0.58) becomes 7.0, 4.2 and 3.4 copies. With the
thresholds of the classes, the deletion is classed `deep_deletion` at any
purity below 0.94, and the gain `amplification` below 0.80. For deletions,
the trap leaves a trace: log2(1 − p) is the lowest level a deletion of the
tumour cells can give, and a level below it makes the corrected copy number
negative, which ifCNV 2 sets to 0. Below a purity of 0.5, a germline
deletion of one copy always does so. Gains have no such bound.

### 4.6 Bounds and the segmentation

Share of the changes found (pathologist's purity) whose main call has their
exact bounds:

| Event | Exact bounds |
|---|---|
| CDKN2A homozygous deletion | 71 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 100 % |
| EGFR amplification, 10 copies | 94 % |
| MET amplification, 6 copies | 77 % |
| BRCA2 deletion of 2 exons, germline | 93 % |
| BRCA2 deletion of 2 exons, somatic | 100 % |
| LDLR gain of 1 exon, germline | 100 % |
| LDLR gain of 1 exon, somatic | – |
| EGFR amplification with EGFRvIII | 70 % |
| Chromosome 7 gain | 100 % |
| 3p loss (CTNNB1) | 25 % |
| ERBB2 amplification, subclonal | 50 % |
| PTEN heterozygous deletion | 75 % |

EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the
segmentation cuts EGFR after exon 7 in 61 % of the runs, and also before
exon 2 in 11 %. The single target of exon 1 is hard to cut out.

**CDKN2A.** Above a purity of 0.54, in samples without raised noise, 31
samples carry the deletion of CDKN2A alone, and it is missed in 6. In these
6, the segmentation kept the targets of chromosome 9 in one segment (or
two, CDKN2B apart), not significant, although the targets of CDKN2A were
at −0.47 to −2.14 and the level of the gene in `genes.tsv` had a *t* of
−3.3 to −6.2:

| Run | Sample | Purity | CDKN2A targets (log2) | Gene t | Segments of chromosome 9 |
|---|---|---|---|---|---|
| 16 | S23 | 0.57 | -1.07 -0.56 -0.47 -0.64 | -3.25 | MTAP_E1-CDKN2B_E1 (14): -0.23, t -1.8 |
| 28 | S05 | 0.68 | -1.23 -0.62 -0.92 -1.13 | -4.90 | MTAP_E1-CDKN2A_E1b (12): -0.40, t -3.5; CDKN2B_E2-CDKN2B_E1 (2): +0.60, t +2.8 |
| 46 | S07 | 0.57 | -1.28 -1.04 -1.10 -2.14 | -4.45 | MTAP_E1-CDKN2B_E1 (14): -0.32, t -2.7 |
| 53 | S06 | 0.55 | -0.89 -1.03 -1.14 -1.15 | -5.30 | MTAP_E1-CDKN2B_E1 (14): -0.13, t -1.2 |
| 69 | S17 | 0.55 | -0.94 -1.11 -1.24 -1.42 | -5.20 | MTAP_E1-CDKN2B_E1 (14): -0.17, t -1.6 |
| 97 | S06 | 0.59 | -1.41 -1.80 -1.13 -1.20 | -6.17 | MTAP_E1-CDKN2B_E1 (14): -0.30, t -3.2 |

**MET.** The segment that covers the most targets of MET goes beyond MET in
47 runs of 100: it reaches EGFR and BRAF in 40, and covers every target of
chromosome 7 in 38. MET is then found in 17 % of these runs, against 98 % of
the 53 others. The merge happens mostly at low purity:

| Purity | Runs | Segment beyond MET | MET found |
|---|---|---|---|
| 0.20-0.37 | 32 | 88 % | 25 % |
| 0.37-0.54 | 34 | 38 % | 71 % |
| 0.54-0.70 | 34 | 18 % | 82 % |

**BRCA2.** The two exons of BRCA2 get a segment of their own in 46 % of the
runs (germline) and 1 % (somatic).

### 4.7 Filters

Changes found by calls of any filter but not by `PASS` calls, with the flags
of the calls over them (exact purity):

| Event | Flags | Changes |
|---|---|---|
| CDKN2A homozygous deletion | noisy | 1 |
| Chromosome 7 gain | noisy | 3 |
| Chromosome 7 gain | recurrent | 1 |
| EGFR amplification with EGFRvIII | noisy | 7 |
| EGFR amplification with EGFRvIII | noisy,recurrent | 2 |
| EGFR amplification with EGFRvIII | recurrent | 1 |
| EGFR amplification, 10 copies | noisy | 6 |
| EGFR amplification, 10 copies | noisy,recurrent | 1 |
| EGFR amplification, 10 copies | recurrent | 1 |
| ERBB2 amplification, subclonal | noisy | 7 |
| MET amplification, 6 copies | noisy | 1 |
| MET amplification, 6 copies | noisy,recurrent | 1 |
| MET amplification, 6 copies | recurrent | 1 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | noisy | 5 |

- `noisy` removes the calls of samples whose estimated noise factor is above
  2: the 3 samples simulated with a factor of 2 to 3 hold about one event in
  eight.
- `recurrent` (calls of the same type in 3 samples or more, with a
  reciprocal overlap of at least 50 %, D§10) removed, alone, 1 of the 100
  EGFR amplifications and 1 of the 100 EGFR amplifications with EGFRvIII.
  The other calls behind the flags were gains over EGFR in other samples:
  the other EGFR event of the run, and the MET amplification or the gain of
  chromosome 7 when their segment covered EGFR (at half noise, also a false
  call). The EGFR events whose calls carry a `recurrent` flag, with the gain
  calls over EGFR in the other samples of their run:

| Run | Event | Found (PASS) | Gain calls over EGFR in the other samples |
|---|---|---|---|
| 28 | EGFR amplification, 10 copies | False | S09: EGFR,MET,BRAF (53 targets, noisy,recurrent; event: MET amplification, 6 copies); S20: EGFR,MET,BRAF (66 targets, noisy; event: Chromosome 7 gain); S24: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 28 | EGFR amplification with EGFRvIII | False | S09: EGFR,MET,BRAF (53 targets, noisy,recurrent; event: MET amplification, 6 copies); S13: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S20: EGFR,MET,BRAF (66 targets, noisy; event: Chromosome 7 gain) |
| 31 | EGFR amplification with EGFRvIII | False | S10: EGFR,MET,BRAF (66 targets, recurrent; event: MET amplification, 6 copies); S13: EGFR,MET,BRAF (66 targets, recurrent; event: Chromosome 7 gain); S23: EGFR (28 targets, no flag; event: EGFR amplification, 10 copies) |
| 77 | EGFR amplification, 10 copies | False | S02: EGFR (28 targets, no flag; event: EGFR amplification with EGFRvIII); S15: EGFR,MET,BRAF (66 targets, pon_member; event: Chromosome 7 gain) |
| 87 | EGFR amplification with EGFRvIII | False | S04: EGFR (28 targets, no flag; event: EGFR amplification, 10 copies); S16: EGFR,MET,BRAF (66 targets, pon_member; event: Chromosome 7 gain) |

The filter was meant for artefacts repeated across samples, such as an
allele dropout under a primer (D§10). In the somatic profile, it also
removes the recurrent changes of a tumour type: in a run of glioblastomas,
where EGFR is amplified in about 30 % of tumours [12], about 7 samples of 24
would carry it, and their calls would be flagged `recurrent`.

### 4.8 False calls

False `PASS` calls per sample (all 24 samples of each run; PoN membership is
that of ifCNV 2's run, also for ifCNV 0.2):

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.059 | 6 % | 0.061 | 0.040 | 0.065 | 0.045 |
| pathologist's purity | 0.059 | 6 % | 0.061 | 0.040 | 0.065 | 0.045 |
| exact purity | 0.059 | 6 % | 0.061 | 0.040 | 0.065 | 0.045 |
| ifCNV 0.2 | 0.019 | 2 % | 0.012 | 0.063 | 0.014 | 0.029 |

- 5.7 % of the samples get at least one false `PASS` call, for α = 0.05;
  5.9 % of the samples without raised noise (standard error of a share of
  5 % over 2,100 samples: 0.5 %).
- PoN members, tested against estimates that leave them out (D§8, D§9),
  get 0.065 false calls each, the other samples 0.045.

Source and size of the false calls:

| Condition | False PASS calls | Single targets | Segments | Targets of the segments (median, max) | deep_deletion or amplification |
|---|---|---|---|---|---|
| no purity | 141 | 33 | 108 | 5, 59 | 34 % |
| pathologist | 141 | 33 | 108 | 5, 59 | 79 % |
| exact | 141 | 33 | 108 | 5, 59 | 89 % |

The 108 false segments hold 1 to 59 targets (quartiles 2, 5 and 14; 24
segments of one target); with the 33 single targets, the median false call
holds 3 targets.

Classes of the false calls:

| Condition | deep_deletion | loss | gain | amplification |
|---|---|---|---|---|
| no purity | 17 | 70 | 23 | 31 |
| pathologist | 66 | 21 | 8 | 46 |
| exact | 73 | 14 | 2 | 52 |

False calls with the exact purity:

| Class | False calls | Median absolute log2 | Median purity |
|---|---|---|---|
| deep_deletion | 73 | 0.85 | 0.42 |
| loss | 14 | 0.42 | 0.62 |
| gain | 2 | 0.31 | 0.56 |
| amplification | 52 | 0.76 | 0.47 |

Corrected for purity, a chance deviation is divided by the purity: with the
exact purity, 89 % of the false calls are classed `deep_deletion` or
`amplification`, against 34 % without purity.

False calls per sample (exact purity) by simulated noise factor, by
estimated noise factor and by PoN membership:

| Simulated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.032 | 308 |
| 0.9-1.1 | 0.067 | 1443 |
| 1.1-2 | 0.063 | 349 |
| ≥ 2 | 0.040 | 300 |

| Estimated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.069 | 304 |
| 0.9-1.1 | 0.066 | 1370 |
| 1.1-1.5 | 0.040 | 424 |
| 1.5-2 | 0.343 | 35 |
| > 2 | 0.000 | 267 |

| PoN membership | False calls per sample | Samples |
|---|---|---|
| member | 0.065 | 1629 |
| outside | 0.045 | 771 |

The 300 noisy samples get 12 false calls, all in the 33 of them whose
estimated factor stayed at 2 or less (0.36 per sample): their tests assume a
noise too low by the ratio of the true factor to its estimate, up to 1.26
here, and they are not flagged `noisy`.

`PASS` calls classed `deep_deletion` or `amplification` (exact purity), and
the share of the `deep_deletion` calls whose 95 % interval of copy number
ends below 1 copy:

| Class | PASS calls | False | upper bound < 1 copy, false | upper bound < 1 copy, true |
|---|---|---|---|---|
| deep_deletion | 229 | 73 | 73 % | 90 % |
| amplification | 342 | 52 |  |  |

The intervals of copy number do not set the false `deep_deletion` calls
apart. The share of false calls among the calls of a class depends on how
often such changes occur: here, 2 homozygous deletions and 4 amplifications
in 24 samples.

### 4.9 Where the large false segments come from

The 25 false `PASS` segments of 15 targets or more (exact purity) cover one
or more whole genes, often all the targets of a chromosome of the panel, at
levels of 0.27 to 0.81 in absolute value. Their runs were simulated again
from their seeds (the counts are identical to those stored), to compare
their level with the hidden parts of the simulation: the mean over the
segment of the simulated gene offsets and correlated noise, times the noise
factor, and the mean of the simulated GC bias of the sample, minus its
median over the panel.

- Correlation of the level with the offsets and noise: 0.98; with the GC
  bias: 0.17.
- The noise is correlated along genes (0.64 between neighbours), so its mean
  over a gene varies more than that of independent targets would.
- 6 of the 25 are in samples simulated with a noise factor above 2 whose
  estimated factor stayed below 2.

| Run | Sample | Targets | Genes | Chromosomes | Level | Offsets and noise | GC bias | k simulated | k estimated |
|---|---|---|---|---|---|---|---|---|---|
| 1 | S13 | 17 | EGFR | chr7 | -0.43 | -0.31 | -0.03 | 1.01 | 0.89 |
| 4 | S05 | 37 | ALK,IDH1 | chr2 (whole) | +0.30 | +0.27 | +0.00 | 1.04 | 1.00 |
| 26 | S21 | 22 | BRCA1 | chr17 | +0.81 | +0.66 | +0.00 | 2.10 | 1.99 |
| 31 | S23 | 26 | PTEN,FGFR2 | chr10 (whole) | +0.45 | +0.43 | -0.00 | 1.14 | 1.20 |
| 33 | S01 | 34 | CTNNB1,PIK3CA | chr3 (whole) | -0.59 | -0.65 | +0.00 | 2.48 | 1.97 |
| 39 | S08 | 34 | CTNNB1,PIK3CA | chr3 (whole) | +0.61 | +0.45 | +0.00 | 2.24 | 1.88 |
| 44 | S05 | 20 | BRCA1 | chr17 | -0.49 | -0.51 | +0.01 | 0.98 | 0.99 |
| 44 | S06 | 26 | PTEN,FGFR2 | chr10 (whole) | -0.46 | -0.53 | -0.01 | 1.00 | 1.04 |
| 45 | S06 | 17 | EGFR | chr7 | -0.51 | -0.50 | -0.03 | 1.10 | 1.08 |
| 45 | S07 | 27 | STK11,LDLR | chr19 (whole) | -0.38 | -0.29 | -0.13 | 0.98 | 1.11 |
| 51 | S12 | 33 | ALK,IDH1 | chr2 | +0.37 | +0.28 | +0.01 | 1.14 | 1.12 |
| 53 | S02 | 15 | LDLR | chr19 | -0.39 | -0.38 | +0.01 | 0.99 | 0.94 |
| 58 | S08 | 37 | ALK,IDH1 | chr2 (whole) | -0.31 | -0.30 | -0.01 | 0.91 | 1.04 |
| 65 | S04 | 37 | ALK,IDH1 | chr2 (whole) | -0.28 | -0.23 | +0.00 | 0.94 | 1.00 |
| 66 | S21 | 26 | PTEN,FGFR2 | chr10 (whole) | -0.51 | -0.64 | -0.01 | 2.03 | 1.92 |
| 68 | S12 | 20 | FGFR1,MYC | chr8 (whole) | -0.78 | -0.72 | +0.01 | 2.03 | 1.77 |
| 69 | S20 | 26 | PTEN,FGFR2 | chr10 (whole) | +0.39 | +0.37 | +0.00 | 0.82 | 0.87 |
| 72 | S11 | 59 | TP53,ERBB2,BRCA1 | chr17 (whole) | -0.27 | -0.18 | -0.03 | 1.06 | 1.00 |
| 72 | S23 | 37 | MET,BRAF | chr7 | -0.59 | -0.57 | +0.01 | 2.17 | 1.86 |
| 75 | S01 | 23 | TP53,ERBB2 | chr17 | -0.47 | -0.45 | +0.01 | 0.97 | 1.00 |
| 76 | S05 | 26 | PTEN,FGFR2 | chr10 (whole) | +0.33 | +0.28 | +0.00 | 1.10 | 1.02 |
| 83 | S18 | 37 | ALK,IDH1 | chr2 (whole) | +0.34 | +0.14 | -0.01 | 1.02 | 1.02 |
| 92 | S10 | 26 | PTEN,FGFR2 | chr10 (whole) | -0.36 | -0.45 | +0.00 | 1.12 | 1.08 |
| 98 | S03 | 25 | PDGFRA,KIT | chr4 | -0.36 | -0.22 | -0.01 | 0.90 | 0.83 |
| 99 | S19 | 26 | PTEN,FGFR2 | chr10 (whole) | +0.46 | +0.43 | -0.01 | 1.28 | 1.26 |

## 5. Results at half noise

`--noise-scale 0.5` halves the noise of the targets and the offsets of the
genes; the noise factors and the GC curves are unchanged.

| Event | Targets | no purity | pathologist's purity | exact purity | ifCNV 0.2 | Isolated |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 77 % | 77 % | 77 % | 37 % | 67 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 85 % | 85 % | 85 % | 43 % | 100 % |
| EGFR amplification, 10 copies | 28 | 86 % | 86 % | 86 % | 82 % | 99 % |
| MET amplification, 6 copies | 20 | 88 % | 88 % | 88 % | 53 % | 91 % |
| BRCA2 deletion of 2 exons, germline | 2 | 85 % | 85 % | 85 % | 0 % | 86 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 20 % | 20 % | 20 % | 0 % | 24 % |
| LDLR gain of 1 exon, germline | 1 | 71 % | 71 % | 71 % | 0 % | 64 % |
| LDLR gain of 1 exon, somatic | 1 | 7 % | 7 % | 7 % | 0 % | 5 % |
| EGFR amplification with EGFRvIII | 28 | 89 % | 88 % | 88 % | 78 % | see below |
| Chromosome 7 gain | 66 | 61 % | 75 % | 76 % | 0 % | 100 % |
| 3p loss (CTNNB1) | 14 | 42 % | 45 % | 45 % | 5 % | 38 % |
| ERBB2 amplification, subclonal | 27 | 73 % | 77 % | 77 % | 39 % | 68 % |
| PTEN heterozygous deletion | 9 | 28 % | 31 % | 31 % | 6 % | 30 % |

Samples with and without raised noise (exact purity):

| Event | other: n | other: found | other: filtered | other: missed | noisy: n | noisy: found | noisy: filtered | noisy: missed | carrier in the PoN |
|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 91 | 76 | 0 | 15 | 9 | 1 | 2 | 6 | 51 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 86 | 84 | 0 | 2 | 14 | 1 | 13 | 0 | 17 % |
| EGFR amplification, 10 copies | 87 | 85 | 2 | 0 | 13 | 1 | 12 | 0 | 0 % |
| MET amplification, 6 copies | 87 | 87 | 0 | 0 | 13 | 1 | 10 | 2 | 2 % |
| BRCA2 deletion of 2 exons, germline | 85 | 85 | 0 | 0 | 15 | 0 | 3 | 12 | 76 % |
| BRCA2 deletion of 2 exons, somatic | 90 | 20 | 0 | 70 | 10 | 0 | 1 | 9 | 87 % |
| LDLR gain of 1 exon, germline | 87 | 71 | 0 | 16 | 13 | 0 | 1 | 12 | 85 % |
| LDLR gain of 1 exon, somatic | 94 | 7 | 0 | 87 | 6 | 0 | 0 | 6 | 91 % |
| EGFR amplification with EGFRvIII | 89 | 87 | 2 | 0 | 11 | 1 | 10 | 0 | 0 % |
| Chromosome 7 gain | 88 | 74 | 0 | 14 | 12 | 2 | 6 | 4 | 38 % |
| 3p loss (CTNNB1) | 82 | 43 | 0 | 39 | 18 | 2 | 4 | 12 | 60 % |
| ERBB2 amplification, subclonal | 80 | 76 | 0 | 4 | 20 | 1 | 16 | 3 | 7 % |
| PTEN heterozygous deletion | 90 | 31 | 0 | 59 | 10 | 0 | 0 | 10 | 83 % |

Detection by purity, samples without raised noise, exact purity:

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 44 % (25) | 97 % (35) | 100 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 93 % (27) | 100 % (30) | 100 % (29) |
| EGFR amplification, 10 copies | 97 % (33) | 100 % (22) | 97 % (32) |
| MET amplification, 6 copies | 100 % (28) | 100 % (30) | 100 % (29) |
| BRCA2 deletion of 2 exons, germline | 100 % (32) | 100 % (24) | 100 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 11 % (35) | 47 % (34) |
| LDLR gain of 1 exon, germline | 85 % (34) | 82 % (28) | 76 % (25) |
| LDLR gain of 1 exon, somatic | 3 % (31) | 7 % (28) | 11 % (35) |
| EGFR amplification with EGFRvIII | 97 % (32) | 97 % (33) | 100 % (24) |
| Chromosome 7 gain | 63 % (38) | 100 % (21) | 100 % (29) |
| 3p loss (CTNNB1) | 17 % (29) | 40 % (25) | 100 % (28) |
| ERBB2 amplification, subclonal | 85 % (26) | 100 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 43 % (28) | 70 % (27) |

- The three conditions now differ. Changes of one copy at low purity can be
  significant with levels between −0.25 and 0.20, the neutral band of the
  classes, and neutral calls are dropped. Without purity, a gain of
  chromosome 7 is found in 29 % of the runs below a purity of 0.37, and in
  58 % with the exact purity (all samples).
- CDKN2A alone gets a segment with its bounds in 67 % of the runs, and is
  missed in none of the 31 samples of purity above 0.54 without raised
  noise. The segment of MET goes beyond MET in 4 runs.
- EGFRvIII: the segmentation cuts EGFR after exon 7 in 94 % of the runs, and
  also before exon 2 in 62 %.

Class of the changes found:

| Event | True class | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 43 % (77) | 94 % (77) | 100 % (77) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 32 % (85) | 92 % (85) | 100 % (85) |
| EGFR amplification, 10 copies | amplification | 100 % (86) | 100 % (86) | 100 % (86) |
| MET amplification, 6 copies | amplification | 77 % (88) | 98 % (88) | 100 % (88) |
| BRCA2 deletion of 2 exons, germline | loss | 76 % (85) | 7 % (85) | 0 % (85) |
| BRCA2 deletion of 2 exons, somatic | loss | 100 % (20) | 50 % (20) | 40 % (20) |
| LDLR gain of 1 exon, germline | gain | 76 % (71) | 11 % (71) | 3 % (71) |
| LDLR gain of 1 exon, somatic | gain | 86 % (7) | 43 % (7) | 43 % (7) |
| EGFR amplification with EGFRvIII | amplification | 100 % (89) | 100 % (88) | 100 % (88) |
| Chromosome 7 gain | gain | 100 % (61) | 61 % (75) | 95 % (76) |
| 3p loss (CTNNB1) | loss | 100 % (42) | 47 % (45) | 67 % (45) |
| ERBB2 amplification, subclonal | amplification | 45 % (73) | 91 % (77) | 95 % (77) |
| PTEN heterozygous deletion | loss | 100 % (28) | 55 % (31) | 58 % (31) |

Classes given to germline changes:

| Event | Condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 85 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 20 | 0 | 65 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 79 | 0 | 6 |
| LDLR gain of 1 exon, germline | exact | 69 | 0 | 2 | 0 |
| LDLR gain of 1 exon, germline | no purity | 17 | 0 | 54 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 63 | 0 | 8 | 0 |

False calls per sample:

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.048 | 5 % | 0.046 | 0.060 | 0.052 | 0.041 |
| pathologist's purity | 0.055 | 5 % | 0.054 | 0.060 | 0.060 | 0.046 |
| exact purity | 0.056 | 5 % | 0.056 | 0.060 | 0.062 | 0.046 |
| ifCNV 0.2 | 0.007 | 1 % | 0.002 | 0.040 | 0.003 | 0.014 |

| Condition | False PASS calls | Single targets | Segments | Targets of the segments (median, max) | deep_deletion or amplification |
|---|---|---|---|---|---|
| no purity | 115 | 35 | 80 | 4, 39 | 9 % |
| pathologist | 132 | 35 | 97 | 5, 66 | 61 % |
| exact | 135 | 35 | 100 | 5, 66 | 64 % |

- 5.4 % of the samples get at least one false `PASS` call with the exact
  purity, 4.5 % without purity.
- The 300 noisy samples get 18 false calls, all in the 44 of them whose
  estimated factor stayed at 2 or less.
- The 30 false segments of 15 targets or more are at levels of 0.13 to
  0.45 in absolute value; their level correlates at 0.98 with the simulated
  offsets and noise and at −0.03 with the GC bias; 9 are in noisy samples
  whose estimated factor stayed at 2 or less.

The other tables of the half-noise series are in
`benchmarks/results/tumour_panel/17a67be/half_noise.md` and
`half_noise_analysis.md`.

## 6. GC correction

The calibrated series was run again without `--fasta`, hence without GC
correction, on the same counts.

| Event | Found, with | Found, without | Expected shift | Kept, with | Kept, without | Removed in the carrier | Removed in the others |
|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 34 % | 27 % | -0.97 | 95 % | 97 % | -0.021 | -0.002 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 72 % | 72 % | -0.90 | 98 % | 101 % | -0.027 | -0.000 |
| EGFR amplification, 10 copies | 88 % | 88 % | +1.41 | 94 % | 95 % | +0.014 | +0.003 |
| MET amplification, 6 copies | 60 % | 54 % | +0.93 | 93 % | 96 % | +0.030 | -0.002 |
| BRCA2 deletion of 2 exons, germline | 43 % | 46 % | -1.00 | 96 % | 98 % | -0.020 | -0.003 |
| BRCA2 deletion of 2 exons, somatic | 1 % | 1 % | -0.40 | 100 % | 102 % | -0.010 | -0.003 |
| LDLR gain of 1 exon, germline | 9 % | 8 % | +0.58 | 98 % | 99 % | +0.006 | -0.001 |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | +0.30 | 117 % | 121 % | +0.012 | +0.000 |
| EGFR amplification with EGFRvIII | 87 % | 88 % | – | – | – | +0.014 | +0.003 |
| Chromosome 7 gain | 34 % | 34 % | +0.27 | 82 % | 86 % | +0.012 | +0.001 |
| 3p loss (CTNNB1) | 8 % | 6 % | -0.37 | 95 % | 98 % | -0.012 | +0.004 |
| ERBB2 amplification, subclonal | 38 % | 46 % | +0.75 | 83 % | 95 % | +0.089 | -0.000 |
| PTEN heterozygous deletion | 4 % | 7 % | -0.35 | 87 % | 89 % | -0.009 | -0.001 |

- False `PASS` calls: 0.059 per sample with the correction, 0.056 without.
- In the carrier of the ERBB2 amplification, the correction removes 0.089
  in log2 from the targets of ERBB2, 12 % of the expected shift; in the
  other samples, it removes nothing from them on average. The GC trend of a
  sample is a rolling median of its residuals against the run, ordered by
  GC, over a window of 10 % of the autosomal targets (44 here) (D§6). ERBB2
  holds 18 of the 80 targets with a GC of 0.60 or more, and 27 % (median) of
  the window around each of its targets. A median does not break down below
  half of the window, but it moves: D§6 foresaw that a CNV made of many
  targets of similar GC content could bend the curve. Smaller changes
  (CDKN2A: 4 targets) or changes at a common GC (EGFR, 0.53) lose 1 to 3 %
  of their shift.
- The correction does not explain the low detection of CDKN2A, whose exons
  are rich in GC: it is found in 34 % of the runs with the correction, 27 %
  without.

## 7. Tests of gene levels (diagnostic)

Genes are fixed before the data are seen, so the test of a gene's level is
valid as it stands, unlike that of a segment chosen by the segmentation
[13]. This diagnostic, not part of ifCNV 2, tests the levels of the 30 genes
in `genes.tsv` (two-sided *p* of their *t*) with Bonferroni over the genes
at α/4, as a fourth family, in the samples whose estimated noise factor is 2
or less. It counts the calls of the three other families at α/3, not at the
α/4 they would then get.

Calibrated noise:

| Event | Calls (PASS) | Gene tests | Either |
|---|---|---|---|
| CDKN2A homozygous deletion | 34 % | 54 % | 55 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 72 % | 53 % | 73 % |
| EGFR amplification, 10 copies | 88 % | 88 % | 89 % |
| MET amplification, 6 copies | 60 % | 77 % | 78 % |
| BRCA2 deletion of 2 exons, germline | 43 % | 0 % | 43 % |
| BRCA2 deletion of 2 exons, somatic | 1 % | 0 % | 1 % |
| LDLR gain of 1 exon, germline | 9 % | 0 % | 9 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 87 % | 88 % | 89 % |
| Chromosome 7 gain | 34 % | 2 % | 34 % |
| 3p loss (CTNNB1) | 8 % | 9 % | 10 % |
| ERBB2 amplification, subclonal | 38 % | 56 % | 56 % |
| PTEN heterozygous deletion | 4 % | 6 % | 7 % |

16 false gene calls (no true change over at least half of the gene) in
2,133 samples: 0.008 per sample.

Half noise:

| Event | Calls (PASS) | Gene tests | Either |
|---|---|---|---|
| CDKN2A homozygous deletion | 77 % | 87 % | 87 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 85 % | 77 % | 85 % |
| EGFR amplification, 10 copies | 86 % | 88 % | 88 % |
| MET amplification, 6 copies | 88 % | 88 % | 88 % |
| BRCA2 deletion of 2 exons, germline | 85 % | 1 % | 85 % |
| BRCA2 deletion of 2 exons, somatic | 20 % | 0 % | 20 % |
| LDLR gain of 1 exon, germline | 71 % | 0 % | 71 % |
| LDLR gain of 1 exon, somatic | 7 % | 0 % | 7 % |
| EGFR amplification with EGFRvIII | 88 % | 90 % | 90 % |
| Chromosome 7 gain | 76 % | 41 % | 76 % |
| 3p loss (CTNNB1) | 45 % | 47 % | 51 % |
| ERBB2 amplification, subclonal | 77 % | 79 % | 79 % |
| PTEN heterozygous deletion | 31 % | 33 % | 36 % |

18 false gene calls in 2,144 samples: 0.008 per sample.

The gene tests find the focal changes that the segmentation merges with
their neighbours (CDKN2A, MET, ERBB2), but not the changes of part of a gene
(BRCA2, LDLR). They do worse than the segments for a change over several
genes, which a segment tests at once: the gain of chromosome 7 is found by
the gene tests in 2 % of the runs, by the segments in 34 %.

## 8. Comparison with ifCNV 0.2

Share of the runs in which the change is found (ifCNV 2: exact purity),
overall and by purity bin (0.20-0.37, 0.37-0.54, 0.54-0.70):

| Event | ifCNV 2 | ifCNV 0.2 | ifCNV 2, by purity | ifCNV 0.2, by purity | ifCNV 2, half noise | ifCNV 0.2, half noise |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 34 % | 18 % | 4, 19, 72 % | 0, 16, 33 % | 77 % | 37 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 72 % | 22 % | 41, 86, 88 % | 3, 17, 45 % | 85 % | 43 % |
| EGFR amplification, 10 copies | 88 % | 61 % | 82, 92, 91 % | 32, 72, 86 % | 86 % | 82 % |
| MET amplification, 6 copies | 60 % | 33 % | 25, 71, 82 % | 31, 18, 50 % | 88 % | 53 % |
| BRCA2 deletion of 2 exons, germline | 43 % | 0 % | 50, 40, 38 % | 0, 0, 0 % | 85 % | 0 % |
| BRCA2 deletion of 2 exons, somatic | 1 % | 0 % | 0, 0, 2 % | 0, 0, 0 % | 20 % | 0 % |
| LDLR gain of 1 exon, germline | 9 % | 0 % | 11, 6, 10 % | 0, 0, 0 % | 71 % | 0 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0, 0, 0 % | 0, 0, 0 % | 7 % | 0 % |
| EGFR amplification with EGFRvIII | 87 % | 47 % | 84, 91, 86 % | 32, 51, 61 % | 88 % | 78 % |
| Chromosome 7 gain | 34 % | 0 % | 9, 30, 72 % | 0, 0, 0 % | 76 % | 0 % |
| 3p loss (CTNNB1) | 8 % | 2 % | 3, 0, 20 % | 0, 0, 6 % | 45 % | 5 % |
| ERBB2 amplification, subclonal | 38 % | 14 % | 10, 26, 69 % | 0, 16, 23 % | 77 % | 39 % |
| PTEN heterozygous deletion | 4 % | 3 % | 0, 6, 7 % | 0, 3, 7 % | 31 % | 6 % |
| False `PASS` calls per sample | 0.059 | 0.019 | | | 0.056 | 0.007 |

- ifCNV 2 finds more changes than ifCNV 0.2 for every event but the
  somatic gain of one exon of LDLR, which neither finds at the calibrated
  noise: 1.9 to 3.3 times as many homozygous deletions and subclonal ERBB2
  amplifications, and germline changes of one or two exons that ifCNV
  0.2 does not report (its calls are genes).
- By purity bin, ifCNV 0.2 finds more only of MET below a purity of 0.37
  (31 % against 25 %), where the segment of MET merges with the rest of
  chromosome 7 (section 4.6), and, at half noise, of the EGFR
  amplifications above a purity of 0.54: 34 of 35 without EGFRvIII and 26
  of 28 with it, against 31 and 24 for ifCNV 2, whose misses were flagged
  `noisy` (7) or `recurrent` (1).
- ifCNV 0.2 makes a third as many false calls at the calibrated noise and a
  seventh at half noise, with no control of their rate. It reports genes
  with a ratio, without bounds within the gene, copy numbers or classes.
- ifCNV 0.2 runs in 1.1 s per run, ifCNV 2 in 2.7-2.8 s per condition.

## 9. Interpretation

**Detection follows the shift of the level.** The purity sets the shift of a
somatic change, and the noise sets what can be seen of it. A homozygous
deletion at a purity of 0.20 shifts the level by −0.32, as a loss of one
copy at a purity of 0.40: over 4 targets (CDKN2A), it is found in 4 % of the
samples below a purity of 0.37; over 14 targets (with MTAP and CDKN2B), in
48 %. Changes of one copy are mostly missed at the calibrated noise
(σ_t = 0.237 per target, correlated along genes): the somatic ones of 1 to
14 targets in 92 to 100 % of the runs, the germline ones (−1, +0.58) in 57 %
(two exons of BRCA2) and 91 % (one exon of LDLR); the gain of chromosome 7
(66 targets) is found in 72 % of the runs of purity 0.54-0.70. Halving the
noise brings every change of two targets or more above 80 % at purities of
0.54-0.70, in samples without raised noise, except the somatic losses of
one copy of two exons of BRCA2 (47 %) and of PTEN (70 %).

**Purity changes the class and the copy number, not the calls.** At the
calibrated noise, the three purity conditions find the same changes, and
the pathologist's estimate gives the class of 88-100 % of the homozygous
deletions and amplifications. An error on the purity scales the copies above
2 by p/p̂, which matters for the copy number of amplifications more than for
their class.

**Germline changes read as somatic.** Every change is corrected as if it
were in the tumour cells only: in a panel that also holds germline
predisposition genes (BRCA1, BRCA2 here), a germline deletion of one copy
becomes a `deep_deletion`, a germline gain an `amplification`. A deletion
whose level is below log2(1 − p) cannot come from the tumour cells alone
(D§13), which could be flagged; gains have no such bound.

**False calls are near their target rate, but take the classes that
matter most.** 5.7 % of the samples get a false call, for 5 % aimed at. The
estimated correlation of the noise along genes (0.57) is below the
simulated one (0.64), which would make the variance of the mean of a long
segment too small; whether it explains the excess was not tested.
Corrected for purity, false calls become `deep_deletion` and
`amplification`, and their intervals of copy number do not set them
apart.

**The noise factor near the `noisy` threshold.** A noisy sample whose
factor is under-estimated, but not flagged, makes false calls at six times
the rate of the other samples (0.36 against 0.061 per sample). The
threshold of 2 is a cut on an estimate; flagging the samples whose estimate
is close to it, or tests that account for the uncertainty of the factor,
could remove these calls (not tested).

**The segmentation dilutes focal changes.** The segments of a sample are
tested, not its genes. A focal change that the segmentation does not cut
out is diluted in a longer segment and missed, as CDKN2A in chromosome 9 or
MET in chromosome 7 at low purity, although the level of the gene is
clearly shifted. Tests of the gene levels, fixed before the data are seen,
would find most of them for few false calls (section 7).

**GC.** The correction does little on average, but its rolling median
follows a large change that makes up a good part of a range of GC, as
ERBB2 here. Fitting the trend without the targets of the calls, or of the
genes far from the run, could avoid it (not tested).

## 10. Limits

- The noise model is that of ifCNV 2 itself (Gaussian noise in log2,
  correlated along genes, with gene offsets), with parameters measured on
  one run of ifCNV 0.2 captured by amplicons. Real tumour panels, captured by
  hybridisation and often from FFPE samples, may differ, in the noise of
  FFPE DNA as in the shape of the GC bias.
- The tumour cells are diploid outside the simulated changes (no
  whole-genome doubling, no other aneuploidy), each sample carries at most
  one event, and the purities are uniform between 0.20 and 0.70.
- Each run holds 13 events in 24 samples, more than a routine run would: the
  share of false calls among the calls of a class depends on this
  prevalence.
- The exact purity is a ceiling; the pathologist's estimate is modelled on
  one study of lung tumours [11].
- The transcripts of the panel have not been checked against a MANE release
  [3].

## 11. Next steps

Decided after this benchmark:

1. **Segmentation within genes.** Genes, read from the target names or an
   annotation BED, become units of the segmentation: the level of each gene
   is tested (genes are fixed before the data are seen [13]), breakpoints are
   searched within genes, single targets keep their own tests, and arms of
   chromosomes are added as a fourth unit. Targets without a gene are grouped
   by proximity, with the 100 kb rule (D§9). The benchmarks are then run
   again.
2. **CNVkit on the same runs**, with a reference pooled from the 24 tumours
   of each run and its own segmentation, calls and filters [2], scored as
   ifCNV 2.

Other items from this report: a flag for deletions below log2(1 − p), a
margin on the `noisy` threshold, a GC trend fitted without the targets of
outlying genes, and whether `recurrent` stays a filter in the somatic
profile.

## 12. Reproduction

From the root of the repository, with ifCNV 2 installed and ifCNV 0.2
cloned in `PATH_TO_IFCNV_0.2` (commit `cf11324`):

```bash
python benchmarks/tumour_panel_simulation.py tp_100 --runs 100 --seed 1 --workers 4 --v1 PATH_TO_IFCNV_0.2
```

```bash
python benchmarks/tumour_panel_simulation.py tp_100_half --runs 100 --seed 1 --workers 4 --v1 PATH_TO_IFCNV_0.2 --noise-scale 0.5
```

```bash
python benchmarks/tumour_panel_simulation.py tp_100_nofasta --runs 100 --seed 1 --workers 4 --no-fasta
```

```bash
python benchmarks/tumour_panel_analysis.py tp_100 --seed 1 --no-gc tp_100_nofasta
```

```bash
python benchmarks/tumour_panel_analysis.py tp_100_half --seed 1 --noise-scale 0.5
```

Each simulation writes `tumour_panel.md`, `changes.tsv` (one row per change,
condition and run), `false_calls.tsv` (one row per sample, condition and
run) and one directory per run with its counts, targets, truth, purities and
the outputs of ifCNV 2. Each analysis writes `tumour_panel_analysis.md`. The
files of `benchmarks/results/tumour_panel/17a67be/` are these markdown
outputs (the same names, for the current version, in
`benchmarks/results/tumour_panel/`):

| File | Output |
|---|---|
| `calibrated_noise.md` | `tp_100/tumour_panel.md` |
| `calibrated_noise_analysis.md` | `tp_100/tumour_panel_analysis.md` |
| `half_noise.md` | `tp_100_half/tumour_panel.md` |
| `half_noise_analysis.md` | `tp_100_half/tumour_panel_analysis.md` |
| `no_gc_correction.md` | `tp_100_nofasta/tumour_panel.md` |

The runs are deterministic for a given seed and versions of the libraries;
the run times depend on the machine.

## References

1. Cabello-Aguilar S *et al.* ifCNV: A novel isolation-forest-based package
   to detect copy-number variations from various targeted NGS datasets. *Mol
   Ther Nucleic Acids* 2022;30:174-183.
   [doi:10.1016/j.omtn.2022.09.009](https://doi.org/10.1016/j.omtn.2022.09.009)
2. Talevich E, Shain AH, Botton T, Bastian BC. CNVkit: genome-wide copy
   number detection and visualization from targeted DNA sequencing. *PLoS
   Comput Biol* 2016;12:e1004873.
   [doi:10.1371/journal.pcbi.1004873](https://doi.org/10.1371/journal.pcbi.1004873);
   thresholds of `call`:
   [CNVkit documentation](https://github.com/etal/cnvkit/blob/master/doc/pipeline.rst).
3. Morales J, Pujar S, Loveland JE *et al.* A joint NCBI and EMBL-EBI
   transcript set for clinical genomics and research. *Nature*
   2022;604:310-315.
   [doi:10.1038/s41586-022-04558-8](https://doi.org/10.1038/s41586-022-04558-8)
4. Illumina iGenomes, *Homo sapiens* UCSC hg38: RefSeq table
   (<https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/Annotation/Genes/refFlat.txt.gz>)
   and genome sequence
   (<https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa>),
   copies of 2017.
5. Aitchison J, Ho CH. The multivariate Poisson-log normal distribution.
   *Biometrika* 1989;76:643-653.
   [doi:10.1093/biomet/76.4.643](https://doi.org/10.1093/biomet/76.4.643)
6. Benjamini Y, Speed TP. Summarizing and correcting the GC content bias in
   high-throughput sequencing. *Nucleic Acids Res* 2012;40:e72.
   [doi:10.1093/nar/gks001](https://doi.org/10.1093/nar/gks001)
7. Brownhill SC, Taylor C, Burchill SA. Chromosome 9p21 gene copy number and
   prognostic significance of p16 in ESFT. *Br J Cancer* 2007;96:1914-1923.
   [doi:10.1038/sj.bjc.6603819](https://doi.org/10.1038/sj.bjc.6603819)
8. Aldea M, Lenahan SM, Locquet M-A *et al.* MTAP loss is frequent in
   oncogene-driven NSCLC and may confer sensitivity to combined PRMT5
   inhibitors and targeted therapies. *Ann Oncol* 2026;37:946-959.
   [doi:10.1016/j.annonc.2026.03.001](https://doi.org/10.1016/j.annonc.2026.03.001)
9. Gan HK, Cvrljevic AN, Johns TG. The epidermal growth factor receptor
   variant III (EGFRvIII): where wild things are altered. *FEBS J*
   2013;280:5350-5370.
   [doi:10.1111/febs.12393](https://doi.org/10.1111/febs.12393)
10. Taylor AM, Shih J, Ha G *et al.* Genomic and functional approaches to
    understanding cancer aneuploidy. *Cancer Cell* 2018;33:676-689.e3.
    [doi:10.1016/j.ccell.2018.03.007](https://doi.org/10.1016/j.ccell.2018.03.007)
11. Smits AJJ, Kummer JA, de Bruin PC *et al.* The estimation of tumor cell
    percentage for molecular testing by pathologists is not accurate. *Mod
    Pathol* 2014;27:168-174.
    [doi:10.1038/modpathol.2013.134](https://doi.org/10.1038/modpathol.2013.134)
12. Lee M, Kang SY, Suh YL. Genetic alterations of epidermal growth factor
    receptor in glioblastoma: the usefulness of immunohistochemistry. *Appl
    Immunohistochem Mol Morphol* 2019;27:589-598.
    [doi:10.1097/PAI.0000000000000669](https://doi.org/10.1097/PAI.0000000000000669)
13. Jewell S, Fearnhead P, Witten D. Testing for a change in mean after
    changepoint detection. *J R Stat Soc Series B Stat Methodol*
    2022;84:1082-1104.
    [doi:10.1111/rssb.12501](https://doi.org/10.1111/rssb.12501)
