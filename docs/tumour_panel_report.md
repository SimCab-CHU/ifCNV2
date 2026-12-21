# Simulated tumour panel: report of the benchmark of the somatic profile

This report gives the design, the results, their interpretation and the
reproduction of the benchmark of the somatic profile of ifCNV 2 on a
simulated tumour panel (`benchmarks/tumour_panel_simulation.py`), and of the
comparison with ifCNV 0.2 [1] and CNVkit [2] on the same counts
(`benchmarks/cnvkit_tumour_panel.py`, `benchmarks/cnvkit_operating_point.py`).
A summary is in [`docs/design.md`, section 13](design.md#13-simulated-tumour-panel-somatic-profile)
(D§*n* below refers to section *n* of `docs/design.md`), and in Table 5 of
[`docs/methods.md`](methods.md). The outputs of the scripts, from which every
table here is copied, are in
[`benchmarks/results/tumour_panel/`](../benchmarks/results/tumour_panel/).

The report of commit `17a67be`, which segmented whole chromosomes, is
[`docs/tumour_panel_report_17a67be.md`](tumour_panel_report_17a67be.md), and
its outputs are in `benchmarks/results/tumour_panel/17a67be/`. Columns
"17a67be" below give its results on the same runs.

| | |
|---|---|
| ifCNV 2 | the package as of commit `947839e` (genes as units of the segmentation and of the calls), with the benchmark scripts of the commit that adds this report |
| ifCNV 0.2 [1] | commit `cf11324` of its repository |
| CNVkit [2] | 0.9.14 (PyPI), with R 4.3.3 and DNAcopy 1.76.0 [15] for its segmentation |
| Environment | Python 3.13.18, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, scikit-learn 1.10.0; Linux, 4 CPUs |
| Date | December 2026 |

## Contents

1. Summary
2. Question
3. Design
4. Results at the calibrated noise
5. Results at half noise
6. GC correction
7. Comparison with ifCNV 0.2
8. Comparison with CNVkit
9. Interpretation
10. Limits
11. Next steps
12. Reproduction

## 1. Summary

- **Design.** 100 simulated runs of 24 tumour samples on a panel of 30
  cancer genes (438 targets, one per coding exon, hg38). Each run holds 13
  copy-number changes, one per sample, and purities from 0.20 to 0.70. The
  noise is that of a real run, then half of it. ifCNV 2 (`--profile
  somatic`) is given no purity, a purity estimated as a pathologist would,
  or the exact purity; ifCNV 0.2 and CNVkit (`batch -m amplicon`, a
  reference pooled from the 24 tumours of the run) are run on the same
  counts.
- **Detection follows the shift of the level**, set by the purity and the
  copy number, against the noise of the sample. At the calibrated noise,
  ifCNV 2 finds EGFR at 10 copies in 84 % of the runs (82 of the 87 samples
  without raised noise), MET at 6 copies in 76 %, the subclonal ERBB2
  amplification in 58 %, the homozygous deletion of MTAP, CDKN2A and
  CDKN2B in 54 %, and that of CDKN2A alone in 37 % (4 %, 24 % and 75 % in
  the three purity bins). Somatic changes of one copy are found in 0 to
  9 % of the runs (7 to 49 % at half noise), the gain of chromosome 7 in
  1 % (26 % at half noise).
- **Genes as units.** CDKN2A, MET and ERBB2 get units with their own bounds
  in 98 to 100 % of the runs, and are found more often than with
  `17a67be` (MET 76 % against 60 %, ERBB2 58 % against 38 %). Changes of
  several genes are found less often: the 9p21 deletion of three genes
  54 % against 72 %, the gain of chromosome 7 1 % against 34 %.
- **Purity changes the class and the copy number, not the calls.** With
  the pathologist's estimate, 93 to 100 % of the homozygous deletions and
  amplifications found get their class, against 48 to 99 % without purity.
  Germline changes are read as somatic: with the exact purity, all the
  germline deletions of BRCA2 found are classed `deep_deletion`.
- **False calls.** 0.047 false `PASS` calls per sample (4 % of the samples
  with any) for α = 0.05; 0.049 at half noise. With a purity, 84 to 99 % of
  them are classed `deep_deletion` or `amplification`.
- **`recurrent` removes EGFR amplifications.** The EGFR amplification, its
  amplification with EGFRvIII and the gain of chromosome 7, now called on
  EGFR, make three matching gains in each run: the filter removes 5 of the
  87 EGFR amplifications of samples without raised noise at the calibrated
  noise, and 30 of 87 at half noise.
- **ifCNV 0.2** finds fewer of every event that either finds, with fewer
  false calls (0.019 per sample; 0.007 at half noise), but for the EGFR
  amplifications at half noise (82 % against 61 %; 78 % against 66 % with
  EGFRvIII).
- **CNVkit at its defaults** finds more of the somatic changes (the 9p21
  deletion 95 to 99 %, EGFR 99 to 100 %, MET 90 to 94 %, ERBB2 79 to 90 %,
  the gain of chromosome 7 50 to 74 %, the losses of 3p and PTEN 15 to
  45 %), fewer of the germline deletions of two exons of BRCA2 (2 to 19 %
  against 41 %), and makes 2.3 to 4.7 false calls per sample (84 to 93 %
  of the samples with any). Its segmentation never sets CDKN2A apart
  from MTAP: the permutation test of CBS cannot split off three bins of a
  chromosome of this panel at its α of 10⁻⁴. With its calls kept at the
  false-call rate of ifCNV 2 (a threshold on the *p* of its segments),
  CNVkit finds EGFR (95 %), EGFRvIII (97 %) and the gain of chromosome 7
  (36 %) more often than ifCNV 2; CDKN2A (0 %), the 9p21 deletion (8 %),
  MET (68 %), ERBB2 (48 %) and the losses of 3p and PTEN (4 % and 0 %)
  less often; and none of the changes of one or two exons. At half noise,
  the same holds, but CNVkit finds MET (98 % against 88 %) and ERBB2 (81 %
  against 79 %) more often.

## 2. Question

The somatic profile of ifCNV 2 corrects the level of each call for the
purity of its sample and classes it with the thresholds of CNVkit [2] (D§10).
The benchmark asks:

- which copy-number changes of tumours it finds in a targeted panel, by
  purity, size of the change and noise of the sample;
- what a purity, exact or estimated as a pathologist would, changes in its
  classes and copy numbers;
- how many false calls it makes, of which kind, and why;
- how it compares with ifCNV 0.2 and with CNVkit on the same counts, at
  their defaults and at the same rate of false calls.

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
    --exon-field 1 --genome hg38 --profile somatic --seed SEED \
    [--purity purity.tsv] --no-vcf --no-report --no-lod -q
```

All the other settings are the defaults. The units of the calls are the
genes, cut into pieces where the segmentation finds a breakpoint within a
gene, and the single targets (D§9, D§10). α = 0.05 per sample is shared by
Bonferroni between the breakpoints, the units and the single targets: the
panel covers no chromosome arm (at most 38 % of 19p and 24 % of 7q, for
more than half needed), so there are 3 parts and no test of arms. The
classes of the purity-corrected level are set at −1.1, −0.25, 0.2 and 0.7
(CNVkit's thresholds [2], D§10); `noisy` flags samples whose estimated
noise factor is above 2, and `recurrent` calls of the same type in 3
samples or more. One thread per process (`OMP_NUM_THREADS=1`).

ifCNV 0.2 is imported from its source, with its plotting modules (plotly,
pybedtools), which its detection does not use, replaced by empty modules,
and `np.in1d`, removed from recent NumPy, mapped to `np.isin`. It runs with
the defaults of its command line: contamination `auto` for samples, 0.05
for targets, score threshold 10, mode `fast`. It reports genes: its call
covers every target of the gene, and a ratio above 1 is a gain.

CNVkit 0.9.14 [2] is run sample by sample as `cnvkit.py batch -m amplicon`
runs it (`batch_run_sample` of `cnvlib/batch.py` [16]), on the counts of
ifCNV 2:

1. **Coverage.** One bin per target, of depth count × 150 / length (the
   depth given by reads of 150 bases; a factor that is the same for a
   target in every sample cancels in the ratio to the reference). No
   target is split, so that CNVkit sees the 438 values ifCNV 2 sees, and
   there are no off-target bins: the simulated runs have no off-target
   reads, as in CNVkit's amplicon protocol.
2. **Reference.** Pooled from the 24 tumours of the run, with the GC of
   each target from the simulated genome and no edge correction (amplicon
   protocol). As with `batch -n` given the same BAM files, each sample is in
   the reference it is compared with.
3. **`fix`, segmentation, calls.** `fix` corrects GC and drops the bins
   whose GC is outside 0.3-0.7, whose reference log2 is beyond ±5 or whose
   reference spread is above 1 (`mask_bad_bins` of `cnvlib/fix.py`,
   `cnvlib/params.py` [16]). CBS (DNAcopy [15], α = 10⁻⁴, the default of
   CNVkit) segments each chromosome arm as CNVkit infers them (`by_arm` of
   `skgenome`: the largest gap between bins, when a chromosome has more
   than 101 bins); this panel has at most 66 targets on a chromosome, so
   each chromosome is segmented whole. Then, as in `batch`: bootstrap
   confidence intervals of the segment means (50 %, smoothed), the `ci`
   filter (adjacent segments whose interval holds 0 are merged), the
   *p* of a *t*-test of each segment (`p_ttest`), median centring and the
   threshold calls (−1.1, −0.25, 0.2, 0.7). A segment whose copy number is
   not 2 is a call: the "no purity" condition.
4. **Purity.** With the pathologist's or the exact purity, `call -m clonal
   --purity` on the same segments, the call that CNVkit's documentation
   gives for a known purity [2]: the log2 ratios are rescaled to those of a
   pure tumour and rounded to the nearest copy number.
5. **`bintest`** (α = 0.005) on the segments of the `ci` filter, as `batch`
   runs it: its significant bins outside the segments called in step 3 are
   added as calls of one target ("CNVkit + bintest").

CNVkit puts no filter on its calls: every call passes. The bootstrap of
step 3 draws from an unseeded generator; it is seeded here, per sample, so
that a series gives the same results twice.

### 3.6 Scoring

- A true change is a run of consecutive targets changed in one direction.
  EGFR with EGFRvIII is one change of 28 gained targets.
- A change is found when `PASS` calls of its direction, in its sample, cover
  at least half of its targets. A `PASS` call of ifCNV 2 has no flag that
  becomes a VCF filter (`noisy`, `hypervariable`, `recurrent`, `baseline`,
  `unstable`, `uncentred`). Its class and copy number are those of the call
  that covers most of it.
- *Isolated*: the segmentation of ifCNV 2 has a unit with exactly the bounds
  of the change.
- A `PASS` call that covers no true change of its direction is a false call.
- *Noisy samples*: the 3 samples of each run simulated with a noise factor
  of 2 or more; *other samples*: the 21 others.
- Purity bins: 0.20-0.37, 0.37-0.54 and 0.54-0.70.
- CNVkit: the same rules, on the targets that its segments cover (a target
  that `fix` dropped is covered by the segment that spans it). Its class is
  that of its copy number (0, 1, 2, 3, 4 or more: `deep_deletion`, `loss`,
  neutral, `gain`, `amplification`).
- **Matched false-call rate.** CNVkit makes far more false calls than
  ifCNV 2 at its defaults, so their detection rates are not read at the same
  error. `cnvkit_operating_point.py` keeps a CNVkit call ("no purity") only
  when a score of its segment reaches a threshold, for two scores: the *p*
  of its `p_ttest` (one-bin segments have none and are dropped), and its
  absolute log2 ratio, as raising the thresholds of `call` would. The
  matched threshold is the weakest that leaves CNVkit no more false calls
  per sample than ifCNV 2 with the pathologist's purity. It is chosen on the
  runs it is evaluated on, which favours CNVkit a little.

### 3.7 Series

| Series | Noise | GC correction | ifCNV 0.2 | CNVkit | Runs | Time, ifCNV 2 and 0.2 (4 workers) | Time, CNVkit (4 workers) |
|---|---|---|---|---|---|---|---|
| Calibrated noise | ×1 | yes | yes | yes | 100 | 3.4 min | 36 min |
| Half noise | ×0.5 | yes | yes | yes | 100 | 3.3 min | 27 min |
| No GC correction | ×1 | no | no | no | 100 | 2.8 min | |

Run *r* is simulated from the seed [1, *r*] (NumPy's `default_rng`), and
ifCNV 2 gets `--seed 1+r`; ifCNV 0.2 draws from NumPy's global generator,
seeded with 1000 + *r*. The series without GC correction has the counts of
the calibrated series: it differs only by the absence of `--fasta`. The
half-noise series has the same draws (events, samples, purities, noise
factors), with the noise of targets and genes halved. A median run takes
2.3 s with ifCNV 2 (each condition; 2.1 s at half noise), 1.1 s with
ifCNV 0.2 and 84 s with CNVkit (64 s at half noise; reference, four
conditions), on one CPU.

## 4. Results at the calibrated noise

### 4.1 Changes found

Share of the 100 runs in which the change is found (`PASS`), by purity
condition; "17a67be": the version that segmented whole chromosomes, with
the pathologist's purity; "Isolated": a unit of ifCNV 2 has exactly the
bounds of the change.

| Event | Targets | No purity | Pathologist | Exact | 17a67be | ifCNV 0.2 | Isolated |
|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 37 % | 37 % | 37 % | 34 % | 18 % | 100 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 14 | 54 % | 54 % | 54 % | 72 % | 22 % | 0 % |
| EGFR amplification | 28 | 84 % | 84 % | 83 % | 88 % | 61 % | 100 % |
| MET amplification | 20 | 76 % | 76 % | 76 % | 60 % | 33 % | 98 % |
| BRCA2 deletion, germline | 2 | 41 % | 41 % | 41 % | 43 % | 0 % | 46 % |
| BRCA2 deletion, somatic | 2 | 1 % | 1 % | 1 % | 1 % | 0 % | 0 % |
| LDLR gain, germline | 1 | 8 % | 8 % | 8 % | 9 % | 0 % | 5 % |
| LDLR gain, somatic | 1 | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 28 | 80 % | 80 % | 79 % | 87 % | 47 % | see 4.6 |
| Chromosome 7 gain | 66 | 1 % | 1 % | 0 % | 34 % | 0 % | 0 % |
| 3p loss | 14 | 9 % | 9 % | 9 % | 8 % | 2 % | 99 % |
| ERBB2 amplification, subclonal | 27 | 58 % | 58 % | 58 % | 38 % | 14 % | 98 % |
| PTEN heterozygous deletion | 9 | 6 % | 6 % | 6 % | 4 % | 3 % | 100 % |

The three purity conditions find the same changes but for one run of EGFR,
of EGFR with EGFRvIII and of the gain of chromosome 7: purity enters
neither the segmentation nor the tests (4.4).

### 4.2 Samples with and without raised noise

What became of each event, with the exact purity: *found* by `PASS` calls,
*filtered* (found only by calls with a flag that becomes a VCF filter) or
*missed*, in the samples simulated with a noise factor below 2 (*other*) or
of 2 to 3 (*noisy*); and how often its carrier was a PoN member.

| Event | Other: n | found | filtered | missed | Noisy: n | found | filtered | missed | Carrier in the PoN |
|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 91 | 36 | 0 | 55 | 9 | 1 | 2 | 6 | 72 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 86 | 53 | 0 | 33 | 14 | 1 | 4 | 9 | 29 % |
| EGFR amplification | 87 | 82 | 5 | 0 | 13 | 1 | 11 | 1 | 0 % |
| MET amplification | 87 | 76 | 0 | 11 | 13 | 0 | 4 | 9 | 13 % |
| BRCA2 deletion, germline | 85 | 41 | 0 | 44 | 15 | 0 | 0 | 15 | 81 % |
| BRCA2 deletion, somatic | 90 | 1 | 0 | 89 | 10 | 0 | 0 | 10 | 85 % |
| LDLR gain, germline | 87 | 8 | 0 | 79 | 13 | 0 | 0 | 13 | 85 % |
| LDLR gain, somatic | 94 | 0 | 0 | 94 | 6 | 0 | 0 | 6 | 91 % |
| EGFR amplification with EGFRvIII | 89 | 79 | 9 | 1 | 11 | 0 | 10 | 1 | 1 % |
| Chromosome 7 gain | 88 | 0 | 2 | 86 | 12 | 0 | 0 | 12 | 63 % |
| 3p loss | 82 | 9 | 0 | 73 | 18 | 0 | 1 | 17 | 73 % |
| ERBB2 amplification, subclonal | 80 | 58 | 0 | 22 | 20 | 0 | 7 | 13 | 20 % |
| PTEN heterozygous deletion | 90 | 6 | 0 | 84 | 10 | 0 | 0 | 10 | 82 % |

- In the noisy samples, ifCNV 2 found 3 of the 164 changes; 39 others are
  found only by calls flagged `noisy`, and 122 are missed.
- The EGFR amplifications of the other samples are all found, but for 5
  flagged `recurrent` (4.7), and so are those with EGFRvIII, but for 9
  flagged `recurrent` and 1 missed.
- The carrier of an amplification or of the 9p21 deletion of three genes
  is rarely a PoN member (0 to 29 %), as the Isolation Forest sets it apart
  (D§7); that of a change of low level or of few targets usually is (63 to
  91 %). A PoN member is tested against estimates that leave it out (D§8,
  D§9).

### 4.3 Detection by purity

Samples without raised noise, exact purity; share found by `PASS` calls
(number of samples in brackets).

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 4 % (25) | 26 % (35) | 84 % (31) |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 15 % (27) | 73 % (30) | 93 % (29) |
| EGFR amplification | 91 % (33) | 95 % (22) | 97 % (32) |
| MET amplification | 79 % (28) | 87 % (30) | 97 % (29) |
| BRCA2 deletion, germline | 59 % (32) | 46 % (24) | 38 % (29) |
| BRCA2 deletion, somatic | 0 % (21) | 0 % (35) | 3 % (34) |
| LDLR gain, germline | 12 % (34) | 4 % (28) | 12 % (25) |
| LDLR gain, somatic | 0 % (31) | 0 % (28) | 0 % (35) |
| EGFR amplification with EGFRvIII | 88 % (32) | 91 % (33) | 88 % (24) |
| Chromosome 7 gain | 0 % (38) | 0 % (21) | 0 % (29) |
| 3p loss | 3 % (29) | 0 % (25) | 29 % (28) |
| ERBB2 amplification, subclonal | 46 % (26) | 65 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 11 % (28) | 11 % (27) |

A homozygous deletion at a purity of 0.20 shifts the level by −0.32, as a
loss of one copy at a purity of 0.40 (3.3). Germline changes do not depend
on the purity: the differences between the bins for the germline BRCA2
deletion (19 of 32, 11 of 24, 11 of 29) are within chance (χ² test,
*p* = 0.24).

### 4.4 Classes and copy numbers

Share of the changes found whose class is that of their true copy number in
the tumour cells (germline changes: loss for one copy, gain for three);
number found in brackets.

| Event | True class | No purity | Pathologist | Exact |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 76 % (37) | 100 % (37) | 100 % (37) |
| MTAP, CDKN2A, CDKN2B homozygous deletion | deep_deletion | 48 % (54) | 93 % (54) | 100 % (54) |
| EGFR amplification | amplification | 99 % (84) | 100 % (84) | 100 % (83) |
| MET amplification | amplification | 79 % (76) | 99 % (76) | 100 % (76) |
| BRCA2 deletion, germline | loss | 66 % (41) | 7 % (41) | 0 % (41) |
| BRCA2 deletion, somatic | loss | 100 % (1) | 0 % (1) | 0 % (1) |
| LDLR gain, germline | gain | 12 % (8) | 0 % (8) | 0 % (8) |
| EGFR amplification with EGFRvIII | amplification | 99 % (80) | 100 % (80) | 100 % (79) |
| Chromosome 7 gain | gain | 100 % (1) | 0 % (1) | – |
| 3p loss | loss | 100 % (9) | 33 % (9) | 11 % (9) |
| ERBB2 amplification, subclonal | amplification | 55 % (58) | 93 % (58) | 100 % (58) |
| PTEN heterozygous deletion | loss | 100 % (6) | 50 % (6) | 0 % (6) |

Median absolute error of the copy number of the call that covers most of
the change, against that of the tumour cells (of all cells for germline
changes):

| Event | True copy number | No purity | Pathologist | Exact |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.78 | 0.00 | 0.00 |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 0 | 0.94 | 0.08 | 0.00 |
| EGFR amplification | 10 | 4.43 | 3.47 | 0.64 |
| MET amplification | 6 | 2.22 | 1.51 | 0.50 |
| BRCA2 deletion, germline | 1 | 0.06 | 1.00 | 1.00 |
| BRCA2 deletion, somatic | 1 | 0.20 | 0.59 | 0.14 |
| LDLR gain, germline | 3 | 0.80 | 2.58 | 3.12 |
| EGFR amplification with EGFRvIII | 10 | 5.09 | 4.03 | 1.27 |
| Chromosome 7 gain | 3 | 0.21 | 1.65 | – |
| 3p loss | 1 | 0.22 | 0.63 | 0.23 |
| ERBB2 amplification, subclonal | 5 | 1.69 | 1.01 | 0.54 |
| PTEN heterozygous deletion | 1 | 0.20 | 0.17 | 0.43 |

- Purity enters neither the segmentation nor the tests: it converts the
  level of a call into the copy number of the tumour cells, and so its
  class. Without purity, the copy number is that of the mixture: EGFR at 10
  copies is reported with a median error of 4.43 copies, and 48 % of the
  9p21 deletions of three genes are classed `deep_deletion`.
- With the pathologist's estimate, 93 to 100 % of the homozygous deletions
  and amplifications get their class. The copies above 2 of a somatic
  change are multiplied by p/p̂, the ratio of the true purity to its
  estimate: the copy number reported is 2 + p(C − 2)/p̂ (median error 3.47
  for EGFR).
- The losses of one copy found are classed `deep_deletion` once corrected
  for purity: with the exact purity, 8 of the 9 losses of 3p and the 6
  losses of PTEN. At this noise, such a change is significant only when the
  noise adds to its shift, so the levels of the changes found overshoot
  their true levels, the winner's curse of tests of low power [14]; the
  correction for purity divides the excess by the purity.

### 4.5 Germline changes in the somatic profile

The somatic profile corrects every level for purity, as if every change
were in the tumour cells only. A germline deletion of one copy (level −1)
then becomes 0 copies at purities of 0.20 and 0.45, and 0.57 at 0.70; a
germline gain of one copy (+0.58) becomes 7.0, 4.2 and 3.4 copies. With the
thresholds of the classes, the deletion is classed `deep_deletion` at any
purity below 0.94, and the gain `amplification` below 0.80.

| Event | Condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion, germline | no purity | 0 | 14 | 0 | 27 |
| BRCA2 deletion, germline | pathologist | 0 | 38 | 0 | 3 |
| BRCA2 deletion, germline | exact | 0 | 41 | 0 | 0 |
| LDLR gain, germline | no purity | 7 | 0 | 1 | 0 |
| LDLR gain, germline | pathologist | 8 | 0 | 0 | 0 |
| LDLR gain, germline | exact | 8 | 0 | 0 | 0 |

For deletions, the trap leaves a trace: log2(1 − p) is the lowest level a
deletion of the tumour cells can give, and a level below it makes the
corrected copy number negative, which ifCNV 2 sets to 0. Below a purity of
0.5, a germline deletion of one copy always does so. Gains have no such
bound.

### 4.6 Units and bounds

- **Focal changes are units of their own.** CDKN2A alone (4 targets) is a
  unit with its own bounds in every run (24 % with 17a67be), MET in 98 %
  (its segment went beyond MET in 47 runs with 17a67be, and reached BRAF
  and EGFR in 40), ERBB2 in 98 %, PTEN in 100 % and CTNNB1, the only gene of
  3p, in 99 %. Main calls with the exact bounds of the change
  (pathologist's purity): 98 to 100 % for these, 90 % for the germline
  deletion of two BRCA2 exons.
- **CDKN2A missed above a purity of 0.54.** In samples without raised
  noise, CDKN2A is still missed in 5 runs of 31 (6 with 17a67be). The test
  of the unit against the baseline of its sample (`t_recentred`,
  `df_recentred` of `segments.tsv`) had a *t* of −3.3 to −7.2. In three,
  it was above −4.3, the threshold of Bonferroni over 30 units at α/3, with
  16 to 17 degrees of freedom. In the other two (*t* of −7.2 and −4.7), the
  test had 4.2 and 8.6 degrees of freedom, and needed |*t*| above 9.4 and
  5.3. In run 23, the variance of
  the test is 0.034, and the variance of the gene's offset, measured on the
  PoN members (D§10), makes 95 % of its sampling variance: the standard
  error of that estimate is 0.023, two thirds of the variance of the test.
  That part is the same in every sample, so the degrees of freedom fall
  with the noise of the sample: 4.2 for a standard error of 0.18 at
  CDKN2A, 9.8 for 0.24, and 13 to 25 for 0.26 to 0.32 (run 23).

| Run | Sample | Purity | CDKN2A targets (log2) | *t* | Degrees of freedom | \|*t*\| needed | Adjusted *p* |
|---|---|---|---|---|---|---|---|
| 16 | S23 | 0.57 | −1.07 −0.56 −0.47 −0.64 | −3.32 | 16.1 | 4.3 | 0.38 |
| 23 | S07 | 0.63 | −1.61 −1.14 −1.16 −1.39 | −7.20 | 4.2 | 9.4 | 0.14 |
| 28 | S05 | 0.68 | −1.23 −0.62 −0.92 −1.13 | −4.74 | 8.6 | 5.3 | 0.11 |
| 46 | S07 | 0.57 | −1.28 −1.04 −1.10 −2.14 | −3.43 | 17.0 | 4.2 | 0.29 |
| 69 | S17 | 0.55 | −0.94 −1.11 −1.24 −1.42 | −4.18 | 15.9 | 4.3 | 0.06 |

- **Changes of several genes are found gene by gene.** The deletion of
  MTAP, CDKN2A and CDKN2B (14 targets) is three units, of 8, 4 and 2
  targets, each tested alone; adjacent units in the same state are merged
  only once each is called (D§10). It is found in 54 % of the runs (72 %
  with 17a67be), and in 15 % below a purity of 0.37 (exact purity, samples
  without raised noise). The gain of chromosome 7, whose three genes carry
  a level of 0.14 to 0.43 (3.3), is found in 1 % (34 %). The panel covers
  no arm, so no test gathers the evidence of several genes.
- **Pieces of genes.** The two exons of BRCA2 get a piece of their own in
  46 % of the runs (86 % at half noise). EGFRvIII (exons 2 to 7 at 4
  copies in an amplification of 10): the segmentation cuts EGFR after exon
  7 in 62 % of the runs and also before exon 2 in 27 % (96 % and 78 % at
  half noise); the single target of exon 1 is hard to cut out.

### 4.7 Filters

Changes found by calls with a flag but not by `PASS` calls (exact purity),
with the flags of the calls over them:

| Event | Flags | Changes |
|---|---|---|
| CDKN2A homozygous deletion | noisy | 2 |
| MTAP, CDKN2A, CDKN2B homozygous deletion | noisy | 4 |
| EGFR amplification | noisy | 7 |
| EGFR amplification | noisy, recurrent | 3 |
| EGFR amplification | recurrent | 6 |
| MET amplification | noisy | 4 |
| EGFR amplification with EGFRvIII | noisy | 10 |
| EGFR amplification with EGFRvIII | recurrent | 6 |
| EGFR amplification with EGFRvIII | recurrent, single_target | 3 |
| Chromosome 7 gain | recurrent | 2 |
| 3p loss | noisy | 1 |
| ERBB2 amplification, subclonal | noisy | 7 |

- `noisy` removes the calls of samples whose estimated noise factor is
  above 2: the 3 samples simulated with a factor of 2 to 3 hold about one
  event in eight.
- `recurrent` flags calls of the same type in 3 samples or more, with a
  reciprocal overlap of at least 50 % (D§10). Three samples of each run
  gain EGFR: its amplification, its amplification with EGFRvIII and the
  gain of chromosome 7, which genes as units call on EGFR alone or with one
  neighbouring gene. When all three are called, their calls match and are
  flagged `recurrent` (the 9 runs of `calibrated_noise_analysis.md`,
  section 7). This removed 5 of the 87 EGFR amplifications of samples
  without raised noise and 9 of the 89 with EGFRvIII. With 17a67be, a call
  of the whole chromosome (66 targets) did not match a call of the 28
  targets of EGFR at 50 %, and the filter removed 1 or 2 EGFR
  amplifications in 100 runs.
- The filter was meant for artefacts repeated across samples, such as an
  allele dropout under a primer (D§10). In the somatic profile, it also
  removes the recurrent changes of a tumour type: in a run of
  glioblastomas, where EGFR is amplified in 30 % of tumours [12], about 7
  samples of 24 would carry it, and their calls would be flagged
  `recurrent`.

### 4.8 False calls

| Condition | False `PASS` calls per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| ifCNV 2, no purity | 0.047 | 4 % | 0.049 | 0.037 | 0.050 | 0.040 |
| ifCNV 2, pathologist | 0.047 | 4 % | 0.048 | 0.037 | 0.050 | 0.040 |
| ifCNV 2, exact | 0.047 | 4 % | 0.048 | 0.037 | 0.050 | 0.040 |
| 17a67be (the three conditions) | 0.059 | 6 % | | | 0.065 | 0.045 |
| ifCNV 0.2 | 0.019 | 2 % | 0.012 | 0.063 | 0.014 | 0.029 |

- **Kind.** 33 of the 113 false calls without purity are single targets,
  80 genes or pieces of genes of 1 to 29 targets (median 3).
- **Classes.** Corrected for purity, a chance deviation is divided by the
  purity: with the exact purity, 64 false calls are classed
  `deep_deletion`, 47 `amplification`, 1 `loss` (99 %; median |log2| 0.89
  and 0.82), against 42 % without purity. Their intervals of copy number
  do not set them apart: 70 % of the false `deep_deletion` calls have an
  upper bound below 1 copy, and 90 % of the true ones. With the exact
  purity, 64 of the 221 `PASS` calls classed `deep_deletion` are false, and
  47 of the 380 classed `amplification`. These shares depend on how often
  such changes occur: here, 2 homozygous deletions and 4 amplifications in
  24 samples.
- **Noise factors.** The 300 samples simulated with a noise factor of 2 to
  3 get 0.037 false calls each. Those whose factor is estimated above 2 are
  flagged `noisy` (267 samples, no false call); the 35 samples whose
  estimate lies between 1.5 and 2 get 0.31 false calls each, against 0.04
  to 0.06 below 1.5. Their tests take a noise too low by the ratio of the
  true factor to its estimate.
- **Where the large false calls come from.** The 18 false calls of 15
  targets or more each cover a whole gene, at levels of 0.37 to 0.99 in
  absolute value (exact purity). Drawing again the hidden parts of their
  runs shows that their level correlates at 0.98 with the mean of the
  simulated gene offsets and correlated noise over their targets, and at
  −0.02 with the GC curve of the sample. The noise is correlated along
  genes (0.64 between neighbours), so its mean over a gene varies more than
  that of independent targets would; 6 of the 18 are in samples simulated
  with a noise factor above 2 whose estimated factor stayed below 2.

### 4.9 Tests of gene levels (diagnostic)

The diagnostic of 17a67be, tests of the levels of `genes.tsv` with
Bonferroni over the 30 genes at α/4 (*p* below 4.17 × 10⁻⁴), in the 2,133
samples whose estimated noise factor is 2 or less, now finds the changes of
the calls: CDKN2A in 35 % of the runs against 37 %, the 9p21 deletion 52 %
against 54 %, MET 77 % against 76 %, ERBB2 56 % against 58 %, PTEN 5 %
against 6 %; but EGFR in 89 % against 83 %, as it ignores the `recurrent`
filter, and none of the changes of one or two exons. It makes 0.007 false
gene calls per sample (15). Genes are fixed before the data are seen, so the
test of a gene's level is valid as it stands, unlike that of a piece chosen
by the segmentation [13].

## 5. Results at half noise

The same runs, with the noise of targets and genes halved (3.7).

| Event | Targets | No purity | Pathologist | Exact | 17a67be | ifCNV 0.2 | Isolated |
|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 75 % | 75 % | 75 % | 77 % | 37 % | 99 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 14 | 78 % | 78 % | 78 % | 85 % | 43 % | 0 % |
| EGFR amplification | 28 | 64 % | 61 % | 57 % | 86 % | 82 % | 100 % |
| MET amplification | 20 | 87 % | 88 % | 88 % | 88 % | 53 % | 100 % |
| BRCA2 deletion, germline | 2 | 85 % | 85 % | 85 % | 85 % | 0 % | 86 % |
| BRCA2 deletion, somatic | 2 | 19 % | 19 % | 19 % | 20 % | 0 % | 21 % |
| LDLR gain, germline | 1 | 71 % | 71 % | 71 % | 71 % | 0 % | 63 % |
| LDLR gain, somatic | 1 | 7 % | 7 % | 7 % | 7 % | 0 % | 5 % |
| EGFR amplification with EGFRvIII | 28 | 76 % | 66 % | 63 % | 88 % | 78 % | see 4.6 |
| Chromosome 7 gain | 66 | 34 % | 26 % | 26 % | 75 % | 0 % | 0 % |
| 3p loss | 14 | 49 % | 49 % | 49 % | 45 % | 5 % | 100 % |
| ERBB2 amplification, subclonal | 27 | 79 % | 79 % | 79 % | 77 % | 39 % | 99 % |
| PTEN heterozygous deletion | 9 | 34 % | 34 % | 34 % | 31 % | 6 % | 100 % |

What became of each event (exact purity; see 4.2):

| Event | Other: n | found | filtered | missed | Noisy: n | found | filtered | missed |
|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 91 | 74 | 0 | 17 | 9 | 1 | 4 | 4 |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 86 | 77 | 0 | 9 | 14 | 1 | 9 | 4 |
| EGFR amplification | 87 | 57 | 30 | 0 | 13 | 0 | 13 | 0 |
| MET amplification | 87 | 87 | 0 | 0 | 13 | 1 | 12 | 0 |
| BRCA2 deletion, germline | 85 | 85 | 0 | 0 | 15 | 0 | 2 | 13 |
| BRCA2 deletion, somatic | 90 | 19 | 0 | 71 | 10 | 0 | 0 | 10 |
| LDLR gain, germline | 87 | 71 | 0 | 16 | 13 | 0 | 1 | 12 |
| LDLR gain, somatic | 94 | 7 | 0 | 87 | 6 | 0 | 0 | 6 |
| EGFR amplification with EGFRvIII | 89 | 62 | 27 | 0 | 11 | 1 | 10 | 0 |
| Chromosome 7 gain | 88 | 26 | 16 | 46 | 12 | 0 | 2 | 10 |
| 3p loss | 82 | 47 | 0 | 35 | 18 | 2 | 4 | 12 |
| ERBB2 amplification, subclonal | 80 | 78 | 0 | 2 | 20 | 1 | 17 | 2 |
| PTEN heterozygous deletion | 90 | 34 | 0 | 56 | 10 | 0 | 0 | 10 |

Samples without raised noise, exact purity, by purity bin:

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 40 % (25) | 94 % (35) | 100 % (31) |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 70 % (27) | 97 % (30) | 100 % (29) |
| EGFR amplification | 70 % (33) | 55 % (22) | 69 % (32) |
| MET amplification | 100 % (28) | 100 % (30) | 100 % (29) |
| BRCA2 deletion, germline | 100 % (32) | 100 % (24) | 100 % (29) |
| BRCA2 deletion, somatic | 0 % (21) | 9 % (35) | 47 % (34) |
| LDLR gain, germline | 85 % (34) | 82 % (28) | 76 % (25) |
| LDLR gain, somatic | 3 % (31) | 7 % (28) | 11 % (35) |
| EGFR amplification with EGFRvIII | 75 % (32) | 64 % (33) | 71 % (24) |
| Chromosome 7 gain | 3 % (38) | 43 % (21) | 55 % (29) |
| 3p loss | 14 % (29) | 60 % (25) | 100 % (28) |
| ERBB2 amplification, subclonal | 92 % (26) | 100 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 3 % (35) | 43 % (28) | 78 % (27) |

- **Changes of one or two exons and of one copy become visible.** The
  germline deletion of two BRCA2 exons is found in all 85 samples without
  raised noise, the germline gain of one LDLR exon in 71 of 87. The losses
  of one copy of 3p and PTEN are found in 100 % and 78 % of the runs above
  a purity of 0.54, the gain of chromosome 7 in 55 %.
- **The EGFR amplifications are lost to `recurrent`.** All 87 EGFR
  amplifications of samples without raised noise are found by some call,
  but 30 only by calls flagged `recurrent`, and so are 27 of the 89 with
  EGFRvIII: the gain of chromosome 7 is called more often, so all three
  EGFR gains of a run are called and match (4.7). 16 gains of chromosome 7
  are lost the same way.
- **Purity moves calls across the neutral band.** Changes of one copy at
  low purity can be significant with levels between −0.25 and 0.20, the
  neutral band of the classes (D§10): their calls are dropped as neutral
  without purity, and kept as `gain` or `loss` with it. The kept gains of
  chromosome 7 make more EGFR amplifications `recurrent`: the gain of
  chromosome 7 is found in 34 % of the runs without purity and 26 % with
  the pathologist's or the exact purity, and the EGFR amplification in 64,
  61 and 57 %.
- **Classes.** With the exact purity, 17 of the 49 losses of 3p found and
  13 of the 34 losses of PTEN are classed `deep_deletion` (the winner's
  curse of 4.4); with the pathologist's purity, 91 to 100 % of the
  homozygous deletions and amplifications get their class (35 to 100 %
  without purity).
- **False calls**: 0.047 per sample without purity, 0.049 with it (4 to
  5 % of the samples with any); 39 single targets and 74 to 78 genes or
  pieces of genes (median 4 targets). The 53 samples whose estimated noise
  factor lies between 1.5 and 2 get 0.28 false calls each, against 0.03 to
  0.08 below 1.5. ifCNV 0.2: 0.007.

## 6. GC correction

The calibrated runs again, without `--fasta` (exact purity): CDKN2A is
found in 37 % of the runs, as with the correction; MET in 77 % against
76 %; EGFR in 79 % against 83 %; ERBB2 in 62 % against 58 %; PTEN in 7 %
against 6 %. False calls: 0.044 against 0.047 per sample.

- The GC correction does not explain the low detection of CDKN2A, whose
  exons are rich in GC (median GC 0.69).
- It removes 0.089 in log2 (12 % of the expected shift) from the targets of
  ERBB2 in the sample that carries its amplification, and nothing on
  average in the other samples: the 27 GC-rich targets of ERBB2 make up
  27 % (median) of the rolling window of the GC trend around each of them
  (D§6), and move its median. The other changes lose 1 to 4 % of their
  shift.

## 7. Comparison with ifCNV 0.2

- At the calibrated noise, ifCNV 2 finds more changes than ifCNV 0.2 for
  every event that either finds: two to four times as many homozygous
  deletions and amplifications of MET and ERBB2, and germline changes of
  one or two exons, which ifCNV 0.2 does not report. Neither finds the
  somatic gain of one LDLR exon, and ifCNV 2 finds the gain of chromosome 7
  in 1 % of the runs.
- At half noise, ifCNV 0.2 finds more EGFR amplifications (82 % of the runs
  against 57 to 64 %; 78 % against 63 to 76 % with EGFRvIII): the misses of
  ifCNV 2 are flagged `recurrent` (5) or `noisy`.
- ifCNV 0.2 makes two fifths as many false calls at the calibrated noise
  (0.019 per sample) and a seventh at half noise (0.007), with no control
  of their rate. It reports genes with a ratio, without bounds within the
  gene, copy numbers or classes.

## 8. Comparison with CNVkit

### 8.1 Changes found at the defaults of CNVkit

Share of the 100 runs; ifCNV 2 with the pathologist's purity (its calls
hardly depend on the purity, 4.1). Every CNVkit call passes. A change is
found when calls cover half of it, however far they extend: the calls of
CNVkit that find CDKN2A extend over MTAP in every run, and those that find
the losses of 3p and PTEN extend over the other gene of their chromosome
in 75 to 79 % of the runs at the calibrated noise (33 to 50 % at half
noise; 8.3). The units of ifCNV 2 have the bounds of these changes in 99
to 100 % of the runs (4.6).

| Event | Targets | ifCNV 2 | CNVkit, no purity | CNVkit, pathologist | CNVkit, exact | CNVkit + bintest |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 37 % | 44 % | 60 % | 60 % | 45 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 14 | 54 % | 95 % | 99 % | 99 % | 95 % |
| EGFR amplification | 28 | 84 % | 100 % | 99 % | 100 % | 100 % |
| MET amplification | 20 | 76 % | 90 % | 94 % | 93 % | 90 % |
| BRCA2 deletion, germline | 2 | 41 % | 2 % | 13 % | 10 % | 19 % |
| BRCA2 deletion, somatic | 2 | 1 % | 4 % | 11 % | 7 % | 8 % |
| LDLR gain, germline | 1 | 8 % | 8 % | 13 % | 16 % | 11 % |
| LDLR gain, somatic | 1 | 0 % | 5 % | 13 % | 13 % | 5 % |
| EGFR amplification with EGFRvIII | 28 | 80 % | 100 % | 100 % | 100 % | 100 % |
| Chromosome 7 gain | 66 | 1 % | 50 % | 69 % | 74 % | 50 % |
| 3p loss | 14 | 9 % | 25 % | 45 % | 41 % | 25 % |
| ERBB2 amplification, subclonal | 27 | 58 % | 79 % | 87 % | 90 % | 79 % |
| PTEN heterozygous deletion | 9 | 6 % | 15 % | 33 % | 27 % | 15 % |

At half noise:

| Event | ifCNV 2 | CNVkit, no purity | CNVkit, pathologist | CNVkit, exact | CNVkit + bintest |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 75 % | 39 % | 69 % | 68 % | 46 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 78 % | 97 % | 100 % | 100 % | 97 % |
| EGFR amplification | 61 % | 100 % | 100 % | 100 % | 100 % |
| MET amplification | 88 % | 99 % | 99 % | 99 % | 99 % |
| BRCA2 deletion, germline | 85 % | 1 % | 11 % | 5 % | 78 % |
| BRCA2 deletion, somatic | 19 % | 1 % | 10 % | 1 % | 19 % |
| LDLR gain, germline | 71 % | 0 % | 11 % | 3 % | 17 % |
| LDLR gain, somatic | 7 % | 1 % | 10 % | 3 % | 6 % |
| EGFR amplification with EGFRvIII | 66 % | 100 % | 100 % | 100 % | 100 % |
| Chromosome 7 gain | 26 % | 58 % | 80 % | 95 % | 58 % |
| 3p loss | 49 % | 28 % | 54 % | 48 % | 28 % |
| ERBB2 amplification, subclonal | 79 % | 86 % | 92 % | 96 % | 86 % |
| PTEN heterozygous deletion | 34 % | 18 % | 37 % | 29 % | 18 % |

Calibrated noise, by purity (ifCNV 2 and CNVkit with the pathologist's
purity; all samples):

| Event | ifCNV 2: 0.20-0.37 | 0.37-0.54 | 0.54-0.70 | CNVkit: 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 % | 24 % | 75 % | 52 % | 54 % | 72 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 12 % | 66 % | 82 % | 97 % | 100 % | 100 % |
| EGFR amplification | 78 % | 88 % | 89 % | 100 % | 96 % | 100 % |
| MET amplification | 69 % | 76 % | 82 % | 84 % | 97 % | 100 % |
| BRCA2 deletion, germline | 53 % | 37 % | 32 % | 28 % | 7 % | 3 % |
| BRCA2 deletion, somatic | 0 % | 0 % | 2 % | 5 % | 16 % | 10 % |
| LDLR gain, germline | 11 % | 3 % | 10 % | 21 % | 6 % | 10 % |
| LDLR gain, somatic | 0 % | 0 % | 0 % | 15 % | 21 % | 5 % |
| EGFR amplification with EGFRvIII | 76 % | 89 % | 75 % | 100 % | 100 % | 100 % |
| Chromosome 7 gain | 0 % | 0 % | 3 % | 62 % | 65 % | 81 % |
| 3p loss | 3 % | 0 % | 23 % | 35 % | 43 % | 57 % |
| ERBB2 amplification, subclonal | 40 % | 48 % | 79 % | 70 % | 94 % | 95 % |
| PTEN heterozygous deletion | 0 % | 8 % | 11 % | 35 % | 19 % | 48 % |

### 8.2 False calls

False calls per sample (all calls of CNVkit pass); noisy samples: simulated
noise factor of 2 or more.

| Condition | Calibrated: per sample | Samples with any | Other samples | Noisy samples | Half noise: per sample | Samples with any | Other samples | Noisy samples |
|---|---|---|---|---|---|---|---|---|
| ifCNV 2 (pathologist) | 0.047 | 4 % | 0.048 | 0.037 | 0.049 | 5 % | 0.049 | 0.050 |
| ifCNV 0.2 | 0.019 | 2 % | 0.012 | 0.063 | 0.007 | 1 % | 0.002 | 0.040 |
| CNVkit, no purity | 2.252 | 84 % | 1.644 | 6.507 | 0.642 | 38 % | 0.335 | 2.793 |
| CNVkit, pathologist | 4.698 | 88 % | 4.197 | 8.203 | 2.708 | 63 % | 2.361 | 5.133 |
| CNVkit, exact | 4.054 | 93 % | 3.479 | 8.077 | 1.758 | 66 % | 1.340 | 4.680 |
| CNVkit + bintest | 3.211 | 85 % | 1.749 | 13.447 | 4.311 | 82 % | 2.767 | 15.120 |

- CNVkit sets no rate of false calls: its calls are segments whose level
  passes fixed thresholds of log2 (−0.25 and 0.2 without purity), whatever
  their noise. At the calibrated noise, a target's noise has a median SD of
  0.24 in log2, and a mean over a few targets often passes 0.2.
- Its purity calls make more false calls than its threshold calls. `call
  -m clonal` rounds the copy number of the pure tumour, so that at a purity
  p a level below log2(1 − p/4) is a loss and above log2(1 + p/4) a gain:
  −0.11 and +0.10 at a purity of 0.30, against −0.25 and +0.2 without
  purity.
- The noisy samples, which ifCNV 2 flags `noisy`, get 2.8 to 15.1 false
  calls each from CNVkit at the two noises.

### 8.3 How CNVkit segments this panel

Each chromosome of the panel is one unit of CBS (3.5), and `fix` drops 20
targets in every run for their GC (outside 0.3-0.7): BRAF_E1, BRCA2_E12,
CDKN2A_E1, CDKN2B_E1, CDKN2B_E2, EGFR_E1, ERBB2_E1, FGFR3_E2, FGFR3_E5,
FGFR3_E18, KRAS_E5, LDLR_E1, PTEN_E3 and six exons of RB1 (E1, E4, E6, E9,
E10, E15); ALK_E1 in 1 run. On chromosome 9, the 14 targets of MTAP,
CDKN2A and CDKN2B are 11 bins.

The segment of CNVkit that covers most of each change (`.call.cns`,
no purity; `benchmarks/cnvkit_segments.py`, whose outputs are
`cnvkit_segments_calibrated_noise.md` and `cnvkit_segments_half_noise.md`):

| Event | Targets of the change | Targets of the segment, calibrated (range) | Exact bounds | Half noise (range) | Exact bounds |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 12 (12-12) | 0 % | 12 (12-12) | 0 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 14 | 12 (12-12) | 0 % | 12 (12-12) | 0 % |
| BRCA2 deletion, germline | 2 | 53 (26-53) | 0 % | 53 (53-53) | 0 % |
| 3p loss | 14 | 34 (9-34) | 5 % | 34 (8-34) | 9 % |
| PTEN heterozygous deletion | 9 | 26 (9-26) | 4 % | 26 (6-26) | 9 % |
| Chromosome 7 gain | 66 | 64 (35-64) | 0 % | 64 (34-64) | 0 % |

- **CDKN2A is never set apart from MTAP.** In every run, at both noises,
  the segment that holds the CDKN2A deletion spans the 8 targets of MTAP
  and the 4 of CDKN2A, at a median level of −0.21 (−0.82 when MTAP is
  deleted too). CNVkit finds CDKN2A in 44 % of the runs (no purity) when
  this segment passes −0.25, and then reports MTAP deleted too, which the
  event leaves intact; the loss of MTAP is studied as a marker of
  sensitivity to PRMT5 inhibitors [8].
- **The permutation test of CBS cannot split off a few bins.** For a
  segment of fewer than 200 markers, DNAcopy takes the *p* of a
  change-point from 10,000 permutations of its markers (`nmin`, `nperm`
  [15]). When k markers stand far from the n − k others, a permutation
  gives about as large a statistic only if it places the k markers next to
  each other on the circle of CBS, which happens with probability
  k!/((n − 1)···(n − k + 1)): a floor under the *p*, whatever the size of
  the change. At CNVkit's α of 10⁻⁴, 3 bins of the 11 of chromosome 9
  (floor 0.067), 2 of the 46 of chromosome 13 (BRCA2, 0.044) or 3 of the
  64 of chromosome 7 (0.0015) can never be split off.
  `benchmarks/cbs_short_changes.R` checks this on simulated series with a
  deletion of nine standard deviations: CBS splits off k markers of n only
  when the floor is below α (`cbs_short_changes.md`; 20 series of each
  size).

| n | k | Floor of the *p* | Split off at α = 10⁻⁴ | at α = 10⁻² |
|---|---|---|---|---|
| 11 | 3 | 0.067 | 0 % | 0 % |
| 33 | 3 | 0.006 | 0 % | 100 % |
| 33 | 4 | 0.00081 | 0 % | 100 % |
| 33 | 5 | 0.00014 | 65 % | 100 % |
| 33 | 6 | 3 × 10⁻⁵ | 100 % | 100 % |
| 66 | 3 | 0.0014 | 0 % | 100 % |
| 66 | 4 | 9.2 × 10⁻⁵ | 70 % | 100 % |

- **Whole chromosomes are tested as one level.** The gain of chromosome 7
  is one segment of 64 bins, at a median level of 0.20 (0.23 at half
  noise), called when it passes 0.2: in 51 % of the runs (58 %). The 3p
  loss is diluted with PIK3CA (3q) and the loss of PTEN with FGFR2 (one
  segment of chromosome 10). `bintest` adds calls of one bin, and finds
  78 % of the germline deletions of two BRCA2 exons at half noise, with
  4.3 false calls per sample.

### 8.4 At the false-call rate of ifCNV 2

CNVkit calls (no purity) kept when the *p* of their segment (`p_ttest`) or
its absolute log2 ratio reaches the weakest threshold that leaves no more
false calls per sample than ifCNV 2 (3.6).

| Event | ifCNV 2 | CNVkit, no threshold | CNVkit, *p* ≤ 6.7 × 10⁻⁸ | CNVkit, \|log2\| ≥ 0.989 |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 37 % | 44 % | 0 % | 0 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 54 % | 95 % | 8 % | 33 % |
| EGFR amplification | 84 % | 100 % | 95 % | 67 % |
| MET amplification | 76 % | 90 % | 68 % | 26 % |
| BRCA2 deletion, germline | 41 % | 2 % | 0 % | 0 % |
| BRCA2 deletion, somatic | 1 % | 4 % | 0 % | 0 % |
| LDLR gain, germline | 8 % | 8 % | 0 % | 0 % |
| LDLR gain, somatic | 0 % | 5 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 80 % | 100 % | 97 % | 74 % |
| Chromosome 7 gain | 1 % | 50 % | 36 % | 0 % |
| 3p loss | 9 % | 25 % | 4 % | 0 % |
| ERBB2 amplification, subclonal | 58 % | 79 % | 48 % | 3 % |
| PTEN heterozygous deletion | 6 % | 15 % | 0 % | 0 % |
| False calls per sample | 0.047 | 2.252 | 0.047 | 0.047 |

At half noise (ifCNV 2: 0.049 false calls per sample):

| Event | ifCNV 2 | CNVkit, no threshold | CNVkit, *p* ≤ 6.9 × 10⁻⁶ | CNVkit, \|log2\| ≥ 0.505 |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 75 % | 39 % | 0 % | 3 % |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 78 % | 97 % | 61 % | 76 % |
| EGFR amplification | 61 % | 100 % | 100 % | 100 % |
| MET amplification | 88 % | 99 % | 98 % | 95 % |
| BRCA2 deletion, germline | 85 % | 1 % | 0 % | 0 % |
| BRCA2 deletion, somatic | 19 % | 1 % | 0 % | 0 % |
| LDLR gain, germline | 71 % | 0 % | 0 % | 0 % |
| LDLR gain, somatic | 7 % | 1 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 66 % | 100 % | 99 % | 99 % |
| Chromosome 7 gain | 26 % | 58 % | 57 % | 0 % |
| 3p loss | 49 % | 28 % | 16 % | 11 % |
| ERBB2 amplification, subclonal | 79 % | 86 % | 81 % | 64 % |
| PTEN heterozygous deletion | 34 % | 18 % | 5 % | 8 % |
| False calls per sample | 0.049 | 0.642 | 0.049 | 0.049 |

- The two scores keep different calls. The *p* of a segment favours long
  segments, whatever their level: it keeps the gain of chromosome 7 (64
  bins) and drops CDKN2A (a segment of 11 bins at −0.2). The level favours
  high copy numbers at high purity: it drops the gain of chromosome 7 and
  the subclonal ERBB2. Neither keeps a change of one or two exons.
- At this rate, ifCNV 2 finds more of the changes of one gene of few
  targets or of one copy (CDKN2A, BRCA2, LDLR, 3p, PTEN), of the 9p21
  deletion of three genes, and of MET and ERBB2 at the calibrated noise; CNVkit more of EGFR, of EGFRvIII and of
  the gain of chromosome 7, and of MET and ERBB2 at half noise. The EGFR
  amplifications that ifCNV 2 misses are flagged `recurrent` or `noisy`
  (4.7, 5): with the calls of any flag, ifCNV 2 finds EGFR in 100 % of the
  samples without raised noise at both noises.

### 8.5 Classes and copy numbers

Share of the changes found whose class is that of their true copy number
(number found in brackets), calibrated noise. CNVkit: the class of the copy
number it calls.

| Event | True class | ifCNV 2, pathologist | ifCNV 2, exact | CNVkit, no purity | CNVkit, pathologist | CNVkit, exact |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 100 % (37) | 100 % (37) | 0 % (44) | 25 % (60) | 3 % (60) |
| MTAP, CDKN2A, CDKN2B homozygous deletion | deep_deletion | 93 % (54) | 100 % (54) | 28 % (95) | 69 % (99) | 88 % (99) |
| EGFR amplification | amplification | 100 % (84) | 100 % (83) | 89 % (100) | 96 % (99) | 99 % (100) |
| MET amplification | amplification | 99 % (76) | 100 % (76) | 70 % (90) | 93 % (94) | 92 % (93) |
| BRCA2 deletion, germline | loss | 7 % (41) | 0 % (41) | 100 % (2) | 77 % (13) | 90 % (10) |
| ERBB2 amplification, subclonal | amplification | 93 % (58) | 100 % (58) | 29 % (79) | 67 % (87) | 60 % (90) |
| 3p loss | loss | 33 % (9) | 11 % (9) | 100 % (25) | 60 % (45) | 83 % (41) |
| PTEN heterozygous deletion | loss | 50 % (6) | 0 % (6) | 100 % (15) | 79 % (33) | 93 % (27) |
| Chromosome 7 gain | gain | 0 % (1) | – | 100 % (50) | 61 % (69) | 92 % (74) |

Median absolute error of the copy number (calibrated noise):

| Event | True | ifCNV 2, pathologist | ifCNV 2, exact | CNVkit, pathologist | CNVkit, exact |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.00 | 0.00 | 1.07 | 1.25 |
| MTAP, CDKN2A, CDKN2B homozygous deletion | 0 | 0.08 | 0.00 | 0.00 | 0.06 |
| EGFR amplification | 10 | 3.47 | 0.64 | 3.51 | 1.19 |
| MET amplification | 6 | 1.51 | 0.50 | 1.75 | 0.86 |
| ERBB2 amplification, subclonal | 5 | 1.01 | 0.54 | 1.48 | 1.18 |
| 3p loss | 1 | 0.63 | 0.23 | 0.43 | 0.28 |
| PTEN heterozygous deletion | 1 | 0.17 | 0.43 | 0.41 | 0.35 |

- CNVkit classes CDKN2A by the level of its segment, which MTAP dilutes:
  1.07 copies of error with the pathologist's purity, against 0.00 for
  ifCNV 2.
- The losses of one copy that CNVkit finds (BRCA2, 3p, PTEN) are found
  mostly by segments of their whole chromosome (8.3), whose level the
  other genes dilute: corrected for purity, it rounds to one copy. ifCNV 2
  corrects the shift of the changed gene itself, with the winner's curse
  of 4.4, and reads germline changes as somatic (4.5).

### 8.6 What the comparison does not show

- **The noise model is that of ifCNV 2** (Gaussian in log2, offsets of
  genes, noise correlated along genes): its tests are built for it. CNVkit
  models no gene offset, and its spread comes from the reference.
- **CNVkit is run as for amplicons**, without the off-target reads its
  hybrid-capture protocol uses: here, every chromosome of the panel holds
  fewer than 102 bins, so CNVkit segments it whole and its permutation test
  cannot split off a few bins (8.3). With off-target bins, CBS would have
  hundreds of markers per arm and the hybrid *p* of DNAcopy.
- **Its reference holds the tumours of the run**, each sample included in
  its own, as `batch -n` with the same BAM files would; CNVkit recommends a
  reference of normal samples [2]. ifCNV 2 is built for this intra-run
  reference.
- **Every CNVkit call passes**: it has no filter of noisy samples or of
  recurrent calls, and its purity call assumes clonal changes.
- **The matched thresholds are chosen on the runs they are evaluated on**,
  which favours CNVkit, and on its calls without purity.

## 9. Interpretation

**Detection follows the shift of the level.** The purity sets the shift of
a somatic change, and the noise of the sample sets what can be seen of it.
A homozygous deletion at a purity of 0.20 shifts the level by −0.32, as a
loss of one copy at a purity of 0.40 (3.3): CDKN2A (4 targets) is found in
4 % of the samples below a purity of 0.37, and in 84 % above 0.54 (4.3). At
the calibrated noise (σ_t = 0.237 per target, correlated along genes), the
somatic changes of one copy are missed in 91 to 100 % of the runs, the
germline ones in 59 % (two exons of BRCA2) and 92 % (one exon of LDLR).
Halving the noise brings the deletions of CDKN2A, of 9p21 and of 3p, the
germline deletion of two BRCA2 exons and the amplifications of MET and
ERBB2 to 100 % of the samples without raised noise above a purity of 0.54;
PTEN to 78 %, the gain of chromosome 7 to 55 % and the somatic deletion of
two BRCA2 exons to 47 % (section 5).

**Genes as units help focal changes and cost changes of several genes.**
Each gene is tested alone, with its own level and degrees of freedom and
Bonferroni over the units of the sample, and adjacent units in the same
state are merged only once each is called (D§10). A focal change that fills
a gene is no longer diluted in a longer segment: MET is found in 76 % of the
runs against 60 % with `17a67be`, ERBB2 in 58 % against 38 %, CDKN2A in
37 % against 34 % (4.1). A change of several genes must pass the test of
each gene: the 9p21 deletion of three genes is found in 54 % against 72 %,
the gain of chromosome 7 in 1 % against 34 % (26 % against 75 % at half
noise). On a panel that covers whole arms, the tests of arms gather such
changes (D§9); this panel covers none.

**Purity changes the class and the copy number, not the calls.** The three
purity conditions find the same changes (4.1). With the pathologist's
estimate, 93 to 100 % of the homozygous deletions and amplifications get
their class, against 48 to 99 % without purity (4.4). An error on the
purity scales the copies above 2 by p/p̂, which matters more for the copy
number of amplifications than for their class.

**Germline changes read as somatic.** The somatic profile corrects every
level as if the change were in the tumour cells only: with the exact
purity, the 41 germline deletions of two BRCA2 exons found are all classed
`deep_deletion`, and the 8 germline gains of one LDLR exon `amplification`
(4.5). A deletion whose level is below log2(1 − p) cannot come from the
tumour cells alone, which could be flagged; gains have no such bound.

**Losses of one copy found at low power overshoot.** At the calibrated
noise, a loss of one copy is significant only when the noise adds to its
shift, and the correction for purity divides the excess by the purity [14]:
with the exact purity, 8 of the 9 losses of 3p found and the 6 losses of
PTEN are classed `deep_deletion` (4.4). Halving the noise reduces the
excess: 17 of 49 and 13 of 34 (section 5).

**False calls are near their target rate, but take the classes that matter
most.** 4 % of the samples get a false `PASS` call (0.047 per sample), for
5 % aimed at (6 % with `17a67be`; 4.8). Corrected for purity, a chance
deviation becomes `deep_deletion` or `amplification` (99 % of the false
calls with the exact purity), and its interval of copy number does not set
it apart from a true one.

**The noise factor near the `noisy` threshold.** The samples whose
estimated noise factor lies between 1.5 and 2 get 0.31 false calls each,
about six times the rate of the samples below 1.5 (0.04 to 0.06; 0.28
against 0.03 to 0.08 at half noise; 4.8, section 5). Their tests take a
noise too low by the ratio of the true factor to its estimate. The
threshold of 2 is a cut on an estimate: flagging the samples whose estimate
is close to it, or tests that account for the uncertainty of the factor,
could remove these calls (not tested).

**`recurrent` removes the changes that tumours share.** The filter was
meant for artefacts repeated across samples, such as an allele dropout
under a primer (D§10). In the somatic profile, it also removes the changes
that the tumours of a run share. Here, the three EGFR gains of each run
match once genes are units: the filter removes 5 of the 87 EGFR
amplifications of samples without raised noise at the calibrated noise, and
30 of 87 at half noise, where the gain of chromosome 7 is called more often
(4.7, section 5). In a run of glioblastomas, where EGFR is amplified in
about 30 % of the tumours [12], about 7 samples of 24 would carry it.

**GC.** The correction does little on average, but its rolling median
follows a large change that makes up a good part of a range of GC, as
ERBB2 here: it removes 12 % of its shift (section 6). Fitting the trend
without the targets of the genes far from the run could avoid it (not
tested).

**CNVkit.**

- At its defaults, CNVkit calls a segment when its level passes fixed
  thresholds of log2, whatever the noise of the sample. On this panel, it
  finds more of the somatic changes than ifCNV 2, and makes 2.3 to 4.7
  false calls per sample (8.1, 8.2).
- Its segmentation cannot set apart a change of a few bins on a panel this
  small. CNVkit segments whole chromosomes when they hold 101 bins or fewer,
  and CBS takes the *p* of a breakpoint from permutations, whose floor is
  above α = 10⁻⁴ for 2 or 3 bins of a chromosome of this panel (8.3).
  CDKN2A is never set apart from MTAP. The calls that find the losses of
  3p and PTEN extend over the other gene of their chromosome in 75 to 79 %
  of the runs. The deletions of two BRCA2 exons are found by calls of the
  whole chromosome 13, or by `bintest`, which finds 78 % of the germline
  ones at half noise with 4.3 false calls per sample.
- At the false-call rate of ifCNV 2, the two tools differ by what they
  pool. The *p* of a CNVkit segment favours long segments: CNVkit finds the
  EGFR amplifications, with or without EGFRvIII, and the gain of chromosome
  7 more often. The units of ifCNV 2 find the changes of one gene of few
  targets or of one copy, and the 9p21 deletion, more often, as well as MET
  and ERBB2 at the calibrated noise (8.4). The gain of chromosome 7 (1 %
  against 36 %) is the cost of testing genes one by one on a panel that
  covers no arm.

## 10. Limits

- The noise model is that of ifCNV 2 itself (Gaussian noise in log2,
  correlated along genes, with gene offsets), with parameters measured on
  one run of ifCNV 0.2 captured by amplicons. Real tumour panels, captured
  by hybridisation and often from FFPE samples, may differ, in the noise of
  FFPE DNA as in the shape of the GC bias.
- The tumour cells are diploid outside the simulated changes (no
  whole-genome doubling, no other aneuploidy), each sample carries at most
  one event, and the purities are uniform between 0.20 and 0.70.
- Each run holds 13 events in 24 samples, more than a routine run would:
  the share of false calls among the calls of a class depends on this
  prevalence.
- The exact purity is a ceiling; the pathologist's estimate is modelled on
  one study of lung tumours [11].
- The transcripts of the panel have not been checked against a MANE
  release [3].
- CNVkit is given the simulated counts, not reads: its coverage step is
  replaced by depths computed from the counts, one bin per target, with no
  off-target bins. Its hybrid-capture protocol, with off-target bins, would
  give CBS hundreds of markers per arm (8.6).

## 11. Next steps

Decided after this benchmark:

1. **A germline panel of the same size**, with difficult changes, run with
   ifCNV 2, ifCNV 0.2 and CNVkit:
   [`docs/germline_panel_report.md`](germline_panel_report.md).
2. **Real data**: a run of exomes, from its count matrix; the validation
   against orthogonal measures of copy number remains a separate task.

Open questions raised by this report:

- whether `recurrent` stays a filter in the somatic profile, or becomes a
  flag that does not remove the call;
- a unit that gathers adjacent genes when the panel covers no arm (for
  example, the genes of a chromosome), with its share of α, for changes of
  several genes such as the gain of chromosome 7;
- a flag for deletions whose level is below log2(1 − p̂);
- a margin on the `noisy` threshold, or tests that account for the
  uncertainty of the noise factor;
- a GC trend fitted without the targets of the genes far from the run;
- the limit of detection of the somatic profile as a minimal purity (D§12),
  decided for later.

## 12. Reproduction

From the root of the repository, with ifCNV 2 installed, ifCNV 0.2 cloned
in `PATH_TO_IFCNV_0.2` (commit `cf11324`), and, for CNVkit, an environment
with `cnvkit==0.9.14` (here `PYTHON_CNVKIT`) and R with the Bioconductor
package DNAcopy:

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

```bash
PYTHON_CNVKIT benchmarks/cnvkit_tumour_panel.py tp_100 --workers 4
```

```bash
PYTHON_CNVKIT benchmarks/cnvkit_tumour_panel.py tp_100_half --workers 4
```

```bash
python benchmarks/cnvkit_operating_point.py tp_100 tp_100_half
```

```bash
python benchmarks/cnvkit_segments.py tp_100
```

```bash
python benchmarks/cnvkit_segments.py tp_100_half
```

```bash
Rscript benchmarks/cbs_short_changes.R > cbs_short_changes.md
```

Each simulation writes `tumour_panel.md`, `changes.tsv` (one row per change,
condition and run), `false_calls.tsv` (one row per sample, condition and
run) and one directory per run with its counts, targets, truth, purities and
the outputs of ifCNV 2. Each analysis writes `tumour_panel_analysis.md`.
`cnvkit_tumour_panel.py` writes `cnvkit.md`, `cnvkit_changes.tsv`,
`cnvkit_false_calls.tsv` and `cnvkit_dropped.tsv`, and the files of CNVkit
in the `cnvkit` directory of each run. The files of
`benchmarks/results/tumour_panel/` are the markdown outputs:

| File | Output |
|---|---|
| `calibrated_noise.md` | `tp_100/tumour_panel.md` |
| `calibrated_noise_analysis.md` | `tp_100/tumour_panel_analysis.md` |
| `half_noise.md` | `tp_100_half/tumour_panel.md` |
| `half_noise_analysis.md` | `tp_100_half/tumour_panel_analysis.md` |
| `no_gc_correction.md` | `tp_100_nofasta/tumour_panel.md` |
| `cnvkit_calibrated_noise.md` | `tp_100/cnvkit.md` |
| `cnvkit_half_noise.md` | `tp_100_half/cnvkit.md` |
| `cnvkit_operating_point_calibrated_noise.md` | `tp_100/cnvkit_operating_point.md` |
| `cnvkit_operating_point_half_noise.md` | `tp_100_half/cnvkit_operating_point.md` |
| `cnvkit_segments_calibrated_noise.md` | `tp_100/cnvkit_segments.md` |
| `cnvkit_segments_half_noise.md` | `tp_100_half/cnvkit_segments.md` |
| `cbs_short_changes.md` | the output of `cbs_short_changes.R` |

The runs are deterministic for a given seed and versions of the libraries
(the bootstrap of CNVkit is seeded per sample, and its CBS sets the seed of
R); the run times depend on the machine.

## References

1. Cabello-Aguilar S *et al.* ifCNV: A novel isolation-forest-based package
   to detect copy-number variations from various targeted NGS datasets. *Mol
   Ther Nucleic Acids* 2022;30:174-183.
   [doi:10.1016/j.omtn.2022.09.009](https://doi.org/10.1016/j.omtn.2022.09.009)
2. Talevich E, Shain AH, Botton T, Bastian BC. CNVkit: genome-wide copy
   number detection and visualization from targeted DNA sequencing. *PLoS
   Comput Biol* 2016;12:e1004873.
   [doi:10.1371/journal.pcbi.1004873](https://doi.org/10.1371/journal.pcbi.1004873);
   [CNVkit documentation](https://github.com/etal/cnvkit/blob/v0.9.14/doc/pipeline.rst)
   (`batch`, `call`, thresholds of the calls).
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
14. Zöllner S, Pritchard JK. Overcoming the winner's curse: estimating
    penetrance parameters from case-control data. *Am J Hum Genet*
    2007;80:605-615.
    [doi:10.1086/512821](https://doi.org/10.1086/512821)
15. Olshen AB, Venkatraman ES, Lucito R, Wigler M. Circular binary
    segmentation for the analysis of array-based DNA copy number data.
    *Biostatistics* 2004;5:557-572.
    [doi:10.1093/biostatistics/kxh008](https://doi.org/10.1093/biostatistics/kxh008);
    Venkatraman ES, Olshen AB. A faster circular binary segmentation
    algorithm for the analysis of array CGH data. *Bioinformatics*
    2007;23:657-663.
    [doi:10.1093/bioinformatics/btl646](https://doi.org/10.1093/bioinformatics/btl646);
    documentation of `segment` in DNAcopy (`nperm`, `p.method`, `nmin`):
    [`man/segment.Rd`](https://github.com/bioc/DNAcopy/blob/devel/man/segment.Rd).
16. CNVkit 0.9.14, source code:
    [`cnvlib/batch.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/batch.py),
    [`cnvlib/fix.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/fix.py),
    [`cnvlib/params.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/params.py),
    [`cnvlib/segmetrics.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/segmetrics.py),
    [`cnvlib/bintest.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/bintest.py),
    [`cnvlib/segmentation/cbs.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/segmentation/cbs.py)
    and
    [`skgenome/gary.py`](https://github.com/etal/cnvkit/blob/v0.9.14/skgenome/gary.py)
    (`by_arm`).
