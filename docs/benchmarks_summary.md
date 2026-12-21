# ifCNV 2: every benchmark run so far and its results

Status on 2026-12-21. Code: commit `947839e` of `SimCab-CHU/ifCNV2` (genes as
the units of the segmentation and of the calls), unless stated otherwise.
Everything is simulated: no test has yet been run on samples with known CNVs.

Sources: `docs/design.md` (D§*n*), `docs/methods.md` (M§*n*),
`docs/tumour_panel_report.md`, `docs/germline_panel_report.md`, and the
outputs of the benchmark scripts in `benchmarks/results/`.

## Contents

1. [Panel of normals](#1-panel-of-normals-pon_simulationpy)
2. [Noise model and target quality control](#2-noise-model-and-target-quality-control)
3. [Segmentation](#3-segmentation-segment_simulationpy)
4. [Single targets](#4-single-targets)
5. [Calls](#5-calls-call_simulationpy-offset_variance_simulationpy)
6. [Limits of detection](#6-limits-of-detection-lod_simulationpy)
7. [Simulated tumour panel](#7-simulated-tumour-panel-somatic-profile)
8. [Simulated ALS germline panel](#8-simulated-als-germline-panel-germline-profile)
9. [What is done, partial or missing](#9-what-is-done-partial-or-missing)
10. [Main lessons](#10-main-lessons)

---

## 1. Panel of normals (`pon_simulation.py`)

**Design.** Runs of n = 12, 24, 48 samples, Poisson counts, 300 targets on 10
chromosomes, depths 0.5-2. Eight abnormal samples per run (amplifications,
deletions of 1 to 5 targets, gains, extra noise, shallow sample, homozygous
deletion), each run with a null twin; 20 replicates (D§7).

| Share left out of the PoN | n = 12 | n = 24 | n = 48 |
|---|---|---|---|
| Amplification ×4, 20 targets | 1.00 | 1.00 | 1.00 |
| Deletion ×0.5, 1 or 3 targets | 0.00 | 1.00 | 1.00 |
| Gain ×1.5, 30 targets | 1.00 | 1.00 | 1.00 |
| Extra noise, SD 0.15 | 0.90 | 1.00 | 1.00 |
| Shallow sample (depth ×0.03) | 0.85 | 1.00 | 1.00 |
| Normal samples, abnormal run | 0.00 | 0.02 | 0.02 |
| Normal samples, null run | 0.39 | 0.29 | 0.25 |

- From 24 samples, every abnormal sample leaves the PoN. With 12, the minimum
  PoN size (6) keeps the two least abnormal.
- In a null run, a quarter to a third of the samples are left out, at little
  cost: a ratio against a median of m samples has SD σ√(1 + π/(2m)), 1.048 σ
  for m = 16.
- Time: 10.6 s for 384 samples × 20,000 targets.

## 2. Noise model and target quality control

### 2.1 Moderated variances (`noise_simulation.py`)

600 targets with target-specific extra-Poisson noise, 5 % hypervariable (3×),
3 % dropouts; 10 replicates (D§8). SD of the z-scores (1 when calibrated):

| n | Ordinary targets | Hypervariable, default (own variance) | Hypervariable, all moderated |
|---|---|---|---|
| 12 | 0.950 | 1.111 | 1.311 |
| 24 | 0.983 | 1.024 | 1.173 |
| 48 | 0.989 | 1.001 | 1.095 |

### 2.2 Isolation Forest for target QC: rejected

Same runs; share of targets flagged (D§8).

| n | Targets | Forest > 0.5 | Forest > 0.65 | q < 0.05 (kept rule) |
|---|---|---|---|---|
| 24 | ordinary, run without bad targets | 0.138 | 0.032 | 0.000 |
| 24 | hypervariable | 0.823 | 0.145 | 0.185 |
| 24 | dropout | 0.971 | 0.560 | 0.247 |

The forest's scores are relative to the run: at 0.65 it still flags 2.5-3 %
of healthy targets and catches 12-15 % of hypervariable ones. No target is
removed; hypervariable targets keep their own variance and are flagged.

## 3. Segmentation (`segment_simulation.py`)

**Design.** Amplicon panels of 599 targets: 15 genes of 8-20 exons, 1-4
overlapping amplicons per exon; noise correlated along genes (ρ = 0.85 within
exons, 0.3 between); gene offsets τ = 0, 0.07, 0.15, equal or spread; CNVs of
1, 2, 5, 20 targets; 10 runs per scenario; n = 12, 24, 48 (D§9).

**False breakpoints** (samples without CNV with at least one breakpoint,
α = 0.05):

| Model | Range over scenarios |
|---|---|
| Independent targets | 72-89 % |
| One ρ per class of pair | 21-30 % |
| ρ per pair, τ per gene (default) | 13-25 % (pooled 15-19 %) |
| Default, α = 0.01 | 3-13 % |
| Profiles drawn from the fitted model | 3.6-5.4 % |

The penalty is right for the model; the excess on simulated runs (3-4 × α) is
a gap between model and runs. Breakpoints are not an edge effect (253 of 367
are 6 targets or more from the end of their gene).

**Calibration of t** over whole genes: SD 1.00-1.08 (shared τ), 1.09-1.23
(spread τ); without the offset in the standard error, 2.2-4.5.

**CNVs found by the segmentation** (default, α = 0.05, no offsets):

| Targets | Loss | Gain |
|---|---|---|
| 1 | 0.88 | 0.40 |
| 2 | 1.00 | 0.46 |
| 5 | 1.00 | 0.90 |
| 20 | 1.00 | 1.00 |

Modelling the correlation helps short events (one-target losses 88 % against
72 % with independent targets). Gains fall as τ grows (one-target gains 0.40
at τ = 0, 0.22 at τ = 0.15).

## 4. Single targets

### 4.1 Isolation Forest against a z-test (`single_target_forest.py`)

387 targets with known variances, both calibrated at the same error rate
(α/3 per sample; D§10). Share of samples in which a target of expected
residual −d is called:

| d | 3.5 | 4 | 4.5 | 5 | 6 |
|---|---|---|---|---|---|
| Forest per sample, 100 trees of 256 targets (ifCNV 0.2) | 0.16 | 0.37 | 0.50 | 0.67 | 0.87 |
| Forest per sample, 500 trees | 0.18 | 0.38 | 0.43 | 0.65 | 0.91 |
| z-test, \|z\| > 4.09 | 0.28 | 0.46 | 0.66 | 0.82 | 0.97 |

A forest fitted on a whole run saturates (same score for every |z| from 3.5 to
12) and cannot be calibrated. Decision: z-test only.

### 4.2 Tail of the single-target test (`single_target_tail.py`)

Runs of 24 samples without CNV, τ = 0, 0.07, 0.15; 10 runs each. The prior
degrees of freedom d0 of the target variances grow with τ (7-16 at τ = 0,
22-94 at τ = 0.15), and p < 10⁻⁴ occurs 1.3-2.3 × too often at τ ≤ 0.07,
3.4-5.6 × at τ = 0.15; 0.7-1.8 × with each target's own degrees of freedom.
**Open** (task: fit the prior on the noise within genes).

## 5. Calls (`call_simulation.py`, `offset_variance_simulation.py`)

**Design.** The whole of `ifcnv call --profile germline` on the panels of
section 3; CNVs of 1, 2, 3, 5, 10 targets or whole genes, losses or gains;
20 runs per scenario; n = 12, 24, 48 (D§10).

**Samples without CNV with a call:**

| n | α = 0.05 | α = 0.01 |
|---|---|---|
| 12 | 0.094 | 0.042 |
| 24 | 0.111 | 0.038 |
| 48 | 0.089 | 0.037 |

About twice α, half of it from single targets (see 4.2). Before the
leave-one-out estimates for PoN members, samples outside the PoN got 4-9 × α.

**CNVs found** (call of the right type, reciprocal overlap ≥ 50 %):

| CNV | Loss, α = 0.05 | Gain, α = 0.05 | Loss, α = 0.01 | Gain, α = 0.01 |
|---|---|---|---|---|
| 1 target | 0.92 | 0.48 | 0.88 | 0.36 |
| 2 targets | 0.95 | 0.35 | 0.91 | 0.24 |
| 3 targets | 0.92 | 0.47 | 0.89 | 0.35 |
| 5 targets | 0.97 | 0.60 | 0.94 | 0.50 |
| 10 targets | 0.98 | 0.75 | 0.97 | 0.61 |
| Whole gene | 0.97 | 0.81 | 0.94 | 0.71 |

Genes as units find whole-gene gains more often than whole-chromosome
segmentation (0.81 against 0.72). Level tests with the offset variance
estimated on 10-40 members keep 0.90-1.02 × the nominal rate
(`offset_variance_simulation.py`). A run of 48 samples × 599 targets takes
about 1.7 s.

## 6. Limits of detection (`lod_simulation.py`)

**Design.** Runs of 24 samples, 240 exons of 1 or 3 targets, noise SD 0.15 or
0.25; one-copy CNVs of one exon inserted in a run whose power was predicted
without them; 1,280 exons (D§12).

| Predicted power | Mean predicted | Detected | Exons |
|---|---|---|---|
| 0-0.2 | 0.062 | 0.116 | 319 |
| 0.2-0.5 | 0.374 | 0.433 | 208 |
| 0.5-0.8 | 0.648 | 0.638 | 271 |
| 0.8-0.9 | 0.850 | 0.842 | 101 |
| 0.9-0.95 | 0.919 | 0.800 | 40 |
| 0.95-0.99 | 0.969 | 0.920 | 25 |
| 0.99-1 | 0.999 | 0.991 | 316 |

- Mean prediction within 0.02 for single-target exons, slightly low for exons
  of 3 targets.
- Exons predicted ≥ 0.95: 98.6 % detected.
- The curve is too steep near the single-target threshold (likely the
  uncertainty of the sample noise factor).
- No missed CNV got the status `negative`.

## 7. Simulated tumour panel (somatic profile)

**Design.** 100 runs of 24 tumours, 30 cancer genes (438 targets, one per
coding exon, hg38). Noise of a real ifCNV 0.2 run (σ 0.237, ρ 0.64, τ 0.072),
3 noisy samples per run, a GC curve per sample. 13 events per run, one per
sample. Purities 0.20-0.70, given as none, as a pathologist's estimate or
exact. ifCNV 0.2 and CNVkit 0.9.14 (`batch -m amplicon`, reference pooled
from the run) on the same counts. Calibrated noise and half noise. Full
report: `docs/tumour_panel_report.md`.

**Changes found** (share of runs; ifCNV 2 with the pathologist's purity;
CNVkit without purity; matched: CNVkit calls kept by a threshold on the *p* of
their segment, chosen on the same runs to give the false-call rate of
ifCNV 2):

| Event | Targets | ifCNV 2 | ifCNV 0.2 | CNVkit | CNVkit matched | ifCNV 2, half noise | CNVkit matched, half noise |
|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 37 % | 18 % | 44 % | 0 % | 75 % | 0 % |
| MTAP-CDKN2A-CDKN2B homozygous deletion | 14 | 54 % | 22 % | 95 % | 8 % | 78 % | 61 % |
| EGFR amplification, 10 copies | 28 | 84 % | 61 % | 100 % | 95 % | 61 % | 100 % |
| EGFR amplification with EGFRvIII | 28 | 80 % | 47 % | 100 % | 97 % | 66 % | 99 % |
| MET amplification, 6 copies | 20 | 76 % | 33 % | 90 % | 68 % | 88 % | 98 % |
| ERBB2 amplification, subclonal | 27 | 58 % | 14 % | 79 % | 48 % | 79 % | 81 % |
| Chromosome 7 gain | 66 | 1 % | 0 % | 50 % | 36 % | 26 % | 57 % |
| 3p loss | 14 | 9 % | 2 % | 25 % | 4 % | 49 % | 16 % |
| PTEN heterozygous deletion | 9 | 6 % | 3 % | 15 % | 0 % | 34 % | 5 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 1 % | 0 % | 4 % | 0 % | 19 % | 0 % |
| LDLR gain of 1 exon, somatic | 1 | 0 % | 0 % | 5 % | 0 % | 7 % | 0 % |
| BRCA2 deletion of 2 exons, germline | 2 | 41 % | 0 % | 2 % | 0 % | 85 % | 0 % |
| LDLR gain of 1 exon, germline | 1 | 8 % | 0 % | 8 % | 0 % | 71 % | 0 % |
| **False calls per sample** | | 0.047 | 0.019 | 2.25 | 0.047 | 0.049 | 0.049 |

- **ifCNV 2**: false calls at the target rate (0.047 per sample, 4 % of samples
  with any). Detection follows purity × copy number against noise (CDKN2A: 4,
  24 and 75 % in the three purity bins). Genes as units: MET 76 % (60 % with
  whole chromosomes), but multi-gene changes are tested gene by gene (chr7
  gain 1 % against 34 %).
- **Purity** changes the class and the copy number, not the calls: with the
  pathologist's estimate, 93-100 % of homozygous deletions and amplifications
  found get their class (48-99 % without). Germline changes are read as
  somatic (BRCA2 germline deletions classed `deep_deletion`).
- **`recurrent`** removes 6 % (calibrated) and 34 % (half noise) of the EGFR
  amplifications outside noisy samples, because three samples per run gain
  EGFR.
- **GC correction** removes 12 % of the expected shift of the ERBB2
  amplification (its 27 GC-rich targets move the rolling GC trend): ERBB2 is
  found in 58 % of the runs with the correction, 62 % without; the other
  changes lose 1 to 4 % of their shift.
- **Noisy samples whose factor is underestimated** carry the false calls:
  the 35 samples whose factor is estimated between 1.5 and 2 get 0.31 false
  calls each, against 0.04-0.06 below 1.5.
- **CNVkit at its defaults** finds more of each somatic change, but makes
  2.3-4.7 false calls per sample (0.6-4.3 at half noise; 84-93 % of samples
  with any), 74 % of them over a whole chromosome. It segments each chromosome
  of this panel whole (≤ 101 bins), and below 200 markers CBS takes the *p* of
  a breakpoint from permutations, whose floor k!/((n−1)···(n−k+1)) lies above
  α = 10⁻⁴ for 1 to 3 bins: it never separates CDKN2A from MTAP, nor a change
  of one or two exons.
- **At the same false-call rate**, ifCNV 2 finds more of the changes of one
  gene of few targets or of one copy; CNVkit more of EGFR, EGFRvIII and the
  chromosome 7 gain (and of MET and ERBB2 at half noise).

## 8. Simulated ALS germline panel (germline profile)

**Design.** 140 runs of 24 samples (12 women, 12 men), 31 ALS genes (445
targets, one per coding exon, hg38; the 27 genes in at least 6 of the 14
clinical panels compared by Dilliott *et al.* 2023, plus NEK1, ANXA11, KIF5A,
C9orf72). Same noise model as section 7. 14 kinds of change chosen to be hard
to call, 5 per run, each in 50 runs. ifCNV 2 (`--profile germline`),
ifCNV 0.2, and CNVkit 0.9.14 with the germline thresholds of its documentation
(−1.1, −0.4, 0.3, 0.7). Calibrated noise and half noise. **CNVkit was run at
the calibrated noise only** (half noise stopped at 60 of 140 runs).

| Event | Targets | ifCNV 2 | ifCNV 0.2 | CNVkit | CNVkit + bintest | CNVkit matched (*p* / level) | ifCNV 2, half noise | ifCNV 0.2, half noise |
|---|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 92 % | 0 % | 94 % | 94 % | 20 / 28 % | 96 % | 0 % |
| SOD1 deletion, whole gene | 5 | 58 % | 32 % | 100 % | 100 % | 0 / 26 % | 86 % | 52 % |
| SOD1 duplication, whole gene | 5 | 4 % | 8 % | 84 % | 84 % | 0 / 2 % | 82 % | 22 % |
| PFN1 duplication, whole gene | 3 | 4 % | 8 % | 0 % | 2 % | 0 / 0 % | 50 % | 18 % |
| ANG deletion (gene of one exon) | 1 | 8 % | 0 % | 94 % | 94 % | 0 / 36 % | 78 % | 0 % |
| TBK1 deletion of 1 exon | 1 | 60 % | 0 % | 0 % | 10 % | 0 / 0 % | 90 % | 0 % |
| OPTN duplication of 1 exon | 1 | 8 % | 0 % | 0 % | 4 % | 0 / 0 % | 62 % | 0 % |
| SPG11 duplication of 2 exons | 2 | 6 % | 0 % | 6 % | 10 % | 2 / 0 % | 70 % | 0 % |
| KIF5A deletion of its last 2 exons | 2 | 58 % | 0 % | 4 % | 28 % | 2 / 0 % | 96 % | 0 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 36 % | 0 % | 2 % | 2 % | 0 / 0 % | 82 % | 4 % |
| TARDBP deletion in 50 % of cells | 5 | 2 % | 0 % | 48 % | 48 % | 0 / 0 % | 30 % | 0 % |
| VCP deletion of 3 exons, noisy sample | 3 | 0 % | 0 % | 12 % | 30 % | 0 / 4 % | 0 % | 0 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 14 % | 0 % | 1 % | 13 % | 0 / 0 % | 14 % | 0 % |
| UBQLN2 deletion in a woman (X) | 1 | 0 % | 0 % | 64 % | 64 % | – | 0 % | 0 % |
| **False calls per sample (autosomes)** | | 0.057 | 0.024 | 1.68 | 2.96 | 0.057 | 0.055 | 0.007 |

Matched thresholds: *p* ≤ 1.7 × 10⁻⁷ or |log2| ≥ 1.095, chosen on the same
runs; X excluded.

**ifCNV 2: three causes of misses.**

- **A change within a gene is found when the segmentation cuts it out.** The
  deletion of one TBK1 exon is found in 92 % of the runs where it gets a unit
  of its own, 31 % otherwise. The segmentation cuts out the TBK1 exon in 48 %
  of the runs, the duplications of one or two exons in 2-4 % (54-72 % at half
  noise).
- **Small genes are tested with few degrees of freedom** (median 10.8 for one
  target to 15.7 for 16 or more): the variance of the gene offsets is
  measured on the 17 PoN members. The Bonferroni threshold rises from 3.5 to
  4.3-4.8 standard errors; the ANG deletion shifts its level by 3.4 (found in
  8 %).
- **A change shared by PoN members raises its own variance.** SETX (3
  carriers per run, 2.2 of them PoN members on average): found in 22 % of the
  carriers when one is in the PoN, 3 % when the three are. At half noise it
  is found in 88 % of the carriers, but `recurrent` removes 111 of the 132.

**Other results.**

- `noisy` removes the VCP deletion of the noisy sample (found in 42 % of the
  runs at half noise, always flagged).
- With one X target, no X dosage groups: women and men are compared, the X
  target has the SD of a mixture (0.64 against 0.25 for autosomal targets),
  the UBQLN2 deletion in a woman is never found, and no call is made on X.
- Limits of detection: for changes of one exon, 5, 33 and 66 % found for
  0.05, 0.33 and 0.66 predicted. In samples without change or raised noise,
  14 % of the exons reach 95 % for a one-copy deletion and none for a
  duplication (92 % and 28 % at half noise).
- False calls: 6 % of samples with at least one (0.057 per sample), 5 % at
  half noise, for α = 0.05.

**Limits of detection at the changed exons.** For each change, the
probability of a call that `lod.tsv` gives at its exons in its carrier
(deletion for a loss, duplication for a gain): median over the exons of the
change, then median over the runs (`benchmarks/lod_at_changes.py`, on the outputs of both series).

| Event | Exons | LoD, calibrated | Found | LoD, half noise | Found |
|---|---|---|---|---|---|
| ANG deletion (gene of one exon) | 1 | 0.10 | 8 % | 0.94 | 78 % |
| TBK1 deletion of 1 exon | 1 | 0.57 | 60 % | 1.00 | 90 % |
| OPTN duplication of 1 exon | 1 | 0.07 | 8 % | 0.69 | 62 % |
| CHCHD10 deletion of exon 1 | 1 | 0.34 | 36 % | 0.98 | 82 % |
| KIF5A deletion of its last 2 exons | 2 | 0.39 | 58 % | 0.99 | 96 % |
| SPG11 duplication of 2 exons | 2 | 0.09 | 6 % | 0.56 | 70 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 0.22 | 14 % | 0.94 | 14 % |
| PFN1 duplication, whole gene | 3 | 0.03 | 4 % | 0.44 | 50 % |
| VCP deletion of 3 exons, noisy sample | 3 | 0.01 | 0 % | 0.28 | 0 % |
| SOD1 deletion, whole gene | 5 | 0.22 | 58 % | 0.98 | 86 % |
| SOD1 duplication, whole gene | 5 | 0.04 | 4 % | 0.41 | 82 % |
| TARDBP deletion in 50 % of cells | 5 | 0.42 | 2 % | 1.00 | 30 % |
| ALS2 deletion of 10 exons | 10 | 0.25 | 92 % | 1.00 | 96 % |
| UBQLN2 deletion in a woman (X) | 1 | 0.01 | 0 % | 0.01 | 0 % |

- For changes of one exon, the LoD predicts the share found.
- For changes of several exons, it is conservative: it is the power for a
  change of the exon alone (ALS2: 0.25 per exon, found in 92 %).
- It is optimistic for the mosaic (it assumes one whole copy: TARDBP 1.00 at
  half noise, found in 30 %) and for the shared change, whose calls
  `recurrent` filters (SETX 0.94, 14 % `PASS`).
- It is low where nothing is found: the noisy sample and X.
- The LoD of a carrier is computed with its own CNV in the data.

**CNVkit (calibrated noise).**

- No chromosome of the panel has more than 101 bins, so each is segmented
  whole; the permutation floor of the *p* is 1 for one bin, 0.002-0.054 for
  two or three bins among 31-53: changes of one to three exons within a gene
  are diluted in their chromosome (segment level between −0.11 and +0.02).
- SOD1, ANG and TARDBP are alone on their chromosome in this panel, so their
  segment is the gene, called against fixed thresholds: hence 84-100 % for
  SOD1 and ANG, 48 % for the mosaic.
- 1.68 false calls per sample (72 % of samples with any; 5.7 per noisy
  sample), 82 % of them over a whole chromosome; chromosome 14 (ANG alone)
  0.31 per sample.
- It infers the sex from the one X target, wrongly for 20 % of the samples;
  it finds the UBQLN2 deletion mostly by taking the carrier for a man (30 of
  32), with the right copy number in 2 of 32.
- `fix` drops 20 targets with GC outside 0.3-0.7 in every run (CHCHD10 exons 1
  and 2, 4 of the 20 TBK1 exons, ...).
- At the false-call rate of ifCNV 2, it finds fewer of every change than
  ifCNV 2 but the ANG deletion (36 % against 8 %) and the deletion in the
  noisy sample (4 % against 0 %).

## 9. What is done, partial or missing

| Item | State |
|---|---|
| Sections 1-6 | Done (`docs/design.md`, `docs/methods.md`) |
| Gene segmentation and its benchmarks | Done (commit `947839e`) |
| Tumour panel with CNVkit | Done (`docs/tumour_panel_report.md`); CNVkit times measured while other benchmarks ran |
| Germline panel, ifCNV 2 and 0.2, both noises | Done (`docs/germline_panel_report.md`); times of the calibrated series measured while other benchmarks ran |
| Germline panel, CNVkit, calibrated noise | Done |
| Germline panel, CNVkit, half noise | Stopped at 60 of 140 runs, not summarized |
| Exome test | Waiting for the real count matrix |
| Validation on real data (ICR96, MLPA), spike-ins, dilutions | Not started |
| Somatic LoD as minimum purity per state | Not started |

## 10. Main lessons

1. **Error control works where the model holds.** False calls are at or near
   α on the realistic panels (0.047-0.057 per sample for α = 0.05), about
   twice α on the synthetic amplicon panels, where the single-target test is
   too liberal when gene offsets are large (4.2).
2. **The segmentation decides the small intragenic changes.** A change of one
   or two exons is found when it gets its own unit, rarely otherwise; one-exon
   duplications are rarely cut out at realistic noise.
3. **Small genes lack degrees of freedom**: their tests use an offset
   variance measured on ~17 PoN members. A pooled prior on the offset
   variance is the obvious next step.
4. **Shared changes hurt twice**: they raise their own variance when carriers
   are PoN members, and `recurrent` filters them (relatives, founder
   variants, frequent tumour changes).
5. **X needs the sex** when the panel has fewer than three X targets.
6. **The LoD per exon is usable**: well calibrated on average, slightly
   optimistic between 0.9 and 0.99.
7. **Against CNVkit**: CNVkit finds more at its defaults, at 30 to 100 × the
   false calls; at the same false-call rate, ifCNV 2 finds more of the changes of
   one to three exons and of single genes, CNVkit more of large
   amplifications, whole-chromosome changes and genes alone on their
   chromosome. On small panels CNVkit segments whole chromosomes, and its
   permutation *p* cannot isolate 1 to 3 bins.

## References

- Cabello-Aguilar S *et al.* ifCNV. *Mol Ther Nucleic Acids* 2022.
  [doi:10.1016/j.omtn.2022.09.009](https://doi.org/10.1016/j.omtn.2022.09.009)
- Talevich E *et al.* CNVkit. *PLoS Comput Biol* 2016;12:e1004873.
  [doi:10.1371/journal.pcbi.1004873](https://doi.org/10.1371/journal.pcbi.1004873)
- Venkatraman ES, Olshen AB. A faster circular binary segmentation
  algorithm. *Bioinformatics* 2007;23:657-663.
  [doi:10.1093/bioinformatics/btl646](https://doi.org/10.1093/bioinformatics/btl646)
- Dilliott AA *et al.* Clinical testing panels for ALS. *Amyotroph Lateral
  Scler Frontotemporal Degener* 2023;24:420-435.
  [doi:10.1080/21678421.2023.2173015](https://doi.org/10.1080/21678421.2023.2173015)
- CNVkit documentation, `call` thresholds:
  <https://github.com/etal/cnvkit/blob/master/doc/pipeline.rst>; `by_arm`:
  <https://github.com/etal/cnvkit/blob/v0.9.14/skgenome/gary.py>
