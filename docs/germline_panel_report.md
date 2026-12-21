# Simulated germline panel: report of the benchmark of the germline profile

This report gives the design, the results, their interpretation and the
reproduction of the benchmark of the germline profile of ifCNV 2 on a
simulated panel of genes of amyotrophic lateral sclerosis (ALS)
(`benchmarks/germline_panel_simulation.py`,
`benchmarks/germline_panel_analysis.py`), and of the comparison with
ifCNV 0.2 [1] and CNVkit [2] on the same counts
(`benchmarks/cnvkit_germline_panel.py`, `benchmarks/cnvkit_operating_point.py`,
`benchmarks/cnvkit_segments.py`). It mirrors the benchmark of the somatic
profile, [`docs/tumour_panel_report.md`](tumour_panel_report.md) (T§*n*
below refers to its section *n*), on a panel of the same size, with germline
changes chosen to be hard to call. A summary is in
[`docs/design.md`, section 14](design.md#14-simulated-germline-panel-germline-profile)
(D§*n* refers to section *n* of `docs/design.md`), and in Table 6 of
[`docs/methods.md`](methods.md). The outputs of the scripts, from which every
table here is copied, are in
[`benchmarks/results/germline_panel/`](../benchmarks/results/germline_panel/).

| | |
|---|---|
| ifCNV 2 | the package as of commit `947839e`, with the benchmark scripts of the commit that adds this report |
| ifCNV 0.2 [1] | commit `cf11324` of its repository |
| CNVkit [2] | 0.9.14 (PyPI), with R 4.3.3 and DNAcopy 1.76.0 [8] for its segmentation |
| Environment | Python 3.13.18, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, scikit-learn 1.10.0; Linux, 4 CPUs |
| Date | December 2026 |

## Contents

1. Summary
2. Question
3. Design
4. Results at the calibrated noise
5. Results at half noise
6. Comparison with ifCNV 0.2
7. Comparison with CNVkit
8. Interpretation
9. Limits
10. Next steps
11. Reproduction

## 1. Summary

- **Design.** 140 simulated runs of 24 samples, 12 women and 12 men, on a
  panel of 31 ALS genes (445 targets, one per coding exon, hg38). Each run
  holds five of 14 kinds of germline change chosen to be hard to call, so
  that each kind is in 50 runs. The noise is that of a real run, then half
  of it. ifCNV 2 (`--profile germline`), ifCNV 0.2 and CNVkit (`batch -m
  amplicon`, with the thresholds its documentation suggests for germline
  samples and a reference pooled from the run) are run on the same counts.
- **At the calibrated noise, ifCNV 2 finds most deletions of one copy and
  few duplications.** It finds the deletion of 10 exons in 92 % of the
  runs, that of the whole SOD1 (5 exons) in 58 %, those of one or two exons
  within a gene in 36 to 60 %, that of ANG, a gene of one exon, in 8 %; the
  duplications in 4 to 8 %, the deletion in half of the cells in 2 %. At
  half noise: 78 to 96 % for the same deletions, 50 to 82 % for the
  duplications, 30 % for the mosaic.
- **Three causes of misses.** A change within a gene is found when the
  segmentation cuts it out (92 % of the deletions of one TBK1 exon that are
  cut out, 31 % of the others), and the duplications of one or two exons
  are cut out in 2 to 4 % of the runs. Whole genes of few targets are
  tested with 11 to 16 degrees of freedom, because the variance of the gene
  offsets is measured on the 17 PoN members: the threshold rises from 3.5
  to 4.3-4.8 standard errors. A change shared by PoN members raises the
  variance it is tested against: the deletion carried by three samples of
  the run is found in 22 % of its carriers when one is in the PoN, 3 % when
  the three are.
- **Filters.** `recurrent` removes a change carried by three samples once
  their calls match (111 of the 132 carriers found at half noise); `noisy`
  removes the deletion in the noisy sample (the 21 found at half noise).
- **Chromosome X.** With one X target, ifCNV 2 forms no X dosage groups and
  compares the X of women and men: the deletion of UBQLN2 in a woman is
  never found, and no call is made on X.
- **Limits of detection.** For the changes of one exon, the probability of
  a call that `lod.tsv` predicts matches the share found (5, 33 and 66 %
  found for 0.05, 0.33 and 0.66 predicted). In the samples without a
  change and without raised noise, 14 % of the exons reach 95 % for a
  deletion of one copy at the calibrated noise, 92 % at half noise.
- **False calls.** 0.057 false `PASS` calls per sample (6 % of the samples
  with any) for α = 0.05; 0.055 at half noise; none on X.
- **ifCNV 0.2** calls whole genes: it finds the deletion of SOD1 and the
  duplications of SOD1 and PFN1 (8 to 32 % of the runs; 18 to 52 % at half
  noise), and none of the other changes but 4 % of the deletions of exon 1
  of CHCHD10 at half noise, with 0.024 false calls per sample.
- **CNVkit at its defaults** finds the changes of the three genes that are
  alone on their chromosome in this panel (SOD1, ANG, TARDBP: 48 to 100 %
  of the runs) and the deletion of 10 exons (94 %), few of the changes of
  one to three exons within a gene (0 to 12 %), which its segmentation
  cannot split off, and makes 1.7 false calls per sample (72 % of the
  samples with any). At the false-call rate of ifCNV 2, it finds fewer of
  every change but the deletions of ANG (36 % against 8 %) and of the noisy
  sample (4 % against 0 %). CNVkit was not run at half noise.

## 2. Question

The germline profile of ifCNV 2 calls changes of an integer number of
copies, gives each exon a limit of detection, and flags the calls it does
not trust (D§10, D§12). The benchmark asks:

- which germline changes, chosen hard to call, it finds on a panel of 31
  ALS genes with one target per coding exon, at the noise of a real run and
  at half of it;
- why it misses those it misses: the segmentation, the size of the gene,
  the noise of the sample, the filters;
- whether its limits of detection per exon predict what it finds;
- how many false calls it makes;
- how it compares with ifCNV 0.2 and with CNVkit on the same counts, at
  their defaults and at the same rate of false calls.

Only a simulation gives the truth for every target of every sample. The
validation on real samples, against orthogonal measures such as MLPA, is a
separate task.

## 3. Design

### 3.1 Panel

- **Genes.** The 27 genes that at least 6 of the 14 clinical ALS panels
  compared by Dilliott *et al.* include [3], and four that fewer of them
  include: NEK1, ANXA11, KIF5A and C9orf72, whose repeat expansion is
  tested by a separate assay [4] but whose coding exons are captured.
- **Targets.** One target per coding exon of the reference RefSeq
  transcript (MANE Select where it exists), padded by 20 bases on each
  side, on hg38: 445 targets, built as those of the tumour panel (T§3.1)
  from the RefSeq table and the genome of iGenomes [5]
  (`benchmarks/data/make_als_panel.py`, `benchmarks/data/als_panel_hg38.tsv`).
- **Genes of few exons.** ANG has one coding exon, PFN1 3, CHCHD10, NEFH,
  SIGMAR1 and TUBA4A 4, SOD1 and TARDBP 5; the largest, SPG11, has 40.
  UBQLN2, of one coding exon, is the only gene of chromosome X.
- **GC.** From 0.19 (NEK1 exon 36) to 0.78 (CHCHD10 exon 1); 20 targets
  lie outside 0.3-0.7.

### 3.2 Counts

The counts are those of the tumour panel (T§3.2): Poisson-lognormal [6],
with the noise of the example run of ifCNV 0.2, an amplicon panel (target
noise σ_t of median 0.237, correlated at 0.64 between neighbouring targets
of a gene; gene offsets τ_g of median 0.072; three samples of each run with
a noise factor of 2 to 3; a GC curve per sample [7]). Each run has 12 women
and 12 men: the mean count of a target is proportional to its copy number,
2 on the autosomes and on the X of women, 1 on the X of men. A change
present in a share f of the cells (a mosaic) gives f·c + (1 − f)·n copies,
c being the copy number of the cells that carry it and n the normal one.
`--noise-scale 0.5` halves σ_t and τ_g.

### 3.3 Changes

Fourteen kinds of change, most of them hard to call (`EVENTS` of
`germline_panel_simulation.py`). A deletion of one copy shifts the log2
ratio by −1, a duplication by +0.58.

| Kind | Targets | Copies | What makes it hard |
|---|---|---|---|
| ALS2 deletion of 10 exons | 10 consecutive of 33, at random | 1 | none: a reference |
| SOD1 deletion, whole gene | 5 | 1 | a gene of 5 exons |
| SOD1 duplication, whole gene | 5 | 3 | a duplication of a small gene |
| PFN1 duplication, whole gene | 3 | 3 | a duplication of a gene of 3 exons |
| ANG deletion, gene of one exon | 1 | 1 | a gene of one coding exon |
| TBK1 deletion of 1 exon | 1 of 20, at random | 1 | one exon within a gene |
| OPTN duplication of 1 exon | 1 of 13, at random | 3 | the duplication of one exon |
| SPG11 duplication of 2 exons | 2 consecutive of 40, at random | 3 | the duplication of two exons within a large gene |
| KIF5A deletion of its last 2 exons | 2 | 1 | at the end of a gene |
| CHCHD10 deletion of exon 1 | 1 | 1 | the exon of highest GC of the panel (0.78) |
| TARDBP deletion in 50 % of cells | 5 | 1.5 | a mosaic: log2 −0.42 |
| VCP deletion of 3 exons, noisy sample | 3 consecutive of 17, at random | 1 | in a sample of noise factor 2.5 |
| SETX deletion of 2 exons, in 3 samples | 2 consecutive of 24, at random | 1 | shared by three samples of the run (relatives, or a founder variant) |
| UBQLN2 deletion in a woman (X) | 1 | 1 | the only target of X |

Each run has five kinds, in turn (run *r* has kinds 5*r* to 5*r* + 4,
modulo 14), so that each kind is in 50 of the 140 runs. Each change is in
one sample of its run, but the shared deletion, in three. The carriers are
drawn among the samples, those of the kinds with a constraint first: the
carrier of the change in a noisy sample is one of the three noisy samples,
with a noise factor of 2.5, and that of UBQLN2 a woman.

### 3.4 Callers

ifCNV 2, for each run:

```text
ifcnv call -c counts.tsv -b targets.bed -o OUT --exon-field 1 --genome hg38 \
    --profile germline --fasta panel_gc.fa.gz --lod-level 0.95 --seed SEED \
    --no-vcf --no-report -q
```

All the other settings are the defaults: α = 0.05 per sample, shared by
Bonferroni between the breakpoints, the units and the single targets (the
panel covers no chromosome arm: F = 3; D§10). `noisy` flags the samples
whose estimated noise factor is above 2, `recurrent` the calls of the same
type in 3 samples or more, and `intermediate` (a flag that does not filter)
the calls whose copy number is more than 0.25 copies from the nearest
integer with a 95 % interval that excludes it, as a mosaic gives (D§10). `lod.tsv` gives, for each exon of
each sample, the probability of a call if the exon carried a deletion or a
duplication of one copy, and a status (D§12).

ifCNV 0.2 is run as on the tumour panel (T§3.5), at the defaults of its
command line.

CNVkit 0.9.14 is run as on the tumour panel (T§3.5: one bin per target, no
off-target bins, a reference pooled from the 24 samples of the run, `fix`,
CBS at α = 10⁻⁴, the `ci` filter, median centring), with two changes for
germline samples (`cnvkit_germline_panel.py`):

- the calls take the thresholds that CNVkit's documentation suggests for a
  germline or otherwise homogeneous sample, −1.1, −0.4, 0.3 and 0.7, in
  place of the defaults for tumours (−1.1, −0.25, 0.2, 0.7) [2];
- CNVkit infers the sex of each sample from its X target and shifts the X
  of men by +1 in the reference, as `reference` does without
  `--male-reference`; each sample is called with the sex CNVkit infers for
  it, and a segment is a call when its copy number is not the normal one
  (2, or 1 on the X of a sample taken for a man).

Conditions: "CNVkit" (the calls of `batch` with the germline thresholds)
and "CNVkit + bintest" (with, as calls of one target, the significant bins
of `bintest`, α = 0.005, outside the called segments). Every call of CNVkit
passes.

### 3.5 Scoring

As on the tumour panel (T§3.6):

- A change is found when calls of its direction, in its sample, cover at
  least half of its targets: `PASS` calls, or calls with any flag.
- A `PASS` call of ifCNV 2 has no flag that becomes a VCF filter (`noisy`,
  `hypervariable`, `recurrent`, `baseline`, `unstable`, `uncentred`).
- A `PASS` call that covers no true change of its direction is a false
  call. False calls on the X target are counted apart, by sex.
- *Noisy samples*: those simulated with a noise factor of 2 or more.
- *Limits of detection*: for the changes of one exon, the probability of a
  call that `lod.tsv` gives at the changed exon of the carrier (`power_del`
  or `power_dup`) is set against how often the change is called (with any
  flag, which is what the probability is of). In the samples without a
  change, the share of exons whose probability reaches 95 %, and the share
  whose status is `negative` (no call, normal copy number favoured 10 to 1,
  probability reached; D§12).
- *Matched false-call rate* (`cnvkit_operating_point.py`): CNVkit calls
  kept when the *p* of their segment (`p_ttest`) or its absolute log2
  ratio reaches the weakest threshold that leaves CNVkit no more false
  calls per sample than ifCNV 2, on the autosomes (T§3.6).

## 4. Results at the calibrated noise

### 4.1 Changes found

Share of the changes found, by `PASS` calls or by calls with any flag
(`calibrated_noise.md`); CNVkit in section 7.

| Event | Targets | Changes | ifCNV 2 | ifCNV 2, any flag | ifCNV 0.2 |
|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 50 | 92 % | 92 % | 0 % |
| SOD1 deletion, whole gene | 5 | 50 | 58 % | 64 % | 32 % |
| SOD1 duplication, whole gene | 5 | 50 | 4 % | 4 % | 8 % |
| PFN1 duplication, whole gene | 3 | 50 | 4 % | 6 % | 8 % |
| ANG deletion, gene of one exon | 1 | 50 | 8 % | 8 % | 0 % |
| TBK1 deletion of 1 exon | 1 | 50 | 60 % | 60 % | 0 % |
| OPTN duplication of 1 exon | 1 | 50 | 8 % | 8 % | 0 % |
| SPG11 duplication of 2 exons | 2 | 50 | 6 % | 6 % | 0 % |
| KIF5A deletion of its last 2 exons | 2 | 50 | 58 % | 58 % | 0 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 50 | 36 % | 36 % | 0 % |
| TARDBP deletion in 50 % of cells | 5 | 50 | 2 % | 2 % | 0 % |
| VCP deletion of 3 exons, noisy sample | 3 | 50 | 0 % | 0 % | 0 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 150 | 14 % | 16 % | 0 % |
| UBQLN2 deletion in a woman (X) | 1 | 50 | 0 % | 0 % | 0 % |

- At this noise (σ_t of median 0.237 per target), ifCNV 2 finds the
  deletion of 10 exons in 92 % of the runs, the deletions of one or two
  exons within a gene in 36 to 60 %, that of the whole SOD1 in 58 % and that
  of ANG in 8 %. It finds the duplications in 4 to 8 % of the runs, the
  mosaic deletion of TARDBP in 2 %, the deletion in a noisy sample and that
  of UBQLN2 never.
- Seven changes are found only by calls with a flag that filters: 3
  deletions of SOD1 and 1 duplication of PFN1 by calls flagged `noisy`, 3
  shared deletions of SETX by calls flagged `recurrent`.

### 4.2 What the segmentation cuts out

The unit of ifCNV 2 that holds the first target of each change
(`calibrated_noise_analysis.md`, section 1). *Cut out*: the unit has
exactly the bounds of the change. A change that is not cut out can still
be found by the test of single targets, or by a larger unit that holds it.

| Event | Changes | Cut out | Found, cut out | Found, not cut out | Targets of the unit | Level | SE | *t* | df |
|---|---|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 50 | 82 % | 100 % | 56 % | 10 | −1.02 | 0.14 | −7.36 | 46.5 |
| SOD1 deletion, whole gene | 50 | 100 % | 58 % | – | 5 | −1.04 | 0.20 | −4.81 | 16.2 |
| SOD1 duplication, whole gene | 50 | 100 % | 4 % | – | 5 | +0.56 | 0.18 | +3.06 | 11.0 |
| PFN1 duplication, whole gene | 50 | 100 % | 4 % | – | 3 | +0.57 | 0.21 | +2.48 | 11.3 |
| ANG deletion, gene of one exon | 50 | 100 % | 8 % | – | 1 | −1.01 | 0.27 | −3.68 | 6.7 |
| TBK1 deletion of 1 exon | 50 | 48 % | 92 % | 31 % | 9 | −0.51 | 0.21 | −2.47 | 22.9 |
| OPTN duplication of 1 exon | 50 | 2 % | 100 % | 6 % | 13 | +0.07 | 0.14 | +0.45 | 17.4 |
| SPG11 duplication of 2 exons | 50 | 4 % | 100 % | 2 % | 40 | +0.03 | 0.09 | +0.29 | 16.9 |
| KIF5A deletion of its last 2 exons | 50 | 72 % | 81 % | 0 % | 2 | −0.97 | 0.21 | −4.12 | 37.9 |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 54 % | 63 % | 4 % | 1 | −0.76 | 0.24 | −3.28 | 16.9 |
| TARDBP deletion in 50 % of cells | 50 | 100 % | 2 % | – | 5 | −0.38 | 0.18 | −1.94 | 13.5 |
| VCP deletion of 3 exons, noisy sample | 50 | 0 % | – | 0 % | 17 | −0.13 | 0.25 | −0.54 | 111.1 |
| SETX deletion of 2 exons, in 3 samples | 150 | 19 % | 69 % | 1 % | 24 | −0.05 | 0.13 | −0.40 | 18.1 |
| UBQLN2 deletion in a woman (X) | 50 | 100 % | 0 % | – | 1 | −0.44 | 0.68 | −0.55 | 9.1 |

- **A change within a gene is found when the segmentation cuts it out.**
  Cut out, the deletion of one TBK1 exon is found in 92 % of the runs, the
  last two exons of KIF5A in 81 %, exon 1 of CHCHD10 in 63 %; otherwise in
  31 %, 0 % and 4 %, by the test of single targets or by a larger unit that
  holds them. A change in the middle
  of a gene takes two breakpoints, one at the end of a gene takes one: each
  breakpoint pays the penalty of the segmentation, set so that a sample
  without change has a breakpoint with probability α/3 (D§9). The exon of
  TBK1 is cut out in 48 % of the runs, the last two exons of KIF5A in 72 %,
  the duplications of one or two exons (+0.58) in 2 to 4 %.
- **Changes of whole genes are units whatever the segmentation**, and are
  tested as genes: the deletion of SOD1 at *t* = −4.8 (median), its
  duplication at +3.1, that of PFN1 at +2.5, the deletion of ANG at −3.7,
  the mosaic deletion of TARDBP at −1.9.

### 4.3 Tests of genes of few targets

The recentred test of whole autosomal genes in the samples without a
change and without raised noise (`calibrated_noise_analysis.md`, section
3). The threshold is that of Bonferroni over the 31 units of a sample at
α/3, two-sided.

| Targets of the gene | Gene tests | SE, median | df, median | df, 10th percentile | \|*t*\| needed at the median df | \|*z*\| needed, known variances | Shift of a loss of one copy / SE |
|---|---|---|---|---|---|---|---|
| 1 | 2,256 | 0.294 | 10.8 | 7.3 | 4.8 | 3.5 | 3.4 |
| 2-3 | 2,255 | 0.213 | 13.1 | 8.6 | 4.5 | 3.5 | 4.7 |
| 4-5 | 13,525 | 0.188 | 13.6 | 9.1 | 4.5 | 3.5 | 5.3 |
| 6-15 | 24,755 | 0.140 | 15.0 | 10.3 | 4.4 | 3.5 | 7.1 |
| 16-99 | 24,668 | 0.104 | 15.7 | 11.3 | 4.3 | 3.5 | 9.6 |

- The standard error of a gene's level falls as its targets add up, but
  not as 1/√n: the noise is correlated along the gene (0.64 between
  neighbours) and the offset of the gene does not average out.
- The degrees of freedom of the test (10.8 to 15.7, median) combine those
  of the noise and those of the variance of the gene offsets, which is
  measured on the PoN members (17 per run, median; D§10). With so few, the
  threshold of Bonferroni rises from 3.5 (known variances) to 4.3-4.8.
- A deletion of one copy of ANG, a gene of one target, shifts its level by
  3.4 standard errors (median) against 4.8 needed, and is found in 8 % of
  the runs; that of SOD1 (5 targets) by 5.3 against 4.5, found in 58 %. A
  duplication of 3 to 5 targets shifts the level by 2.7 to 3.1 standard
  errors, and is found in 4 %.

### 4.4 The deletion shared by three samples

SD that ifCNV 2 gives the two deleted targets of SETX and the other
targets of the gene, by number of the three carriers in the PoN
(`calibrated_noise_analysis.md`, section 2):

| Carriers in the PoN | Runs | SD, deleted targets | SD, other targets of the gene | Hypervariable | Found (`PASS`) | Found (any flag) |
|---|---|---|---|---|---|---|
| 0 | 1 | 0.216 | 0.252 | 0 % | 0 % | 100 % |
| 1 | 9 | 0.301 | 0.249 | 0 % | 22 % | 22 % |
| 2 | 19 | 0.348 | 0.248 | 0 % | 23 % | 23 % |
| 3 | 21 | 0.443 | 0.252 | 0 % | 3 % | 3 % |
| all | 50 | 0.384 | 0.251 | 0 % | 14 % | 16 % |

- A carrier of a change of two exons is rarely set apart by the Isolation
  Forest: 2.2 of the 3 carriers are PoN members, on average. The variance of a
  target is measured on the PoN members, each member against the others
  (D§8): a carrier is tested against a variance that holds the changes of
  the other carriers in the PoN. The SD of the deleted targets grows with
  their number, from 0.22 to 0.44, against 0.25 for the other targets of
  SETX, and the deletion hides itself: found in 22 % of the carriers when
  one carrier is in the PoN, 3 % when the three are.
- None of these targets is flagged `hypervariable`: the excess of variance
  of two targets does not pass the Benjamini-Hochberg correction over the
  targets of the run (D§8).
- The segmentation cuts the deletion out in 19 % of the runs (4.2), against
  72 % for the last two exons of KIF5A, carried by one sample.

### 4.5 States and copy numbers

Changes found (`PASS`) with the expected state (that of the nearest
integer copy number; `loss` for the mosaic), the flag `intermediate`, the
median absolute error of the copy number and the share with the exact
bounds of the change (`calibrated_noise.md`):

| Event | Copies | Found | Expected state | Intermediate | Copy number error | Exact bounds |
|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 1 | 46 | 100 % | 4 % | 0.06 | 89 % |
| SOD1 deletion, whole gene | 1 | 29 | 100 % | 0 % | 0.07 | 100 % |
| SOD1 duplication, whole gene | 3 | 2 | 100 % | 0 % | 0.38 | 100 % |
| PFN1 duplication, whole gene | 3 | 2 | 0 % | 0 % | 1.55 | 100 % |
| ANG deletion, gene of one exon | 1 | 4 | 100 % | 25 % | 0.25 | 100 % |
| TBK1 deletion of 1 exon | 1 | 30 | 100 % | 7 % | 0.10 | 97 % |
| OPTN duplication of 1 exon | 3 | 4 | 25 % | 0 % | 0.58 | 100 % |
| SPG11 duplication of 2 exons | 3 | 3 | 67 % | 0 % | 0.27 | 67 % |
| KIF5A deletion of its last 2 exons | 1 | 29 | 100 % | 0 % | 0.13 | 100 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 18 | 100 % | 6 % | 0.10 | 94 % |
| TARDBP deletion in 50 % of cells | 1.5 | 1 | 100 % | 0 % | 0.43 | 100 % |
| SETX deletion of 2 exons, in 3 samples | 1 | 21 | 100 % | 10 % | 0.09 | 95 % |

- The deletions found get their state, with a copy number within 0.06 to
  0.25 copies (median).
- The few duplications found overshoot: at this noise, a duplication is
  significant only when the noise adds to its shift, the winner's curse of
  tests of low power [9]. The two duplications of PFN1 found are called
  amplifications (median error 1.55 copies), 3 of the 4 of OPTN too.

### 4.6 Limits of detection

Changes of one exon: mean probability of a call that `lod.tsv` gives at
the exon of the carrier, against the share found with any flag (`PASS` in
brackets):

| Event | Changes | Predicted | Found |
|---|---|---|---|
| ANG deletion, gene of one exon | 50 | 14 % | 8 % (8 %) |
| TBK1 deletion of 1 exon | 50 | 53 % | 60 % (60 %) |
| OPTN duplication of 1 exon | 50 | 10 % | 8 % (8 %) |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 35 % | 36 % (36 %) |
| UBQLN2 deletion in a woman (X) | 50 | 1 % | 0 % (0 %) |

All the changes of one exon, by predicted probability, at both noises:

| Predicted | Calibrated: changes | Mean predicted | Found | Half noise: changes | Mean predicted | Found |
|---|---|---|---|---|---|---|
| < 0.2 | 156 | 0.05 | 5 % | 78 | 0.03 | 0 % |
| 0.2-0.5 | 49 | 0.33 | 33 % | 15 | 0.39 | 40 % |
| 0.5-0.8 | 35 | 0.66 | 66 % | 25 | 0.67 | 88 % |
| 0.8-0.95 | 7 | 0.88 | 100 % | 30 | 0.89 | 97 % |
| ≥ 0.95 | 3 | 0.98 | 67 % | 102 | 0.99 | 99 % |

- The predicted probabilities match the shares found within the sampling
  error of these counts, as in the simulations of D§12; at half noise,
  they are a little low between 0.5 and 0.95.
- In the samples without a change and without raised noise, 14 % of the
  exons of the autosomes reach a probability of 95 % for a deletion of one
  copy, and none for a duplication (92 % and 28 % at half noise). The median
  probability for a deletion goes from 0.16 (ANG) and 0.36 (PFN1) to 0.71
  (SPG11), with the size of the gene (`calibrated_noise.md`, limits of
  detection by gene).
- In the noisy samples, no exon reaches 95 % for a deletion at the
  calibrated noise, and 2 % at half noise: their exons are almost never
  `negative`.
- At the exons of every change, in its carrier (`lod_at_changes_calibrated_noise.md`,
  `lod_at_changes_half_noise.md`): the median probability for a change of
  one copy of the exon alone is 0.57 for the exon of TBK1 (60 % found),
  0.34 for that of CHCHD10 (36 %), 0.10 for ANG (8 %) and 0.07 for OPTN
  (8 %). It is conservative for changes of several exons, which are
  found more often than one of their exons would be (ALS2: 0.25, 92 %
  found), and optimistic for the mosaic deletion (TARDBP: 1.00 at half
  noise, 30 % found) and for the shared deletion, whose calls `recurrent`
  removes (SETX: 0.94 at half noise, 14 % `PASS`).

### 4.7 False calls

`PASS` calls that cover no true change of their direction, per sample:

| Tool | Autosomes | Samples with any | Not noisy | Noisy | X, women | X, men |
|---|---|---|---|---|---|---|
| ifCNV 2 | 0.057 | 6 % | 0.061 | 0.033 | 0.000 | 0.000 |
| ifCNV 0.2 | 0.024 | 2 % | 0.021 | 0.048 | 0.000 | 0.000 |

6 % of the samples get a false call on the autosomes, for 5 % aimed at
(α = 0.05 per sample), as on the tumour panel (T§4.8).

### 4.8 Chromosome X

The panel has one X target, UBQLN2_E1, and ifCNV 2 forms X dosage groups
from three (D§7): every sample of every run is in the group `all`, so that
the X of women and men are compared. The SD that ifCNV 2 gives the X
target is that of a mixture of one and two copies, 0.64 in median over the
runs (0.37 to 1.04), against 0.25 for the targets of the autosomes; the
target is flagged `hypervariable` in 1 % of the runs (`calibrated_noise.md`,
X chromosome).

The deletion of UBQLN2 in a woman, one copy of two, is never found: its
level, −0.44 against the mixture of the run (median), is 0.55 standard
errors from it (4.2). No false call is made on X either.

## 5. Results at half noise

The same runs, with the noise of targets and genes halved (3.2;
`half_noise.md`, `half_noise_analysis.md`).

| Event | Targets | Changes | ifCNV 2 | ifCNV 2, any flag | ifCNV 0.2 |
|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 50 | 96 % | 100 % | 0 % |
| SOD1 deletion, whole gene | 5 | 50 | 86 % | 98 % | 52 % |
| SOD1 duplication, whole gene | 5 | 50 | 82 % | 84 % | 22 % |
| PFN1 duplication, whole gene | 3 | 50 | 50 % | 52 % | 18 % |
| ANG deletion, gene of one exon | 1 | 50 | 78 % | 78 % | 0 % |
| TBK1 deletion of 1 exon | 1 | 50 | 90 % | 92 % | 0 % |
| OPTN duplication of 1 exon | 1 | 50 | 62 % | 62 % | 0 % |
| SPG11 duplication of 2 exons | 2 | 50 | 70 % | 70 % | 0 % |
| KIF5A deletion of its last 2 exons | 2 | 50 | 96 % | 98 % | 0 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 50 | 82 % | 82 % | 4 % |
| TARDBP deletion in 50 % of cells | 5 | 50 | 30 % | 32 % | 0 % |
| VCP deletion of 3 exons, noisy sample | 3 | 50 | 0 % | 42 % | 0 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 150 | 14 % | 88 % | 0 % |
| UBQLN2 deletion in a woman (X) | 1 | 50 | 0 % | 2 % | 0 % |

- **Most changes become visible.** The deletions of one or two exons are
  found in 82 to 96 % of the runs, ANG in 78 %, the duplication of the
  whole SOD1 in 82 %, those of one or two exons in 62 to 70 %, that of PFN1
  in 50 %, the mosaic deletion of TARDBP in 30 %. The segmentation cuts out
  the exon of TBK1 in 90 % of the runs, the duplications of one or two
  exons in 54 % and 72 % (`half_noise_analysis.md`, section 1).
- **`recurrent` removes the shared deletion.** The deletion of SETX is
  found in 88 % of its carriers, but in 14 % by `PASS` calls: the calls of
  its three carriers match, and 111 of the 132 found are flagged
  `recurrent`. The SD of its targets is less raised than at the calibrated
  noise (0.165 against 0.132 for the other targets of SETX), and fewer
  carriers are PoN members (1.2 of 3, on average).
- **`noisy` removes the change of the noisy sample.** The deletion of VCP
  is found in 42 % of its carriers, all by calls flagged `noisy`.
- **States.** 97 to 100 % of the changes found get the expected state, but
  for the duplication of PFN1 (88 %); the 15 mosaic deletions of TARDBP
  found are all flagged `intermediate` (`half_noise.md`).
- **Limits of detection.** In the samples without a change and without
  raised noise, 92 % of the exons reach a probability of 95 % for a
  deletion of one copy and 28 % for a duplication; ANG 49 % and 0 %, PFN1
  79 % and 9 %. The predicted probabilities follow the shares found (4.6).
- **False calls**: 0.055 per sample on the autosomes (5 % of the samples
  with any); ifCNV 0.2: 0.007. None on X.

- **Chromosome X.** As at the calibrated noise, every sample is in the X
  dosage group `all` (`half_noise.md`, X chromosome). The deletion of
  UBQLN2 is found in 2 % of the runs, by a flagged call, never by a `PASS`
  call; no false call on X.

## 6. Comparison with ifCNV 0.2

- ifCNV 0.2 reports genes: its call covers every target of the gene. It
  finds the changes of whole small genes, the deletion of SOD1 (32 % of the
  runs; 52 % at half noise) and the duplications of SOD1 (8 %; 22 %) and
  PFN1 (8 %; 18 %), and, at half noise, the deletion of exon 1 of CHCHD10
  in 4 % of the runs, by calls of the whole gene. It finds none of the
  other changes, the deletion of 10 of the 33 exons of ALS2 included.
- At the calibrated noise, it finds the duplications of SOD1 and PFN1 a
  little more often than ifCNV 2 (4 of 50 against 2 of 50 for each); ifCNV
  2 finds more of every other change.
- It makes 0.024 false calls per sample at the calibrated noise and 0.007
  at half noise, against 0.057 and 0.055 for ifCNV 2, with no control of
  their rate.

## 7. Comparison with CNVkit

CNVkit was run at the calibrated noise only: its run on the half-noise
series was stopped after 60 of the 140 runs, before its summary, and its
half-noise columns are empty (–).

### 7.1 Changes found at the defaults of CNVkit

Share of the changes found (`cnvkit_calibrated_noise.md`). Every CNVkit call passes. A change is found when
calls of its direction cover half of it, however far they extend (7.3).

| Event | Targets | ifCNV 2 | CNVkit | CNVkit + bintest | Half noise: ifCNV 2 | CNVkit | CNVkit + bintest |
|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 92 % | 94 % | 94 % | 96 % | – | – |
| SOD1 deletion, whole gene | 5 | 58 % | 100 % | 100 % | 86 % | – | – |
| SOD1 duplication, whole gene | 5 | 4 % | 84 % | 84 % | 82 % | – | – |
| PFN1 duplication, whole gene | 3 | 4 % | 0 % | 2 % | 50 % | – | – |
| ANG deletion, gene of one exon | 1 | 8 % | 94 % | 94 % | 78 % | – | – |
| TBK1 deletion of 1 exon | 1 | 60 % | 0 % | 10 % | 90 % | – | – |
| OPTN duplication of 1 exon | 1 | 8 % | 0 % | 4 % | 62 % | – | – |
| SPG11 duplication of 2 exons | 2 | 6 % | 6 % | 10 % | 70 % | – | – |
| KIF5A deletion of its last 2 exons | 2 | 58 % | 4 % | 28 % | 96 % | – | – |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 36 % | 2 % | 2 % | 82 % | – | – |
| TARDBP deletion in 50 % of cells | 5 | 2 % | 48 % | 48 % | 30 % | – | – |
| VCP deletion of 3 exons, noisy sample | 3 | 0 % | 12 % | 30 % | 0 % | – | – |
| SETX deletion of 2 exons, in 3 samples | 2 | 14 % | 1 % | 13 % | 14 % | – | – |
| UBQLN2 deletion in a woman (X) | 1 | 0 % | 64 % | 64 % | 0 % | – | – |

- **Genes alone on their chromosome.** In this panel, SOD1 (5 targets),
  ANG (1) and TARDBP (5) are each the only gene of their chromosome, which
  CNVkit segments whole (7.3): their segment is the gene, and its level is
  called against fixed thresholds of log2, −0.4 for a loss and +0.3 for a
  gain, whatever the noise of the sample. CNVkit finds the deletion and the
  duplication of SOD1 in 100 % and 84 % of the runs, that of ANG in 94 %,
  the mosaic deletion of TARDBP in 48 %; ifCNV 2 tests these genes against
  their noise with few degrees of freedom (4.3), and finds them in 2 to 58
  %.
- **Changes of one to three exons within a gene.** CNVkit finds almost none
  of them: its segmentation cannot split them off (7.3). `bintest`, which
  tests each bin outside the called segments, adds some: the last two exons
  of KIF5A in 28 % of the runs, the deletion of SETX in 13 %, the exon of
  TBK1 in 10 %. `fix` drops exon 1 of CHCHD10 for its GC (0.78), and with
  it 4 of the 20 exons of TBK1, 1 of the 13 of OPTN and 2 of the 40 of
  SPG11 (7.3).
- **The deletion of 10 exons** of ALS2 is found as often by both (94 % and
  92 %), with the exact bounds in 66 % of the changes CNVkit finds and 89 %
  of those ifCNV 2 finds (4.5).
- **The noisy sample.** CNVkit finds the deletion of three VCP exons in a
  sample of noise factor 2.5 in 12 % of the runs (30 % with `bintest`),
  which ifCNV 2 flags `noisy` when its estimated factor is above 2. The
  noisy samples get 5.7 false calls each from CNVkit (7.2).

### 7.2 False calls

False calls per sample (every CNVkit call passes); noisy samples: simulated
noise factor of 2 or more.

| Tool | Calibrated: autosomes | Samples with any | Not noisy | Noisy | X, women | X, men | Half noise: autosomes | Samples with any | Not noisy | Noisy | X, women | X, men |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ifCNV 2 | 0.057 | 6 % | 0.061 | 0.033 | 0.000 | 0.000 | 0.055 | 5 % | 0.057 | 0.038 | 0.000 | 0.000 |
| ifCNV 0.2 | 0.024 | 2 % | 0.021 | 0.048 | 0.000 | 0.000 | 0.007 | 1 % | 0.002 | 0.045 | 0.000 | 0.000 |
| CNVkit | 1.679 | 72 % | 1.098 | 5.748 | 0.254 | 0.642 | – | – | – | – | – | – |
| CNVkit + bintest | 2.961 | 75 % | 1.257 | 14.890 | 0.254 | 0.642 | – | – | – | – | – | – |

- CNVkit sets no rate of false calls: a segment is called when its level
  passes −0.4 or +0.3, and the noise of a target has a median SD of 0.24 in
  log2 (3.2). At the calibrated noise, 82 % of its false calls on the
  autosomes hold every bin of their chromosome, and the six chromosomes of
  1 to 8 targets give 1.02 of the 1.68 per sample (0.31 for chromosome 14,
  whose one target is ANG); gains outnumber losses two to one (3,723
  against 1,918), the threshold of a gain being closer to 0
  (`cnvkit_segments_calibrated_noise.md`).
- The three noisy samples of each run get 5.7 false calls each from CNVkit
  at the calibrated noise, 14.9 with `bintest`.

### 7.3 How CNVkit segments this panel

No chromosome of the panel holds more than 101 bins (chromosome 2 has 96
after `fix`), so CNVkit segments each one whole (`by_arm` [10]); below 200
markers, CBS takes the *p* of a breakpoint from permutations [8]
(T§8.3). `fix`
drops the 20 targets whose GC lies outside 0.3-0.7, in every run:
CHCHD10_E1, CHCHD10_E2, CHMP2B_E4, FIG4_E5, MATR3_E14, NEFH_E1, NEK1_E7,
NEK1_E15, NEK1_E36, OPTN_E11, SIGMAR1_E1, SPG11_E1, SPG11_E13, SQSTM1_E1,
TBK1_E3, TBK1_E12, TBK1_E15, TBK1_E16, TUBA4A_E1 and VCP_E1.

The segment of CNVkit that covers most of each change
(`cnvkit_segments_calibrated_noise.md`):

| Event | Targets of the change | Bins of its chromosome | Floor of the *p* | Targets of the segment, calibrated (range) | Exact bounds | Half noise (range) | Exact bounds |
|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 96 | 8.5 × 10⁻¹² | 10 (7-96) | 62 % | – | – |
| PFN1 duplication, whole gene | 3 | 31 | 0.0069 | 31 (31-31) | 0 % | – | – |
| TBK1 deletion of 1 exon | 1 | 53 | 1 | 58 (37-58) | 0 % | – | – |
| OPTN duplication of 1 exon | 1 | 26 | 1 | 27 (27-27) | 0 % | – | – |
| SPG11 duplication of 2 exons | 2 | 38 | 0.054 | 39 (26-39) | 0 % | – | – |
| KIF5A deletion of its last 2 exons | 2 | 53 | 0.038 | 58 (7-58) | 0 % | – | – |
| VCP deletion of 3 exons, noisy sample | 3 | 53 | 0.0023 | 55 (5-55) | 0 % | – | – |
| SETX deletion of 2 exons, in 3 samples | 2 | 53 | 0.038 | 55 (8-55) | 0 % | – | – |

- **One exon is never split off.** The floor of the *p* of a breakpoint,
  k!/((n − 1)···(n − k + 1)) for k bins far from the n − k others of their
  chromosome (T§8.3), is 1 for one bin: every permutation of the markers
  holds the same single outlier, and gives the same statistic. For two or
  three bins, it is 0.002 to 0.054 here, far above α = 10⁻⁴. The changes of
  one to three exons are diluted in the segment of their chromosome, at a
  median level between −0.11 and +0.02.
- **The deletion of 10 exons is split off**: the floor is 8.5 × 10⁻¹² for
  10 bins of 96.
- **The genes alone on their chromosome** (SOD1, ANG, TARDBP) have their
  own segment in every run (`cnvkit_segments_calibrated_noise.md`).

### 7.4 At the false-call rate of ifCNV 2

CNVkit calls kept when the *p* of their segment (`p_ttest`) or its absolute
log2 ratio reaches the weakest threshold that leaves no more false calls
per sample than ifCNV 2, on the autosomes (3.5;
`cnvkit_operating_point_calibrated_noise.md`). The *p* of a segment of one bin is
undefined, and never passes.

| Event | ifCNV 2 | CNVkit, no threshold | CNVkit, *p* ≤ 1.7 × 10⁻⁷ | CNVkit, \|log2\| ≥ 1.095 |
|---|---|---|---|---|
| ALS2 deletion of 10 exons | 92 % | 94 % | 20 % | 28 % |
| SOD1 deletion, whole gene | 58 % | 100 % | 0 % | 26 % |
| SOD1 duplication, whole gene | 4 % | 84 % | 0 % | 2 % |
| PFN1 duplication, whole gene | 4 % | 0 % | 0 % | 0 % |
| ANG deletion, gene of one exon | 8 % | 94 % | 0 % | 36 % |
| TBK1 deletion of 1 exon | 60 % | 0 % | 0 % | 0 % |
| OPTN duplication of 1 exon | 8 % | 0 % | 0 % | 0 % |
| SPG11 duplication of 2 exons | 6 % | 6 % | 2 % | 0 % |
| KIF5A deletion of its last 2 exons | 58 % | 4 % | 2 % | 0 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 36 % | 2 % | 0 % | 0 % |
| TARDBP deletion in 50 % of cells | 2 % | 48 % | 0 % | 0 % |
| VCP deletion of 3 exons, noisy sample | 0 % | 12 % | 0 % | 4 % |
| SETX deletion of 2 exons, in 3 samples | 14 % | 1 % | 0 % | 0 % |
| False calls per sample | 0.057 | 1.679 | 0.057 | 0.057 |

- At the calibrated noise, the matched threshold of level, 1.095, lies
  beyond the shift of a deletion of one copy (−1): CNVkit keeps a deletion
  only when the noise deepens it, 26 to 36 % of the deletions of SOD1 and
  ANG and 28 % of that of ALS2. The matched *p* keeps 20 % of the deletion
  of ALS2 and almost nothing else. ifCNV 2 finds more of every change but
  the deletion of ANG (8 % against 36 %) and that of the noisy sample (0 %
  against 4 %).

### 7.5 Sex and the X chromosome

- CNVkit infers the sex of each sample from its X target alone (no Y
  target, no off-target bins; `verify_sample_sex` and `guess_xx` [10]): it
  is right for 80 % of the samples, 1,521 of the 1,680 men and 1,156 of the
  1,680 women.
- The woman with the deletion of UBQLN2 has one X, as a man. CNVkit takes
  her for a man in 45 of the 50 runs, and calls a loss on her X in 30 of
  these 45, at 0.4 to 0.9 copies (class `deep_deletion`): it finds the
  deletion in 64 % of the runs, with the right copy number in 2 of the 32.
- The level of the reference on X varies between runs (SD 0.72 in log2
  over the 140 runs at the calibrated noise), and falls as CNVkit takes more
  women for men (correlation −0.70 with the number of women taken for men,
  less that of men taken for women). It makes 0.25 false calls on X per
  woman and 0.64 per man, more when it gets the sex right (0.31 and 0.68)
  than when it does not (0.12 and 0.32).
- ifCNV 2, with one X target, compares the X of women and men (4.8) and
  makes no call on X.

### 7.6 What the comparison does not show

- **The noise model is that of ifCNV 2** (T§8.6).
- **The panel favours CNVkit for three genes**: SOD1, ANG and TARDBP are
  alone on their chromosome, so that CBS needs no breakpoint to give them
  their own segment. With other targets on these chromosomes, CBS would
  have to split them off, at the floor of the *p* of 7.3.
- **CNVkit is run as for amplicons**, without the off-target reads of its
  hybrid-capture protocol, which would give CBS hundreds of markers per
  arm and the hybrid *p* of DNAcopy (T§8.6), and would give its inference
  of sex the off-target bins of X and Y.
- **Its thresholds are those its documentation suggests for germline
  samples**, not tuned to this noise; the matched thresholds are chosen on
  the runs they are evaluated on, which favours CNVkit.
- **Its reference holds the samples of the run**, each sample included in
  its own; CNVkit recommends a reference of normal samples [2].

## 8. Interpretation

**Deletions and duplications at the noise of an amplicon run.** A deletion
of one copy shifts the log2 ratio by −1, a duplication by +0.58, against a
target noise of median SD 0.24 correlated along genes (3.2). At this noise,
ifCNV 2 finds most deletions of several exons or of a gene of 5 exons, and
few duplications: those it finds are significant only when the noise adds
to their shift, and overshoot their copy number (4.5) [9]. Halving the
noise brings the duplications to 50 to 82 % of the runs (section 5).

**Changes within a gene depend on the segmentation.** A change that fills
a gene is a unit whatever the segmentation, and is tested as a gene. A
change within a gene needs breakpoints: two in the middle of a gene, one
at its end, each paying the penalty that keeps a sample without change at
α/3 (D§9). When the segmentation cuts out a change of one or two exons, it
is found in 63 to 92 % of the runs at the calibrated noise; otherwise, in 0
to 31 %, by the test of single targets or by a larger unit (4.2). At this
noise, the
segmentation cuts out the deletion of one TBK1 exon in 48 % of the runs,
the duplications of one or two exons in 2 to 4 %.

**Small genes are tested with few degrees of freedom.** The test of a
gene's level counts the variance of the gene offsets, measured on the PoN
members, each against the others (D§10). With 17 members, the test of a
gene of one target has 11 degrees of freedom in median, and needs |*t*| of
4.8 where known variances would need 3.5 (4.3). The deletion of ANG shifts
its level by 3.4 standard errors, and is found in 8 % of the runs. CNVkit,
which calls the level of ANG against a fixed threshold, finds 94 % of these
deletions, with 0.31 false calls per sample on chromosome 14 alone (7.2),
and 36 % at the false-call rate of ifCNV 2 (7.4). A prior on the variance
of the gene offsets, pooled across the genes of the run, would give these
tests more degrees of freedom (not tested).

**A change shared by PoN members raises its own noise.** The Isolation
Forest sets apart the samples whose profile stands out (D§7): a change of
two exons does not make a profile stand out, and 2.2 of the 3 carriers of
the shared deletion are PoN members, on average. The variance of a target
is measured on the PoN members, each against the others: a carrier in the
PoN is tested against a variance that holds the deletions of the other
carriers in the PoN, and the deletion is found in 3 % of its carriers when
the three are in the PoN (4.4). The variance test of D§8 does not flag
these targets: two targets with an excess of variance do not pass the
Benjamini-Hochberg correction over the run. A variance that leaves out the
co-carriers of a call, or a robust one, would avoid it (not tested).

**`recurrent` removes the changes that samples share.** The filter was
meant for artefacts repeated across samples, such as an allele dropout
under a primer (D§10). It also removes a true change carried by relatives
sequenced in the same run, or a founder variant: at half noise, where the
shared deletion is found, 111 of its 132 carriers found are removed by it
(section 5). In the germline profile, a flag that does not filter would
leave these calls to the user, as on the tumour panel (T§9).

**Noisy samples.** `noisy` removes the calls of the samples whose
estimated noise factor is above 2. The deletion of three VCP exons in a
sample of factor 2.5 is found only by such calls (42 % of the runs at half
noise), and the limits of detection of these samples say so: almost none of
their exons reach 95 % (4.6). CNVkit calls them, with 5.7 false calls per
noisy sample (7.2).

**Chromosome X needs the sex of the samples.** ifCNV 2 forms X dosage
groups from three X targets (D§7). With one, it compares the X of women and
men: the X target has the variance of a mixture of one and two copies, and
a deletion on the X of a woman, one copy like a man, cannot be told apart
(4.8). CNVkit infers the sex from the same single target, and is wrong for
a fifth of the samples (7.5). On such a panel, the sex of each sample,
declared or inferred from reads of X and Y, would be needed.

**The limits of detection hold.** The probability of a call that `lod.tsv`
gives at an exon matches the share of the changes of one exon found at the
calibrated noise, and is a little low between 0.5 and 0.95 at half noise
(4.6). In the samples without raised noise, a deletion of one copy reaches
95 % at 14 % of the exons at the calibrated noise, and 92 % at half noise:
a negative result is worth more on a quieter run.

**False calls are near their target rate.** 6 % of the samples get a false
`PASS` call on the autosomes (0.057 per sample) for 5 % aimed at; 5 % at
half noise (4.7, section 5), as on the tumour panel (T§4.8).

**CNVkit.**

At its defaults, CNVkit calls the level of a segment against fixed
thresholds of log2, and segments each chromosome of this panel whole
(7.3); its results follow from these two choices.

- A change of one to three exons within a gene is diluted in the segment
  of its chromosome, because the permutation *p* of CBS cannot pass α
  with so few bins (7.3). CNVkit finds almost none of them, where ifCNV 2,
  which places breakpoints within genes and tests single targets, finds 36
  to 60 % of the deletions of one or two exons carried by one sample at the
  calibrated noise.
- A gene alone on its chromosome is its own segment, and its level is
  called against thresholds of −0.4 and +0.3, which a change of one copy
  passes (−1 and +0.58 in log2) and a deletion in half of the cells reaches
  (−0.42): CNVkit finds the changes of SOD1, ANG and TARDBP more often than
  ifCNV 2, whose tests of small genes have few degrees of freedom (4.3). The same
  thresholds give 1.7 false calls per sample, most of them over whole
  chromosomes of few targets (7.2).
- Brought to the false-call rate of ifCNV 2 by a threshold on the *p* or
  the level of its segments, CNVkit finds fewer of every change but the
  deletion of ANG and that of the noisy sample (7.4).
- The comparison favours CNVkit where its segment is the gene, which other
  targets on these chromosomes would not give, and by thresholds chosen on
  the runs they are evaluated on; it favours ifCNV 2 by a noise model that
  is its own (7.6).

## 9. Limits

- The noise model is that of ifCNV 2 itself (Gaussian noise in log2,
  correlated along genes, with gene offsets), with parameters measured on
  one run of ifCNV 0.2 captured by amplicons (3.2). ALS panels are often
  captured by hybridisation, whose noise and GC bias may differ.
- Each run holds five kinds of change, seven carriers in the runs with
  the shared deletion, in 24 samples: far more than a routine run, and the
  kinds were chosen to be hard to call. The share of false calls among the
  calls depends on this prevalence.
- The X chromosome has one target, the single coding exon of UBQLN2
  (3.1). ifCNV 2 forms X dosage groups from three X targets (D§7); with
  one, it compares women and men (4.8).
- The changes are in the coding exons only; a change of a promoter or of
  an untranslated exon, outside the targets, is not simulated, nor the
  repeat expansion of C9orf72, tested by another assay [4].
- The transcripts of the panel have not been checked against a MANE
  release [11].
- CNVkit is given the simulated counts, not reads, with one bin per target
  and no off-target bins (T§10).

## 10. Next steps

Decided:

1. **Real data**: a run of exomes, from its count matrix; the validation
   against orthogonal measures of copy number (MLPA) remains a separate
   task.

Open questions raised by this report:

- whether `recurrent` stays a filter in the germline profile: a variant
  shared by relatives of the same run, or a founder variant, is flagged in
  all its carriers (4.4, 5);
- a variance of the targets that excludes the co-carriers of a call, or a
  robust one, so that a change shared by several PoN members does not
  raise the noise it is tested against (4.4);
- a prior on the variance of the gene offsets, pooled across genes, to
  raise the degrees of freedom of the tests of genes and units (4.3);
- the sex of each sample, declared or inferred from reads of X and Y,
  when a panel has fewer than three X targets (4.8);
- a margin on the `noisy` threshold, or tests that account for the
  uncertainty of the noise factor (T§11).

## 11. Reproduction

From the root of the repository, with ifCNV 2 installed, ifCNV 0.2 cloned
in `PATH_TO_IFCNV_0.2` (commit `cf11324`), and, for CNVkit, an environment
with `cnvkit==0.9.14` (here `PYTHON_CNVKIT`) and R with the Bioconductor
package DNAcopy:

```bash
python benchmarks/germline_panel_simulation.py gp_100 --runs 140 --seed 1 --workers 4 --v1 PATH_TO_IFCNV_0.2
```

```bash
python benchmarks/germline_panel_simulation.py gp_100_half --runs 140 --seed 1 --workers 4 --v1 PATH_TO_IFCNV_0.2 --noise-scale 0.5
```

```bash
python benchmarks/germline_panel_analysis.py gp_100
```

```bash
python benchmarks/germline_panel_analysis.py gp_100_half
```

```bash
PYTHON_CNVKIT benchmarks/cnvkit_germline_panel.py gp_100 --workers 4
```

```bash
python benchmarks/cnvkit_operating_point.py gp_100
```

```bash
python benchmarks/cnvkit_segments.py gp_100
```

```bash
python benchmarks/lod_at_changes.py gp_100
```

```bash
python benchmarks/lod_at_changes.py gp_100_half
```

Each simulation writes `germline_panel.md`, `changes.tsv` (one row per
change, tool and run), `false_calls.tsv` (one row per sample, tool and
run), `lod.tsv` (the limits of detection at the changed exons and in the
samples without a change) and one directory per run with its counts,
targets, truth, samples and the outputs of ifCNV 2. Each analysis writes
`germline_panel_analysis.md`. `cnvkit_germline_panel.py` writes
`cnvkit.md`, `cnvkit_changes.tsv` and `cnvkit_false_calls.tsv`, and the
files of CNVkit in the `cnvkit` directory of each run. The files of
`benchmarks/results/germline_panel/` are the markdown outputs:

| File | Output |
|---|---|
| `calibrated_noise.md` | `gp_100/germline_panel.md` |
| `calibrated_noise_analysis.md` | `gp_100/germline_panel_analysis.md` |
| `half_noise.md` | `gp_100_half/germline_panel.md` |
| `half_noise_analysis.md` | `gp_100_half/germline_panel_analysis.md` |
| `cnvkit_calibrated_noise.md` | `gp_100/cnvkit.md` |
| `cnvkit_operating_point_calibrated_noise.md` | `gp_100/cnvkit_operating_point.md` |
| `cnvkit_segments_calibrated_noise.md` | `gp_100/cnvkit_segments.md` |
| `lod_at_changes_calibrated_noise.md` | `gp_100/lod_at_changes.md` |
| `lod_at_changes_half_noise.md` | `gp_100_half/lod_at_changes.md` |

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
   [CNVkit documentation](https://github.com/etal/cnvkit/blob/v0.9.14/doc/pipeline.rst)
   (`batch`, `reference`, `call`, thresholds of the calls for germline
   samples).
3. Dilliott AA, Al Nasser A, Elnagheeb M *et al.* Clinical testing panels
   for ALS: global distribution, consistency, and challenges. *Amyotroph
   Lateral Scler Frontotemporal Degener* 2023;24:420-435.
   [doi:10.1080/21678421.2023.2173015](https://doi.org/10.1080/21678421.2023.2173015)
4. Roggenbuck J, Eubank BHF, Wright J, Harms MB, Kolb SJ. Evidence-based
   consensus guidelines for ALS genetic testing and counseling. *Ann Clin
   Transl Neurol* 2023;10:2074-2091.
   [doi:10.1002/acn3.51895](https://doi.org/10.1002/acn3.51895)
5. Illumina iGenomes, *Homo sapiens* UCSC hg38: RefSeq table
   (<https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/Annotation/Genes/refFlat.txt.gz>)
   and genome sequence
   (<https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa>),
   copies of 2017.
6. Aitchison J, Ho CH. The multivariate Poisson-log normal distribution.
   *Biometrika* 1989;76:643-653.
   [doi:10.1093/biomet/76.4.643](https://doi.org/10.1093/biomet/76.4.643)
7. Benjamini Y, Speed TP. Summarizing and correcting the GC content bias in
   high-throughput sequencing. *Nucleic Acids Res* 2012;40:e72.
   [doi:10.1093/nar/gks001](https://doi.org/10.1093/nar/gks001)
8. Olshen AB, Venkatraman ES, Lucito R, Wigler M. Circular binary
   segmentation for the analysis of array-based DNA copy number data.
   *Biostatistics* 2004;5:557-572.
   [doi:10.1093/biostatistics/kxh008](https://doi.org/10.1093/biostatistics/kxh008);
   Venkatraman ES, Olshen AB. A faster circular binary segmentation
   algorithm for the analysis of array CGH data. *Bioinformatics*
   2007;23:657-663.
   [doi:10.1093/bioinformatics/btl646](https://doi.org/10.1093/bioinformatics/btl646);
   documentation of `segment` in DNAcopy (`nperm`, `p.method`, `nmin`):
   [`man/segment.Rd`](https://github.com/bioc/DNAcopy/blob/devel/man/segment.Rd).
9. Zöllner S, Pritchard JK. Overcoming the winner's curse: estimating
   penetrance parameters from case-control data. *Am J Hum Genet*
   2007;80:605-615.
   [doi:10.1086/512821](https://doi.org/10.1086/512821)
10. CNVkit 0.9.14, source code:
    [`cnvlib/batch.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/batch.py),
    [`cnvlib/fix.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/fix.py),
    [`cnvlib/params.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/params.py),
    [`cnvlib/segmetrics.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/segmetrics.py),
    [`cnvlib/bintest.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/bintest.py),
    [`cnvlib/segmentation/cbs.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/segmentation/cbs.py),
    [`skgenome/gary.py`](https://github.com/etal/cnvkit/blob/v0.9.14/skgenome/gary.py)
    (`by_arm`), and the inference of sex:
    [`cnvlib/cmdutil.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/cmdutil.py)
    (`verify_sample_sex`),
    [`cnvlib/cnary.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/cnary.py)
    (`guess_xx`) and
    [`cnvlib/reference.py`](https://github.com/etal/cnvkit/blob/v0.9.14/cnvlib/reference.py)
    (`infer_sexes`).
11. Morales J, Pujar S, Loveland JE *et al.* A joint NCBI and EMBL-EBI
    transcript set for clinical genomics and research. *Nature*
    2022;604:310-315.
    [doi:10.1038/s41586-022-04558-8](https://doi.org/10.1038/s41586-022-04558-8)
