# Simulated tumour panel: supplementary analyses (100 runs, seed 1, noise scale 0.5)

## 1. What became of each event (exact purity)

Counts over runs. *other*: samples simulated with a noise factor below 2; *noisy*: 2 or more. *filtered*: found only by calls with a flag that becomes a VCF filter.

| Event | other: n | other: found | other: filtered | other: missed | noisy: n | noisy: found | noisy: filtered | noisy: missed | carrier in the PoN |
|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 91 | 74 | 0 | 17 | 9 | 1 | 4 | 4 | 51 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 86 | 77 | 0 | 9 | 14 | 1 | 9 | 4 | 17 % |
| EGFR amplification, 10 copies | 87 | 57 | 30 | 0 | 13 | 0 | 13 | 0 | 0 % |
| MET amplification, 6 copies | 87 | 87 | 0 | 0 | 13 | 1 | 12 | 0 | 2 % |
| BRCA2 deletion of 2 exons, germline | 85 | 85 | 0 | 0 | 15 | 0 | 2 | 13 | 76 % |
| BRCA2 deletion of 2 exons, somatic | 90 | 19 | 0 | 71 | 10 | 0 | 0 | 10 | 87 % |
| LDLR gain of 1 exon, germline | 87 | 71 | 0 | 16 | 13 | 0 | 1 | 12 | 85 % |
| LDLR gain of 1 exon, somatic | 94 | 7 | 0 | 87 | 6 | 0 | 0 | 6 | 91 % |
| EGFR amplification with EGFRvIII | 89 | 62 | 27 | 0 | 11 | 1 | 10 | 0 | 0 % |
| Chromosome 7 gain | 88 | 26 | 16 | 46 | 12 | 0 | 2 | 10 | 38 % |
| 3p loss (CTNNB1) | 82 | 47 | 0 | 35 | 18 | 2 | 4 | 12 | 60 % |
| ERBB2 amplification, subclonal | 80 | 78 | 0 | 2 | 20 | 1 | 17 | 2 | 7 % |
| PTEN heterozygous deletion | 90 | 34 | 0 | 56 | 10 | 0 | 0 | 10 | 83 % |

## 2. Detection in samples without raised noise, by purity

Share found by `PASS` calls (number of samples in brackets).

### no purity

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 40 % (25) | 94 % (35) | 100 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 70 % (27) | 97 % (30) | 100 % (29) |
| EGFR amplification, 10 copies | 79 % (33) | 68 % (22) | 72 % (32) |
| MET amplification, 6 copies | 100 % (28) | 97 % (30) | 100 % (29) |
| BRCA2 deletion of 2 exons, germline | 100 % (32) | 100 % (24) | 100 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 9 % (35) | 47 % (34) |
| LDLR gain of 1 exon, germline | 85 % (34) | 82 % (28) | 76 % (25) |
| LDLR gain of 1 exon, somatic | 3 % (31) | 7 % (28) | 11 % (35) |
| EGFR amplification with EGFRvIII | 88 % (32) | 82 % (33) | 83 % (24) |
| Chromosome 7 gain | 5 % (38) | 57 % (21) | 69 % (29) |
| 3p loss (CTNNB1) | 14 % (29) | 60 % (25) | 100 % (28) |
| ERBB2 amplification, subclonal | 92 % (26) | 100 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 3 % (35) | 43 % (28) | 78 % (27) |

### pathologist

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 40 % (25) | 94 % (35) | 100 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 70 % (27) | 97 % (30) | 100 % (29) |
| EGFR amplification, 10 copies | 76 % (33) | 64 % (22) | 69 % (32) |
| MET amplification, 6 copies | 100 % (28) | 100 % (30) | 100 % (29) |
| BRCA2 deletion of 2 exons, germline | 100 % (32) | 100 % (24) | 100 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 9 % (35) | 47 % (34) |
| LDLR gain of 1 exon, germline | 85 % (34) | 82 % (28) | 76 % (25) |
| LDLR gain of 1 exon, somatic | 3 % (31) | 7 % (28) | 11 % (35) |
| EGFR amplification with EGFRvIII | 78 % (32) | 73 % (33) | 71 % (24) |
| Chromosome 7 gain | 3 % (38) | 48 % (21) | 52 % (29) |
| 3p loss (CTNNB1) | 14 % (29) | 60 % (25) | 100 % (28) |
| ERBB2 amplification, subclonal | 92 % (26) | 100 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 3 % (35) | 43 % (28) | 78 % (27) |

### exact

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 40 % (25) | 94 % (35) | 100 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 70 % (27) | 97 % (30) | 100 % (29) |
| EGFR amplification, 10 copies | 70 % (33) | 55 % (22) | 69 % (32) |
| MET amplification, 6 copies | 100 % (28) | 100 % (30) | 100 % (29) |
| BRCA2 deletion of 2 exons, germline | 100 % (32) | 100 % (24) | 100 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 9 % (35) | 47 % (34) |
| LDLR gain of 1 exon, germline | 85 % (34) | 82 % (28) | 76 % (25) |
| LDLR gain of 1 exon, somatic | 3 % (31) | 7 % (28) | 11 % (35) |
| EGFR amplification with EGFRvIII | 75 % (32) | 64 % (33) | 71 % (24) |
| Chromosome 7 gain | 3 % (38) | 43 % (21) | 55 % (29) |
| 3p loss (CTNNB1) | 14 % (29) | 60 % (25) | 100 % (28) |
| ERBB2 amplification, subclonal | 92 % (26) | 100 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 3 % (35) | 43 % (28) | 78 % (27) |

## 3. Focal changes and the segmentation

### CDKN2A deletions missed above a purity of 0.54

CDKN2A homozygous deletions in samples without raised noise and of purity above 0.54: 31, missed: 0.

### The segment that holds the MET amplification

Runs: 100. The segment that covers the most targets of MET goes beyond MET in 0 (it reaches BRAF and EGFR in 0, and covers every target of chromosome 7 in 0); MET is then found in – of these runs, and in 88 % of the 100 others.

| Purity | Runs | Segment beyond MET | MET found |
|---|---|---|---|
| 0.20-0.37 | 32 | 0 % | 88 % |
| 0.37-0.54 | 34 | 0 % | 91 % |
| 0.54-0.70 | 34 | 0 % | 85 % |

## 4. Tests of gene levels (diagnostic, not part of ifCNV 2)

Gene tests: two-sided *p* of the *t* of `genes.tsv` below 0.05/4/30 = 4.17e-04, in samples whose estimated noise factor is 2 or less. False gene calls (no true change over at least half of the gene): 15 in 2144 samples, 0.007 per sample.

| Event | Calls (PASS) | Gene tests | Either |
|---|---|---|---|
| CDKN2A homozygous deletion | 75 % | 75 % | 75 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 78 % | 76 % | 78 % |
| EGFR amplification, 10 copies | 57 % | 88 % | 88 % |
| MET amplification, 6 copies | 88 % | 88 % | 88 % |
| BRCA2 deletion of 2 exons, germline | 85 % | 0 % | 85 % |
| BRCA2 deletion of 2 exons, somatic | 19 % | 0 % | 19 % |
| LDLR gain of 1 exon, germline | 71 % | 0 % | 71 % |
| LDLR gain of 1 exon, somatic | 7 % | 0 % | 7 % |
| EGFR amplification with EGFRvIII | 63 % | 90 % | 90 % |
| Chromosome 7 gain | 26 % | 40 % | 40 % |
| 3p loss (CTNNB1) | 49 % | 47 % | 49 % |
| ERBB2 amplification, subclonal | 79 % | 79 % | 79 % |
| PTEN heterozygous deletion | 34 % | 33 % | 34 % |

## 5. False PASS calls

False `PASS` calls, by condition:

| Condition | False PASS calls | Single targets | Genes or segments | Targets of the genes or segments (median, max) | deep_deletion or amplification |
|---|---|---|---|---|---|
| no purity | 113 | 39 | 74 | 4, 29 | 11 % |
| pathologist | 117 | 39 | 78 | 4, 29 | 70 % |
| exact | 117 | 39 | 78 | 4, 29 | 69 % |

Classes of the false calls:

| condition | deep_deletion | loss | gain | amplification |
|---|---|---|---|---|
| no purity | 2 | 55 | 46 | 10 |
| pathologist | 36 | 25 | 10 | 46 |
| exact | 38 | 23 | 13 | 43 |

False calls with the exact purity:

| Class | False calls | Median absolute log2 | Median purity |
|---|---|---|---|
| deep_deletion | 38 | 0.58 | 0.37 |
| loss | 23 | 0.39 | 0.59 |
| gain | 13 | 0.31 | 0.59 |
| amplification | 43 | 0.54 | 0.40 |

False calls per sample (exact purity), by simulated noise factor:

| Simulated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.029 | 308 |
| 0.9-1.1 | 0.054 | 1443 |
| 1.1-2 | 0.043 | 349 |
| ≥ 2 | 0.050 | 300 |

False calls per sample (exact purity), by estimated noise factor:

| Estimated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.079 | 292 |
| 0.9-1.1 | 0.049 | 1307 |
| 1.1-1.5 | 0.030 | 492 |
| 1.5-2 | 0.283 | 53 |
| > 2 | 0.000 | 256 |

False calls per sample (exact purity), by PoN membership:

| PoN membership | False calls per sample | Samples |
|---|---|---|
| member | 0.055 | 1539 |
| outside | 0.038 | 861 |

PASS calls classed `deep_deletion` or `amplification` (exact purity), and the share of the `deep_deletion` calls whose 95 % interval of copy number ends below 1 copy:

| Class | PASS calls | False | upper bound < 1 copy, false | upper bound < 1 copy, true |
|---|---|---|---|---|
| deep_deletion | 322 | 38 | 58 % | 87 % |
| amplification | 432 | 43 |  |  |

## 6. Where the large false segments come from

False `PASS` segments of 15 targets or more (exact purity): 15, at absolute levels of 0.19 to 0.48. Each run was simulated again from its seed (counts identical to those stored: yes). Offsets and noise: mean over the segment of the simulated gene offsets and correlated noise, times the noise factor; GC bias: mean over the segment of the simulated GC bias of the sample, minus its median over the panel.

Correlation of the level with the offsets and noise: 0.99; with the GC bias: -0.01. Segments in samples simulated with a noise factor of 2 or more whose estimated factor stayed at 2 or less: 4.

| Run | Sample | Targets | Genes | Chromosomes | Level | Offsets and noise | GC bias | k simulated | k estimated |
|---|---|---|---|---|---|---|---|---|---|
| 32 | S03 | 17 | FGFR2 | chr10 | +0.24 | +0.25 | +0.02 | 1.03 | 1.26 |
| 41 | S17 | 15 | ALK | chr2 | +0.27 | +0.24 | +0.01 | 1.06 | 0.99 |
| 44 | S06 | 17 | FGFR2 | chr10 | -0.32 | -0.36 | +0.01 | 1.00 | 0.87 |
| 49 | S06 | 18 | LDLR | chr19 | -0.35 | -0.27 | +0.01 | 2.10 | 1.96 |
| 51 | S12 | 29 | ALK | chr2 | +0.19 | +0.17 | +0.01 | 1.14 | 1.12 |
| 51 | S22 | 27 | RB1 | chr13 | +0.42 | +0.46 | -0.10 | 2.10 | 1.89 |
| 53 | S13 | 29 | ALK | chr2 | -0.20 | -0.19 | -0.05 | 1.08 | 1.00 |
| 53 | S19 | 20 | PIK3CA | chr3 | +0.33 | +0.27 | -0.03 | 1.14 | 1.12 |
| 59 | S13 | 22 | BRCA1 | chr17 | -0.22 | -0.28 | -0.00 | 1.15 | 1.30 |
| 64 | S15 | 18 | BRAF | chr7 | -0.45 | -0.51 | -0.00 | 2.04 | 1.72 |
| 68 | S12 | 17 | FGFR1 | chr8 | -0.48 | -0.44 | +0.01 | 2.03 | 1.75 |
| 70 | S23 | 20 | RB1 | chr13 | -0.22 | -0.21 | -0.17 | 1.17 | 1.14 |
| 79 | S13 | 20 | PIK3CA | chr3 | +0.22 | +0.25 | -0.03 | 0.89 | 0.92 |
| 86 | S13 | 27 | ERBB2 | chr17 | -0.26 | -0.18 | -0.04 | 0.84 | 1.42 |
| 88 | S12 | 29 | ALK | chr2 | +0.26 | +0.33 | +0.03 | 0.91 | 0.97 |

## 7. Calls behind the `recurrent` flags of EGFR amplifications (exact purity)

| Run | Event | Found (PASS) | Gain calls over EGFR in the other samples |
|---|---|---|---|
| 2 | EGFR amplification, 10 copies | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S17: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 2 | EGFR amplification with EGFRvIII | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S13: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 4 | EGFR amplification, 10 copies | False | S19: EGFR,MET (48 targets, pon_member,recurrent; event: Chromosome 7 gain); S21: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 4 | EGFR amplification with EGFRvIII | False | S08: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S19: EGFR,MET (48 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 5 | EGFR amplification, 10 copies | False | S01: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S08: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S08: EGFR (21 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 5 | EGFR amplification with EGFRvIII | False | S01: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S16: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 8 | EGFR amplification, 10 copies | False | S05: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S05: EGFR (21 targets, no flag; event: EGFR amplification with EGFRvIII); S15: EGFR,MET (48 targets, no flag; event: Chromosome 7 gain) |
| 10 | EGFR amplification, 10 copies | False | S05: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S07: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 10 | EGFR amplification with EGFRvIII | False | S07: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S24: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 14 | EGFR amplification, 10 copies | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S22: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 14 | EGFR amplification with EGFRvIII | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S04: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 17 | EGFR amplification, 10 copies | False | S01: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S05: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 17 | EGFR amplification with EGFRvIII | False | S05: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S09: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 19 | EGFR amplification, 10 copies | False | S10: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S19: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 19 | EGFR amplification with EGFRvIII | False | S10: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S24: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 21 | EGFR amplification, 10 copies | False | S01: EGFR,MET (48 targets, pon_member; event: Chromosome 7 gain); S10: EGFR (21 targets, noisy; event: EGFR amplification with EGFRvIII) |
| 22 | EGFR amplification, 10 copies | False | S16: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S18: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 22 | EGFR amplification with EGFRvIII | False | S18: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S21: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 23 | EGFR amplification, 10 copies | False | S01: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S01: EGFR (21 targets, no flag; event: EGFR amplification with EGFRvIII); S23: EGFR,MET (48 targets, no flag; event: Chromosome 7 gain) |
| 24 | EGFR amplification, 10 copies | False | S03: EGFR (28 targets, noisy,recurrent; event: Chromosome 7 gain); S07: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 24 | EGFR amplification with EGFRvIII | False | S03: EGFR (28 targets, noisy,recurrent; event: Chromosome 7 gain); S13: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 25 | EGFR amplification, 10 copies | False | S11: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S15: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 25 | EGFR amplification with EGFRvIII | False | S11: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S22: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 31 | EGFR amplification, 10 copies | False | S12: EGFR (28 targets, noisy,recurrent; event: EGFR amplification with EGFRvIII); S13: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 31 | EGFR amplification with EGFRvIII | False | S13: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S23: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 35 | EGFR amplification, 10 copies | False | S01: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain); S03: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S08: EGFR (15 targets, noisy,recurrent; event: MTAP + CDKN2A + CDKN2B homozygous deletion) |
| 35 | EGFR amplification with EGFRvIII | False | S01: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain); S08: EGFR (15 targets, noisy,recurrent; event: MTAP + CDKN2A + CDKN2B homozygous deletion); S19: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 37 | EGFR amplification, 10 copies | False | S03: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S22: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 37 | EGFR amplification with EGFRvIII | False | S05: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S22: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 41 | EGFR amplification, 10 copies | False | S10: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S24: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 41 | EGFR amplification with EGFRvIII | False | S04: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S10: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 42 | EGFR amplification, 10 copies | False | S07: EGFR (21 targets, noisy,recurrent; event: EGFR amplification with EGFRvIII); S24: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 42 | EGFR amplification with EGFRvIII | False | S04: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S24: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 47 | EGFR amplification, 10 copies | False | S02: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S19: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 47 | EGFR amplification with EGFRvIII | False | S01: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S19: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 49 | EGFR amplification, 10 copies | False | S13: EGFR (28 targets, noisy,recurrent; event: Chromosome 7 gain); S19: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 49 | EGFR amplification with EGFRvIII | False | S13: EGFR (28 targets, noisy,recurrent; event: Chromosome 7 gain); S20: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 56 | EGFR amplification, 10 copies | False | S13: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S16: EGFR (14 targets, noisy,recurrent; event: none) |
| 56 | EGFR amplification with EGFRvIII | False | S02: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S16: EGFR (14 targets, noisy,recurrent; event: none) |
| 58 | EGFR amplification, 10 copies | False | S12: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S24: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 58 | EGFR amplification with EGFRvIII | False | S21: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S24: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 63 | EGFR amplification, 10 copies | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S17: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 63 | EGFR amplification with EGFRvIII | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S16: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 68 | EGFR amplification, 10 copies | False | S11: EGFR (28 targets, recurrent; event: BRCA2 deletion of 2 exons, germline); S21: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S21: EGFR (21 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 68 | EGFR amplification with EGFRvIII | False | S09: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S11: EGFR (28 targets, recurrent; event: BRCA2 deletion of 2 exons, germline) |
| 71 | EGFR amplification, 10 copies | False | S16: EGFR (21 targets, no flag; event: EGFR amplification with EGFRvIII); S23: EGFR,MET (48 targets, pon_member; event: Chromosome 7 gain) |
| 73 | EGFR amplification, 10 copies | False | S03: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S17: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 73 | EGFR amplification with EGFRvIII | False | S13: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies); S17: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 75 | EGFR amplification, 10 copies | False | S20: EGFR,MET (48 targets, no flag; event: Chromosome 7 gain); S23: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S23: EGFR (21 targets, no flag; event: EGFR amplification with EGFRvIII) |
| 77 | EGFR amplification, 10 copies | False | S02: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S02: EGFR (21 targets, recurrent; event: EGFR amplification with EGFRvIII); S15: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 77 | EGFR amplification with EGFRvIII | False | S15: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S22: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 78 | EGFR amplification, 10 copies | False | S06: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S20: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 78 | EGFR amplification with EGFRvIII | False | S16: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S20: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 82 | EGFR amplification, 10 copies | False | S07: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S16: EGFR,MET,BRAF (66 targets, no flag; event: Chromosome 7 gain); S23: EGFR (28 targets, noisy,recurrent; event: MTAP + CDKN2A + CDKN2B homozygous deletion) |
| 82 | EGFR amplification with EGFRvIII | False | S03: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S16: EGFR,MET,BRAF (66 targets, no flag; event: Chromosome 7 gain); S23: EGFR (28 targets, noisy,recurrent; event: MTAP + CDKN2A + CDKN2B homozygous deletion) |
| 85 | EGFR amplification, 10 copies | False | S04: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S23: EGFR (28 targets, noisy,recurrent; event: EGFR amplification with EGFRvIII) |
| 85 | EGFR amplification with EGFRvIII | False | S04: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S15: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 87 | EGFR amplification, 10 copies | False | S16: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain); S19: EGFR (28 targets, noisy,recurrent; event: EGFR amplification with EGFRvIII) |
| 87 | EGFR amplification with EGFRvIII | False | S04: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S16: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 91 | EGFR amplification, 10 copies | False | S09: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S13: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 91 | EGFR amplification with EGFRvIII | False | S05: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S09: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 93 | EGFR amplification, 10 copies | False | S09: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S22: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 93 | EGFR amplification with EGFRvIII | False | S09: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S15: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 97 | EGFR amplification, 10 copies | False | S07: EGFR,MET (48 targets, pon_member,recurrent; event: Chromosome 7 gain); S18: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 97 | EGFR amplification with EGFRvIII | False | S04: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S07: EGFR,MET (48 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 98 | EGFR amplification, 10 copies | False | S09: EGFR (28 targets, noisy,recurrent; event: EGFR amplification with EGFRvIII); S19: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 98 | EGFR amplification with EGFRvIII | False | S19: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S23: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 99 | EGFR amplification, 10 copies | False | S01: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S06: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 99 | EGFR amplification with EGFRvIII | False | S01: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S19: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |

