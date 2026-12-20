# Simulated tumour panel: supplementary analyses (100 runs, seed 1, noise scale 0.5)

## 1. What became of each event (exact purity)

Counts over runs. *other*: samples simulated with a noise factor below 2; *noisy*: 2 or more. *filtered*: found only by calls with a flag that becomes a VCF filter.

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

## 2. Detection in samples without raised noise, by purity

Share found by `PASS` calls (number of samples in brackets).

### no purity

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
| EGFR amplification with EGFRvIII | 97 % (32) | 100 % (33) | 100 % (24) |
| Chromosome 7 gain | 29 % (38) | 90 % (21) | 100 % (29) |
| 3p loss (CTNNB1) | 14 % (29) | 36 % (25) | 96 % (28) |
| ERBB2 amplification, subclonal | 73 % (26) | 96 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 32 % (28) | 70 % (27) |

### pathologist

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
| Chromosome 7 gain | 61 % (38) | 100 % (21) | 100 % (29) |
| 3p loss (CTNNB1) | 17 % (29) | 40 % (25) | 100 % (28) |
| ERBB2 amplification, subclonal | 85 % (26) | 100 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 43 % (28) | 70 % (27) |

### exact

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

## 3. Focal changes and the segmentation

### CDKN2A deletions missed above a purity of 0.54

CDKN2A homozygous deletions in samples without raised noise and of purity above 0.54: 31, missed: 0.

### The segment that holds the MET amplification

Runs: 100. The segment that covers the most targets of MET goes beyond MET in 4 (it reaches BRAF and EGFR in 2, and covers every target of chromosome 7 in 2); MET is then found in 0 % of these runs, and in 92 % of the 96 others.

| Purity | Runs | Segment beyond MET | MET found |
|---|---|---|---|
| 0.20-0.37 | 32 | 9 % | 88 % |
| 0.37-0.54 | 34 | 3 % | 91 % |
| 0.54-0.70 | 34 | 0 % | 85 % |

## 4. Tests of gene levels (diagnostic, not part of ifCNV 2)

Gene tests: two-sided *p* of the *t* of `genes.tsv` below 0.05/4/30 = 4.17e-04, in samples whose estimated noise factor is 2 or less. False gene calls (no true change over at least half of the gene): 18 in 2144 samples, 0.008 per sample.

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

## 5. False PASS calls

False `PASS` calls, by condition:

| Condition | False PASS calls | Single targets | Segments | Targets of the segments (median, max) | deep_deletion or amplification |
|---|---|---|---|---|---|
| no purity | 115 | 35 | 80 | 4, 39 | 9 % |
| pathologist | 132 | 35 | 97 | 5, 66 | 61 % |
| exact | 135 | 35 | 100 | 5, 66 | 64 % |

Classes of the false calls:

| condition | deep_deletion | loss | gain | amplification |
|---|---|---|---|---|
| no purity | 1 | 59 | 46 | 9 |
| pathologist | 41 | 30 | 22 | 39 |
| exact | 44 | 30 | 19 | 42 |

False calls with the exact purity:

| Class | False calls | Median absolute log2 | Median purity |
|---|---|---|---|
| deep_deletion | 44 | 0.54 | 0.35 |
| loss | 30 | 0.29 | 0.58 |
| gain | 19 | 0.24 | 0.46 |
| amplification | 42 | 0.52 | 0.42 |

False calls per sample (exact purity), by simulated noise factor:

| Simulated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.026 | 308 |
| 0.9-1.1 | 0.060 | 1443 |
| 1.1-2 | 0.066 | 349 |
| ≥ 2 | 0.060 | 300 |

False calls per sample (exact purity), by estimated noise factor:

| Estimated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.068 | 292 |
| 0.9-1.1 | 0.056 | 1307 |
| 1.1-1.5 | 0.049 | 492 |
| 1.5-2 | 0.340 | 53 |
| > 2 | 0.000 | 256 |

False calls per sample (exact purity), by PoN membership:

| PoN membership | False calls per sample | Samples |
|---|---|---|
| member | 0.062 | 1539 |
| outside | 0.046 | 861 |

PASS calls classed `deep_deletion` or `amplification` (exact purity), and the share of the `deep_deletion` calls whose 95 % interval of copy number ends below 1 copy:

| Class | PASS calls | False | upper bound < 1 copy, false | upper bound < 1 copy, true |
|---|---|---|---|---|
| deep_deletion | 334 | 44 | 52 % | 86 % |
| amplification | 464 | 42 |  |  |

## 6. Where the large false segments come from

False `PASS` segments of 15 targets or more (exact purity): 30, at absolute levels of 0.13 to 0.45. Each run was simulated again from its seed (counts identical to those stored: yes). Offsets and noise: mean over the segment of the simulated gene offsets and correlated noise, times the noise factor; GC bias: mean over the segment of the simulated GC bias of the sample, minus its median over the panel.

Correlation of the level with the offsets and noise: 0.98; with the GC bias: -0.03. Segments in samples simulated with a noise factor of 2 or more whose estimated factor stayed at 2 or less: 9.

| Run | Sample | Targets | Genes | Chromosomes | Level | Offsets and noise | GC bias | k simulated | k estimated |
|---|---|---|---|---|---|---|---|---|---|
| 1 | S13 | 17 | EGFR | chr7 | -0.20 | -0.15 | -0.03 | 1.01 | 0.90 |
| 8 | S19 | 18 | ALK,IDH1 | chr2 | +0.22 | +0.12 | -0.02 | 0.97 | 1.02 |
| 10 | S19 | 66 | EGFR,MET,BRAF | chr7 (whole) | +0.16 | +0.11 | -0.01 | 1.06 | 1.18 |
| 14 | S22 | 59 | TP53,ERBB2,BRCA1 | chr17 (whole) | -0.14 | -0.10 | -0.00 | 1.15 | 1.14 |
| 17 | S16 | 31 | MET,BRAF | chr7 | -0.18 | -0.17 | +0.00 | 1.10 | 0.97 |
| 30 | S16 | 37 | ALK,IDH1 | chr2 (whole) | +0.15 | +0.21 | -0.02 | 1.30 | 1.21 |
| 31 | S23 | 26 | PTEN,FGFR2 | chr10 (whole) | +0.23 | +0.22 | -0.00 | 1.14 | 1.19 |
| 39 | S08 | 34 | CTNNB1,PIK3CA | chr3 (whole) | +0.34 | +0.22 | +0.00 | 2.24 | 1.80 |
| 43 | S01 | 20 | FGFR1,MYC | chr8 (whole) | +0.35 | +0.25 | +0.00 | 2.32 | 1.84 |
| 44 | S06 | 26 | PTEN,FGFR2 | chr10 (whole) | -0.23 | -0.26 | -0.01 | 1.00 | 0.87 |
| 45 | S07 | 27 | STK11,LDLR | chr19 (whole) | -0.19 | -0.14 | -0.13 | 0.98 | 1.17 |
| 49 | S06 | 27 | STK11,LDLR | chr19 (whole) | -0.25 | -0.21 | +0.00 | 2.10 | 1.96 |
| 51 | S11 | 27 | STK11,LDLR | chr19 (whole) | +0.16 | +0.13 | -0.09 | 1.02 | 1.02 |
| 51 | S12 | 33 | ALK,IDH1 | chr2 | +0.18 | +0.14 | +0.01 | 1.14 | 1.12 |
| 51 | S22 | 39 | BRCA2,RB1 | chr13 | +0.41 | +0.39 | -0.08 | 2.10 | 1.89 |
| 56 | S10 | 34 | CTNNB1,PIK3CA | chr3 (whole) | +0.26 | +0.14 | -0.01 | 2.18 | 1.97 |
| 57 | S24 | 16 | CTNNB1,PIK3CA | chr3 | -0.22 | -0.19 | +0.02 | 0.95 | 0.87 |
| 58 | S08 | 18 | ALK,IDH1 | chr2 | -0.21 | -0.25 | -0.01 | 0.91 | 0.96 |
| 62 | S22 | 27 | STK11,LDLR | chr19 (whole) | -0.16 | -0.14 | -0.13 | 1.03 | 1.15 |
| 64 | S15 | 18 | BRAF | chr7 | -0.45 | -0.51 | -0.00 | 2.04 | 1.72 |
| 65 | S04 | 37 | ALK,IDH1 | chr2 (whole) | -0.15 | -0.12 | +0.00 | 0.94 | 1.06 |
| 66 | S04 | 60 | FGFR3,PDGFRA,KIT | chr4 (whole) | +0.15 | +0.08 | -0.01 | 0.99 | 0.96 |
| 66 | S21 | 26 | PTEN,FGFR2 | chr10 (whole) | -0.26 | -0.32 | -0.01 | 2.03 | 1.98 |
| 67 | S06 | 17 | TP53,ERBB2 | chr17 | -0.21 | -0.19 | -0.04 | 1.02 | 0.89 |
| 68 | S12 | 20 | FGFR1,MYC | chr8 (whole) | -0.40 | -0.36 | +0.01 | 2.03 | 1.75 |
| 73 | S05 | 66 | EGFR,MET,BRAF | chr7 (whole) | -0.15 | -0.11 | -0.01 | 1.15 | 1.23 |
| 75 | S01 | 23 | TP53,ERBB2 | chr17 | -0.21 | -0.22 | +0.01 | 0.97 | 0.97 |
| 83 | S18 | 37 | ALK,IDH1 | chr2 (whole) | +0.15 | +0.07 | -0.01 | 1.02 | 1.00 |
| 85 | S20 | 26 | PTEN,FGFR2 | chr10 (whole) | +0.38 | +0.41 | -0.00 | 2.16 | 1.90 |
| 99 | S23 | 53 | EGFR,MET,BRAF | chr7 | -0.13 | -0.08 | -0.01 | 0.96 | 0.95 |

## 7. Calls behind the `recurrent` flags of EGFR amplifications (exact purity)

| Run | Event | Found (PASS) | Gain calls over EGFR in the other samples |
|---|---|---|---|
| 28 | EGFR amplification, 10 copies | False | S09: EGFR,MET (47 targets, noisy,recurrent; event: MET amplification, 6 copies); S20: EGFR,MET,BRAF (66 targets, noisy; event: Chromosome 7 gain); S24: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 28 | EGFR amplification with EGFRvIII | False | S09: EGFR,MET (47 targets, noisy,recurrent; event: MET amplification, 6 copies); S13: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S20: EGFR,MET,BRAF (66 targets, noisy; event: Chromosome 7 gain) |
| 68 | EGFR amplification, 10 copies | False | S11: EGFR (19 targets, recurrent; event: BRCA2 deletion of 2 exons, germline); S15: EGFR,MET,BRAF (66 targets, no flag; event: Chromosome 7 gain); S21: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S21: EGFR (21 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 68 | EGFR amplification with EGFRvIII | False | S09: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S11: EGFR (19 targets, recurrent; event: BRCA2 deletion of 2 exons, germline); S15: EGFR,MET,BRAF (66 targets, no flag; event: Chromosome 7 gain) |
