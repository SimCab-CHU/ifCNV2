# Simulated tumour panel: supplementary analyses (100 runs, seed 1, noise scale 1)

## 1. What became of each event (exact purity)

Counts over runs. *other*: samples simulated with a noise factor below 2; *noisy*: 2 or more. *filtered*: found only by calls with a flag that becomes a VCF filter.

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

## 2. Detection in samples without raised noise, by purity

Share found by `PASS` calls (number of samples in brackets).

### no purity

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

### pathologist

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

### exact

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

## 3. Focal changes and the segmentation

### CDKN2A deletions missed above a purity of 0.54

CDKN2A homozygous deletions in samples without raised noise and of purity above 0.54: 31, missed: 6.

| Run | Sample | Purity | CDKN2A targets (log2) | Gene t | Segments of chromosome 9 |
|---|---|---|---|---|---|
| 16 | S23 | 0.57 | -1.07 -0.56 -0.47 -0.64 | -3.25 | MTAP_E1-CDKN2B_E1 (14): -0.23, t -1.8 |
| 28 | S05 | 0.68 | -1.23 -0.62 -0.92 -1.13 | -4.90 | MTAP_E1-CDKN2A_E1b (12): -0.40, t -3.5; CDKN2B_E2-CDKN2B_E1 (2): +0.60, t +2.8 |
| 46 | S07 | 0.57 | -1.28 -1.04 -1.10 -2.14 | -4.45 | MTAP_E1-CDKN2B_E1 (14): -0.32, t -2.7 |
| 53 | S06 | 0.55 | -0.89 -1.03 -1.14 -1.15 | -5.30 | MTAP_E1-CDKN2B_E1 (14): -0.13, t -1.2 |
| 69 | S17 | 0.55 | -0.94 -1.11 -1.24 -1.42 | -5.20 | MTAP_E1-CDKN2B_E1 (14): -0.17, t -1.6 |
| 97 | S06 | 0.59 | -1.41 -1.80 -1.13 -1.20 | -6.17 | MTAP_E1-CDKN2B_E1 (14): -0.30, t -3.2 |

### The segment that holds the MET amplification

Runs: 100. The segment that covers the most targets of MET goes beyond MET in 47 (it reaches BRAF and EGFR in 40, and covers every target of chromosome 7 in 38); MET is then found in 17 % of these runs, and in 98 % of the 53 others.

| Purity | Runs | Segment beyond MET | MET found |
|---|---|---|---|
| 0.20-0.37 | 32 | 88 % | 25 % |
| 0.37-0.54 | 34 | 38 % | 71 % |
| 0.54-0.70 | 34 | 18 % | 82 % |

## 4. Tests of gene levels (diagnostic, not part of ifCNV 2)

Gene tests: two-sided *p* of the *t* of `genes.tsv` below 0.05/4/30 = 4.17e-04, in samples whose estimated noise factor is 2 or less. False gene calls (no true change over at least half of the gene): 16 in 2133 samples, 0.008 per sample.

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

## 5. False PASS calls

False `PASS` calls, by condition:

| Condition | False PASS calls | Single targets | Segments | Targets of the segments (median, max) | deep_deletion or amplification |
|---|---|---|---|---|---|
| no purity | 141 | 33 | 108 | 5, 59 | 34 % |
| pathologist | 141 | 33 | 108 | 5, 59 | 79 % |
| exact | 141 | 33 | 108 | 5, 59 | 89 % |

Classes of the false calls:

| condition | deep_deletion | loss | gain | amplification |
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

False calls per sample (exact purity), by simulated noise factor:

| Simulated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.032 | 308 |
| 0.9-1.1 | 0.067 | 1443 |
| 1.1-2 | 0.063 | 349 |
| ≥ 2 | 0.040 | 300 |

False calls per sample (exact purity), by estimated noise factor:

| Estimated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.069 | 304 |
| 0.9-1.1 | 0.066 | 1370 |
| 1.1-1.5 | 0.040 | 424 |
| 1.5-2 | 0.343 | 35 |
| > 2 | 0.000 | 267 |

False calls per sample (exact purity), by PoN membership:

| PoN membership | False calls per sample | Samples |
|---|---|---|
| member | 0.065 | 1629 |
| outside | 0.045 | 771 |

PASS calls classed `deep_deletion` or `amplification` (exact purity), and the share of the `deep_deletion` calls whose 95 % interval of copy number ends below 1 copy:

| Class | PASS calls | False | upper bound < 1 copy, false | upper bound < 1 copy, true |
|---|---|---|---|---|
| deep_deletion | 229 | 73 | 73 % | 90 % |
| amplification | 342 | 52 |  |  |

## 6. Where the large false segments come from

False `PASS` segments of 15 targets or more (exact purity): 25, at absolute levels of 0.27 to 0.81. Each run was simulated again from its seed (counts identical to those stored: yes). Offsets and noise: mean over the segment of the simulated gene offsets and correlated noise, times the noise factor; GC bias: mean over the segment of the simulated GC bias of the sample, minus its median over the panel.

Correlation of the level with the offsets and noise: 0.98; with the GC bias: 0.17. Segments in samples simulated with a noise factor of 2 or more whose estimated factor stayed at 2 or less: 6.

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

## 7. Calls behind the `recurrent` flags of EGFR amplifications (exact purity)

| Run | Event | Found (PASS) | Gain calls over EGFR in the other samples |
|---|---|---|---|
| 28 | EGFR amplification, 10 copies | False | S09: EGFR,MET,BRAF (53 targets, noisy,recurrent; event: MET amplification, 6 copies); S20: EGFR,MET,BRAF (66 targets, noisy; event: Chromosome 7 gain); S24: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 28 | EGFR amplification with EGFRvIII | False | S09: EGFR,MET,BRAF (53 targets, noisy,recurrent; event: MET amplification, 6 copies); S13: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S20: EGFR,MET,BRAF (66 targets, noisy; event: Chromosome 7 gain) |
| 31 | EGFR amplification with EGFRvIII | False | S10: EGFR,MET,BRAF (66 targets, recurrent; event: MET amplification, 6 copies); S13: EGFR,MET,BRAF (66 targets, recurrent; event: Chromosome 7 gain); S23: EGFR (28 targets, no flag; event: EGFR amplification, 10 copies) |
| 77 | EGFR amplification, 10 copies | False | S02: EGFR (28 targets, no flag; event: EGFR amplification with EGFRvIII); S15: EGFR,MET,BRAF (66 targets, pon_member; event: Chromosome 7 gain) |
| 87 | EGFR amplification with EGFRvIII | False | S04: EGFR (28 targets, no flag; event: EGFR amplification, 10 copies); S16: EGFR,MET,BRAF (66 targets, pon_member; event: Chromosome 7 gain) |

## 8. GC correction

Same runs without GC correction: `tp_100_nofasta`.

Exact purity. *Found*: share of the runs (`PASS` calls), with and without the GC correction. *Expected shift*: mean over the runs of the level that the change gives in its sample (log2(1 + p(C − 2)/2) for a somatic change to C copies at purity p, log2(C/2) for a germline one; not given for EGFRvIII, whose targets have two copy numbers). *Kept*: mean log2 ratio of the targets of the change in its sample, over the expected shift. *Removed*: mean of the level without the correction minus the level with it, over the targets of the change, in its sample and in the 23 others.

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
