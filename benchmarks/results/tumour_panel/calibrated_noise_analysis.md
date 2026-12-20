# Simulated tumour panel: supplementary analyses (100 runs, seed 1, noise scale 1)

## 1. What became of each event (exact purity)

Counts over runs. *other*: samples simulated with a noise factor below 2; *noisy*: 2 or more. *filtered*: found only by calls with a flag that becomes a VCF filter.

| Event | other: n | other: found | other: filtered | other: missed | noisy: n | noisy: found | noisy: filtered | noisy: missed | carrier in the PoN |
|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 91 | 36 | 0 | 55 | 9 | 1 | 2 | 6 | 72 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 86 | 53 | 0 | 33 | 14 | 1 | 4 | 9 | 29 % |
| EGFR amplification, 10 copies | 87 | 82 | 5 | 0 | 13 | 1 | 11 | 1 | 0 % |
| MET amplification, 6 copies | 87 | 76 | 0 | 11 | 13 | 0 | 4 | 9 | 13 % |
| BRCA2 deletion of 2 exons, germline | 85 | 41 | 0 | 44 | 15 | 0 | 0 | 15 | 81 % |
| BRCA2 deletion of 2 exons, somatic | 90 | 1 | 0 | 89 | 10 | 0 | 0 | 10 | 85 % |
| LDLR gain of 1 exon, germline | 87 | 8 | 0 | 79 | 13 | 0 | 0 | 13 | 85 % |
| LDLR gain of 1 exon, somatic | 94 | 0 | 0 | 94 | 6 | 0 | 0 | 6 | 91 % |
| EGFR amplification with EGFRvIII | 89 | 79 | 9 | 1 | 11 | 0 | 10 | 1 | 1 % |
| Chromosome 7 gain | 88 | 0 | 2 | 86 | 12 | 0 | 0 | 12 | 63 % |
| 3p loss (CTNNB1) | 82 | 9 | 0 | 73 | 18 | 0 | 1 | 17 | 73 % |
| ERBB2 amplification, subclonal | 80 | 58 | 0 | 22 | 20 | 0 | 7 | 13 | 20 % |
| PTEN heterozygous deletion | 90 | 6 | 0 | 84 | 10 | 0 | 0 | 10 | 82 % |

## 2. Detection in samples without raised noise, by purity

Share found by `PASS` calls (number of samples in brackets).

### no purity

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 4 % (25) | 26 % (35) | 84 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 15 % (27) | 73 % (30) | 93 % (29) |
| EGFR amplification, 10 copies | 91 % (33) | 100 % (22) | 97 % (32) |
| MET amplification, 6 copies | 79 % (28) | 87 % (30) | 97 % (29) |
| BRCA2 deletion of 2 exons, germline | 59 % (32) | 46 % (24) | 38 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 0 % (35) | 3 % (34) |
| LDLR gain of 1 exon, germline | 12 % (34) | 4 % (28) | 12 % (25) |
| LDLR gain of 1 exon, somatic | 0 % (31) | 0 % (28) | 0 % (35) |
| EGFR amplification with EGFRvIII | 88 % (32) | 94 % (33) | 88 % (24) |
| Chromosome 7 gain | 0 % (38) | 0 % (21) | 3 % (29) |
| 3p loss (CTNNB1) | 3 % (29) | 0 % (25) | 29 % (28) |
| ERBB2 amplification, subclonal | 46 % (26) | 65 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 11 % (28) | 11 % (27) |

### pathologist

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 4 % (25) | 26 % (35) | 84 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 15 % (27) | 73 % (30) | 93 % (29) |
| EGFR amplification, 10 copies | 91 % (33) | 100 % (22) | 97 % (32) |
| MET amplification, 6 copies | 79 % (28) | 87 % (30) | 97 % (29) |
| BRCA2 deletion of 2 exons, germline | 59 % (32) | 46 % (24) | 38 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 0 % (35) | 3 % (34) |
| LDLR gain of 1 exon, germline | 12 % (34) | 4 % (28) | 12 % (25) |
| LDLR gain of 1 exon, somatic | 0 % (31) | 0 % (28) | 0 % (35) |
| EGFR amplification with EGFRvIII | 88 % (32) | 94 % (33) | 88 % (24) |
| Chromosome 7 gain | 0 % (38) | 0 % (21) | 3 % (29) |
| 3p loss (CTNNB1) | 3 % (29) | 0 % (25) | 29 % (28) |
| ERBB2 amplification, subclonal | 46 % (26) | 65 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 11 % (28) | 11 % (27) |

### exact

| Event | 0.20-0.37 | 0.37-0.54 | 0.54-0.70 |
|---|---|---|---|
| CDKN2A homozygous deletion | 4 % (25) | 26 % (35) | 84 % (31) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 15 % (27) | 73 % (30) | 93 % (29) |
| EGFR amplification, 10 copies | 91 % (33) | 95 % (22) | 97 % (32) |
| MET amplification, 6 copies | 79 % (28) | 87 % (30) | 97 % (29) |
| BRCA2 deletion of 2 exons, germline | 59 % (32) | 46 % (24) | 38 % (29) |
| BRCA2 deletion of 2 exons, somatic | 0 % (21) | 0 % (35) | 3 % (34) |
| LDLR gain of 1 exon, germline | 12 % (34) | 4 % (28) | 12 % (25) |
| LDLR gain of 1 exon, somatic | 0 % (31) | 0 % (28) | 0 % (35) |
| EGFR amplification with EGFRvIII | 88 % (32) | 91 % (33) | 88 % (24) |
| Chromosome 7 gain | 0 % (38) | 0 % (21) | 0 % (29) |
| 3p loss (CTNNB1) | 3 % (29) | 0 % (25) | 29 % (28) |
| ERBB2 amplification, subclonal | 46 % (26) | 65 % (23) | 100 % (31) |
| PTEN heterozygous deletion | 0 % (35) | 11 % (28) | 11 % (27) |

## 3. Focal changes and the segmentation

### CDKN2A deletions missed above a purity of 0.54

CDKN2A homozygous deletions in samples without raised noise and of purity above 0.54: 31, missed: 5.

| Run | Sample | Purity | CDKN2A targets (log2) | Gene t | Segments of chromosome 9 |
|---|---|---|---|---|---|
| 16 | S23 | 0.57 | -1.07 -0.56 -0.47 -0.64 | -3.32 | MTAP_E1-MTAP_E8 (8): -0.19, t -1.1; CDKN2A_E3-CDKN2A_E1b (4): -0.68, t -3.1; CDKN2B_E2-CDKN2B_E1 (2): +0.29, t +1.1 |
| 23 | S07 | 0.63 | -1.61 -1.14 -1.16 -1.39 | -7.20 | MTAP_E1-MTAP_E8 (8): +0.03, t +0.2; CDKN2A_E3-CDKN2A_E1b (4): -1.29, t -6.6; CDKN2B_E2-CDKN2B_E1 (2): -0.23, t -0.9 |
| 28 | S05 | 0.68 | -1.23 -0.62 -0.92 -1.13 | -4.74 | MTAP_E1-MTAP_E8 (8): -0.16, t -1.2; CDKN2A_E3-CDKN2A_E1b (4): -1.11, t -4.8; CDKN2B_E2-CDKN2B_E1 (2): +0.60, t +2.8 |
| 46 | S07 | 0.57 | -1.28 -1.04 -1.10 -2.14 | -3.43 | MTAP_E1-MTAP_E8 (8): -0.08, t -0.5; CDKN2A_E3-CDKN2A_E1b (4): -0.96, t -4.4; CDKN2B_E2-CDKN2B_E1 (2): -0.15, t -0.6 |
| 69 | S17 | 0.55 | -0.94 -1.11 -1.24 -1.42 | -4.18 | MTAP_E1-MTAP_E8 (8): +0.17, t +1.2; CDKN2A_E3-CDKN2A_E1b (4): -1.18, t -5.5; CDKN2B_E2-CDKN2B_E1 (2): -0.02, t -0.1 |

### The segment that holds the MET amplification

Runs: 100. The segment that covers the most targets of MET goes beyond MET in 0 (it reaches BRAF and EGFR in 0, and covers every target of chromosome 7 in 0); MET is then found in – of these runs, and in 76 % of the 100 others.

| Purity | Runs | Segment beyond MET | MET found |
|---|---|---|---|
| 0.20-0.37 | 32 | 0 % | 69 % |
| 0.37-0.54 | 34 | 0 % | 76 % |
| 0.54-0.70 | 34 | 0 % | 82 % |

## 4. Tests of gene levels (diagnostic, not part of ifCNV 2)

Gene tests: two-sided *p* of the *t* of `genes.tsv` below 0.05/4/30 = 4.17e-04, in samples whose estimated noise factor is 2 or less. False gene calls (no true change over at least half of the gene): 15 in 2133 samples, 0.007 per sample.

| Event | Calls (PASS) | Gene tests | Either |
|---|---|---|---|
| CDKN2A homozygous deletion | 37 % | 35 % | 37 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 54 % | 52 % | 54 % |
| EGFR amplification, 10 copies | 83 % | 89 % | 89 % |
| MET amplification, 6 copies | 76 % | 77 % | 77 % |
| BRCA2 deletion of 2 exons, germline | 41 % | 0 % | 41 % |
| BRCA2 deletion of 2 exons, somatic | 1 % | 0 % | 1 % |
| LDLR gain of 1 exon, germline | 8 % | 0 % | 8 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 79 % | 88 % | 88 % |
| Chromosome 7 gain | 0 % | 2 % | 2 % |
| 3p loss (CTNNB1) | 9 % | 8 % | 9 % |
| ERBB2 amplification, subclonal | 58 % | 56 % | 58 % |
| PTEN heterozygous deletion | 6 % | 5 % | 6 % |

## 5. False PASS calls

False `PASS` calls, by condition:

| Condition | False PASS calls | Single targets | Genes or segments | Targets of the genes or segments (median, max) | deep_deletion or amplification |
|---|---|---|---|---|---|
| no purity | 113 | 33 | 80 | 3, 29 | 42 % |
| pathologist | 112 | 33 | 79 | 3, 29 | 84 % |
| exact | 112 | 33 | 79 | 3, 29 | 99 % |

Classes of the false calls:

| condition | deep_deletion | loss | gain | amplification |
|---|---|---|---|---|
| no purity | 15 | 50 | 16 | 32 |
| pathologist | 52 | 13 | 5 | 42 |
| exact | 64 | 1 | 0 | 47 |

False calls with the exact purity:

| Class | False calls | Median absolute log2 | Median purity |
|---|---|---|---|
| deep_deletion | 64 | 0.89 | 0.48 |
| loss | 1 | 0.43 | 0.57 |
| amplification | 47 | 0.82 | 0.46 |

False calls per sample (exact purity), by simulated noise factor:

| Simulated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.026 | 308 |
| 0.9-1.1 | 0.051 | 1443 |
| 1.1-2 | 0.057 | 349 |
| ≥ 2 | 0.037 | 300 |

False calls per sample (exact purity), by estimated noise factor:

| Estimated noise factor | False calls per sample | Samples |
|---|---|---|
| < 0.9 | 0.056 | 304 |
| 0.9-1.1 | 0.050 | 1370 |
| 1.1-1.5 | 0.038 | 424 |
| 1.5-2 | 0.314 | 35 |
| > 2 | 0.000 | 267 |

False calls per sample (exact purity), by PoN membership:

| PoN membership | False calls per sample | Samples |
|---|---|---|
| member | 0.050 | 1629 |
| outside | 0.040 | 771 |

PASS calls classed `deep_deletion` or `amplification` (exact purity), and the share of the `deep_deletion` calls whose 95 % interval of copy number ends below 1 copy:

| Class | PASS calls | False | upper bound < 1 copy, false | upper bound < 1 copy, true |
|---|---|---|---|---|
| deep_deletion | 221 | 64 | 70 % | 90 % |
| amplification | 380 | 47 |  |  |

## 6. Where the large false segments come from

False `PASS` segments of 15 targets or more (exact purity): 18, at absolute levels of 0.37 to 0.99. Each run was simulated again from its seed (counts identical to those stored: yes). Offsets and noise: mean over the segment of the simulated gene offsets and correlated noise, times the noise factor; GC bias: mean over the segment of the simulated GC bias of the sample, minus its median over the panel.

Correlation of the level with the offsets and noise: 0.98; with the GC bias: -0.02. Segments in samples simulated with a noise factor of 2 or more whose estimated factor stayed at 2 or less: 6.

| Run | Sample | Targets | Genes | Chromosomes | Level | Offsets and noise | GC bias | k simulated | k estimated |
|---|---|---|---|---|---|---|---|---|---|
| 9 | S17 | 27 | ERBB2 | chr17 | +0.37 | +0.23 | -0.08 | 1.00 | 1.14 |
| 26 | S21 | 22 | BRCA1 | chr17 | +0.81 | +0.66 | +0.00 | 2.10 | 1.99 |
| 33 | S01 | 20 | PIK3CA | chr3 | -0.99 | -1.24 | -0.00 | 2.48 | 1.97 |
| 39 | S08 | 28 | EGFR | chr7 | -0.68 | -0.52 | -0.01 | 2.24 | 1.88 |
| 44 | S06 | 17 | FGFR2 | chr10 | -0.66 | -0.73 | +0.01 | 1.00 | 1.04 |
| 49 | S06 | 18 | LDLR | chr19 | -0.70 | -0.55 | +0.01 | 2.10 | 1.86 |
| 51 | S12 | 29 | ALK | chr2 | +0.37 | +0.33 | +0.01 | 1.14 | 1.12 |
| 53 | S13 | 29 | ALK | chr2 | -0.39 | -0.37 | -0.05 | 1.08 | 1.08 |
| 53 | S19 | 20 | PIK3CA | chr3 | +0.61 | +0.53 | -0.03 | 1.14 | 1.08 |
| 53 | S21 | 22 | PDGFRA | chr4 | +0.44 | +0.65 | +0.01 | 1.07 | 1.19 |
| 58 | S24 | 20 | PIK3CA | chr3 | -0.67 | -0.47 | -0.00 | 1.01 | 1.06 |
| 59 | S13 | 22 | BRCA1 | chr17 | -0.43 | -0.56 | -0.00 | 1.15 | 1.15 |
| 64 | S15 | 18 | BRAF | chr7 | -0.85 | -1.03 | -0.00 | 2.04 | 1.73 |
| 68 | S12 | 17 | FGFR1 | chr8 | -0.92 | -0.88 | +0.01 | 2.03 | 1.77 |
| 76 | S05 | 17 | FGFR2 | chr10 | +0.44 | +0.40 | +0.01 | 1.10 | 1.02 |
| 79 | S13 | 20 | PIK3CA | chr3 | +0.45 | +0.49 | -0.03 | 0.89 | 0.92 |
| 83 | S14 | 22 | PDGFRA | chr4 | +0.54 | +0.57 | +0.02 | 1.13 | 1.29 |
| 88 | S12 | 29 | ALK | chr2 | +0.53 | +0.65 | +0.03 | 0.91 | 1.03 |

## 7. Calls behind the `recurrent` flags of EGFR amplifications (exact purity)

| Run | Event | Found (PASS) | Gain calls over EGFR in the other samples |
|---|---|---|---|
| 10 | EGFR amplification, 10 copies | False | S05: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S05: EGFR (21 targets, recurrent; event: EGFR amplification with EGFRvIII); S07: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 10 | EGFR amplification with EGFRvIII | False | S07: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S24: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 14 | EGFR amplification, 10 copies | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S22: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 14 | EGFR amplification with EGFRvIII | False | S02: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S04: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 22 | EGFR amplification, 10 copies | False | S16: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S18: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain) |
| 22 | EGFR amplification with EGFRvIII | False | S18: EGFR,MET (48 targets, recurrent; event: Chromosome 7 gain); S21: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies) |
| 35 | EGFR amplification, 10 copies | False | S03: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S03: EGFR (21 targets, recurrent; event: EGFR amplification with EGFRvIII); S08: EGFR (15 targets, recurrent; event: MTAP + CDKN2A + CDKN2B homozygous deletion) |
| 35 | EGFR amplification with EGFRvIII | False | S08: EGFR (15 targets, recurrent; event: MTAP + CDKN2A + CDKN2B homozygous deletion); S19: EGFR (28 targets, noisy,recurrent; event: EGFR amplification, 10 copies) |
| 46 | EGFR amplification, 10 copies | False | S08: EGFR (1 targets, single_target; event: EGFR amplification with EGFRvIII); S08: EGFR (21 targets, recurrent; event: EGFR amplification with EGFRvIII); S23: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 46 | EGFR amplification with EGFRvIII | False | S02: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S23: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 67 | EGFR amplification, 10 copies | False | S12: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S17: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 67 | EGFR amplification with EGFRvIII | False | S11: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S12: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 78 | EGFR amplification, 10 copies | False | S06: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S20: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 78 | EGFR amplification with EGFRvIII | False | S16: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S20: EGFR (28 targets, pon_member,recurrent; event: Chromosome 7 gain) |
| 84 | EGFR amplification, 10 copies | False | S04: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII); S18: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 84 | EGFR amplification with EGFRvIII | False | S05: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S18: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |
| 91 | EGFR amplification, 10 copies | False | S09: EGFR (28 targets, recurrent; event: Chromosome 7 gain); S13: EGFR (28 targets, recurrent; event: EGFR amplification with EGFRvIII) |
| 91 | EGFR amplification with EGFRvIII | False | S05: EGFR (28 targets, recurrent; event: EGFR amplification, 10 copies); S09: EGFR (28 targets, recurrent; event: Chromosome 7 gain) |

## 8. GC correction

Same runs without GC correction: `tp_100_nofasta`.

Exact purity. *Found*: share of the runs (`PASS` calls), with and without the GC correction. *Expected shift*: mean over the runs of the level that the change gives in its sample (log2(1 + p(C − 2)/2) for a somatic change to C copies at purity p, log2(C/2) for a germline one; not given for EGFRvIII, whose targets have two copy numbers). *Kept*: mean log2 ratio of the targets of the change in its sample, over the expected shift. *Removed*: mean of the level without the correction minus the level with it, over the targets of the change, in its sample and in the 23 others.

| Event | Found, with | Found, without | Expected shift | Kept, with | Kept, without | Removed in the carrier | Removed in the others |
|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 37 % | 37 % | -0.97 | 95 % | 97 % | -0.021 | -0.002 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 54 % | 54 % | -0.90 | 98 % | 101 % | -0.027 | -0.000 |
| EGFR amplification, 10 copies | 83 % | 79 % | +1.41 | 94 % | 95 % | +0.014 | +0.003 |
| MET amplification, 6 copies | 76 % | 77 % | +0.93 | 93 % | 96 % | +0.030 | -0.002 |
| BRCA2 deletion of 2 exons, germline | 41 % | 43 % | -1.00 | 96 % | 98 % | -0.020 | -0.003 |
| BRCA2 deletion of 2 exons, somatic | 1 % | 1 % | -0.40 | 100 % | 102 % | -0.010 | -0.003 |
| LDLR gain of 1 exon, germline | 8 % | 8 % | +0.58 | 98 % | 99 % | +0.006 | -0.001 |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | +0.30 | 117 % | 121 % | +0.012 | +0.000 |
| EGFR amplification with EGFRvIII | 79 % | 79 % | – | – | – | +0.014 | +0.003 |
| Chromosome 7 gain | 0 % | 1 % | +0.27 | 82 % | 86 % | +0.012 | +0.001 |
| 3p loss (CTNNB1) | 9 % | 8 % | -0.37 | 95 % | 98 % | -0.012 | +0.004 |
| ERBB2 amplification, subclonal | 58 % | 62 % | +0.75 | 83 % | 95 % | +0.089 | -0.000 |
| PTEN heterozygous deletion | 6 % | 7 % | -0.35 | 87 % | 89 % | -0.009 | -0.001 |

