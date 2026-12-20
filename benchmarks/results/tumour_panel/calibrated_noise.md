# Simulated tumour panel

100 runs of 24 samples on 438 targets (seed 1, noise scale 1), 3.4 min. Each event is in one sample of each run: percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Isolated: the segmentation has a segment with exactly the bounds of the change.

| Event | Targets | no purity | pathologist's purity | exact purity | ifCNV 0.2 | Isolated |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 37 % | 37 % | 37 % | 18 % | 100 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 54 % | 54 % | 54 % | 22 % | 0 % |
| EGFR amplification, 10 copies | 28 | 84 % | 84 % | 83 % | 61 % | 100 % |
| MET amplification, 6 copies | 20 | 76 % | 76 % | 76 % | 33 % | 98 % |
| BRCA2 deletion of 2 exons, germline | 2 | 41 % | 41 % | 41 % | 0 % | 46 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 1 % | 1 % | 1 % | 0 % | 0 % |
| LDLR gain of 1 exon, germline | 1 | 8 % | 8 % | 8 % | 0 % | 5 % |
| LDLR gain of 1 exon, somatic | 1 | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 28 | 80 % | 80 % | 79 % | 47 % | see below |
| Chromosome 7 gain | 66 | 1 % | 1 % | 0 % | 0 % | 0 % |
| 3p loss (CTNNB1) | 14 | 9 % | 9 % | 9 % | 2 % | 99 % |
| ERBB2 amplification, subclonal | 27 | 58 % | 58 % | 58 % | 14 % | 98 % |
| PTEN heterozygous deletion | 9 | 6 % | 6 % | 6 % | 3 % | 100 % |

## Changes found, by purity

| Event | no purity, 0.20-0.37 | no purity, 0.37-0.54 | no purity, 0.54-0.70 | pathologist's purity, 0.20-0.37 | pathologist's purity, 0.37-0.54 | pathologist's purity, 0.54-0.70 | exact purity, 0.20-0.37 | exact purity, 0.37-0.54 | exact purity, 0.54-0.70 | ifCNV 0.2, 0.20-0.37 | ifCNV 0.2, 0.37-0.54 | ifCNV 0.2, 0.54-0.70 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 % | 24 % | 75 % | 4 % | 24 % | 75 % | 4 % | 24 % | 75 % | 0 % | 16 % | 33 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 12 % | 66 % | 82 % | 12 % | 66 % | 82 % | 12 % | 66 % | 82 % | 3 % | 17 % | 45 % |
| EGFR amplification, 10 copies | 78 % | 88 % | 89 % | 78 % | 88 % | 89 % | 78 % | 84 % | 89 % | 32 % | 72 % | 86 % |
| MET amplification, 6 copies | 69 % | 76 % | 82 % | 69 % | 76 % | 82 % | 69 % | 76 % | 82 % | 31 % | 18 % | 50 % |
| BRCA2 deletion of 2 exons, germline | 53 % | 37 % | 32 % | 53 % | 37 % | 32 % | 53 % | 37 % | 32 % | 0 % | 0 % | 0 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, germline | 11 % | 3 % | 10 % | 11 % | 3 % | 10 % | 11 % | 3 % | 10 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 76 % | 89 % | 75 % | 76 % | 89 % | 75 % | 76 % | 86 % | 75 % | 32 % | 51 % | 61 % |
| Chromosome 7 gain | 0 % | 0 % | 3 % | 0 % | 0 % | 3 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % |
| 3p loss (CTNNB1) | 3 % | 0 % | 23 % | 3 % | 0 % | 23 % | 3 % | 0 % | 23 % | 0 % | 0 % | 6 % |
| ERBB2 amplification, subclonal | 40 % | 48 % | 79 % | 40 % | 48 % | 79 % | 40 % | 48 % | 79 % | 0 % | 16 % | 23 % |
| PTEN heterozygous deletion | 0 % | 8 % | 11 % | 0 % | 8 % | 11 % | 0 % | 8 % | 11 % | 0 % | 3 % | 7 % |

## Class of the changes found (ifCNV 2)

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets.

| Event | True class | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 76 % (37) | 100 % (37) | 100 % (37) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 48 % (54) | 93 % (54) | 100 % (54) |
| EGFR amplification, 10 copies | amplification | 99 % (84) | 100 % (84) | 100 % (83) |
| MET amplification, 6 copies | amplification | 79 % (76) | 99 % (76) | 100 % (76) |
| BRCA2 deletion of 2 exons, germline | loss | 66 % (41) | 7 % (41) | 0 % (41) |
| BRCA2 deletion of 2 exons, somatic | loss | 100 % (1) | 0 % (1) | 0 % (1) |
| LDLR gain of 1 exon, germline | gain | 12 % (8) | 0 % (8) | 0 % (8) |
| LDLR gain of 1 exon, somatic | gain | – | – | – |
| EGFR amplification with EGFRvIII | amplification | 99 % (80) | 100 % (80) | 100 % (79) |
| Chromosome 7 gain | gain | 100 % (1) | 0 % (1) | – |
| 3p loss (CTNNB1) | loss | 100 % (9) | 33 % (9) | 11 % (9) |
| ERBB2 amplification, subclonal | amplification | 55 % (58) | 93 % (58) | 100 % (58) |
| PTEN heterozygous deletion | loss | 100 % (6) | 50 % (6) | 0 % (6) |

## Classes given to germline changes (ifCNV 2)

| event | condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 41 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 14 | 0 | 27 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 38 | 0 | 3 |
| LDLR gain of 1 exon, germline | exact | 8 | 0 | 0 | 0 |
| LDLR gain of 1 exon, germline | no purity | 7 | 0 | 1 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 8 | 0 | 0 | 0 |

## Copy number of the changes found (ifCNV 2)

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes).

| Event | True copy number | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.78 | 0.00 | 0.00 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 0.94 | 0.08 | 0.00 |
| EGFR amplification, 10 copies | 10 | 4.43 | 3.47 | 0.64 |
| MET amplification, 6 copies | 6 | 2.22 | 1.51 | 0.50 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.06 | 1.00 | 1.00 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.20 | 0.59 | 0.14 |
| LDLR gain of 1 exon, germline | 3 | 0.80 | 2.58 | 3.12 |
| LDLR gain of 1 exon, somatic | 3 | – | – | – |
| EGFR amplification with EGFRvIII | 10 | 5.09 | 4.03 | 1.27 |
| Chromosome 7 gain | 3 | 0.21 | 1.65 | – |
| 3p loss (CTNNB1) | 1 | 0.22 | 0.63 | 0.23 |
| ERBB2 amplification, subclonal | 5 | 1.69 | 1.01 | 0.54 |
| PTEN heterozygous deletion | 1 | 0.20 | 0.17 | 0.43 |

## Boundaries

Share of the changes found (pathologist's purity) whose main call has their exact bounds. EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the segmentation cuts EGFR after exon 7 in 62 % of runs, and also before exon 2 in 27 %.

| Event | Exact bounds |
|---|---|
| CDKN2A homozygous deletion | 100 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 33 % |
| EGFR amplification, 10 copies | 100 % |
| MET amplification, 6 copies | 100 % |
| BRCA2 deletion of 2 exons, germline | 90 % |
| BRCA2 deletion of 2 exons, somatic | 0 % |
| LDLR gain of 1 exon, germline | 100 % |
| LDLR gain of 1 exon, somatic | – |
| EGFR amplification with EGFRvIII | 46 % |
| Chromosome 7 gain | 100 % |
| 3p loss (CTNNB1) | 100 % |
| ERBB2 amplification, subclonal | 98 % |
| PTEN heterozygous deletion | 100 % |

## Changes lost to filters (ifCNV 2, exact purity)

Changes found by calls of any filter but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| 3p loss (CTNNB1) | noisy | 1 |
| CDKN2A homozygous deletion | noisy | 2 |
| Chromosome 7 gain | recurrent | 2 |
| EGFR amplification with EGFRvIII | noisy | 10 |
| EGFR amplification with EGFRvIII | recurrent | 6 |
| EGFR amplification with EGFRvIII | recurrent,single_target | 3 |
| EGFR amplification, 10 copies | noisy | 7 |
| EGFR amplification, 10 copies | noisy,recurrent | 3 |
| EGFR amplification, 10 copies | recurrent | 6 |
| ERBB2 amplification, subclonal | noisy | 7 |
| MET amplification, 6 copies | noisy | 4 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | noisy | 4 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.047 | 4 % | 0.049 | 0.037 | 0.050 | 0.040 |
| pathologist's purity | 0.047 | 4 % | 0.048 | 0.037 | 0.050 | 0.040 |
| exact purity | 0.047 | 4 % | 0.048 | 0.037 | 0.050 | 0.040 |
| ifCNV 0.2 | 0.019 | 2 % | 0.012 | 0.063 | 0.014 | 0.029 |

PoN membership is that of ifCNV 2's run, also for ifCNV 0.2.

## Time

Median time per run: no purity 2.3 s, pathologist's purity 2.3 s, exact purity 2.3 s, ifCNV 0.2 1.1 s.
