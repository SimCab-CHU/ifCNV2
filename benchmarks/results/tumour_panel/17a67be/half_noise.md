# Simulated tumour panel

100 runs of 24 samples on 438 targets (seed 1, noise scale 0.5), 4.1 min. Each event is in one sample of each run: percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Isolated: the segmentation has a segment with exactly the bounds of the change.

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

## Changes found, by purity

| Event | no purity, 0.20-0.37 | no purity, 0.37-0.54 | no purity, 0.54-0.70 | pathologist's purity, 0.20-0.37 | pathologist's purity, 0.37-0.54 | pathologist's purity, 0.54-0.70 | exact purity, 0.20-0.37 | exact purity, 0.37-0.54 | exact purity, 0.54-0.70 | ifCNV 0.2, 0.20-0.37 | ifCNV 0.2, 0.37-0.54 | ifCNV 0.2, 0.54-0.70 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 41 % | 92 % | 89 % | 41 % | 92 % | 89 % | 41 % | 92 % | 89 % | 22 % | 30 % | 56 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 78 % | 89 % | 88 % | 78 % | 89 % | 88 % | 78 % | 89 % | 88 % | 9 % | 51 % | 67 % |
| EGFR amplification, 10 copies | 80 % | 92 % | 89 % | 80 % | 92 % | 89 % | 80 % | 92 % | 89 % | 65 % | 88 % | 97 % |
| MET amplification, 6 copies | 88 % | 91 % | 85 % | 88 % | 91 % | 85 % | 88 % | 91 % | 85 % | 47 % | 47 % | 65 % |
| BRCA2 deletion of 2 exons, germline | 89 % | 80 % | 85 % | 89 % | 80 % | 85 % | 89 % | 80 % | 85 % | 0 % | 0 % | 0 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 11 % | 39 % | 0 % | 11 % | 39 % | 0 % | 11 % | 39 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, germline | 76 % | 74 % | 61 % | 76 % | 74 % | 61 % | 76 % | 74 % | 61 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, somatic | 3 % | 7 % | 11 % | 3 % | 7 % | 11 % | 3 % | 7 % | 11 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 86 % | 94 % | 86 % | 86 % | 91 % | 86 % | 86 % | 91 % | 86 % | 70 % | 74 % | 93 % |
| Chromosome 7 gain | 29 % | 83 % | 91 % | 56 % | 91 % | 91 % | 58 % | 91 % | 91 % | 0 % | 0 % | 0 % |
| 3p loss (CTNNB1) | 11 % | 32 % | 83 % | 14 % | 36 % | 86 % | 14 % | 36 % | 86 % | 0 % | 0 % | 14 % |
| ERBB2 amplification, subclonal | 63 % | 71 % | 82 % | 73 % | 74 % | 82 % | 73 % | 74 % | 82 % | 7 % | 45 % | 59 % |
| PTEN heterozygous deletion | 0 % | 25 % | 70 % | 0 % | 33 % | 70 % | 0 % | 33 % | 70 % | 0 % | 0 % | 22 % |

## Class of the changes found (ifCNV 2)

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets.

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

## Classes given to germline changes (ifCNV 2)

| event | condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 85 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 20 | 0 | 65 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 79 | 0 | 6 |
| LDLR gain of 1 exon, germline | exact | 69 | 0 | 2 | 0 |
| LDLR gain of 1 exon, germline | no purity | 17 | 0 | 54 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 63 | 0 | 8 | 0 |

## Copy number of the changes found (ifCNV 2)

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes).

| Event | True copy number | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 1.00 | 0.00 | 0.01 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 1.08 | 0.08 | 0.02 |
| EGFR amplification, 10 copies | 10 | 4.56 | 3.22 | 0.33 |
| MET amplification, 6 copies | 6 | 2.20 | 1.44 | 0.27 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.06 | 0.85 | 1.00 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.37 | 0.32 | 0.13 |
| LDLR gain of 1 exon, germline | 3 | 0.15 | 1.46 | 1.46 |
| LDLR gain of 1 exon, somatic | 3 | 0.28 | 0.60 | 0.39 |
| EGFR amplification with EGFRvIII | 10 | 4.82 | 3.48 | 1.58 |
| Chromosome 7 gain | 3 | 0.52 | 0.43 | 0.11 |
| 3p loss (CTNNB1) | 1 | 0.45 | 0.35 | 0.10 |
| ERBB2 amplification, subclonal | 5 | 1.78 | 1.12 | 0.35 |
| PTEN heterozygous deletion | 1 | 0.38 | 0.26 | 0.14 |

## Boundaries

Share of the changes found (pathologist's purity) whose main call has their exact bounds. EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the segmentation cuts EGFR after exon 7 in 94 % of runs, and also before exon 2 in 62 %.

| Event | Exact bounds |
|---|---|
| CDKN2A homozygous deletion | 87 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 100 % |
| EGFR amplification, 10 copies | 100 % |
| MET amplification, 6 copies | 95 % |
| BRCA2 deletion of 2 exons, germline | 99 % |
| BRCA2 deletion of 2 exons, somatic | 100 % |
| LDLR gain of 1 exon, germline | 99 % |
| LDLR gain of 1 exon, somatic | 100 % |
| EGFR amplification with EGFRvIII | 72 % |
| Chromosome 7 gain | 100 % |
| 3p loss (CTNNB1) | 78 % |
| ERBB2 amplification, subclonal | 84 % |
| PTEN heterozygous deletion | 84 % |

## Changes lost to filters (ifCNV 2, exact purity)

Changes found by calls of any filter but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| 3p loss (CTNNB1) | noisy | 4 |
| BRCA2 deletion of 2 exons, germline | noisy | 3 |
| BRCA2 deletion of 2 exons, somatic | noisy | 1 |
| CDKN2A homozygous deletion | noisy | 2 |
| Chromosome 7 gain | noisy | 6 |
| EGFR amplification with EGFRvIII | noisy | 10 |
| EGFR amplification with EGFRvIII | recurrent | 1 |
| EGFR amplification with EGFRvIII | recurrent,single_target | 1 |
| EGFR amplification, 10 copies | noisy | 12 |
| EGFR amplification, 10 copies | recurrent | 2 |
| ERBB2 amplification, subclonal | noisy | 16 |
| LDLR gain of 1 exon, germline | noisy | 1 |
| MET amplification, 6 copies | noisy | 9 |
| MET amplification, 6 copies | noisy,recurrent | 1 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | noisy | 13 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.048 | 5 % | 0.046 | 0.060 | 0.052 | 0.041 |
| pathologist's purity | 0.055 | 5 % | 0.054 | 0.060 | 0.060 | 0.046 |
| exact purity | 0.056 | 5 % | 0.056 | 0.060 | 0.062 | 0.046 |
| ifCNV 0.2 | 0.007 | 1 % | 0.002 | 0.040 | 0.003 | 0.014 |

PoN membership is that of ifCNV 2's run, also for ifCNV 0.2.

## Time

Median time per run: no purity 2.6 s, pathologist's purity 2.6 s, exact purity 2.6 s, ifCNV 0.2 1.2 s.
