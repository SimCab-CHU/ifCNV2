# Simulated tumour panel

100 runs of 24 samples on 438 targets (seed 1, noise scale 0.5), 3.3 min. Each event is in one sample of each run: percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Isolated: the segmentation has a segment with exactly the bounds of the change.

| Event | Targets | no purity | pathologist's purity | exact purity | ifCNV 0.2 | Isolated |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 75 % | 75 % | 75 % | 37 % | 99 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 78 % | 78 % | 78 % | 43 % | 0 % |
| EGFR amplification, 10 copies | 28 | 64 % | 61 % | 57 % | 82 % | 100 % |
| MET amplification, 6 copies | 20 | 87 % | 88 % | 88 % | 53 % | 100 % |
| BRCA2 deletion of 2 exons, germline | 2 | 85 % | 85 % | 85 % | 0 % | 86 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 19 % | 19 % | 19 % | 0 % | 21 % |
| LDLR gain of 1 exon, germline | 1 | 71 % | 71 % | 71 % | 0 % | 63 % |
| LDLR gain of 1 exon, somatic | 1 | 7 % | 7 % | 7 % | 0 % | 5 % |
| EGFR amplification with EGFRvIII | 28 | 76 % | 66 % | 63 % | 78 % | see below |
| Chromosome 7 gain | 66 | 34 % | 26 % | 26 % | 0 % | 0 % |
| 3p loss (CTNNB1) | 14 | 49 % | 49 % | 49 % | 5 % | 100 % |
| ERBB2 amplification, subclonal | 27 | 79 % | 79 % | 79 % | 39 % | 99 % |
| PTEN heterozygous deletion | 9 | 34 % | 34 % | 34 % | 6 % | 100 % |

## Changes found, by purity

| Event | no purity, 0.20-0.37 | no purity, 0.37-0.54 | no purity, 0.54-0.70 | pathologist's purity, 0.20-0.37 | pathologist's purity, 0.37-0.54 | pathologist's purity, 0.54-0.70 | exact purity, 0.20-0.37 | exact purity, 0.37-0.54 | exact purity, 0.54-0.70 | ifCNV 0.2, 0.20-0.37 | ifCNV 0.2, 0.37-0.54 | ifCNV 0.2, 0.54-0.70 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 37 % | 89 % | 89 % | 37 % | 89 % | 89 % | 37 % | 89 % | 89 % | 22 % | 30 % | 56 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 59 % | 86 % | 88 % | 59 % | 86 % | 88 % | 59 % | 86 % | 88 % | 9 % | 51 % | 67 % |
| EGFR amplification, 10 copies | 65 % | 60 % | 66 % | 62 % | 56 % | 63 % | 57 % | 48 % | 63 % | 65 % | 88 % | 97 % |
| MET amplification, 6 copies | 88 % | 88 % | 85 % | 88 % | 91 % | 85 % | 88 % | 91 % | 85 % | 47 % | 47 % | 65 % |
| BRCA2 deletion of 2 exons, germline | 89 % | 80 % | 85 % | 89 % | 80 % | 85 % | 89 % | 80 % | 85 % | 0 % | 0 % | 0 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 8 % | 39 % | 0 % | 8 % | 39 % | 0 % | 8 % | 39 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, germline | 76 % | 74 % | 61 % | 76 % | 74 % | 61 % | 76 % | 74 % | 61 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, somatic | 3 % | 7 % | 11 % | 3 % | 7 % | 11 % | 3 % | 7 % | 11 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 78 % | 77 % | 71 % | 68 % | 69 % | 61 % | 68 % | 60 % | 61 % | 70 % | 74 % | 93 % |
| Chromosome 7 gain | 4 % | 52 % | 62 % | 2 % | 43 % | 47 % | 2 % | 39 % | 50 % | 0 % | 0 % | 0 % |
| 3p loss (CTNNB1) | 11 % | 54 % | 86 % | 11 % | 54 % | 86 % | 11 % | 54 % | 86 % | 0 % | 0 % | 14 % |
| ERBB2 amplification, subclonal | 80 % | 74 % | 82 % | 80 % | 74 % | 82 % | 80 % | 74 % | 82 % | 7 % | 45 % | 59 % |
| PTEN heterozygous deletion | 3 % | 33 % | 78 % | 3 % | 33 % | 78 % | 3 % | 33 % | 78 % | 0 % | 0 % | 22 % |

## Class of the changes found (ifCNV 2)

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets.

| Event | True class | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 44 % (75) | 96 % (75) | 100 % (75) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 35 % (78) | 91 % (78) | 100 % (78) |
| EGFR amplification, 10 copies | amplification | 100 % (64) | 100 % (61) | 100 % (57) |
| MET amplification, 6 copies | amplification | 76 % (87) | 98 % (88) | 100 % (88) |
| BRCA2 deletion of 2 exons, germline | loss | 78 % (85) | 7 % (85) | 0 % (85) |
| BRCA2 deletion of 2 exons, somatic | loss | 100 % (19) | 47 % (19) | 47 % (19) |
| LDLR gain of 1 exon, germline | gain | 76 % (71) | 10 % (71) | 3 % (71) |
| LDLR gain of 1 exon, somatic | gain | 86 % (7) | 43 % (7) | 43 % (7) |
| EGFR amplification with EGFRvIII | amplification | 100 % (76) | 100 % (66) | 100 % (63) |
| Chromosome 7 gain | gain | 100 % (34) | 69 % (26) | 92 % (26) |
| 3p loss (CTNNB1) | loss | 100 % (49) | 47 % (49) | 65 % (49) |
| ERBB2 amplification, subclonal | amplification | 43 % (79) | 91 % (79) | 100 % (79) |
| PTEN heterozygous deletion | loss | 100 % (34) | 62 % (34) | 62 % (34) |

## Classes given to germline changes (ifCNV 2)

| event | condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 85 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 19 | 0 | 66 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 79 | 0 | 6 |
| LDLR gain of 1 exon, germline | exact | 69 | 0 | 2 | 0 |
| LDLR gain of 1 exon, germline | no purity | 17 | 0 | 54 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 64 | 0 | 7 | 0 |

## Copy number of the changes found (ifCNV 2)

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes).

| Event | True copy number | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.98 | 0.00 | 0.00 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 1.04 | 0.04 | 0.01 |
| EGFR amplification, 10 copies | 10 | 4.75 | 3.17 | 0.32 |
| MET amplification, 6 copies | 6 | 2.23 | 1.43 | 0.27 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.06 | 0.85 | 1.00 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.37 | 0.32 | 0.13 |
| LDLR gain of 1 exon, germline | 3 | 0.13 | 1.46 | 1.45 |
| LDLR gain of 1 exon, somatic | 3 | 0.28 | 0.60 | 0.39 |
| EGFR amplification with EGFRvIII | 10 | 4.87 | 3.50 | 1.46 |
| Chromosome 7 gain | 3 | 0.42 | 0.30 | 0.08 |
| 3p loss (CTNNB1) | 1 | 0.46 | 0.35 | 0.10 |
| ERBB2 amplification, subclonal | 5 | 1.82 | 1.23 | 0.33 |
| PTEN heterozygous deletion | 1 | 0.42 | 0.26 | 0.10 |

## Boundaries

Share of the changes found (pathologist's purity) whose main call has their exact bounds. EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the segmentation cuts EGFR after exon 7 in 96 % of runs, and also before exon 2 in 78 %.

| Event | Exact bounds |
|---|---|
| CDKN2A homozygous deletion | 100 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 68 % |
| EGFR amplification, 10 copies | 100 % |
| MET amplification, 6 copies | 100 % |
| BRCA2 deletion of 2 exons, germline | 99 % |
| BRCA2 deletion of 2 exons, somatic | 95 % |
| LDLR gain of 1 exon, germline | 99 % |
| LDLR gain of 1 exon, somatic | 100 % |
| EGFR amplification with EGFRvIII | 58 % |
| Chromosome 7 gain | 69 % |
| 3p loss (CTNNB1) | 100 % |
| ERBB2 amplification, subclonal | 100 % |
| PTEN heterozygous deletion | 100 % |

## Changes lost to filters (ifCNV 2, exact purity)

Changes found by calls of any filter but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| 3p loss (CTNNB1) | noisy | 4 |
| BRCA2 deletion of 2 exons, germline | noisy | 2 |
| CDKN2A homozygous deletion | noisy | 4 |
| Chromosome 7 gain | noisy | 1 |
| Chromosome 7 gain | noisy,recurrent | 1 |
| Chromosome 7 gain | pon_member,recurrent | 3 |
| Chromosome 7 gain | recurrent | 13 |
| EGFR amplification with EGFRvIII | noisy | 5 |
| EGFR amplification with EGFRvIII | noisy,recurrent | 5 |
| EGFR amplification with EGFRvIII | recurrent | 24 |
| EGFR amplification with EGFRvIII | recurrent,single_target | 3 |
| EGFR amplification, 10 copies | noisy | 6 |
| EGFR amplification, 10 copies | noisy,recurrent | 6 |
| EGFR amplification, 10 copies | recurrent | 31 |
| ERBB2 amplification, subclonal | noisy | 17 |
| LDLR gain of 1 exon, germline | noisy,single_target | 1 |
| MET amplification, 6 copies | noisy | 12 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | noisy | 9 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.047 | 4 % | 0.047 | 0.050 | 0.053 | 0.037 |
| pathologist's purity | 0.049 | 5 % | 0.049 | 0.050 | 0.055 | 0.038 |
| exact purity | 0.049 | 5 % | 0.049 | 0.050 | 0.055 | 0.038 |
| ifCNV 0.2 | 0.007 | 1 % | 0.002 | 0.040 | 0.003 | 0.014 |

PoN membership is that of ifCNV 2's run, also for ifCNV 0.2.

## Time

Median time per run: no purity 2.1 s, pathologist's purity 2.1 s, exact purity 2.1 s, ifCNV 0.2 1.1 s.
