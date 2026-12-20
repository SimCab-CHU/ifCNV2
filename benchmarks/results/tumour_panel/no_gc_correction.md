# Simulated tumour panel

100 runs of 24 samples on 438 targets (seed 1, noise scale 1, no GC correction), 2.8 min. Each event is in one sample of each run: percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Isolated: the segmentation has a segment with exactly the bounds of the change.

| Event | Targets | no purity | pathologist's purity | exact purity | Isolated |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 37 % | 37 % | 37 % | 100 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 54 % | 54 % | 54 % | 0 % |
| EGFR amplification, 10 copies | 28 | 79 % | 79 % | 79 % | 100 % |
| MET amplification, 6 copies | 20 | 77 % | 77 % | 77 % | 99 % |
| BRCA2 deletion of 2 exons, germline | 2 | 43 % | 43 % | 43 % | 48 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 1 % | 1 % | 1 % | 0 % |
| LDLR gain of 1 exon, germline | 1 | 8 % | 8 % | 8 % | 4 % |
| LDLR gain of 1 exon, somatic | 1 | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 28 | 82 % | 79 % | 79 % | see below |
| Chromosome 7 gain | 66 | 4 % | 1 % | 1 % | 0 % |
| 3p loss (CTNNB1) | 14 | 8 % | 8 % | 8 % | 100 % |
| ERBB2 amplification, subclonal | 27 | 62 % | 62 % | 62 % | 99 % |
| PTEN heterozygous deletion | 9 | 7 % | 7 % | 7 % | 100 % |

## Changes found, by purity

| Event | no purity, 0.20-0.37 | no purity, 0.37-0.54 | no purity, 0.54-0.70 | pathologist's purity, 0.20-0.37 | pathologist's purity, 0.37-0.54 | pathologist's purity, 0.54-0.70 | exact purity, 0.20-0.37 | exact purity, 0.37-0.54 | exact purity, 0.54-0.70 |
|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 % | 19 % | 81 % | 4 % | 19 % | 81 % | 4 % | 19 % | 81 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 6 % | 63 % | 91 % | 6 % | 63 % | 91 % | 6 % | 63 % | 91 % |
| EGFR amplification, 10 copies | 80 % | 72 % | 83 % | 80 % | 72 % | 83 % | 80 % | 72 % | 83 % |
| MET amplification, 6 copies | 62 % | 82 % | 85 % | 62 % | 82 % | 85 % | 62 % | 82 % | 85 % |
| BRCA2 deletion of 2 exons, germline | 50 % | 43 % | 35 % | 50 % | 43 % | 35 % | 50 % | 43 % | 35 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % |
| LDLR gain of 1 exon, germline | 13 % | 3 % | 6 % | 13 % | 3 % | 6 % | 13 % | 3 % | 6 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 81 % | 86 % | 79 % | 81 % | 80 % | 75 % | 81 % | 80 % | 75 % |
| Chromosome 7 gain | 0 % | 4 % | 9 % | 0 % | 4 % | 0 % | 0 % | 4 % | 0 % |
| 3p loss (CTNNB1) | 0 % | 0 % | 23 % | 0 % | 0 % | 23 % | 0 % | 0 % | 23 % |
| ERBB2 amplification, subclonal | 50 % | 52 % | 79 % | 50 % | 52 % | 79 % | 50 % | 52 % | 79 % |
| PTEN heterozygous deletion | 3 % | 11 % | 7 % | 3 % | 11 % | 7 % | 3 % | 11 % | 7 % |

## Class of the changes found (ifCNV 2)

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets.

| Event | True class | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 81 % (37) | 100 % (37) | 100 % (37) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 52 % (54) | 94 % (54) | 100 % (54) |
| EGFR amplification, 10 copies | amplification | 100 % (79) | 100 % (79) | 100 % (79) |
| MET amplification, 6 copies | amplification | 83 % (77) | 99 % (77) | 100 % (77) |
| BRCA2 deletion of 2 exons, germline | loss | 65 % (43) | 7 % (43) | 0 % (43) |
| BRCA2 deletion of 2 exons, somatic | loss | 100 % (1) | 0 % (1) | 0 % (1) |
| LDLR gain of 1 exon, germline | gain | 38 % (8) | 0 % (8) | 0 % (8) |
| LDLR gain of 1 exon, somatic | gain | – | – | – |
| EGFR amplification with EGFRvIII | amplification | 99 % (82) | 100 % (79) | 100 % (79) |
| Chromosome 7 gain | gain | 100 % (4) | 0 % (1) | 0 % (1) |
| 3p loss (CTNNB1) | loss | 100 % (8) | 25 % (8) | 25 % (8) |
| ERBB2 amplification, subclonal | amplification | 61 % (62) | 98 % (62) | 100 % (62) |
| PTEN heterozygous deletion | loss | 100 % (7) | 14 % (7) | 0 % (7) |

## Classes given to germline changes (ifCNV 2)

| event | condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 43 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 15 | 0 | 28 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 40 | 0 | 3 |
| LDLR gain of 1 exon, germline | exact | 8 | 0 | 0 | 0 |
| LDLR gain of 1 exon, germline | no purity | 5 | 0 | 3 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 8 | 0 | 0 | 0 |

## Copy number of the changes found (ifCNV 2)

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes).

| Event | True copy number | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.75 | 0.00 | 0.00 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 0.93 | 0.13 | 0.00 |
| EGFR amplification, 10 copies | 10 | 4.46 | 3.58 | 0.71 |
| MET amplification, 6 copies | 6 | 2.11 | 1.37 | 0.51 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.07 | 1.00 | 1.00 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.12 | 0.75 | 0.25 |
| LDLR gain of 1 exon, germline | 3 | 0.59 | 4.47 | 3.19 |
| LDLR gain of 1 exon, somatic | 3 | – | – | – |
| EGFR amplification with EGFRvIII | 10 | 4.98 | 3.92 | 1.18 |
| Chromosome 7 gain | 3 | 0.18 | 1.08 | 1.06 |
| 3p loss (CTNNB1) | 1 | 0.22 | 0.81 | 0.23 |
| ERBB2 amplification, subclonal | 5 | 1.62 | 1.00 | 0.43 |
| PTEN heterozygous deletion | 1 | 0.25 | 0.26 | 0.60 |

## Boundaries

Share of the changes found (pathologist's purity) whose main call has their exact bounds. EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the segmentation cuts EGFR after exon 7 in 65 % of runs, and also before exon 2 in 24 %.

| Event | Exact bounds |
|---|---|
| CDKN2A homozygous deletion | 100 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 39 % |
| EGFR amplification, 10 copies | 100 % |
| MET amplification, 6 copies | 100 % |
| BRCA2 deletion of 2 exons, germline | 93 % |
| BRCA2 deletion of 2 exons, somatic | 0 % |
| LDLR gain of 1 exon, germline | 100 % |
| LDLR gain of 1 exon, somatic | – |
| EGFR amplification with EGFRvIII | 43 % |
| Chromosome 7 gain | 0 % |
| 3p loss (CTNNB1) | 100 % |
| ERBB2 amplification, subclonal | 100 % |
| PTEN heterozygous deletion | 100 % |

## Changes lost to filters (ifCNV 2, exact purity)

Changes found by calls of any filter but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| CDKN2A homozygous deletion | noisy | 1 |
| Chromosome 7 gain | recurrent | 3 |
| EGFR amplification with EGFRvIII | noisy | 7 |
| EGFR amplification with EGFRvIII | noisy,recurrent | 1 |
| EGFR amplification with EGFRvIII | recurrent | 8 |
| EGFR amplification with EGFRvIII | recurrent,single_target | 2 |
| EGFR amplification, 10 copies | noisy | 9 |
| EGFR amplification, 10 copies | noisy,recurrent | 2 |
| EGFR amplification, 10 copies | recurrent | 9 |
| ERBB2 amplification, subclonal | noisy | 9 |
| MET amplification, 6 copies | noisy | 6 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | noisy | 3 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.044 | 4 % | 0.044 | 0.043 | 0.046 | 0.039 |
| pathologist's purity | 0.044 | 4 % | 0.044 | 0.043 | 0.046 | 0.039 |
| exact purity | 0.044 | 4 % | 0.044 | 0.043 | 0.046 | 0.039 |

PoN membership is that of ifCNV 2's run, also for ifCNV 0.2.

## Time

Median time per run: no purity 2.2 s, pathologist's purity 2.2 s, exact purity 2.2 s.
