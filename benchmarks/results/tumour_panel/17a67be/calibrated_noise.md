# Simulated tumour panel

100 runs of 24 samples on 438 targets (seed 1, noise scale 1), 4.0 min. Each event is in one sample of each run: percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Isolated: the segmentation has a segment with exactly the bounds of the change.

| Event | Targets | no purity | pathologist's purity | exact purity | ifCNV 0.2 | Isolated |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 34 % | 34 % | 34 % | 18 % | 24 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 72 % | 72 % | 72 % | 22 % | 100 % |
| EGFR amplification, 10 copies | 28 | 88 % | 88 % | 88 % | 61 % | 87 % |
| MET amplification, 6 copies | 20 | 60 % | 60 % | 60 % | 33 % | 47 % |
| BRCA2 deletion of 2 exons, germline | 2 | 43 % | 43 % | 43 % | 0 % | 46 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 1 % | 1 % | 1 % | 0 % | 1 % |
| LDLR gain of 1 exon, germline | 1 | 9 % | 9 % | 9 % | 0 % | 5 % |
| LDLR gain of 1 exon, somatic | 1 | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 28 | 87 % | 87 % | 87 % | 47 % | see below |
| Chromosome 7 gain | 66 | 34 % | 34 % | 34 % | 0 % | 100 % |
| 3p loss (CTNNB1) | 14 | 8 % | 8 % | 8 % | 2 % | 3 % |
| ERBB2 amplification, subclonal | 27 | 38 % | 38 % | 38 % | 14 % | 19 % |
| PTEN heterozygous deletion | 9 | 4 % | 4 % | 4 % | 3 % | 5 % |

## Changes found, by purity

| Event | no purity, 0.20-0.37 | no purity, 0.37-0.54 | no purity, 0.54-0.70 | pathologist's purity, 0.20-0.37 | pathologist's purity, 0.37-0.54 | pathologist's purity, 0.54-0.70 | exact purity, 0.20-0.37 | exact purity, 0.37-0.54 | exact purity, 0.54-0.70 | ifCNV 0.2, 0.20-0.37 | ifCNV 0.2, 0.37-0.54 | ifCNV 0.2, 0.54-0.70 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 % | 19 % | 72 % | 4 % | 19 % | 72 % | 4 % | 19 % | 72 % | 0 % | 16 % | 33 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 41 % | 86 % | 88 % | 41 % | 86 % | 88 % | 41 % | 86 % | 88 % | 3 % | 17 % | 45 % |
| EGFR amplification, 10 copies | 82 % | 92 % | 91 % | 82 % | 92 % | 91 % | 82 % | 92 % | 91 % | 32 % | 72 % | 86 % |
| MET amplification, 6 copies | 25 % | 71 % | 82 % | 25 % | 71 % | 82 % | 25 % | 71 % | 82 % | 31 % | 18 % | 50 % |
| BRCA2 deletion of 2 exons, germline | 50 % | 40 % | 38 % | 50 % | 40 % | 38 % | 50 % | 40 % | 38 % | 0 % | 0 % | 0 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, germline | 11 % | 6 % | 10 % | 11 % | 6 % | 10 % | 11 % | 6 % | 10 % | 0 % | 0 % | 0 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 84 % | 91 % | 86 % | 84 % | 91 % | 86 % | 84 % | 91 % | 86 % | 32 % | 51 % | 61 % |
| Chromosome 7 gain | 9 % | 30 % | 72 % | 9 % | 30 % | 72 % | 9 % | 30 % | 72 % | 0 % | 0 % | 0 % |
| 3p loss (CTNNB1) | 3 % | 0 % | 20 % | 3 % | 0 % | 20 % | 3 % | 0 % | 20 % | 0 % | 0 % | 6 % |
| ERBB2 amplification, subclonal | 10 % | 26 % | 69 % | 10 % | 26 % | 69 % | 10 % | 26 % | 69 % | 0 % | 16 % | 23 % |
| PTEN heterozygous deletion | 0 % | 6 % | 7 % | 0 % | 6 % | 7 % | 0 % | 6 % | 7 % | 0 % | 3 % | 7 % |

## Class of the changes found (ifCNV 2)

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets.

| Event | True class | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 71 % (34) | 91 % (34) | 97 % (34) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 38 % (72) | 88 % (72) | 100 % (72) |
| EGFR amplification, 10 copies | amplification | 100 % (88) | 100 % (88) | 100 % (88) |
| MET amplification, 6 copies | amplification | 92 % (60) | 98 % (60) | 98 % (60) |
| BRCA2 deletion of 2 exons, germline | loss | 67 % (43) | 7 % (43) | 0 % (43) |
| BRCA2 deletion of 2 exons, somatic | loss | 100 % (1) | 0 % (1) | 0 % (1) |
| LDLR gain of 1 exon, germline | gain | 22 % (9) | 0 % (9) | 0 % (9) |
| LDLR gain of 1 exon, somatic | gain | – | – | – |
| EGFR amplification with EGFRvIII | amplification | 99 % (87) | 100 % (87) | 100 % (87) |
| Chromosome 7 gain | gain | 100 % (34) | 56 % (34) | 79 % (34) |
| 3p loss (CTNNB1) | loss | 100 % (8) | 50 % (8) | 62 % (8) |
| ERBB2 amplification, subclonal | amplification | 63 % (38) | 89 % (38) | 84 % (38) |
| PTEN heterozygous deletion | loss | 100 % (4) | 50 % (4) | 25 % (4) |

## Classes given to germline changes (ifCNV 2)

| event | condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 43 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 14 | 0 | 29 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 40 | 0 | 3 |
| LDLR gain of 1 exon, germline | exact | 9 | 0 | 0 | 0 |
| LDLR gain of 1 exon, germline | no purity | 7 | 0 | 2 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 9 | 0 | 0 | 0 |

## Copy number of the changes found (ifCNV 2)

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes).

| Event | True copy number | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.78 | 0.06 | 0.00 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 0.99 | 0.14 | 0.01 |
| EGFR amplification, 10 copies | 10 | 4.46 | 3.40 | 0.80 |
| MET amplification, 6 copies | 6 | 1.98 | 1.43 | 0.50 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.09 | 1.00 | 1.00 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.05 | 0.19 | 0.61 |
| LDLR gain of 1 exon, germline | 3 | 0.67 | 2.20 | 2.73 |
| LDLR gain of 1 exon, somatic | 3 | – | – | – |
| EGFR amplification with EGFRvIII | 10 | 5.10 | 3.93 | 1.62 |
| Chromosome 7 gain | 3 | 0.44 | 0.38 | 0.14 |
| 3p loss (CTNNB1) | 1 | 0.49 | 0.32 | 0.21 |
| ERBB2 amplification, subclonal | 5 | 1.48 | 1.07 | 0.62 |
| PTEN heterozygous deletion | 1 | 0.23 | 0.29 | 0.43 |

## Boundaries

Share of the changes found (pathologist's purity) whose main call has their exact bounds. EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the segmentation cuts EGFR after exon 7 in 61 % of runs, and also before exon 2 in 11 %.

| Event | Exact bounds |
|---|---|
| CDKN2A homozygous deletion | 71 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 100 % |
| EGFR amplification, 10 copies | 94 % |
| MET amplification, 6 copies | 77 % |
| BRCA2 deletion of 2 exons, germline | 93 % |
| BRCA2 deletion of 2 exons, somatic | 100 % |
| LDLR gain of 1 exon, germline | 100 % |
| LDLR gain of 1 exon, somatic | – |
| EGFR amplification with EGFRvIII | 70 % |
| Chromosome 7 gain | 100 % |
| 3p loss (CTNNB1) | 25 % |
| ERBB2 amplification, subclonal | 50 % |
| PTEN heterozygous deletion | 75 % |

## Changes lost to filters (ifCNV 2, exact purity)

Changes found by calls of any filter but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| CDKN2A homozygous deletion | noisy | 1 |
| Chromosome 7 gain | noisy | 3 |
| Chromosome 7 gain | recurrent | 1 |
| EGFR amplification with EGFRvIII | noisy | 7 |
| EGFR amplification with EGFRvIII | noisy,recurrent | 2 |
| EGFR amplification with EGFRvIII | recurrent | 1 |
| EGFR amplification, 10 copies | noisy | 6 |
| EGFR amplification, 10 copies | noisy,recurrent | 1 |
| EGFR amplification, 10 copies | recurrent | 1 |
| ERBB2 amplification, subclonal | noisy | 7 |
| MET amplification, 6 copies | noisy | 1 |
| MET amplification, 6 copies | noisy,recurrent | 1 |
| MET amplification, 6 copies | recurrent | 1 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | noisy | 5 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.059 | 6 % | 0.061 | 0.040 | 0.065 | 0.045 |
| pathologist's purity | 0.059 | 6 % | 0.061 | 0.040 | 0.065 | 0.045 |
| exact purity | 0.059 | 6 % | 0.061 | 0.040 | 0.065 | 0.045 |
| ifCNV 0.2 | 0.019 | 2 % | 0.012 | 0.063 | 0.014 | 0.029 |

PoN membership is that of ifCNV 2's run, also for ifCNV 0.2.

## Time

Median time per run: no purity 2.8 s, pathologist's purity 2.8 s, exact purity 2.7 s, ifCNV 0.2 1.1 s.
