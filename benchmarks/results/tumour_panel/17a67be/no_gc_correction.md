# Simulated tumour panel

100 runs of 24 samples on 438 targets (seed 1, noise scale 1, no GC correction), 3.3 min. Each event is in one sample of each run: percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Isolated: the segmentation has a segment with exactly the bounds of the change.

| Event | Targets | no purity | pathologist's purity | exact purity | Isolated |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 27 % | 27 % | 27 % | 21 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 72 % | 72 % | 72 % | 100 % |
| EGFR amplification, 10 copies | 28 | 88 % | 88 % | 88 % | 86 % |
| MET amplification, 6 copies | 20 | 54 % | 54 % | 54 % | 46 % |
| BRCA2 deletion of 2 exons, germline | 2 | 46 % | 46 % | 46 % | 49 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 1 % | 1 % | 1 % | 1 % |
| LDLR gain of 1 exon, germline | 1 | 8 % | 8 % | 8 % | 4 % |
| LDLR gain of 1 exon, somatic | 1 | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 28 | 88 % | 88 % | 88 % | see below |
| Chromosome 7 gain | 66 | 34 % | 34 % | 34 % | 99 % |
| 3p loss (CTNNB1) | 14 | 6 % | 6 % | 6 % | 1 % |
| ERBB2 amplification, subclonal | 27 | 46 % | 46 % | 46 % | 21 % |
| PTEN heterozygous deletion | 9 | 7 % | 7 % | 7 % | 7 % |

## Changes found, by purity

| Event | no purity, 0.20-0.37 | no purity, 0.37-0.54 | no purity, 0.54-0.70 | pathologist's purity, 0.20-0.37 | pathologist's purity, 0.37-0.54 | pathologist's purity, 0.54-0.70 | exact purity, 0.20-0.37 | exact purity, 0.37-0.54 | exact purity, 0.54-0.70 |
|---|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 % | 14 % | 61 % | 0 % | 14 % | 61 % | 0 % | 14 % | 61 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 41 % | 83 % | 91 % | 41 % | 83 % | 91 % | 41 % | 83 % | 91 % |
| EGFR amplification, 10 copies | 82 % | 92 % | 91 % | 82 % | 92 % | 91 % | 82 % | 92 % | 91 % |
| MET amplification, 6 copies | 12 % | 65 % | 82 % | 12 % | 65 % | 82 % | 12 % | 65 % | 82 % |
| BRCA2 deletion of 2 exons, germline | 50 % | 47 % | 41 % | 50 % | 47 % | 41 % | 50 % | 47 % | 41 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % | 0 % | 0 % | 2 % |
| LDLR gain of 1 exon, germline | 13 % | 3 % | 6 % | 13 % | 3 % | 6 % | 13 % | 3 % | 6 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % |
| EGFR amplification with EGFRvIII | 84 % | 94 % | 86 % | 84 % | 94 % | 86 % | 84 % | 94 % | 86 % |
| Chromosome 7 gain | 9 % | 30 % | 72 % | 9 % | 30 % | 72 % | 9 % | 30 % | 72 % |
| 3p loss (CTNNB1) | 0 % | 0 % | 17 % | 0 % | 0 % | 17 % | 0 % | 0 % | 17 % |
| ERBB2 amplification, subclonal | 27 % | 32 % | 72 % | 27 % | 32 % | 72 % | 27 % | 32 % | 72 % |
| PTEN heterozygous deletion | 3 % | 8 % | 11 % | 3 % | 8 % | 11 % | 3 % | 8 % | 11 % |

## Class of the changes found (ifCNV 2)

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets.

| Event | True class | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 85 % (27) | 96 % (27) | 100 % (27) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 43 % (72) | 93 % (72) | 100 % (72) |
| EGFR amplification, 10 copies | amplification | 100 % (88) | 100 % (88) | 100 % (88) |
| MET amplification, 6 copies | amplification | 94 % (54) | 98 % (54) | 98 % (54) |
| BRCA2 deletion of 2 exons, germline | loss | 67 % (46) | 11 % (46) | 0 % (46) |
| BRCA2 deletion of 2 exons, somatic | loss | 100 % (1) | 0 % (1) | 0 % (1) |
| LDLR gain of 1 exon, germline | gain | 25 % (8) | 0 % (8) | 0 % (8) |
| LDLR gain of 1 exon, somatic | gain | – | – | – |
| EGFR amplification with EGFRvIII | amplification | 100 % (88) | 100 % (88) | 100 % (88) |
| Chromosome 7 gain | gain | 100 % (34) | 56 % (34) | 79 % (34) |
| 3p loss (CTNNB1) | loss | 100 % (6) | 50 % (6) | 67 % (6) |
| ERBB2 amplification, subclonal | amplification | 57 % (46) | 83 % (46) | 78 % (46) |
| PTEN heterozygous deletion | loss | 100 % (7) | 14 % (7) | 14 % (7) |

## Classes given to germline changes (ifCNV 2)

| event | condition | amplification | deep_deletion | gain | loss |
|---|---|---|---|---|---|
| BRCA2 deletion of 2 exons, germline | exact | 0 | 46 | 0 | 0 |
| BRCA2 deletion of 2 exons, germline | no purity | 0 | 15 | 0 | 31 |
| BRCA2 deletion of 2 exons, germline | pathologist | 0 | 41 | 0 | 5 |
| LDLR gain of 1 exon, germline | exact | 8 | 0 | 0 | 0 |
| LDLR gain of 1 exon, germline | no purity | 6 | 0 | 2 | 0 |
| LDLR gain of 1 exon, germline | pathologist | 8 | 0 | 0 | 0 |

## Copy number of the changes found (ifCNV 2)

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes).

| Event | True copy number | no purity | pathologist's purity | exact purity |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.75 | 0.08 | 0.00 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 0.98 | 0.10 | 0.00 |
| EGFR amplification, 10 copies | 10 | 4.47 | 3.53 | 0.79 |
| MET amplification, 6 copies | 6 | 1.83 | 1.35 | 0.44 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.07 | 0.99 | 1.00 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.07 | 1.00 | 0.46 |
| LDLR gain of 1 exon, germline | 3 | 0.58 | 4.47 | 3.19 |
| LDLR gain of 1 exon, somatic | 3 | – | – | – |
| EGFR amplification with EGFRvIII | 10 | 5.08 | 4.28 | 1.68 |
| Chromosome 7 gain | 3 | 0.42 | 0.39 | 0.17 |
| 3p loss (CTNNB1) | 1 | 0.41 | 0.22 | 0.13 |
| ERBB2 amplification, subclonal | 5 | 1.47 | 1.40 | 0.73 |
| PTEN heterozygous deletion | 1 | 0.25 | 0.26 | 0.67 |

## Boundaries

Share of the changes found (pathologist's purity) whose main call has their exact bounds. EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the segmentation cuts EGFR after exon 7 in 65 % of runs, and also before exon 2 in 4 %.

| Event | Exact bounds |
|---|---|
| CDKN2A homozygous deletion | 78 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 100 % |
| EGFR amplification, 10 copies | 94 % |
| MET amplification, 6 copies | 83 % |
| BRCA2 deletion of 2 exons, germline | 91 % |
| BRCA2 deletion of 2 exons, somatic | 100 % |
| LDLR gain of 1 exon, germline | 88 % |
| LDLR gain of 1 exon, somatic | – |
| EGFR amplification with EGFRvIII | 69 % |
| Chromosome 7 gain | 97 % |
| 3p loss (CTNNB1) | 17 % |
| ERBB2 amplification, subclonal | 43 % |
| PTEN heterozygous deletion | 86 % |

## Changes lost to filters (ifCNV 2, exact purity)

Changes found by calls of any filter but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| 3p loss (CTNNB1) | noisy | 1 |
| CDKN2A homozygous deletion | noisy | 1 |
| Chromosome 7 gain | noisy | 3 |
| Chromosome 7 gain | pon_member,recurrent | 1 |
| Chromosome 7 gain | recurrent | 1 |
| EGFR amplification with EGFRvIII | noisy | 8 |
| EGFR amplification with EGFRvIII | noisy,recurrent | 1 |
| EGFR amplification, 10 copies | noisy | 7 |
| EGFR amplification, 10 copies | noisy,recurrent | 2 |
| ERBB2 amplification, subclonal | noisy | 9 |
| MET amplification, 6 copies | noisy | 3 |
| MET amplification, 6 copies | recurrent | 1 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | noisy | 4 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples | PoN members | Outside the PoN |
|---|---|---|---|---|---|---|
| no purity | 0.056 | 5 % | 0.055 | 0.060 | 0.060 | 0.047 |
| pathologist's purity | 0.056 | 5 % | 0.055 | 0.060 | 0.060 | 0.047 |
| exact purity | 0.056 | 5 % | 0.055 | 0.060 | 0.060 | 0.047 |

PoN membership is that of ifCNV 2's run, also for ifCNV 0.2.

## Time

Median time per run: no purity 2.6 s, pathologist's purity 2.6 s, exact purity 2.6 s.
