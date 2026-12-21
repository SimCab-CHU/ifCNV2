# CNVkit on the simulated tumour panel

100 runs of 24 samples, the runs of the ifCNV 2 benchmark (`tumour_panel_simulation.py`). CNVkit 0.9.14 as `cnvkit.py batch -m amplicon`, with a reference pooled from the run's tumours (see the docstring of `cnvkit_tumour_panel.py`). ifCNV 2 with the pathologist's purity in the tables of detection and false calls: its calls hardly depend on the purity, only their class and copy number do. Percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Every CNVkit call passes.

| Event | Targets | ifCNV 2 | ifCNV 0.2 | CNVkit, no purity | CNVkit, pathologist's purity | CNVkit, exact purity | CNVkit + bintest |
|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 37 % | 18 % | 44 % | 60 % | 60 % | 45 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 54 % | 22 % | 95 % | 99 % | 99 % | 95 % |
| EGFR amplification, 10 copies | 28 | 84 % | 61 % | 100 % | 99 % | 100 % | 100 % |
| MET amplification, 6 copies | 20 | 76 % | 33 % | 90 % | 94 % | 93 % | 90 % |
| BRCA2 deletion of 2 exons, germline | 2 | 41 % | 0 % | 2 % | 13 % | 10 % | 19 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 1 % | 0 % | 4 % | 11 % | 7 % | 8 % |
| LDLR gain of 1 exon, germline | 1 | 8 % | 0 % | 8 % | 13 % | 16 % | 11 % |
| LDLR gain of 1 exon, somatic | 1 | 0 % | 0 % | 5 % | 13 % | 13 % | 5 % |
| EGFR amplification with EGFRvIII | 28 | 80 % | 47 % | 100 % | 100 % | 100 % | 100 % |
| Chromosome 7 gain | 66 | 1 % | 0 % | 50 % | 69 % | 74 % | 50 % |
| 3p loss (CTNNB1) | 14 | 9 % | 2 % | 25 % | 45 % | 41 % | 25 % |
| ERBB2 amplification, subclonal | 27 | 58 % | 14 % | 79 % | 87 % | 90 % | 79 % |
| PTEN heterozygous deletion | 9 | 6 % | 3 % | 15 % | 33 % | 27 % | 15 % |

## Changes found, by purity

| Event | ifCNV 2, 0.20-0.37 | ifCNV 2, 0.37-0.54 | ifCNV 2, 0.54-0.70 | CNVkit, pathologist's purity, 0.20-0.37 | CNVkit, pathologist's purity, 0.37-0.54 | CNVkit, pathologist's purity, 0.54-0.70 |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 % | 24 % | 75 % | 52 % | 54 % | 72 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 12 % | 66 % | 82 % | 97 % | 100 % | 100 % |
| EGFR amplification, 10 copies | 78 % | 88 % | 89 % | 100 % | 96 % | 100 % |
| MET amplification, 6 copies | 69 % | 76 % | 82 % | 84 % | 97 % | 100 % |
| BRCA2 deletion of 2 exons, germline | 53 % | 37 % | 32 % | 28 % | 7 % | 3 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 0 % | 2 % | 5 % | 16 % | 10 % |
| LDLR gain of 1 exon, germline | 11 % | 3 % | 10 % | 21 % | 6 % | 10 % |
| LDLR gain of 1 exon, somatic | 0 % | 0 % | 0 % | 15 % | 21 % | 5 % |
| EGFR amplification with EGFRvIII | 76 % | 89 % | 75 % | 100 % | 100 % | 100 % |
| Chromosome 7 gain | 0 % | 0 % | 3 % | 62 % | 65 % | 81 % |
| 3p loss (CTNNB1) | 3 % | 0 % | 23 % | 35 % | 43 % | 57 % |
| ERBB2 amplification, subclonal | 40 % | 48 % | 79 % | 70 % | 94 % | 95 % |
| PTEN heterozygous deletion | 0 % | 8 % | 11 % | 35 % | 19 % | 48 % |

## Class of the changes found

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets. CNVkit: class of the copy number it calls (0, 1, 3, 4 or more).

| Event | True class | ifCNV 2 | ifCNV 2, exact purity | CNVkit, no purity | CNVkit, pathologist's purity | CNVkit, exact purity |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 100 % (37) | 100 % (37) | 0 % (44) | 25 % (60) | 3 % (60) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 93 % (54) | 100 % (54) | 28 % (95) | 69 % (99) | 88 % (99) |
| EGFR amplification, 10 copies | amplification | 100 % (84) | 100 % (83) | 89 % (100) | 96 % (99) | 99 % (100) |
| MET amplification, 6 copies | amplification | 99 % (76) | 100 % (76) | 70 % (90) | 93 % (94) | 92 % (93) |
| BRCA2 deletion of 2 exons, germline | loss | 7 % (41) | 0 % (41) | 100 % (2) | 77 % (13) | 90 % (10) |
| BRCA2 deletion of 2 exons, somatic | loss | 0 % (1) | 0 % (1) | 100 % (4) | 82 % (11) | 86 % (7) |
| LDLR gain of 1 exon, germline | gain | 0 % (8) | 0 % (8) | 100 % (8) | 69 % (13) | 94 % (16) |
| LDLR gain of 1 exon, somatic | gain | – | – | 100 % (5) | 85 % (13) | 92 % (13) |
| EGFR amplification with EGFRvIII | amplification | 100 % (80) | 100 % (79) | 92 % (100) | 100 % (100) | 99 % (100) |
| Chromosome 7 gain | gain | 0 % (1) | – | 100 % (50) | 61 % (69) | 92 % (74) |
| 3p loss (CTNNB1) | loss | 33 % (9) | 11 % (9) | 100 % (25) | 60 % (45) | 83 % (41) |
| ERBB2 amplification, subclonal | amplification | 93 % (58) | 100 % (58) | 29 % (79) | 67 % (87) | 60 % (90) |
| PTEN heterozygous deletion | loss | 50 % (6) | 0 % (6) | 100 % (15) | 79 % (33) | 93 % (27) |

## Copy number of the changes found

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes). CNVkit: 2 x 2^log2 of the segment, after rescaling for purity.

| Event | True copy number | ifCNV 2 | ifCNV 2, exact purity | CNVkit, pathologist's purity | CNVkit, exact purity |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.00 | 0.00 | 1.07 | 1.25 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 0.08 | 0.00 | 0.00 | 0.06 |
| EGFR amplification, 10 copies | 10 | 3.47 | 0.64 | 3.51 | 1.19 |
| MET amplification, 6 copies | 6 | 1.51 | 0.50 | 1.75 | 0.86 |
| BRCA2 deletion of 2 exons, germline | 1 | 1.00 | 1.00 | 0.31 | 0.15 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.59 | 0.14 | 0.27 | 0.33 |
| LDLR gain of 1 exon, germline | 3 | 2.58 | 3.12 | 0.44 | 0.25 |
| LDLR gain of 1 exon, somatic | 3 | – | – | 0.40 | 0.38 |
| EGFR amplification with EGFRvIII | 10 | 4.03 | 1.27 | 3.82 | 1.76 |
| Chromosome 7 gain | 3 | 1.65 | – | 0.41 | 0.25 |
| 3p loss (CTNNB1) | 1 | 0.63 | 0.23 | 0.43 | 0.28 |
| ERBB2 amplification, subclonal | 5 | 1.01 | 0.54 | 1.48 | 1.18 |
| PTEN heterozygous deletion | 1 | 0.17 | 0.43 | 0.41 | 0.35 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples |
|---|---|---|---|---|
| ifCNV 2 | 0.047 | 4 % | 0.048 | 0.037 |
| ifCNV 0.2 | 0.019 | 2 % | 0.012 | 0.063 |
| CNVkit, no purity | 2.252 | 84 % | 1.644 | 6.507 |
| CNVkit, pathologist's purity | 4.698 | 88 % | 4.197 | 8.203 |
| CNVkit, exact purity | 4.054 | 93 % | 3.479 | 8.077 |
| CNVkit + bintest | 3.211 | 85 % | 1.749 | 13.447 |

## Targets CNVkit drops

`fix` drops 20 targets in every run (GC outside 0.3-0.7): BRAF_E1, BRCA2_E12, CDKN2A_E1, CDKN2B_E1, CDKN2B_E2, EGFR_E1, ERBB2_E1, FGFR3_E18, FGFR3_E2, FGFR3_E5, KRAS_E5, LDLR_E1, PTEN_E3, RB1_E1, RB1_E10, RB1_E15, RB1_E4, RB1_E6, RB1_E9, STK11_E5. Others, in some runs: ALK_E1 (1).

## Time

CNVkit: median 84 s per run of 24 samples (reference and the four conditions), most of it in CBS (R is started once per chromosome arm of each sample).
