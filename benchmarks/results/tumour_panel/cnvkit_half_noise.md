# CNVkit on the simulated tumour panel

100 runs of 24 samples, the runs of the ifCNV 2 benchmark (`tumour_panel_simulation.py`). CNVkit 0.9.14 as `cnvkit.py batch -m amplicon`, with a reference pooled from the run's tumours (see the docstring of `cnvkit_tumour_panel.py`). ifCNV 2 with the pathologist's purity in the tables of detection and false calls: its calls hardly depend on the purity, only their class and copy number do. Percentages are over runs.

## Changes found

PASS calls of the right direction cover at least half of the change. Every CNVkit call passes.

| Event | Targets | ifCNV 2 | ifCNV 0.2 | CNVkit, no purity | CNVkit, pathologist's purity | CNVkit, exact purity | CNVkit + bintest |
|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 75 % | 37 % | 39 % | 69 % | 68 % | 46 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 78 % | 43 % | 97 % | 100 % | 100 % | 97 % |
| EGFR amplification, 10 copies | 28 | 61 % | 82 % | 100 % | 100 % | 100 % | 100 % |
| MET amplification, 6 copies | 20 | 88 % | 53 % | 99 % | 99 % | 99 % | 99 % |
| BRCA2 deletion of 2 exons, germline | 2 | 85 % | 0 % | 1 % | 11 % | 5 % | 78 % |
| BRCA2 deletion of 2 exons, somatic | 2 | 19 % | 0 % | 1 % | 10 % | 1 % | 19 % |
| LDLR gain of 1 exon, germline | 1 | 71 % | 0 % | 0 % | 11 % | 3 % | 17 % |
| LDLR gain of 1 exon, somatic | 1 | 7 % | 0 % | 1 % | 10 % | 3 % | 6 % |
| EGFR amplification with EGFRvIII | 28 | 66 % | 78 % | 100 % | 100 % | 100 % | 100 % |
| Chromosome 7 gain | 66 | 26 % | 0 % | 58 % | 80 % | 95 % | 58 % |
| 3p loss (CTNNB1) | 14 | 49 % | 5 % | 28 % | 54 % | 48 % | 28 % |
| ERBB2 amplification, subclonal | 27 | 79 % | 39 % | 86 % | 92 % | 96 % | 86 % |
| PTEN heterozygous deletion | 9 | 34 % | 6 % | 18 % | 37 % | 29 % | 18 % |

## Changes found, by purity

| Event | ifCNV 2, 0.20-0.37 | ifCNV 2, 0.37-0.54 | ifCNV 2, 0.54-0.70 | CNVkit, pathologist's purity, 0.20-0.37 | CNVkit, pathologist's purity, 0.37-0.54 | CNVkit, pathologist's purity, 0.54-0.70 |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 37 % | 89 % | 89 % | 56 % | 62 % | 86 % |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 59 % | 86 % | 88 % | 100 % | 100 % | 100 % |
| EGFR amplification, 10 copies | 62 % | 56 % | 63 % | 100 % | 100 % | 100 % |
| MET amplification, 6 copies | 88 % | 91 % | 85 % | 97 % | 100 % | 100 % |
| BRCA2 deletion of 2 exons, germline | 89 % | 80 % | 85 % | 25 % | 3 % | 3 % |
| BRCA2 deletion of 2 exons, somatic | 0 % | 8 % | 39 % | 5 % | 11 % | 12 % |
| LDLR gain of 1 exon, germline | 76 % | 74 % | 61 % | 21 % | 10 % | 0 % |
| LDLR gain of 1 exon, somatic | 3 % | 7 % | 11 % | 18 % | 14 % | 0 % |
| EGFR amplification with EGFRvIII | 68 % | 69 % | 61 % | 100 % | 100 % | 100 % |
| Chromosome 7 gain | 2 % | 43 % | 47 % | 73 % | 74 % | 94 % |
| 3p loss (CTNNB1) | 11 % | 54 % | 86 % | 41 % | 46 % | 74 % |
| ERBB2 amplification, subclonal | 80 % | 74 % | 82 % | 80 % | 97 % | 97 % |
| PTEN heterozygous deletion | 3 % | 33 % | 78 % | 30 % | 28 % | 59 % |

## Class of the changes found

Share of the changes found whose class is that of their true copy number in the tumour cells (germline changes: loss for one copy, gain for three); number found in brackets. CNVkit: class of the copy number it calls (0, 1, 3, 4 or more).

| Event | True class | ifCNV 2 | ifCNV 2, exact purity | CNVkit, no purity | CNVkit, pathologist's purity | CNVkit, exact purity |
|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | deep_deletion | 96 % (75) | 100 % (75) | 0 % (39) | 22 % (69) | 0 % (68) |
| MTAP + CDKN2A + CDKN2B homozygous deletion | deep_deletion | 91 % (78) | 100 % (78) | 27 % (97) | 70 % (100) | 94 % (100) |
| EGFR amplification, 10 copies | amplification | 100 % (61) | 100 % (57) | 96 % (100) | 100 % (100) | 100 % (100) |
| MET amplification, 6 copies | amplification | 98 % (88) | 100 % (88) | 74 % (99) | 94 % (99) | 100 % (99) |
| BRCA2 deletion of 2 exons, germline | loss | 7 % (85) | 0 % (85) | 100 % (1) | 82 % (11) | 100 % (5) |
| BRCA2 deletion of 2 exons, somatic | loss | 47 % (19) | 47 % (19) | 100 % (1) | 90 % (10) | 100 % (1) |
| LDLR gain of 1 exon, germline | gain | 10 % (71) | 3 % (71) | – | 91 % (11) | 100 % (3) |
| LDLR gain of 1 exon, somatic | gain | 43 % (7) | 43 % (7) | 100 % (1) | 90 % (10) | 100 % (3) |
| EGFR amplification with EGFRvIII | amplification | 100 % (66) | 100 % (63) | 97 % (100) | 100 % (100) | 100 % (100) |
| Chromosome 7 gain | gain | 69 % (26) | 92 % (26) | 100 % (58) | 61 % (80) | 98 % (95) |
| 3p loss (CTNNB1) | loss | 47 % (49) | 65 % (49) | 100 % (28) | 61 % (54) | 98 % (48) |
| ERBB2 amplification, subclonal | amplification | 91 % (79) | 100 % (79) | 36 % (86) | 76 % (92) | 80 % (96) |
| PTEN heterozygous deletion | loss | 62 % (34) | 62 % (34) | 100 % (18) | 70 % (37) | 97 % (29) |

## Copy number of the changes found

Median absolute error of the copy number of the call that covers most of the change, against that of the tumour cells (of all cells for germline changes). CNVkit: 2 x 2^log2 of the segment, after rescaling for purity.

| Event | True copy number | ifCNV 2 | ifCNV 2, exact purity | CNVkit, pathologist's purity | CNVkit, exact purity |
|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 0 | 0.00 | 0.00 | 1.20 | 1.30 |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 0 | 0.04 | 0.01 | 0.08 | 0.07 |
| EGFR amplification, 10 copies | 10 | 3.17 | 0.32 | 3.32 | 0.95 |
| MET amplification, 6 copies | 6 | 1.43 | 0.27 | 1.58 | 0.52 |
| BRCA2 deletion of 2 exons, germline | 1 | 0.85 | 1.00 | 0.36 | 0.27 |
| BRCA2 deletion of 2 exons, somatic | 1 | 0.32 | 0.13 | 0.34 | 0.12 |
| LDLR gain of 1 exon, germline | 3 | 1.46 | 1.45 | 0.31 | 0.42 |
| LDLR gain of 1 exon, somatic | 3 | 0.60 | 0.39 | 0.31 | 0.16 |
| EGFR amplification with EGFRvIII | 10 | 3.50 | 1.46 | 3.67 | 0.98 |
| Chromosome 7 gain | 3 | 0.30 | 0.08 | 0.40 | 0.20 |
| 3p loss (CTNNB1) | 1 | 0.35 | 0.10 | 0.43 | 0.23 |
| ERBB2 amplification, subclonal | 5 | 1.23 | 0.33 | 1.26 | 0.88 |
| PTEN heterozygous deletion | 1 | 0.26 | 0.10 | 0.42 | 0.25 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample. Noisy samples: simulated noise factor of 2 or more.

| Condition | Per sample | Samples with any | Other samples | Noisy samples |
|---|---|---|---|---|
| ifCNV 2 | 0.049 | 5 % | 0.049 | 0.050 |
| ifCNV 0.2 | 0.007 | 1 % | 0.002 | 0.040 |
| CNVkit, no purity | 0.642 | 38 % | 0.335 | 2.793 |
| CNVkit, pathologist's purity | 2.708 | 63 % | 2.361 | 5.133 |
| CNVkit, exact purity | 1.758 | 66 % | 1.340 | 4.680 |
| CNVkit + bintest | 4.311 | 82 % | 2.767 | 15.120 |

## Targets CNVkit drops

`fix` drops 20 targets in every run (GC outside 0.3-0.7): BRAF_E1, BRCA2_E12, CDKN2A_E1, CDKN2B_E1, CDKN2B_E2, EGFR_E1, ERBB2_E1, FGFR3_E18, FGFR3_E2, FGFR3_E5, KRAS_E5, LDLR_E1, PTEN_E3, RB1_E1, RB1_E10, RB1_E15, RB1_E4, RB1_E6, RB1_E9, STK11_E5.

## Time

CNVkit: median 64 s per run of 24 samples (reference and the four conditions), most of it in CBS (R is started once per chromosome arm of each sample).
