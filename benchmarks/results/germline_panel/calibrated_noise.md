# Simulated germline panel (ALS)

140 runs of 24 samples (12 women, 12 men) on 445 targets (31 genes; seed 1, noise scale 1), 6.0 min. Each run has 5 of the 14 kinds of change, in turn: each kind is in 50 runs or so, in one sample (three for the shared deletion). Percentages are over changes.

## Changes found

Calls of the right direction cover at least half of the change: PASS calls, or calls with any flag.

| Event | Targets | Changes | ifCNV 2 | ifCNV 2, any flag | ifCNV 0.2 |
|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 50 | 92 % | 92 % | 0 % |
| SOD1 deletion, whole gene | 5 | 50 | 58 % | 64 % | 32 % |
| SOD1 duplication, whole gene | 5 | 50 | 4 % | 4 % | 8 % |
| PFN1 duplication, whole gene | 3 | 50 | 4 % | 6 % | 8 % |
| ANG deletion, gene of one exon | 1 | 50 | 8 % | 8 % | 0 % |
| TBK1 deletion of 1 exon | 1 | 50 | 60 % | 60 % | 0 % |
| OPTN duplication of 1 exon | 1 | 50 | 8 % | 8 % | 0 % |
| SPG11 duplication of 2 exons | 2 | 50 | 6 % | 6 % | 0 % |
| KIF5A deletion of its last 2 exons | 2 | 50 | 58 % | 58 % | 0 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 50 | 36 % | 36 % | 0 % |
| TARDBP deletion in 50 % of cells | 5 | 50 | 2 % | 2 % | 0 % |
| VCP deletion of 3 exons, noisy sample | 3 | 50 | 0 % | 0 % | 0 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 150 | 14 % | 16 % | 0 % |
| UBQLN2 deletion in a woman (X) | 1 | 50 | 0 % | 0 % | 0 % |

## State and copy number of the changes found (ifCNV 2)

Share of the changes found (PASS) with the expected state (that of the nearest integer copy number; loss for the mosaic deletion of 1.5 copies) and with the flag `intermediate`; median absolute error of the copy number; share with the exact bounds of the change.

| Event | Copies | Found | Expected state | Intermediate | Copy number error | Exact bounds |
|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 1 | 46 | 100 % | 4 % | 0.06 | 89 % |
| SOD1 deletion, whole gene | 1 | 29 | 100 % | 0 % | 0.07 | 100 % |
| SOD1 duplication, whole gene | 3 | 2 | 100 % | 0 % | 0.38 | 100 % |
| PFN1 duplication, whole gene | 3 | 2 | 0 % | 0 % | 1.55 | 100 % |
| ANG deletion, gene of one exon | 1 | 4 | 100 % | 25 % | 0.25 | 100 % |
| TBK1 deletion of 1 exon | 1 | 30 | 100 % | 7 % | 0.10 | 97 % |
| OPTN duplication of 1 exon | 3 | 4 | 25 % | 0 % | 0.58 | 100 % |
| SPG11 duplication of 2 exons | 3 | 3 | 67 % | 0 % | 0.27 | 67 % |
| KIF5A deletion of its last 2 exons | 1 | 29 | 100 % | 0 % | 0.13 | 100 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 18 | 100 % | 6 % | 0.10 | 94 % |
| TARDBP deletion in 50 % of cells | 1.5 | 1 | 100 % | 0 % | 0.43 | 100 % |
| VCP deletion of 3 exons, noisy sample | 1 | 0 | – | – | – | – |
| SETX deletion of 2 exons, in 3 samples | 1 | 21 | 100 % | 10 % | 0.09 | 95 % |
| UBQLN2 deletion in a woman (X) | 1 | 0 | – | – | – | – |

## Changes lost to filters (ifCNV 2)

Changes found by calls with a flag but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| PFN1 duplication, whole gene | noisy | 1 |
| SETX deletion of 2 exons, in 3 samples | recurrent | 3 |
| SOD1 deletion, whole gene | noisy | 3 |

## Limits of detection: predicted against observed (ifCNV 2)

Changes of one exon: mean probability of a call that `lod.tsv` gives at the exon of the carrier, against the share of changes found (calls with any flag, which is what the probability is of; PASS in brackets).

| Event | Changes | Predicted | Found |
|---|---|---|---|
| ANG deletion, gene of one exon | 50 | 14 % | 8 % (8 %) |
| TBK1 deletion of 1 exon | 50 | 53 % | 60 % (60 %) |
| OPTN duplication of 1 exon | 50 | 10 % | 8 % (8 %) |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 35 % | 36 % (36 %) |
| UBQLN2 deletion in a woman (X) | 50 | 1 % | 0 % (0 %) |

All changes of one exon, by predicted probability:

| Predicted | Changes | Mean predicted | Found |
|---|---|---|---|
| < 0.2 | 156 | 0.05 | 5 % |
| 0.2-0.5 | 49 | 0.33 | 33 % |
| 0.5-0.8 | 35 | 0.66 | 66 % |
| 0.8-0.95 | 7 | 0.88 | 100 % |
| >= 0.95 | 3 | 0.98 | 67 % |

## Limits of detection in the samples without a change (ifCNV 2)

Exons of the autosomes: share whose probability of a call reaches 95 % for a deletion and a duplication of one copy, and share whose status is `negative` (no call, normal copy number favoured 10 to 1, probability reached). Noisy: simulated noise factor of 2 or more.

| Samples | Exons | Deletion reached | Duplication reached | Deletion negative | Duplication negative | Suggestive |
|---|---|---|---|---|---|---|
| All | 1136640 | 12 % | 0 % | 12 % | 0 % | 2 % |
| Not noisy | 1001664 | 14 % | 0 % | 13 % | 0 % | 2 % |
| Noisy | 134976 | 0 % | 0 % | 0 % | 0 % | 2 % |

By gene, samples that are not noisy:

| Gene | Exons | Deletion reached | Duplication reached | Median, deletion | Median, duplication |
|---|---|---|---|---|---|
| TARDBP | 5 | 5 % | 0 % | 0.48 | 0.04 |
| DCTN1 | 32 | 17 % | 0 % | 0.71 | 0.09 |
| ALS2 | 33 | 16 % | 0 % | 0.70 | 0.08 |
| ERBB4 | 28 | 14 % | 0 % | 0.67 | 0.08 |
| TUBA4A | 4 | 5 % | 0 % | 0.48 | 0.04 |
| CHMP2B | 6 | 6 % | 0 % | 0.52 | 0.05 |
| NEK1 | 34 | 15 % | 0 % | 0.69 | 0.08 |
| MATR3 | 14 | 13 % | 0 % | 0.66 | 0.07 |
| SQSTM1 | 8 | 9 % | 0 % | 0.58 | 0.06 |
| FIG4 | 23 | 15 % | 0 % | 0.68 | 0.08 |
| HNRNPA2B1 | 11 | 10 % | 0 % | 0.61 | 0.06 |
| C9orf72 | 10 | 11 % | 0 % | 0.63 | 0.07 |
| SIGMAR1 | 4 | 6 % | 0 % | 0.48 | 0.04 |
| VCP | 17 | 15 % | 0 % | 0.68 | 0.08 |
| SETX | 24 | 14 % | 0 % | 0.67 | 0.08 |
| OPTN | 13 | 13 % | 0 % | 0.65 | 0.07 |
| ANXA11 | 14 | 12 % | 0 % | 0.65 | 0.07 |
| HNRNPA1 | 10 | 11 % | 0 % | 0.62 | 0.07 |
| KIF5A | 28 | 16 % | 0 % | 0.70 | 0.08 |
| TBK1 | 20 | 15 % | 0 % | 0.69 | 0.08 |
| ANG | 1 | 0 % | 0 % | 0.16 | 0.02 |
| SPG11 | 40 | 17 % | 0 % | 0.71 | 0.09 |
| FUS | 15 | 13 % | 0 % | 0.65 | 0.07 |
| PFN1 | 3 | 3 % | 0 % | 0.36 | 0.03 |
| TAF15 | 16 | 14 % | 0 % | 0.67 | 0.08 |
| GRN | 12 | 14 % | 0 % | 0.68 | 0.08 |
| VAPB | 6 | 7 % | 0 % | 0.53 | 0.05 |
| SOD1 | 5 | 5 % | 0 % | 0.45 | 0.04 |
| CHCHD10 | 4 | 5 % | 0 % | 0.47 | 0.04 |
| NEFH | 4 | 5 % | 0 % | 0.47 | 0.04 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample: on the autosomes (all samples, carriers of a change or not; samples that are not noisy; noisy samples), and on the X target (women, men).

| Tool | Autosomes | Samples with any | Not noisy | Noisy | X, women | X, men |
|---|---|---|---|---|---|---|
| ifCNV 2 | 0.057 | 6 % | 0.061 | 0.033 | 0.000 | 0.000 |
| ifCNV 0.2 | 0.024 | 2 % | 0.021 | 0.048 | 0.000 | 0.000 |

## X chromosome

The panel has 1 X target (UBQLN2_E1). X dosage groups of ifCNV 2 (`x_group` of `pon.tsv`), over the 3360 samples: `all` 3360. Men and women are then compared on X: the SD that ifCNV 2 gives an X target is 0.64 (median over runs; 0.37-1.04), that of a mixture of one and two copies, against 0.25 for the targets of the autosomes; flagged hypervariable in 1 % of the runs.

## Time

Median time per run: ifCNV 2 7.6 s, ifCNV 0.2 2.3 s.
