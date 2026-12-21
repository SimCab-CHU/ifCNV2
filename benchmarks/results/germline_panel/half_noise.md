# Simulated germline panel (ALS)

140 runs of 24 samples (12 women, 12 men) on 445 targets (31 genes; seed 1, noise scale 0.5), 3.0 min. Each run has 5 of the 14 kinds of change, in turn: each kind is in 50 runs or so, in one sample (three for the shared deletion). Percentages are over changes.

## Changes found

Calls of the right direction cover at least half of the change: PASS calls, or calls with any flag.

| Event | Targets | Changes | ifCNV 2 | ifCNV 2, any flag | ifCNV 0.2 |
|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 50 | 96 % | 100 % | 0 % |
| SOD1 deletion, whole gene | 5 | 50 | 86 % | 98 % | 52 % |
| SOD1 duplication, whole gene | 5 | 50 | 82 % | 84 % | 22 % |
| PFN1 duplication, whole gene | 3 | 50 | 50 % | 52 % | 18 % |
| ANG deletion, gene of one exon | 1 | 50 | 78 % | 78 % | 0 % |
| TBK1 deletion of 1 exon | 1 | 50 | 90 % | 92 % | 0 % |
| OPTN duplication of 1 exon | 1 | 50 | 62 % | 62 % | 0 % |
| SPG11 duplication of 2 exons | 2 | 50 | 70 % | 70 % | 0 % |
| KIF5A deletion of its last 2 exons | 2 | 50 | 96 % | 98 % | 0 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 50 | 82 % | 82 % | 4 % |
| TARDBP deletion in 50 % of cells | 5 | 50 | 30 % | 32 % | 0 % |
| VCP deletion of 3 exons, noisy sample | 3 | 50 | 0 % | 42 % | 0 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 150 | 14 % | 88 % | 0 % |
| UBQLN2 deletion in a woman (X) | 1 | 50 | 0 % | 2 % | 0 % |

## State and copy number of the changes found (ifCNV 2)

Share of the changes found (PASS) with the expected state (that of the nearest integer copy number; loss for the mosaic deletion of 1.5 copies) and with the flag `intermediate`; median absolute error of the copy number; share with the exact bounds of the change.

| Event | Copies | Found | Expected state | Intermediate | Copy number error | Exact bounds |
|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 1 | 48 | 100 % | 0 % | 0.04 | 100 % |
| SOD1 deletion, whole gene | 1 | 43 | 100 % | 0 % | 0.04 | 100 % |
| SOD1 duplication, whole gene | 3 | 41 | 100 % | 0 % | 0.11 | 100 % |
| PFN1 duplication, whole gene | 3 | 25 | 88 % | 0 % | 0.13 | 100 % |
| ANG deletion, gene of one exon | 1 | 39 | 100 % | 0 % | 0.06 | 100 % |
| TBK1 deletion of 1 exon | 1 | 45 | 100 % | 0 % | 0.06 | 100 % |
| OPTN duplication of 1 exon | 3 | 31 | 97 % | 0 % | 0.15 | 97 % |
| SPG11 duplication of 2 exons | 3 | 35 | 97 % | 0 % | 0.11 | 100 % |
| KIF5A deletion of its last 2 exons | 1 | 48 | 100 % | 2 % | 0.07 | 100 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 41 | 100 % | 0 % | 0.07 | 100 % |
| TARDBP deletion in 50 % of cells | 1.5 | 15 | 100 % | 100 % | 0.07 | 100 % |
| VCP deletion of 3 exons, noisy sample | 1 | 0 | – | – | – | – |
| SETX deletion of 2 exons, in 3 samples | 1 | 21 | 100 % | 5 % | 0.09 | 100 % |
| UBQLN2 deletion in a woman (X) | 1 | 0 | – | – | – | – |

## Changes lost to filters (ifCNV 2)

Changes found by calls with a flag but not by PASS calls, with the flags of the calls over them.

| event | flags | changes |
|---|---|---|
| ALS2 deletion of 10 exons | noisy | 2 |
| KIF5A deletion of its last 2 exons | noisy | 1 |
| PFN1 duplication, whole gene | noisy | 1 |
| SETX deletion of 2 exons, in 3 samples | intermediate,pon_member,recurrent | 1 |
| SETX deletion of 2 exons, in 3 samples | noisy,recurrent | 1 |
| SETX deletion of 2 exons, in 3 samples | pon_member,recurrent | 45 |
| SETX deletion of 2 exons, in 3 samples | recurrent | 64 |
| SOD1 deletion, whole gene | noisy | 6 |
| SOD1 duplication, whole gene | noisy | 1 |
| TARDBP deletion in 50 % of cells | intermediate,noisy | 1 |
| TBK1 deletion of 1 exon | noisy,single_target | 1 |
| UBQLN2 deletion in a woman (X) | pon_member,recurrent,single_target | 1 |
| VCP deletion of 3 exons, noisy sample | intermediate,noisy | 2 |
| VCP deletion of 3 exons, noisy sample | noisy | 19 |

## Limits of detection: predicted against observed (ifCNV 2)

Changes of one exon: mean probability of a call that `lod.tsv` gives at the exon of the carrier, against the share of changes found (calls with any flag, which is what the probability is of; PASS in brackets).

| Event | Changes | Predicted | Found |
|---|---|---|---|
| ANG deletion, gene of one exon | 50 | 75 % | 78 % (78 %) |
| TBK1 deletion of 1 exon | 50 | 90 % | 92 % (90 %) |
| OPTN duplication of 1 exon | 50 | 57 % | 62 % (62 %) |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 81 % | 82 % (82 %) |
| UBQLN2 deletion in a woman (X) | 50 | 3 % | 2 % (0 %) |

All changes of one exon, by predicted probability:

| Predicted | Changes | Mean predicted | Found |
|---|---|---|---|
| < 0.2 | 78 | 0.03 | 0 % |
| 0.2-0.5 | 15 | 0.39 | 40 % |
| 0.5-0.8 | 25 | 0.67 | 88 % |
| 0.8-0.95 | 30 | 0.89 | 97 % |
| >= 0.95 | 102 | 0.99 | 99 % |

## Limits of detection in the samples without a change (ifCNV 2)

Exons of the autosomes: share whose probability of a call reaches 95 % for a deletion and a duplication of one copy, and share whose status is `negative` (no call, normal copy number favoured 10 to 1, probability reached). Noisy: simulated noise factor of 2 or more.

| Samples | Exons | Deletion reached | Duplication reached | Deletion negative | Duplication negative | Suggestive |
|---|---|---|---|---|---|---|
| All | 1136640 | 81 % | 24 % | 81 % | 24 % | 1 % |
| Not noisy | 1001664 | 92 % | 28 % | 91 % | 27 % | 0 % |
| Noisy | 134976 | 2 % | 0 % | 2 % | 0 % | 3 % |

By gene, samples that are not noisy:

| Gene | Exons | Deletion reached | Duplication reached | Median, deletion | Median, duplication |
|---|---|---|---|---|---|
| TARDBP | 5 | 84 % | 14 % | 1.00 | 0.66 |
| DCTN1 | 32 | 93 % | 32 % | 1.00 | 0.86 |
| ALS2 | 33 | 93 % | 31 % | 1.00 | 0.85 |
| ERBB4 | 28 | 92 % | 29 % | 1.00 | 0.84 |
| TUBA4A | 4 | 86 % | 14 % | 1.00 | 0.66 |
| CHMP2B | 6 | 88 % | 17 % | 1.00 | 0.72 |
| NEK1 | 34 | 93 % | 30 % | 1.00 | 0.84 |
| MATR3 | 14 | 92 % | 27 % | 1.00 | 0.83 |
| SQSTM1 | 8 | 90 % | 21 % | 1.00 | 0.75 |
| FIG4 | 23 | 92 % | 30 % | 1.00 | 0.84 |
| HNRNPA2B1 | 11 | 91 % | 24 % | 1.00 | 0.79 |
| C9orf72 | 10 | 91 % | 24 % | 1.00 | 0.79 |
| SIGMAR1 | 4 | 88 % | 15 % | 1.00 | 0.68 |
| VCP | 17 | 92 % | 29 % | 1.00 | 0.84 |
| SETX | 24 | 93 % | 30 % | 1.00 | 0.84 |
| OPTN | 13 | 91 % | 27 % | 1.00 | 0.82 |
| ANXA11 | 14 | 91 % | 26 % | 1.00 | 0.81 |
| HNRNPA1 | 10 | 91 % | 24 % | 1.00 | 0.79 |
| KIF5A | 28 | 93 % | 31 % | 1.00 | 0.85 |
| TBK1 | 20 | 92 % | 30 % | 1.00 | 0.85 |
| ANG | 1 | 49 % | 0 % | 0.95 | 0.34 |
| SPG11 | 40 | 94 % | 33 % | 1.00 | 0.86 |
| FUS | 15 | 92 % | 27 % | 1.00 | 0.82 |
| PFN1 | 3 | 79 % | 9 % | 1.00 | 0.54 |
| TAF15 | 16 | 92 % | 27 % | 1.00 | 0.83 |
| GRN | 12 | 93 % | 30 % | 1.00 | 0.85 |
| VAPB | 6 | 90 % | 16 % | 1.00 | 0.72 |
| SOD1 | 5 | 86 % | 15 % | 1.00 | 0.67 |
| CHCHD10 | 4 | 85 % | 11 % | 1.00 | 0.64 |
| NEFH | 4 | 88 % | 16 % | 1.00 | 0.67 |

## False calls (PASS)

Calls that cover no true change of their direction, per sample: on the autosomes (all samples, carriers of a change or not; samples that are not noisy; noisy samples), and on the X target (women, men).

| Tool | Autosomes | Samples with any | Not noisy | Noisy | X, women | X, men |
|---|---|---|---|---|---|---|
| ifCNV 2 | 0.055 | 5 % | 0.057 | 0.038 | 0.000 | 0.000 |
| ifCNV 0.2 | 0.007 | 1 % | 0.002 | 0.045 | 0.000 | 0.000 |

## X chromosome

X dosage groups that ifCNV 2 formed, over samples: all 3360.

## Time

Median time per run: ifCNV 2 3.7 s, ifCNV 0.2 1.2 s.
