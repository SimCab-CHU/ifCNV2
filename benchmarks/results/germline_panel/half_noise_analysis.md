# Simulated germline panel: supplementary analyses

`gp_100_half`: 140 runs. See the docstring of `germline_panel_analysis.py`.

## 1. The units that hold the changes

Unit of ifCNV 2 that holds the first target of each change, in its sample. Cut out: the unit has exactly the bounds of the change. Found: PASS calls (any unit, or single targets). Level, SE, t, df: medians of the recentred test of the unit.

| Event | Changes | Cut out | Found, cut out | Found, not cut out | Targets of the unit | Level | SE | t | df |
|---|---|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 50 | 98 % | 98 % | 0 % | 10 | -1.01 | 0.08 | -13.54 | 51.6 |
| SOD1 deletion, whole gene | 50 | 100 % | 86 % | – | 5 | -1.02 | 0.10 | -10.03 | 19.2 |
| SOD1 duplication, whole gene | 50 | 100 % | 82 % | – | 5 | +0.58 | 0.09 | +6.10 | 15.5 |
| PFN1 duplication, whole gene | 50 | 100 % | 50 % | – | 3 | +0.57 | 0.11 | +4.97 | 12.8 |
| ANG deletion, gene of one exon | 50 | 100 % | 78 % | – | 1 | -0.99 | 0.14 | -7.18 | 11.5 |
| TBK1 deletion of 1 exon | 50 | 90 % | 98 % | 20 % | 1 | -0.99 | 0.13 | -7.04 | 26.7 |
| OPTN duplication of 1 exon | 50 | 54 % | 93 % | 26 % | 1 | +0.44 | 0.12 | +3.45 | 26.0 |
| SPG11 duplication of 2 exons | 50 | 72 % | 97 % | 0 % | 2 | +0.53 | 0.10 | +4.70 | 43.8 |
| KIF5A deletion of its last 2 exons | 50 | 100 % | 96 % | – | 2 | -1.01 | 0.12 | -8.02 | 45.9 |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 88 % | 93 % | 0 % | 1 | -1.00 | 0.15 | -6.69 | 20.3 |
| TARDBP deletion in 50 % of cells | 50 | 100 % | 30 % | – | 5 | -0.40 | 0.09 | -4.19 | 12.7 |
| VCP deletion of 3 exons, noisy sample | 50 | 32 % | 0 % | 0 % | 8 | -0.42 | 0.16 | -3.12 | 84.2 |
| SETX deletion of 2 exons, in 3 samples | 150 | 89 % | 16 % | 0 % | 2 | -0.97 | 0.12 | -7.56 | 39.1 |
| UBQLN2 deletion in a woman (X) | 50 | 100 % | 0 % | – | 1 | -0.36 | 0.66 | -0.53 | 9.8 |

## 2. The deletion shared by three samples

SD that ifCNV 2 gives the deleted targets (mean of the two) and the other targets of the gene (median), median over runs, by number of the three carriers in the PoN; hypervariable: share of the runs in which a deleted target is flagged `hypervariable`; found: share of the carriers.

| Carriers in the PoN | Runs | SD, deleted targets | SD, other targets of the gene | Hypervariable | Found (PASS) | Found (any flag) |
|---|---|---|---|---|---|---|
| 0 | 11 | 0.126 | 0.125 | 0 % | 9 % | 91 % |
| 1 | 18 | 0.157 | 0.132 | 0 % | 19 % | 85 % |
| 2 | 19 | 0.178 | 0.133 | 0 % | 14 % | 88 % |
| 3 | 2 | 0.226 | 0.142 | 50 % | 0 % | 100 % |
| all | 50 | 0.165 | 0.132 | 2 % | 14 % | 88 % |

## 3. Tests of genes of few targets

Whole autosomal genes in the samples without a change and without raised noise. |t| needed: Bonferroni over the units of the sample (median) at alpha/3, alpha = 0.05, two-sided, at the median degrees of freedom.

| Targets of the gene | Gene tests | SE, median | df, median | df, 10th percentile | \|t\| needed at the median df | \|z\| needed, known variances | Shift of a loss of one copy / SE |
|---|---|---|---|---|---|---|---|
| 1 | 2256 | 0.141 | 11.0 | 7.0 | 4.8 | 3.5 | 7.1 |
| 2-3 | 2256 | 0.107 | 13.3 | 8.5 | 4.5 | 3.5 | 9.3 |
| 4-5 | 13524 | 0.097 | 14.1 | 9.1 | 4.4 | 3.5 | 10.3 |
| 6-15 | 24755 | 0.072 | 15.4 | 10.4 | 4.3 | 3.5 | 14.0 |
| 16-99 | 24652 | 0.054 | 16.0 | 11.4 | 4.3 | 3.5 | 18.5 |

PoN members per run: median 17 (14-19).
