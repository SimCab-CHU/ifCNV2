# Simulated germline panel: supplementary analyses

`gp_100`: 140 runs. See the docstring of `germline_panel_analysis.py`.

## 1. The units that hold the changes

Unit of ifCNV 2 that holds the first target of each change, in its sample. Cut out: the unit has exactly the bounds of the change. Found: PASS calls (any unit, or single targets). Level, SE, t, df: medians of the recentred test of the unit.

| Event | Changes | Cut out | Found, cut out | Found, not cut out | Targets of the unit | Level | SE | t | df |
|---|---|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 50 | 82 % | 100 % | 56 % | 10 | -1.02 | 0.14 | -7.36 | 46.5 |
| SOD1 deletion, whole gene | 50 | 100 % | 58 % | – | 5 | -1.04 | 0.20 | -4.81 | 16.2 |
| SOD1 duplication, whole gene | 50 | 100 % | 4 % | – | 5 | +0.56 | 0.18 | +3.06 | 11.0 |
| PFN1 duplication, whole gene | 50 | 100 % | 4 % | – | 3 | +0.57 | 0.21 | +2.48 | 11.3 |
| ANG deletion, gene of one exon | 50 | 100 % | 8 % | – | 1 | -1.01 | 0.27 | -3.68 | 6.7 |
| TBK1 deletion of 1 exon | 50 | 48 % | 92 % | 31 % | 9 | -0.51 | 0.21 | -2.47 | 22.9 |
| OPTN duplication of 1 exon | 50 | 2 % | 100 % | 6 % | 13 | +0.07 | 0.14 | +0.45 | 17.4 |
| SPG11 duplication of 2 exons | 50 | 4 % | 100 % | 2 % | 40 | +0.03 | 0.09 | +0.29 | 16.9 |
| KIF5A deletion of its last 2 exons | 50 | 72 % | 81 % | 0 % | 2 | -0.97 | 0.21 | -4.12 | 37.9 |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 54 % | 63 % | 4 % | 1 | -0.76 | 0.24 | -3.28 | 16.9 |
| TARDBP deletion in 50 % of cells | 50 | 100 % | 2 % | – | 5 | -0.38 | 0.18 | -1.94 | 13.5 |
| VCP deletion of 3 exons, noisy sample | 50 | 0 % | – | 0 % | 17 | -0.13 | 0.25 | -0.54 | 111.1 |
| SETX deletion of 2 exons, in 3 samples | 150 | 19 % | 69 % | 1 % | 24 | -0.05 | 0.13 | -0.40 | 18.1 |
| UBQLN2 deletion in a woman (X) | 50 | 100 % | 0 % | – | 1 | -0.44 | 0.68 | -0.55 | 9.1 |

## 2. The deletion shared by three samples

SD that ifCNV 2 gives the deleted targets (mean of the two) and the other targets of the gene (median), median over runs, by number of the three carriers in the PoN; hypervariable: share of the runs in which a deleted target is flagged `hypervariable`; found: share of the carriers.

| Carriers in the PoN | Runs | SD, deleted targets | SD, other targets of the gene | Hypervariable | Found (PASS) | Found (any flag) |
|---|---|---|---|---|---|---|
| 0 | 1 | 0.216 | 0.252 | 0 % | 0 % | 100 % |
| 1 | 9 | 0.301 | 0.249 | 0 % | 22 % | 22 % |
| 2 | 19 | 0.348 | 0.248 | 0 % | 23 % | 23 % |
| 3 | 21 | 0.443 | 0.252 | 0 % | 3 % | 3 % |
| all | 50 | 0.384 | 0.251 | 0 % | 14 % | 16 % |

## 3. Tests of genes of few targets

Whole autosomal genes in the samples without a change and without raised noise. |t| needed: Bonferroni over the units of the sample (median) at alpha/3, alpha = 0.05, two-sided, at the median degrees of freedom.

| Targets of the gene | Gene tests | SE, median | df, median | df, 10th percentile | \|t\| needed at the median df | \|z\| needed, known variances | Shift of a loss of one copy / SE |
|---|---|---|---|---|---|---|---|
| 1 | 2256 | 0.294 | 10.8 | 7.3 | 4.8 | 3.5 | 3.4 |
| 2-3 | 2255 | 0.213 | 13.1 | 8.6 | 4.5 | 3.5 | 4.7 |
| 4-5 | 13525 | 0.188 | 13.6 | 9.1 | 4.5 | 3.5 | 5.3 |
| 6-15 | 24755 | 0.140 | 15.0 | 10.3 | 4.4 | 3.5 | 7.1 |
| 16-99 | 24668 | 0.104 | 15.7 | 11.3 | 4.3 | 3.5 | 9.6 |

PoN members per run: median 17 (14-20).
