# Limits of detection at the simulated changes

`gp_100`. For each change, the probability of a call that `lod.tsv` gives at its exons in its carrier (deletion for a loss, duplication for a gain), for a change of one copy of the exon alone (see the docstring of `lod_at_changes.py`).

| Event | Changes | Exons | LoD, median (quartiles) | Largest, median | All exons ≥ 0.95 | Found |
|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 50 | 10 | 0.25 (0.14-0.50) | 0.79 | 0% | 92% |
| SOD1 deletion, whole gene | 50 | 5 | 0.22 (0.04-0.37) | 0.49 | 0% | 58% |
| SOD1 duplication, whole gene | 50 | 5 | 0.04 (0.02-0.07) | 0.09 | 0% | 4% |
| PFN1 duplication, whole gene | 50 | 3 | 0.02 (0.01-0.05) | 0.06 | 0% | 4% |
| ANG deletion, gene of one exon | 50 | 1 | 0.10 (0.03-0.17) | 0.10 | 0% | 8% |
| TBK1 deletion of 1 exon | 50 | 1 | 0.57 (0.28-0.74) | 0.57 | 6% | 60% |
| OPTN duplication of 1 exon | 50 | 1 | 0.07 (0.01-0.13) | 0.07 | 0% | 8% |
| SPG11 duplication of 2 exons | 50 | 2 | 0.09 (0.03-0.15) | 0.13 | 0% | 6% |
| KIF5A deletion of its last 2 exons | 50 | 2 | 0.39 (0.15-0.51) | 0.47 | 0% | 58% |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 1 | 0.34 (0.11-0.53) | 0.34 | 0% | 36% |
| VCP deletion of 3 exons, noisy sample | 50 | 3 | 0.01 (0.01-0.02) | 0.03 | 0% | 0% |
| SETX deletion of 2 exons, in 3 samples | 150 | 2 | 0.22 (0.09-0.35) | 0.31 | 0% | 14% |
| UBQLN2 deletion in a woman (X) | 50 | 1 | 0.01 (0.00-0.01) | 0.01 | 0% | 0% |
| TARDBP deletion in 50 % of cells | 50 | 5 | 0.42 (0.22-0.64) | 0.71 | 0% | 2% |

## Found, by the largest LoD of the change

| Largest LoD | Changes | Found |
|---|---|---|
| 0.00-0.20 | 412 | 9% |
| 0.20-0.50 | 169 | 28% |
| 0.50-0.80 | 140 | 49% |
| 0.80-0.95 | 64 | 45% |
| 0.95-1.00 | 15 | 47% |
