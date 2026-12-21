# Limits of detection at the simulated changes

`gp_100_half`. For each change, the probability of a call that `lod.tsv` gives at its exons in its carrier (deletion for a loss, duplication for a gain), for a change of one copy of the exon alone (see the docstring of `lod_at_changes.py`).

| Event | Changes | Exons | LoD, median (quartiles) | Largest, median | All exons ≥ 0.95 | Found |
|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 50 | 10 | 1.00 (0.99-1.00) | 1.00 | 30% | 96% |
| SOD1 deletion, whole gene | 50 | 5 | 0.98 (0.83-1.00) | 1.00 | 16% | 86% |
| SOD1 duplication, whole gene | 50 | 5 | 0.41 (0.25-0.67) | 0.74 | 2% | 82% |
| PFN1 duplication, whole gene | 50 | 3 | 0.44 (0.20-0.63) | 0.62 | 0% | 50% |
| ANG deletion, gene of one exon | 50 | 1 | 0.94 (0.74-0.99) | 0.94 | 46% | 78% |
| TBK1 deletion of 1 exon | 50 | 1 | 1.00 (0.97-1.00) | 1.00 | 78% | 90% |
| OPTN duplication of 1 exon | 50 | 1 | 0.69 (0.21-0.89) | 0.69 | 12% | 62% |
| SPG11 duplication of 2 exons | 50 | 2 | 0.56 (0.30-0.76) | 0.63 | 2% | 70% |
| KIF5A deletion of its last 2 exons | 50 | 2 | 0.99 (0.94-1.00) | 1.00 | 64% | 96% |
| CHCHD10 deletion of exon 1 (GC 0.78) | 50 | 1 | 0.98 (0.77-1.00) | 0.98 | 66% | 82% |
| VCP deletion of 3 exons, noisy sample | 50 | 3 | 0.28 (0.20-0.44) | 0.44 | 0% | 0% |
| SETX deletion of 2 exons, in 3 samples | 150 | 2 | 0.94 (0.44-1.00) | 0.99 | 45% | 14% |
| UBQLN2 deletion in a woman (X) | 50 | 1 | 0.01 (0.01-0.01) | 0.01 | 2% | 0% |
| TARDBP deletion in 50 % of cells | 50 | 5 | 1.00 (0.99-1.00) | 1.00 | 36% | 30% |

## Found, by the largest LoD of the change

| Largest LoD | Changes | Found |
|---|---|---|
| 0.00-0.20 | 121 | 3% |
| 0.20-0.50 | 91 | 38% |
| 0.50-0.80 | 123 | 56% |
| 0.80-0.95 | 89 | 71% |
| 0.95-1.00 | 376 | 69% |
