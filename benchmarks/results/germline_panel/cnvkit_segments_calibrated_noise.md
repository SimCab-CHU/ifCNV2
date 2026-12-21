# The segments CNVkit gives to the simulated changes

140 runs of `gp_100`. For each change, the CNVkit segment (`.call.cns`) that covers most of its targets, in its sample (see the docstring of `cnvkit_segments.py`). Beyond: share of the called segments that cover half of the change or more and span more targets than it.

| Event | Targets | Changes | Targets of the segment, median (range) | Exact bounds | Called | Level, median | Called, covering half: n | Beyond |
|---|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 50 | 10 (7-96) | 62% | 94% | -0.96 | 47 | 23% |
| SOD1 deletion, whole gene | 5 | 50 | 5 (5-5) | 100% | 100% | -0.96 | 50 | 0% |
| SOD1 duplication, whole gene | 5 | 50 | 5 (5-5) | 100% | 84% | +0.52 | 42 | 0% |
| PFN1 duplication, whole gene | 3 | 50 | 31 (31-31) | 0% | 0% | +0.02 | 0 | – |
| ANG deletion, gene of one exon | 1 | 50 | 1 (1-1) | 100% | 94% | -0.95 | 47 | 0% |
| TBK1 deletion of 1 exon | 1 | 50 | 58 (37-58) | 0% | 0% | -0.00 | 0 | – |
| OPTN duplication of 1 exon | 1 | 50 | 27 (27-27) | 0% | 2% | +0.02 | 1 | 100% |
| SPG11 duplication of 2 exons | 2 | 50 | 39 (26-39) | 0% | 8% | +0.01 | 4 | 100% |
| KIF5A deletion of its last 2 exons | 2 | 50 | 58 (7-58) | 0% | 4% | -0.03 | 2 | 100% |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 50 | 8 (8-8) | 0% | 14% | -0.00 | 7 | 100% |
| VCP deletion of 3 exons, noisy sample | 3 | 50 | 55 (5-55) | 0% | 20% | -0.11 | 10 | 100% |
| SETX deletion of 2 exons, in 3 samples | 2 | 150 | 55 (8-55) | 0% | 3% | -0.00 | 4 | 100% |
| TARDBP deletion in 50 % of cells | 5 | 50 | 5 (5-5) | 100% | 48% | -0.38 | 24 | 0% |

## Bins of each chromosome

Targets of the panel and bins that CBS segments after `fix` (first sample of the first run); with 101 bins or fewer, a chromosome is segmented whole.

| Chromosome | Targets | Bins |
|---|---|---|
| chr1 | 5 | 5 |
| chr2 | 97 | 96 |
| chr3 | 6 | 5 |
| chr4 | 34 | 31 |
| chr5 | 22 | 20 |
| chr6 | 23 | 22 |
| chr7 | 11 | 11 |
| chr9 | 55 | 53 |
| chr10 | 27 | 26 |
| chr12 | 58 | 53 |
| chr14 | 1 | 1 |
| chr15 | 40 | 38 |
| chr16 | 15 | 15 |
| chr17 | 31 | 31 |
| chr20 | 6 | 6 |
| chr21 | 5 | 5 |
| chr22 | 8 | 5 |
| chrX | 1 | 1 |

## False calls on the autosomes

Called segments of `.call.cns` (CNVkit at its defaults, without `bintest`) that cover no true change of their direction in their sample, per sample, by chromosome. Whole: share of them that hold every bin of their chromosome.

| Chromosome | Targets | False calls per sample | Whole |
|---|---|---|---|
| chr1 | 5 | 0.169 | 98% |
| chr2 | 97 | 0.105 | 3% |
| chr3 | 6 | 0.138 | 99% |
| chr4 | 34 | 0.054 | 68% |
| chr5 | 22 | 0.041 | 92% |
| chr6 | 23 | 0.051 | 93% |
| chr7 | 11 | 0.098 | 100% |
| chr9 | 55 | 0.061 | 22% |
| chr10 | 27 | 0.040 | 66% |
| chr12 | 58 | 0.063 | 16% |
| chr14 | 1 | 0.313 | 100% |
| chr15 | 40 | 0.057 | 49% |
| chr16 | 15 | 0.061 | 100% |
| chr17 | 31 | 0.032 | 43% |
| chr20 | 6 | 0.124 | 99% |
| chr21 | 5 | 0.145 | 99% |
| chr22 | 8 | 0.128 | 99% |
| all | 444 | 1.679 | 82% |

Gains: 3723; losses: 1918; over 3360 samples.
