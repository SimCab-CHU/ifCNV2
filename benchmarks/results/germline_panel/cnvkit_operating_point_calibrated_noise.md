# CNVkit at the false-call rate of ifCNV 2

140 simulated runs. CNVkit calls are kept when a score of their segment reaches a threshold (see the docstring of `cnvkit_operating_point.py`). ifCNV 2: 0.057 false calls per sample (6% of the samples with any).

## Changes found at the matched thresholds

Share of the runs. Matched: the weakest threshold that leaves CNVkit no more false calls per sample than ifCNV 2.

| Event | ifCNV 2 | CNVkit, no threshold | CNVkit, p ≤ 1.7e-07 (matched) | CNVkit, \|log2\| ≥ 1.095 (matched) |
|---|---|---|---|---|
| ALS2 deletion of 10 exons | 92% | 94% | 20% | 28% |
| SOD1 deletion, whole gene | 58% | 100% | 0% | 26% |
| SOD1 duplication, whole gene | 4% | 84% | 0% | 2% |
| PFN1 duplication, whole gene | 4% | 0% | 0% | 0% |
| ANG deletion, gene of one exon | 8% | 94% | 0% | 36% |
| TBK1 deletion of 1 exon | 60% | 0% | 0% | 0% |
| OPTN duplication of 1 exon | 8% | 0% | 0% | 0% |
| SPG11 duplication of 2 exons | 6% | 6% | 2% | 0% |
| KIF5A deletion of its last 2 exons | 58% | 4% | 2% | 0% |
| CHCHD10 deletion of exon 1 (GC 0.78) | 36% | 2% | 0% | 0% |
| VCP deletion of 3 exons, noisy sample | 0% | 12% | 0% | 4% |
| SETX deletion of 2 exons, in 3 samples | 14% | 1% | 0% | 0% |
| TARDBP deletion in 50 % of cells | 2% | 48% | 0% | 0% |

## Threshold on p_ttest

| | none | p ≤ 1.0e-02 | p ≤ 1.0e-03 | p ≤ 1.0e-04 | p ≤ 1.0e-05 | p ≤ 1.0e-06 | p ≤ 1.7e-07 (matched) | p ≤ 1.0e-08 | p ≤ 1.0e-10 | p ≤ 1.0e-12 | p ≤ 1.0e-15 | p ≤ 1.0e-20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| False calls per sample | 1.679 | 0.713 | 0.427 | 0.259 | 0.146 | 0.085 | 0.057 | 0.028 | 0.008 | 0.002 | 0.000 | 0.000 |
| Samples with any | 72% | 41% | 29% | 20% | 13% | 8% | 5% | 3% | 1% | 0% | 0% | 0% |
| ALS2 deletion of 10 exons | 94% | 94% | 94% | 88% | 76% | 34% | 20% | 4% | 0% | 0% | 0% | 0% |
| SOD1 deletion, whole gene | 100% | 84% | 32% | 4% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| SOD1 duplication, whole gene | 84% | 36% | 6% | 2% | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| PFN1 duplication, whole gene | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| ANG deletion, gene of one exon | 94% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| TBK1 deletion of 1 exon | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| OPTN duplication of 1 exon | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| SPG11 duplication of 2 exons | 6% | 6% | 4% | 4% | 2% | 2% | 2% | 0% | 0% | 0% | 0% | 0% |
| KIF5A deletion of its last 2 exons | 4% | 4% | 4% | 2% | 2% | 2% | 2% | 0% | 0% | 0% | 0% | 0% |
| CHCHD10 deletion of exon 1 (GC 0.78) | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| VCP deletion of 3 exons, noisy sample | 12% | 12% | 12% | 6% | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| SETX deletion of 2 exons, in 3 samples | 1% | 1% | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| TARDBP deletion in 50 % of cells | 48% | 20% | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |

## Threshold on |log2|

| | none | \|log2\| ≥ 0.30 | \|log2\| ≥ 0.40 | \|log2\| ≥ 0.50 | \|log2\| ≥ 0.60 | \|log2\| ≥ 0.80 | \|log2\| ≥ 1.00 | \|log2\| ≥ 1.095 (matched) | \|log2\| ≥ 1.25 | \|log2\| ≥ 1.50 | \|log2\| ≥ 2.00 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| False calls per sample | 1.679 | 1.679 | 1.172 | 0.668 | 0.410 | 0.170 | 0.080 | 0.057 | 0.032 | 0.011 | 0.002 |
| Samples with any | 72% | 72% | 56% | 35% | 23% | 11% | 6% | 5% | 3% | 1% | 0% |
| ALS2 deletion of 10 exons | 94% | 94% | 94% | 92% | 88% | 80% | 44% | 28% | 6% | 0% | 0% |
| SOD1 deletion, whole gene | 100% | 100% | 100% | 98% | 98% | 74% | 44% | 26% | 20% | 4% | 0% |
| SOD1 duplication, whole gene | 84% | 84% | 68% | 54% | 34% | 10% | 2% | 2% | 0% | 0% | 0% |
| PFN1 duplication, whole gene | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| ANG deletion, gene of one exon | 94% | 94% | 94% | 88% | 86% | 68% | 46% | 36% | 22% | 8% | 0% |
| TBK1 deletion of 1 exon | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| OPTN duplication of 1 exon | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| SPG11 duplication of 2 exons | 6% | 6% | 4% | 2% | 2% | 0% | 0% | 0% | 0% | 0% | 0% |
| KIF5A deletion of its last 2 exons | 4% | 4% | 4% | 2% | 2% | 2% | 0% | 0% | 0% | 0% | 0% |
| CHCHD10 deletion of exon 1 (GC 0.78) | 2% | 2% | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| VCP deletion of 3 exons, noisy sample | 12% | 12% | 12% | 6% | 4% | 4% | 4% | 4% | 4% | 4% | 0% |
| SETX deletion of 2 exons, in 3 samples | 1% | 1% | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% |
| TARDBP deletion in 50 % of cells | 48% | 48% | 48% | 28% | 12% | 2% | 0% | 0% | 0% | 0% | 0% |
