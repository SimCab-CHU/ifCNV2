# CNVkit at the false-call rate of ifCNV 2

100 simulated runs. CNVkit calls are kept when a score of their segment reaches a threshold (see the docstring of `cnvkit_operating_point.py`). ifCNV 2, pathologist's purity: 0.047 false calls per sample (4% of the samples with any).

## Changes found at the matched thresholds

Share of the runs. Matched: the weakest threshold that leaves CNVkit no more false calls per sample than ifCNV 2.

| Event | ifCNV 2 | CNVkit, no threshold | CNVkit, p ≤ 6.7e-08 (matched) | CNVkit, \|log2\| ≥ 0.989 (matched) |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 37% | 44% | 0% | 0% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 54% | 95% | 8% | 33% |
| EGFR amplification, 10 copies | 84% | 100% | 95% | 67% |
| MET amplification, 6 copies | 76% | 90% | 68% | 26% |
| BRCA2 deletion of 2 exons, germline | 41% | 2% | 0% | 0% |
| BRCA2 deletion of 2 exons, somatic | 1% | 4% | 0% | 0% |
| LDLR gain of 1 exon, germline | 8% | 8% | 0% | 0% |
| LDLR gain of 1 exon, somatic | 0% | 5% | 0% | 0% |
| EGFR amplification with EGFRvIII | 80% | 100% | 97% | 74% |
| Chromosome 7 gain | 1% | 50% | 36% | 0% |
| 3p loss (CTNNB1) | 9% | 25% | 4% | 0% |
| ERBB2 amplification, subclonal | 58% | 79% | 48% | 3% |
| PTEN heterozygous deletion | 6% | 15% | 0% | 0% |

## Threshold on p_ttest

| | none | p ≤ 1.0e-02 | p ≤ 1.0e-03 | p ≤ 1.0e-04 | p ≤ 1.0e-05 | p ≤ 1.0e-06 | p ≤ 6.7e-08 (matched) | p ≤ 1.0e-08 | p ≤ 1.0e-10 | p ≤ 1.0e-12 | p ≤ 1.0e-15 | p ≤ 1.0e-20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| False calls per sample | 2.252 | 1.196 | 0.705 | 0.402 | 0.217 | 0.110 | 0.047 | 0.023 | 0.005 | 0.001 | 0.000 | 0.000 |
| Samples with any | 84% | 62% | 46% | 32% | 19% | 10% | 5% | 2% | 0% | 0% | 0% | 0% |
| CDKN2A homozygous deletion | 44% | 4% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 95% | 86% | 75% | 65% | 44% | 22% | 8% | 4% | 0% | 0% | 0% | 0% |
| EGFR amplification, 10 copies | 100% | 100% | 100% | 97% | 97% | 96% | 95% | 94% | 86% | 76% | 61% | 11% |
| MET amplification, 6 copies | 90% | 90% | 90% | 90% | 85% | 82% | 68% | 61% | 34% | 10% | 0% | 0% |
| BRCA2 deletion of 2 exons, germline | 2% | 2% | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| BRCA2 deletion of 2 exons, somatic | 4% | 4% | 3% | 3% | 2% | 1% | 0% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, germline | 8% | 7% | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, somatic | 5% | 4% | 3% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| EGFR amplification with EGFRvIII | 100% | 99% | 98% | 98% | 98% | 98% | 97% | 95% | 81% | 55% | 19% | 0% |
| Chromosome 7 gain | 50% | 50% | 50% | 50% | 47% | 42% | 36% | 30% | 13% | 6% | 3% | 0% |
| 3p loss (CTNNB1) | 25% | 24% | 22% | 19% | 13% | 9% | 4% | 2% | 1% | 0% | 0% | 0% |
| ERBB2 amplification, subclonal | 79% | 77% | 74% | 67% | 61% | 57% | 48% | 46% | 26% | 10% | 0% | 0% |
| PTEN heterozygous deletion | 15% | 12% | 9% | 7% | 4% | 1% | 0% | 0% | 0% | 0% | 0% | 0% |

## Threshold on |log2|

| | none | \|log2\| ≥ 0.30 | \|log2\| ≥ 0.40 | \|log2\| ≥ 0.50 | \|log2\| ≥ 0.60 | \|log2\| ≥ 0.80 | \|log2\| ≥ 0.989 (matched) | \|log2\| ≥ 1.00 | \|log2\| ≥ 1.25 | \|log2\| ≥ 1.50 | \|log2\| ≥ 2.00 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| False calls per sample | 2.252 | 1.307 | 0.704 | 0.400 | 0.239 | 0.102 | 0.047 | 0.043 | 0.020 | 0.012 | 0.003 |
| Samples with any | 84% | 60% | 37% | 23% | 14% | 8% | 4% | 4% | 2% | 1% | 0% |
| CDKN2A homozygous deletion | 44% | 37% | 15% | 8% | 3% | 0% | 0% | 0% | 0% | 0% | 0% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 95% | 93% | 87% | 78% | 68% | 51% | 33% | 32% | 19% | 7% | 0% |
| EGFR amplification, 10 copies | 100% | 99% | 99% | 98% | 95% | 80% | 67% | 66% | 53% | 36% | 0% |
| MET amplification, 6 copies | 90% | 88% | 88% | 84% | 71% | 54% | 26% | 24% | 5% | 1% | 0% |
| BRCA2 deletion of 2 exons, germline | 2% | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| BRCA2 deletion of 2 exons, somatic | 4% | 4% | 1% | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, germline | 8% | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, somatic | 5% | 4% | 2% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| EGFR amplification with EGFRvIII | 100% | 99% | 98% | 97% | 95% | 86% | 74% | 73% | 49% | 26% | 0% |
| Chromosome 7 gain | 50% | 24% | 7% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| 3p loss (CTNNB1) | 25% | 20% | 15% | 9% | 6% | 2% | 0% | 0% | 0% | 0% | 0% |
| ERBB2 amplification, subclonal | 79% | 60% | 57% | 52% | 36% | 13% | 3% | 3% | 1% | 0% | 0% |
| PTEN heterozygous deletion | 15% | 10% | 7% | 6% | 2% | 0% | 0% | 0% | 0% | 0% | 0% |
