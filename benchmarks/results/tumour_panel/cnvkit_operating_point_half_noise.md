# CNVkit at the false-call rate of ifCNV 2

100 simulated runs. CNVkit calls are kept when a score of their segment reaches a threshold (see the docstring of `cnvkit_operating_point.py`). ifCNV 2, pathologist's purity: 0.049 false calls per sample (5% of the samples with any).

## Changes found at the matched thresholds

Share of the runs. Matched: the weakest threshold that leaves CNVkit no more false calls per sample than ifCNV 2.

| Event | ifCNV 2 | CNVkit, no threshold | CNVkit, p ≤ 6.9e-06 (matched) | CNVkit, \|log2\| ≥ 0.505 (matched) |
|---|---|---|---|---|
| CDKN2A homozygous deletion | 75% | 39% | 0% | 3% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 78% | 97% | 61% | 76% |
| EGFR amplification, 10 copies | 61% | 100% | 100% | 100% |
| MET amplification, 6 copies | 88% | 99% | 98% | 95% |
| BRCA2 deletion of 2 exons, germline | 85% | 1% | 0% | 0% |
| BRCA2 deletion of 2 exons, somatic | 19% | 1% | 0% | 0% |
| LDLR gain of 1 exon, germline | 71% | 0% | 0% | 0% |
| LDLR gain of 1 exon, somatic | 7% | 1% | 0% | 0% |
| EGFR amplification with EGFRvIII | 66% | 100% | 99% | 99% |
| Chromosome 7 gain | 26% | 58% | 57% | 0% |
| 3p loss (CTNNB1) | 49% | 28% | 16% | 11% |
| ERBB2 amplification, subclonal | 79% | 86% | 81% | 64% |
| PTEN heterozygous deletion | 34% | 18% | 5% | 8% |

## Threshold on p_ttest

| | none | p ≤ 1.0e-02 | p ≤ 1.0e-03 | p ≤ 1.0e-04 | p ≤ 1.0e-05 | p ≤ 6.9e-06 (matched) | p ≤ 1.0e-06 | p ≤ 1.0e-08 | p ≤ 1.0e-10 | p ≤ 1.0e-12 | p ≤ 1.0e-15 | p ≤ 1.0e-20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| False calls per sample | 0.642 | 0.315 | 0.194 | 0.106 | 0.053 | 0.049 | 0.026 | 0.006 | 0.000 | 0.000 | 0.000 | 0.000 |
| Samples with any | 38% | 20% | 14% | 9% | 5% | 4% | 2% | 1% | 0% | 0% | 0% | 0% |
| CDKN2A homozygous deletion | 39% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 97% | 96% | 89% | 80% | 65% | 61% | 47% | 17% | 2% | 0% | 0% | 0% |
| EGFR amplification, 10 copies | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 98% | 98% | 97% | 86% | 47% |
| MET amplification, 6 copies | 99% | 99% | 99% | 99% | 98% | 98% | 98% | 90% | 66% | 37% | 5% | 0% |
| BRCA2 deletion of 2 exons, germline | 1% | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| BRCA2 deletion of 2 exons, somatic | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, germline | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, somatic | 1% | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| EGFR amplification with EGFRvIII | 100% | 100% | 100% | 100% | 99% | 99% | 99% | 99% | 99% | 93% | 54% | 4% |
| Chromosome 7 gain | 58% | 58% | 58% | 58% | 57% | 57% | 57% | 50% | 41% | 33% | 20% | 4% |
| 3p loss (CTNNB1) | 28% | 27% | 24% | 21% | 16% | 16% | 12% | 2% | 0% | 0% | 0% | 0% |
| ERBB2 amplification, subclonal | 86% | 86% | 84% | 83% | 81% | 81% | 81% | 73% | 51% | 33% | 8% | 0% |
| PTEN heterozygous deletion | 18% | 18% | 17% | 12% | 5% | 5% | 0% | 0% | 0% | 0% | 0% | 0% |

## Threshold on |log2|

| | none | \|log2\| ≥ 0.30 | \|log2\| ≥ 0.40 | \|log2\| ≥ 0.50 | \|log2\| ≥ 0.505 (matched) | \|log2\| ≥ 0.60 | \|log2\| ≥ 0.80 | \|log2\| ≥ 1.00 | \|log2\| ≥ 1.25 | \|log2\| ≥ 1.50 | \|log2\| ≥ 2.00 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| False calls per sample | 0.642 | 0.289 | 0.123 | 0.051 | 0.049 | 0.024 | 0.007 | 0.001 | 0.000 | 0.000 | 0.000 |
| Samples with any | 38% | 19% | 9% | 4% | 4% | 2% | 1% | 0% | 0% | 0% | 0% |
| CDKN2A homozygous deletion | 39% | 31% | 14% | 3% | 3% | 0% | 0% | 0% | 0% | 0% | 0% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 97% | 96% | 87% | 77% | 76% | 69% | 52% | 35% | 20% | 7% | 0% |
| EGFR amplification, 10 copies | 100% | 100% | 100% | 100% | 100% | 99% | 86% | 75% | 57% | 38% | 0% |
| MET amplification, 6 copies | 99% | 99% | 98% | 95% | 95% | 86% | 57% | 31% | 1% | 0% | 0% |
| BRCA2 deletion of 2 exons, germline | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| BRCA2 deletion of 2 exons, somatic | 1% | 1% | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, germline | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| LDLR gain of 1 exon, somatic | 1% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| EGFR amplification with EGFRvIII | 100% | 100% | 99% | 99% | 99% | 99% | 95% | 80% | 57% | 32% | 0% |
| Chromosome 7 gain | 58% | 28% | 5% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| 3p loss (CTNNB1) | 28% | 24% | 15% | 12% | 11% | 7% | 0% | 0% | 0% | 0% | 0% |
| ERBB2 amplification, subclonal | 86% | 80% | 75% | 65% | 64% | 44% | 18% | 0% | 0% | 0% | 0% |
| PTEN heterozygous deletion | 18% | 18% | 17% | 8% | 8% | 5% | 0% | 0% | 0% | 0% | 0% |
