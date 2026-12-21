# The segments CNVkit gives to the simulated changes

100 runs of `tp_100_half`. For each change, the CNVkit segment (`.call.cns`) that covers most of its targets, in its sample (see the docstring of `cnvkit_segments.py`). Beyond: share of the called segments that cover half of the change or more and span more targets than it.

| Event | Targets | Changes | Targets of the segment, median (range) | Exact bounds | Called | Level, median | Called, covering half: n | Beyond |
|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 100 | 12 (12-12) | 0% | 39% | -0.22 | 39 | 100% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 100 | 12 (12-12) | 0% | 97% | -0.82 | 97 | 0% |
| EGFR amplification, 10 copies | 28 | 100 | 27 (17-52) | 0% | 100% | +1.31 | 100 | 2% |
| MET amplification, 6 copies | 20 | 100 | 20 (12-64) | 76% | 99% | +0.88 | 99 | 5% |
| BRCA2 deletion of 2 exons, germline | 2 | 100 | 53 (53-53) | 0% | 1% | -0.02 | 1 | 100% |
| BRCA2 deletion of 2 exons, somatic | 2 | 100 | 53 (10-53) | 0% | 2% | -0.01 | 2 | 100% |
| LDLR gain of 1 exon, germline | 1 | 100 | 27 (27-27) | 0% | 0% | +0.02 | 0 | – |
| LDLR gain of 1 exon, somatic | 1 | 100 | 27 (15-27) | 0% | 1% | +0.01 | 1 | 100% |
| EGFR amplification with EGFRvIII | 28 | 100 | 21 (20-45) | 0% | 100% | +1.32 | 100 | 2% |
| Chromosome 7 gain | 66 | 100 | 64 (34-64) | 0% | 58% | +0.23 | 58 | 0% |
| 3p loss (CTNNB1) | 14 | 100 | 34 (8-34) | 9% | 28% | -0.15 | 28 | 50% |
| ERBB2 amplification, subclonal | 27 | 100 | 26 (16-59) | 0% | 86% | +0.56 | 86 | 15% |
| PTEN heterozygous deletion | 9 | 100 | 26 (6-26) | 9% | 18% | -0.12 | 18 | 33% |

## Bins of each chromosome

Targets of the panel and bins that CBS segments after `fix` (first sample of the first run); with 101 bins or fewer, a chromosome is segmented whole.

| Chromosome | Targets | Bins |
|---|---|---|
| chr1 | 4 | 4 |
| chr2 | 37 | 37 |
| chr3 | 34 | 34 |
| chr4 | 60 | 57 |
| chr7 | 66 | 64 |
| chr8 | 20 | 20 |
| chr9 | 14 | 11 |
| chr10 | 26 | 25 |
| chr11 | 5 | 5 |
| chr12 | 22 | 21 |
| chr13 | 53 | 46 |
| chr17 | 59 | 58 |
| chr18 | 11 | 11 |
| chr19 | 27 | 25 |

## False calls on the autosomes

Called segments of `.call.cns` (CNVkit at its defaults, without `bintest`) that cover no true change of their direction in their sample, per sample, by chromosome. Whole: share of them that hold every bin of their chromosome.

| Chromosome | Targets | False calls per sample | Whole |
|---|---|---|---|
| chr1 | 4 | 0.158 | 98% |
| chr2 | 37 | 0.021 | 53% |
| chr3 | 34 | 0.022 | 40% |
| chr4 | 60 | 0.040 | 11% |
| chr7 | 66 | 0.034 | 6% |
| chr8 | 20 | 0.018 | 95% |
| chr9 | 14 | 0.037 | 100% |
| chr10 | 26 | 0.020 | 82% |
| chr11 | 5 | 0.128 | 100% |
| chr12 | 22 | 0.015 | 92% |
| chr13 | 53 | 0.018 | 32% |
| chr17 | 59 | 0.044 | 8% |
| chr18 | 11 | 0.067 | 100% |
| chr19 | 27 | 0.020 | 75% |
| all | 438 | 0.642 | 76% |

Gains: 963; losses: 578; over 2400 samples.
