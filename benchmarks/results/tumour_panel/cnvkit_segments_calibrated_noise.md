# The segments CNVkit gives to the simulated changes

100 runs of `tp_100`. For each change, the CNVkit segment (`.call.cns`) that covers most of its targets, in its sample (see the docstring of `cnvkit_segments.py`). Beyond: share of the called segments that cover half of the change or more and span more targets than it.

| Event | Targets | Changes | Targets of the segment, median (range) | Exact bounds | Called | Level, median | Called, covering half: n | Beyond |
|---|---|---|---|---|---|---|---|---|
| CDKN2A homozygous deletion | 4 | 100 | 12 (12-12) | 0% | 46% | -0.21 | 46 | 100% |
| MTAP + CDKN2A + CDKN2B homozygous deletion | 14 | 100 | 12 (12-12) | 0% | 95% | -0.82 | 95 | 0% |
| EGFR amplification, 10 copies | 28 | 100 | 27 (13-64) | 0% | 100% | +1.30 | 99 | 8% |
| MET amplification, 6 copies | 20 | 100 | 20 (13-64) | 55% | 90% | +0.83 | 90 | 17% |
| BRCA2 deletion of 2 exons, germline | 2 | 100 | 53 (26-53) | 0% | 2% | -0.04 | 2 | 100% |
| BRCA2 deletion of 2 exons, somatic | 2 | 100 | 53 (9-53) | 0% | 7% | -0.01 | 7 | 100% |
| LDLR gain of 1 exon, germline | 1 | 100 | 27 (11-27) | 0% | 11% | +0.02 | 11 | 100% |
| LDLR gain of 1 exon, somatic | 1 | 100 | 27 (15-27) | 0% | 7% | +0.01 | 7 | 100% |
| EGFR amplification with EGFRvIII | 28 | 100 | 21 (15-64) | 0% | 100% | +1.24 | 100 | 5% |
| Chromosome 7 gain | 66 | 100 | 64 (35-64) | 0% | 51% | +0.20 | 51 | 0% |
| 3p loss (CTNNB1) | 14 | 100 | 34 (9-34) | 5% | 28% | -0.13 | 28 | 75% |
| ERBB2 amplification, subclonal | 27 | 100 | 32 (16-59) | 0% | 79% | +0.51 | 79 | 47% |
| PTEN heterozygous deletion | 9 | 100 | 26 (9-26) | 4% | 19% | -0.10 | 19 | 79% |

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
| chr1 | 4 | 0.355 | 93% |
| chr2 | 37 | 0.109 | 63% |
| chr3 | 34 | 0.107 | 57% |
| chr4 | 60 | 0.159 | 21% |
| chr7 | 66 | 0.140 | 16% |
| chr8 | 20 | 0.123 | 96% |
| chr9 | 14 | 0.157 | 100% |
| chr10 | 26 | 0.122 | 90% |
| chr11 | 5 | 0.328 | 99% |
| chr12 | 22 | 0.087 | 92% |
| chr13 | 53 | 0.103 | 36% |
| chr17 | 59 | 0.147 | 18% |
| chr18 | 11 | 0.212 | 100% |
| chr19 | 27 | 0.101 | 86% |
| all | 438 | 2.252 | 74% |

Gains: 3181; losses: 2223; over 2400 samples.
