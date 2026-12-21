# CNVkit on the simulated germline panel

140 runs of 24 samples, the runs of the ifCNV 2 benchmark (`germline_panel_simulation.py`). CNVkit 0.9.14 as `cnvkit.py batch -m amplicon`, with a reference pooled from the run's samples and the germline thresholds of its documentation (see the docstring of `cnvkit_germline_panel.py`). Percentages are over changes.

## Changes found

PASS calls of the right direction cover at least half of the change. Every CNVkit call passes.

| Event | Targets | Changes | ifCNV 2 | ifCNV 2, any flag | ifCNV 0.2 | CNVkit | CNVkit + bintest |
|---|---|---|---|---|---|---|---|
| ALS2 deletion of 10 exons | 10 | 50 | 92 % | 92 % | 0 % | 94 % | 94 % |
| SOD1 deletion, whole gene | 5 | 50 | 58 % | 64 % | 32 % | 100 % | 100 % |
| SOD1 duplication, whole gene | 5 | 50 | 4 % | 4 % | 8 % | 84 % | 84 % |
| PFN1 duplication, whole gene | 3 | 50 | 4 % | 6 % | 8 % | 0 % | 2 % |
| ANG deletion, gene of one exon | 1 | 50 | 8 % | 8 % | 0 % | 94 % | 94 % |
| TBK1 deletion of 1 exon | 1 | 50 | 60 % | 60 % | 0 % | 0 % | 10 % |
| OPTN duplication of 1 exon | 1 | 50 | 8 % | 8 % | 0 % | 0 % | 4 % |
| SPG11 duplication of 2 exons | 2 | 50 | 6 % | 6 % | 0 % | 6 % | 10 % |
| KIF5A deletion of its last 2 exons | 2 | 50 | 58 % | 58 % | 0 % | 4 % | 28 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 50 | 36 % | 36 % | 0 % | 2 % | 2 % |
| TARDBP deletion in 50 % of cells | 5 | 50 | 2 % | 2 % | 0 % | 48 % | 48 % |
| VCP deletion of 3 exons, noisy sample | 3 | 50 | 0 % | 0 % | 0 % | 12 % | 30 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 150 | 14 % | 16 % | 0 % | 1 % | 13 % |
| UBQLN2 deletion in a woman (X) | 1 | 50 | 0 % | 0 % | 0 % | 64 % | 64 % |

## Copy number of the changes found by CNVkit

Share of the changes found whose call has the true integer copy number (1 for a deletion, 3 for a duplication; the mosaic deletion of 1.5 copies is counted right with 1), and share with the exact bounds of the change.

| Event | Found | Copy number | Exact bounds |
|---|---|---|---|
| ALS2 deletion of 10 exons | 47 | 70 % | 66 % |
| SOD1 deletion, whole gene | 50 | 74 % | 100 % |
| SOD1 duplication, whole gene | 42 | 69 % | 100 % |
| PFN1 duplication, whole gene | 0 | – | – |
| ANG deletion, gene of one exon | 47 | 62 % | 100 % |
| TBK1 deletion of 1 exon | 0 | – | – |
| OPTN duplication of 1 exon | 0 | – | – |
| SPG11 duplication of 2 exons | 3 | 67 % | 0 % |
| KIF5A deletion of its last 2 exons | 2 | 100 % | 0 % |
| CHCHD10 deletion of exon 1 (GC 0.78) | 1 | 100 % | 0 % |
| TARDBP deletion in 50 % of cells | 24 | 100 % | 100 % |
| VCP deletion of 3 exons, noisy sample | 6 | 67 % | 0 % |
| SETX deletion of 2 exons, in 3 samples | 2 | 100 % | 0 % |
| UBQLN2 deletion in a woman (X) | 32 | 6 % | 100 % |

## False calls (PASS)

Calls that cover no true change of their direction, per sample: on the autosomes (all samples, carriers of a change or not; samples that are not noisy; noisy samples), and on the X target (women, men).

| Tool | Autosomes | Samples with any | Not noisy | Noisy | X, women | X, men |
|---|---|---|---|---|---|---|
| ifCNV 2 | 0.057 | 6 % | 0.061 | 0.033 | 0.000 | 0.000 |
| ifCNV 0.2 | 0.024 | 2 % | 0.021 | 0.048 | 0.000 | 0.000 |
| CNVkit | 1.679 | 72 % | 1.098 | 5.748 | 0.254 | 0.642 |
| CNVkit + bintest | 2.961 | 75 % | 1.257 | 14.890 | 0.254 | 0.642 |

## Sex that CNVkit infers

Right for 80 % of the samples, from the X target alone (no Y target, no off-target bins). True sex in rows, inferred sex in columns:

| True sex | man | woman |
|---|---|---|
| man | 1521 | 159 |
| woman | 524 | 1156 |

## Targets CNVkit drops

`fix` drops 20 targets in every run (GC outside 0.3-0.7): CHCHD10_E1, CHCHD10_E2, CHMP2B_E4, FIG4_E5, MATR3_E14, NEFH_E1, NEK1_E15, NEK1_E36, NEK1_E7, OPTN_E11, SIGMAR1_E1, SPG11_E1, SPG11_E13, SQSTM1_E1, TBK1_E12, TBK1_E15, TBK1_E16, TBK1_E3, TUBA4A_E1, VCP_E1.

## Time

CNVkit: median 82 s per run of 24 samples.
