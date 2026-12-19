# ifCNV 2

Copy-number variant (CNV) detection in targeted sequencing (amplicon or capture
panels). Each run provides its own reference: an Isolation Forest selects the
samples whose coverage looks normal, and the other samples are compared with them.

> **Development version (2.0.0.dev0), not for clinical use.** The published,
> validated method is ifCNV 0.2 ([SimCab-CHU/ifCNV](https://github.com/SimCab-CHU/ifCNV)),
> described in Cabello-Aguilar *et al.* 2022 (see [Citation](#citation)).

## Status

| Stage | State |
|---|---|
| Target table (BED) and fragment counts (BAM/CRAM) | done |
| Quality control and normalisation | done |
| Intra-run panel of normals (multivariate Isolation Forest) | done |
| Noise model | done |
| Segmentation over consecutive targets | done |
| Calls, annotation, germline and somatic profiles | done |
| HTML report | planned |

The design choices, and the references behind them, are in
[docs/design.md](docs/design.md).

## Installation

Python 3.11 or later, on Linux or macOS (pysam publishes no Windows build).

```bash
git clone https://github.com/SimCab-CHU/ifCNV2.git
cd ifCNV2
python -m pip install .
```

## Usage

Count fragments per target in indexed BAM or CRAM files:

```bash
ifcnv count -i bams/ -b panel.bed -o run42/
```

This writes `run42/counts.tsv` (one row per target, one column per sample),
`run42/count_stats.tsv` (read statistics per sample) and
`run42/provenance_count.json`. Run `ifcnv count -h` for the options (mapping
quality, duplicates, CRAM reference, parallel processes).

Call the CNVs of the run from its count matrix:

```bash
ifcnv call -c run42/counts.tsv -o run42/ --profile germline --fasta genome.fa --exclude-samples '^NTC'
```

The calls are in `calls.tsv` (one row per call: genes and exons, log2 ratio
against the sample's baseline with its standard error, adjusted p-value, copy
number or class, flags) and in `vcf/`, one VCF 4.4 file per sample, whose
filters are the flags that put a call in doubt. `--alpha` (0.05) is the
probability that a sample without CNV gets a call: in simulations, it holds
for the samples of the panel of normals, while those outside it get 4 to 9
times as many false calls (`docs/design.md`, section 10). `--profile somatic` gives
classes from log2 thresholds, after a correction for the purity of each sample
if one is given (`--purity`, a TSV file with the columns `sample` and
`purity`). Write `--thresholds=-1.1,-0.25,0.2,0.7` with `=`, as the value
starts with a minus sign. `genes.tsv` gives the level of every gene of every
sample, and `samples.tsv` the baseline, tests and flags of each sample.

The command also writes `qc_targets.tsv` and `qc_samples.tsv` (status of each target and
sample, and why it was left out), `log2_depth.tsv` (normalised log2 depths),
`pon.tsv` (features and anomaly score of each sample, whether it is in the
panel of normals, its noise factor and its number of breakpoints), `log2_ratio.tsv` (log2 depths relative
to the panel of normals), `noise_targets.tsv` (noise of each target),
`z_score.tsv` (log2 ratios divided by their standard deviation),
`correlation.tsv` (correlation between neighbouring targets: of their z-scores, and of the noise within genes),
`offsets.tsv` (standard deviation of the offset of each gene, by which a whole
gene moves from sample to sample without a CNV), `segments.tsv` (runs of
consecutive targets that share one log2 ratio, with its standard error, gene
offsets included, t-statistic and test against the sample's baseline) and
`provenance_call.json`. A count matrix written by ifCNV 0.2 (option `-rm`) has
no coordinates: give the BED file it was made from with `-b`.

## Development

```bash
python -m pip install -e ".[dev]"
python -m pytest
ruff check .
ruff format .
```

## Citation

Cabello-Aguilar S, Vendrell JA, Van Goethem C, Brousse M, Gozé C, Frantz L,
Solassol J. ifCNV: A novel isolation-forest-based package to detect copy-number
variations from various targeted NGS datasets. *Mol Ther Nucleic Acids*.
2022;30:174-183. [doi:10.1016/j.omtn.2022.09.009](https://doi.org/10.1016/j.omtn.2022.09.009)

## License

GNU General Public License, version 3 or (at your option) any later version.
See [LICENSE](LICENSE).
