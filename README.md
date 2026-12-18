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
| Calls, annotation, germline and somatic profiles | planned |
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

Analyse the count matrix (this version stops after the segmentation):

```bash
ifcnv call -c run42/counts.tsv -o run42/ --fasta genome.fa --exclude-samples '^NTC'
```

This writes `qc_targets.tsv` and `qc_samples.tsv` (status of each target and
sample, and why it was left out), `log2_depth.tsv` (normalised log2 depths),
`pon.tsv` (features and anomaly score of each sample, whether it is in the
panel of normals, its noise factor and its number of breakpoints), `log2_ratio.tsv` (log2 depths relative
to the panel of normals), `noise_targets.tsv` (noise of each target),
`z_score.tsv` (log2 ratios divided by their standard deviation),
`correlation.tsv` (correlation between neighbouring targets: of their z-scores, and of the noise within genes),
`offsets.tsv` (standard deviation of the offset of each gene, by which a whole
gene moves from sample to sample without a CNV), `segments.tsv` (runs of
consecutive targets that share one log2 ratio, with its standard error, gene
offsets included, and t-statistic) and `provenance_call.json`. A count matrix written by ifCNV 0.2 (option `-rm`) has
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
