# ifCNV 2

Copy-number variant (CNV) detection in targeted sequencing (amplicon or capture
panels). Each run provides its own reference: an Isolation Forest selects the
samples whose coverage looks normal, and the other samples are compared with them.

> **Development version (2.0.0.dev0), not for clinical use.** The published,
> validated method is ifCNV 0.2 ([SimCab-CHU/ifCNV](https://github.com/SimCab-CHU/ifCNV)),
> described in Cabello-Aguilar *et al.* 2022 (see [Citation](#citation)).
> Version 2 has been evaluated on simulations only (see [Limits](#limits)).

## Status

| Stage | State |
|---|---|
| Target table (BED) and fragment counts (BAM/CRAM) | done |
| Quality control and normalisation | done |
| Intra-run panel of normals (multivariate Isolation Forest) | done |
| Noise model | done |
| Segmentation over consecutive targets | done |
| Calls, annotation, germline and somatic profiles | done |
| HTML report | done |
| Validation on samples with known CNVs | planned |

## How it works

`ifcnv count` counts the fragments of each sample in each target. `ifcnv call`
then works on the count matrix of one run:

1. **Quality control.** Targets and samples whose median count is below 20 are
   left out, as are the samples and targets named by `--exclude-samples` and
   `--exclude-targets`.
2. **Normalisation.** Counts become log2 depths, each sample scaled by a size
   factor (the median of ratios, computed on autosomal targets). With
   `--fasta`, the GC trend of each sample, relative to the other samples of
   the run, is removed.
3. **Panel of normals.** An Isolation Forest scores each sample on features of
   its profile (noise, segments, correlation between neighbouring targets).
   The samples that score above `--pon-threshold` (0.5) are left out; the
   others are the reference of the run.
4. **Noise model.** The variance of each target among the panel of normals,
   moderated by empirical Bayes, times a noise factor per sample. A sample of
   the panel of normals is tested against the variance of the other members,
   so that its own CNVs cannot hide in it.
5. **Segmentation.** Each gene is a unit: the targets that share a gene name
   in the BED file, or, for targets without one, runs of targets less than
   100 kb apart. Within a gene, the segmentation cuts out pieces of
   consecutive targets that share one log2 ratio, where the data call for
   it. The model allows for noise correlated between neighbouring targets,
   and for gene offsets: a gene can move as a whole from sample to sample
   without a CNV. The penalty of a breakpoint is set by simulation.
6. **Calls.** Each unit (a gene, or a piece of a gene), each target alone
   and, with `--genome`, each chromosome arm that the panel covers, is
   tested against the baseline of its sample (the level of its units without
   a change). `--alpha` is split in three equal parts (four with arms):
   breakpoints within genes, levels of units, single targets (and arms). A
   significant change gets an integer copy number (germline profile) or a
   class (somatic profile), and flags. Adjacent calls in the same state on a
   chromosome are merged.
7. **Limits of detection** (germline profile). For each exon of each sample,
   the probability that a deletion or a duplication of one copy of that exon
   would have been called, the copy number called with a probability of 95 %,
   and a likelihood ratio of the observed level: what a negative result rules
   out, exon by exon.

The results are written as tables, one VCF file per sample and an HTML
report (see [Outputs](#outputs)). The choices, and the references behind
them, are in [docs/design.md](docs/design.md). A draft of the methods for the
paper, with every formula, default and detection limit, is in
[docs/methods.md](docs/methods.md).

## Installation

Python 3.11 or later, on Linux or macOS (pysam publishes no Windows build).

```bash
git clone https://github.com/SimCab-CHU/ifCNV2.git
cd ifCNV2
python -m venv .venv
source .venv/bin/activate
python -m pip install .
ifcnv --version
```

## Input files

- **Targets (BED).** Tab-separated, 0-based with the end excluded. Only the
  first four columns are read: chromosome, start, end and name. `track`,
  `browser` and `#` lines are skipped. Target names are split on `_`
  (`--region-sep`): field `--region-field` (default 0) gives the gene, and
  field `--exon-field`, if given, the exon reported in the calls. For names
  such as `4q12_PDGFRA_E2_STA101420`, use `--region-field 1 --exon-field 2`.
- **Alignments.** Indexed BAM or CRAM files; CRAM files need `--reference`.
  Each sample is named after its file (`S01.bam` gives `S01`) or, with
  `--sample-names rg`, after the SM field of its read groups.
- **Count matrix.** `ifcnv call` reads the `counts.tsv` that `ifcnv count`
  writes: chromosome, start, end and name of each target, then one column per
  sample. It also reads a matrix written by ifCNV 0.2 (option `-rm`), which has
  no coordinates: give the BED file it was made from with `-b`.
- **Optional.** The reference genome (`--fasta`), for the GC correction; the
  purity of each sample (`--purity`, somatic profile), a TSV file with the
  columns `sample` and `purity`; features whose names are reported with each
  call (`--annotation`), a BED file.
- **Run size.** At least 3 samples must pass quality control. The simulations
  of `docs/design.md` use runs of 12, 24 and 48 samples, and sensitivity grows
  with the size of the run (see [Limits](#limits)).

## Usage

Count fragments per target:

```bash
ifcnv count -i bams/ -b panel.bed -o run42/
```

- `-i` takes files, or directories (not searched recursively).
- Alignments with a mapping quality below 20 (`--min-mapq`) are left out, as
  are reads flagged as duplicates. Every read of an amplicon starts at a
  primer, so duplicate marking flags most of an amplicon library: use
  `--include-duplicates` for amplicon panels (`docs/design.md`, section 5).
- With tiled amplicons, `--assign best` counts a fragment only in the target
  it overlaps most.
- `-p` counts several files in parallel.

The command writes `counts.tsv`, `count_stats.tsv` (read statistics per
sample) and `provenance_count.json`.

Call the CNVs of the run:

```bash
ifcnv call -c run42/counts.tsv -o run42/ --profile germline --fasta genome.fa --exclude-samples '^NTC'
```

- `--profile germline` gives each call an integer copy number.
  `--profile somatic` gives it a class from log2 thresholds (`--thresholds`,
  CNVkit's defaults), after a correction for the purity of the sample if one
  is given. Write `--thresholds=-1.1,-0.25,0.2,0.7` with `=`, as the value
  starts with a minus sign.
- `--alpha` (0.05) is the probability that a sample without CNV gets a call.
  In simulations, samples get about twice as many false calls, inside the
  panel of normals and outside it alike (`docs/design.md`, section 10).
- `--genome hg19` or `--genome hg38` also tests the level of each chromosome
  arm that the panel covers: its targets span more than half of the arm
  and come from two genes or more. The panels of a few dozen genes cover
  none; a panel with a backbone of probes along the chromosomes does.
- `--no-report` skips the HTML report, `--no-vcf` the VCF files, and
  `--no-lod` the limits of detection. `--lod-level` (0.95) sets the
  probability of detection that defines a limit of detection and a negative
  exon.
- `ifcnv call -h` lists the other options.

## Outputs

`ifcnv call` writes, in the output directory:

| File | Content |
|---|---|
| `report.html` | The run in one page, to read in a browser: the calls with their filters, the profile of each sample, its exons that are not negative, the targets of a call in every sample of the run, quality control and provenance (see below) |
| `calls.tsv` | One row per call: sample, coordinates, first and last target, genes and exons, arm, source of the call (`gene`, `segment` for a piece of a gene, `arm` or `target`), log2 ratio against the baseline of the sample with its standard error, t-statistic and degrees of freedom, adjusted p-value, copy number with its 95 % interval (germline) or class (somatic), flags |
| `vcf/<sample>.vcf` | The calls of each sample in VCF 4.4 (`<DEL>`, `<DUP>`); the flags that put a call in doubt are its filters |
| `genes.tsv` | Level of every gene in every sample |
| `lod.tsv` | Germline profile: one row per sample and exon, with the probability that a one-copy deletion or duplication of the exon would be called (`power_del`, `power_dup`), the limits of detection in copies, the log2 ratio of the exon against the baseline, the likelihood ratios (log10, positive values favour the normal copy number) and a status: `call`, `suggestive`, `low_power`, `ambiguous` or `negative` (`docs/design.md`, section 12) |
| `samples.tsv` | Baseline, tests and flags of each sample, and its numbers of exons evaluated, negative for a deletion, negative for a duplication and suggestive of a change |
| `segments.tsv` | Units of each sample (genes, and the pieces of genes cut by the segmentation): log2 ratio, standard error (gene offsets included), t-statistic and test against the baseline |
| `arms.tsv` | With `--genome`: the test of every arm the panel covers, in every sample |
| `pon.tsv` | Features and anomaly score of each sample, whether it is in the panel of normals, its noise factor and its number of breakpoints |
| `qc_targets.tsv`, `qc_samples.tsv` | Status of each target and sample, and why it was left out |
| `log2_depth.tsv`, `log2_ratio.tsv`, `z_score.tsv` | Normalised log2 depths, log2 ratios to the panel of normals, and these ratios divided by their standard deviation (for a member of the panel of normals, the standard deviation of the other members) |
| `noise_targets.tsv`, `correlation.tsv`, `offsets.tsv` | Noise of each target, correlation between neighbouring targets (both over all the members of the panel of normals), and standard deviation of the offset of each gene |
| `provenance_call.json` | Version, command line, settings, input files (with the SHA-256 of the count matrix), dependencies and summary results |

`report.html` holds its data and its code: it needs no network and no other
file, so it can be attached or archived with the run. It weighs 0.5 MB for
the example run of ifCNV 0.2 (22 samples, 387 targets) and 12 MB for 48
samples and 20,000 targets, and opens in under a second in Chromium, the only
browser it has been tested in. Past 100,000 rows (samples × exons), the
table of limits of detection stays in `lod.tsv`, and the report gives the
number of exons of each sample in each status. The values it shows come from the files
below, which keep full precision (`docs/design.md`, section 11).

Flags of the calls:

| Flag | VCF filter | Meaning |
|---|---|---|
| `noisy` | yes | The noise factor of the sample is above `--max-noise-factor` (2) |
| `hypervariable` | yes | Most targets of the call are hypervariable |
| `recurrent` | yes | Calls of the same type overlap this one in at least `--recurrent-samples` (3) samples, its own included |
| `baseline` | yes | The baseline of the sample covers less than half of its autosomal targets |
| `unstable` | yes | The baseline of the sample did not converge |
| `uncentred` | yes | No baseline: the level is tested against the centre of the normalisation |
| `intermediate` | no | Germline profile: the copy number is more than 0.25 from the nearest integer, with a confidence interval that excludes that integer (mosaicism, or a wrong baseline) |
| `single_target` | no | The call covers one target |
| `pon_member` | no | The sample is in the panel of normals |

## Limits

In the simulations of `docs/design.md` (sections 10 and 12), at
`--alpha 0.05`, in runs of 12 to 48 samples:

- A loss of one copy is found in 92 to 98 % of cases, from one target to a
  whole gene.
- A gain of one copy is harder to find: 35 to 81 %.
- A sample without CNV gets a call in 9 to 11 % of cases, about twice
  `--alpha`. About half of these calls come from single targets: the noise
  model gives the variance of a target more degrees of freedom than it has
  when gene offsets are large.
- Gene offsets as large as the change hide it.
- Of the exons whose deletion or duplication would be called with a
  probability of 95 % or more (`lod.tsv`), 98 % were found, and no exon
  with a missed CNV was `negative`. Between 50 and 99 %, the probability is
  optimistic, by up to 0.12: 0.92 predicted for 0.80 found between 0.9 and
  0.95 (40 exons). By chance, 0.5 to 1 % of the exons are `suggestive` of each change
  in the runs we looked at (at most 1.6 % in theory).

In a simulated tumour panel (`docs/design.md`, section 13, and the full
report `docs/tumour_panel_report.md`: runs of 24 tumour samples, 30 genes
with one target per coding exon, purities from 0.20 to 0.70), with
`--profile somatic`:

- EGFR amplified to 10 copies is found in 84 % of the runs (82 of the 87
  outside the noisy samples), MET at 6 copies in 76 %, and CDKN2A deleted on
  both copies in 37 % (75 % above a purity of 0.54). Changes of one copy in
  the tumour cells are found in 0 to 9 % of the runs.
- Genes are tested one by one: a change of several genes is found only
  where each gene's change is significant. The gain of chromosome 7 (its
  three genes in the panel) is found in 1 % of the runs.
- `recurrent` filters a change found in three samples of the run or more.
  Three samples of each simulated run gain EGFR, and the filter removes 6 %
  of the EGFR amplifications outside the noisy samples at the calibrated
  noise and 34 % at half noise, where the gain of chromosome 7 is called
  more often. In a series of tumours of one type, it would
  also filter its frequent changes.
- The purity (`--purity`) does not change the tests, only the copy number
  and the class of a call. As calls classed neutral are dropped, it can
  still add calls of small changes in samples of low purity.
- Every change is corrected for purity as if it were somatic: a germline
  deletion of one copy is reported as a deep deletion (at any purity below
  0.94), a germline gain as an amplification (below 0.80).
- With a purity, most false calls are classed `deep_deletion` or
  `amplification`: the correction divides chance deviations by the purity.
- CNVkit, run on the same counts at its defaults, finds more of each
  somatic change at this noise and fewer of the germline deletions of two
  BRCA2 exons (2 to 19 % of the runs against 41 %), with 2.3 to 4.7 false
  calls per sample against 0.05 for ifCNV 2.

In a simulated germline panel (`docs/design.md`, section 14, and the full
report `docs/germline_panel_report.md`: runs of 24 samples, 31 ALS genes with
one target per coding exon, 14 kinds of change chosen to be hard to call),
with `--profile germline`:

- A loss of one copy of 10 exons is found in 92 % of the runs, of a whole
  gene of 5 exons in 58 %, of one or two exons within a gene in 36 to 60 %:
  such a change is found when the segmentation gives it a unit of its own.
  A gain of one copy is found in 4 to 8 % of the runs, 50 to 82 % at half
  the noise.
- A gene of one to three targets is tested with few degrees of freedom: the
  loss of the one exon of ANG is found in 8 % of the runs.
- A change carried by several samples of the run is flagged `recurrent`,
  and, when its carriers are in the PoN, raises the noise it is tested
  against.
- With one target on X, the X of women and men are compared: a loss on the
  X of a woman is not found.
- CNVkit, run on the same counts with the thresholds of its documentation
  for germline samples, finds more of the changes of the genes that are
  alone on their chromosome in this panel and fewer of the deletions of one
  or two exons within a gene (0 to 28 % of the runs against 14 to 60 %),
  with 1.7 false calls per sample against 0.06 for ifCNV 2.

These panels are simulated: the method has not yet been validated on samples
with known CNVs.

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
