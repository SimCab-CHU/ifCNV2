"""Command-line interface: ``ifcnv COMMAND [options]``."""

from __future__ import annotations

import argparse
import logging
import math
import sys
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING

from ifcnv import __version__
from ifcnv.config import (
    ALPHA_PARTS,
    MIN_EXCEEDANCES,
    CallConfig,
    CountConfig,
    NoiseConfig,
    NormalizeConfig,
    PonConfig,
    QCConfig,
    SegmentConfig,
    TargetConfig,
)
from ifcnv.errors import InputError
from ifcnv.provenance import build_record, describe_file, write_record

if TYPE_CHECKING:
    import pandas as pd

log = logging.getLogger("ifcnv")

Handler = Callable[[argparse.Namespace], int]


def build_parser() -> argparse.ArgumentParser:
    """Build the top-level parser and register one subparser per command."""
    parser = argparse.ArgumentParser(
        prog="ifcnv",
        description=(
            "Copy-number variant detection in targeted sequencing, with an intra-run "
            "panel of normals selected by Isolation Forest."
        ),
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(
        title="commands", dest="command", metavar="COMMAND", required=True
    )
    _add_count_command(commands)
    _add_call_command(commands)
    return parser


def add_logging_options(parser: argparse.ArgumentParser) -> None:
    """Add ``-v``/``-q`` to a command's parser."""
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "-v",
        "--verbose",
        dest="verbosity",
        action="store_const",
        const=logging.DEBUG,
        default=logging.INFO,
        help="also print debugging messages",
    )
    group.add_argument(
        "-q",
        "--quiet",
        dest="verbosity",
        action="store_const",
        const=logging.WARNING,
        help="print warnings and errors only",
    )


def _non_negative_int(text: str) -> int:
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError(f"must be >= 0, got {value}")
    return value


def _positive_int(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be >= 1, got {value}")
    return value


def _thresholds(text: str) -> tuple[float, ...]:
    message = f"expected 4 numbers separated by commas, got {text!r}"
    try:
        values = tuple(float(value) for value in text.split(","))
    except ValueError:
        raise argparse.ArgumentTypeError(message) from None
    if len(values) != 4:
        raise argparse.ArgumentTypeError(message)
    return values


def _genome(text: str) -> str:
    from ifcnv.arms import genome_build

    try:
        return genome_build(text)
    except InputError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None


def _file_name(sample: str) -> str:
    """A file name for a sample: characters other than letters, digits, '.',
    '-' and '_' become '_'."""
    return "".join(c if c.isascii() and (c.isalnum() or c in "._-") else "_" for c in sample)


def _output_directory(path: Path) -> Path:
    try:
        path.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise InputError(f"cannot create the output directory {path}: {exc.strerror}") from None
    return path


# --- ifcnv count -------------------------------------------------------------


def _add_count_command(commands: argparse._SubParsersAction) -> None:
    defaults = CountConfig()
    parser = commands.add_parser(
        "count",
        help="count fragments per target in BAM/CRAM files",
        description=(
            "Count, in each BAM or CRAM file, the fragments that overlap each target. "
            "Writes counts.tsv, count_stats.tsv and provenance_count.json."
        ),
    )
    parser.add_argument(
        "-i",
        "--input",
        nargs="+",
        required=True,
        type=Path,
        metavar="PATH",
        help="indexed BAM/CRAM files, or directories holding them (not searched recursively)",
    )
    parser.add_argument("-b", "--bed", required=True, type=Path, help="targets (BED file)")
    parser.add_argument(
        "-o", "--output", required=True, type=Path, metavar="DIR", help="output directory"
    )
    parser.add_argument(
        "--reference", type=Path, metavar="FASTA", help="reference genome, needed for CRAM files"
    )
    parser.add_argument(
        "--min-mapq",
        type=_non_negative_int,
        default=defaults.min_mapq,
        metavar="Q",
        help="ignore alignments with a lower mapping quality (default: %(default)s)",
    )
    parser.add_argument(
        "--include-duplicates",
        action="store_true",
        help="also count reads flagged as duplicates (amplicon libraries)",
    )
    parser.add_argument(
        "--assign",
        choices=("overlap", "best"),
        default=defaults.assign,
        help=(
            "count a fragment in every target it overlaps, or only in the target it "
            "overlaps most (default: %(default)s)"
        ),
    )
    parser.add_argument(
        "--sample-names",
        choices=("file", "rg"),
        default=defaults.sample_names,
        help=(
            "name samples after their file, or after the SM field of their read groups "
            "(default: %(default)s)"
        ),
    )
    parser.add_argument(
        "-p",
        "--processes",
        type=_positive_int,
        default=1,
        metavar="N",
        help="number of files counted in parallel (default: %(default)s)",
    )
    add_logging_options(parser)
    parser.set_defaults(handler=run_count)


def run_count(args: argparse.Namespace) -> int:
    """``ifcnv count``: BAM/CRAM files to a count matrix."""
    from ifcnv.bamcount import count_alignments, find_alignment_files
    from ifcnv.counts import write_counts
    from ifcnv.targets import read_bed

    config = CountConfig(
        min_mapq=args.min_mapq,
        include_duplicates=args.include_duplicates,
        assign=args.assign,
        sample_names=args.sample_names,
    )
    targets = read_bed(args.bed)
    files = find_alignment_files(args.input)
    run, statistics = count_alignments(
        files, targets, config, reference=args.reference, processes=args.processes
    )
    output = _output_directory(args.output)
    write_counts(run, output / "counts.tsv")
    statistics.to_csv(output / "count_stats.tsv", sep="\t", float_format="%.4f")
    inputs = {
        "bed": describe_file(args.bed, checksum=True),
        "alignments": [describe_file(path) for path in files],
        "reference": None if args.reference is None else describe_file(args.reference),
    }
    record = build_record("count", args.argv, parameters={"count": config}, inputs=inputs)
    write_record(record, output / "provenance_count.json")
    log.info("Wrote %s", output / "counts.tsv")
    return 0


# --- ifcnv call ---------------------------------------------------------------


def _add_call_command(commands: argparse._SubParsersAction) -> None:
    target_defaults = TargetConfig()
    qc_defaults = QCConfig()
    call_defaults = CallConfig()
    parser = commands.add_parser(
        "call",
        help="call the copy-number variants of a run from its count matrix",
        description=(
            "Call the copy-number variants of one run from its count matrix. Writes "
            "calls.tsv, one VCF file per sample (vcf/), an HTML report (report.html), "
            "the limits of detection of each exon (lod.tsv, germline profile), "
            "genes.tsv, samples.tsv, segments.tsv, arms.tsv (with --genome), and the "
            "intermediate tables "
            "qc_targets.tsv, qc_samples.tsv, log2_depth.tsv, pon.tsv, log2_ratio.tsv, "
            "noise_targets.tsv, z_score.tsv, correlation.tsv and offsets.tsv, with "
            "provenance_call.json."
        ),
    )
    parser.add_argument(
        "-c",
        "--counts",
        required=True,
        type=Path,
        metavar="TSV",
        help="count matrix written by 'ifcnv count', or by ifCNV 0.2 (option -rm)",
    )
    parser.add_argument(
        "-b",
        "--bed",
        type=Path,
        help="targets (BED file); required for ifCNV 0.2 matrices, which have no coordinates",
    )
    parser.add_argument(
        "-o", "--output", required=True, type=Path, metavar="DIR", help="output directory"
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        help="reference genome, to compute the GC content of targets (enables GC correction)",
    )

    regions = parser.add_argument_group("regions")
    regions.add_argument(
        "--region-sep",
        default=target_defaults.region_sep,
        metavar="TEXT",
        help="separator of the fields of target names (default: %(default)r)",
    )
    regions.add_argument(
        "--region-field",
        type=int,
        default=target_defaults.region_field,
        metavar="N",
        help="field of the target name that gives its region, from 0 (default: %(default)s)",
    )
    regions.add_argument(
        "--exon-field",
        type=_non_negative_int,
        metavar="N",
        help="field of the target name that gives its exon, from 0, reported in the calls",
    )

    quality = parser.add_argument_group("quality control")
    quality.add_argument(
        "--min-target-median",
        type=float,
        default=qc_defaults.min_target_median,
        metavar="N",
        help="leave out targets with a lower median count (default: %(default)g)",
    )
    quality.add_argument(
        "--min-sample-median",
        type=float,
        default=qc_defaults.min_sample_median,
        metavar="N",
        help="leave out samples with a lower median count (default: %(default)g)",
    )
    quality.add_argument(
        "--exclude-samples",
        metavar="REGEX",
        help="leave out samples whose name contains a match (e.g. '^NTC|^H2O')",
    )
    quality.add_argument(
        "--exclude-targets",
        metavar="REGEX",
        help="leave out targets whose name contains a match (e.g. '^MSI')",
    )

    normalisation = parser.add_argument_group("normalisation")
    normalisation.add_argument(
        "--gc-correction",
        action=argparse.BooleanOptionalAction,
        default=NormalizeConfig().gc_correction,
        help="remove the GC trend of each sample; needs --fasta (default: on)",
    )

    pon_defaults = PonConfig()
    pon = parser.add_argument_group("panel of normals")
    pon.add_argument(
        "--pon-threshold",
        type=float,
        default=pon_defaults.threshold,
        metavar="SCORE",
        help=(
            "leave out of the panel of normals the samples whose Isolation Forest anomaly "
            "score is higher (default: %(default)s)"
        ),
    )
    pon.add_argument(
        "--seed",
        type=int,
        default=pon_defaults.seed,
        help="seed of the Isolation Forest and of the simulations (default: %(default)s)",
    )

    segment_defaults = SegmentConfig()
    calls = parser.add_argument_group("calls")
    calls.add_argument(
        "--profile",
        required=True,
        choices=["germline", "somatic"],
        help=(
            "germline: integer copy numbers; somatic: classes from log2 thresholds, "
            "after an optional purity correction"
        ),
    )
    calls.add_argument(
        "--alpha",
        type=float,
        default=call_defaults.alpha,
        metavar="P",
        help=(
            "probability that a sample without CNV gets a call, split in equal parts between "
            "breakpoints within genes, levels of genes and pieces of genes, single targets "
            "and, with --genome, levels of the chromosome arms the targets cover "
            "(default: %(default)s)"
        ),
    )
    calls.add_argument(
        "--genome",
        type=_genome,
        metavar="BUILD",
        help=(
            "genome build of the targets (hg19, hg38, GRCh37 or GRCh38), which places the "
            "centromeres: the level of each chromosome arm whose targets span more than half "
            "its length, in two genes or more, is tested (default: no test of arms)"
        ),
    )
    calls.add_argument(
        "--purity",
        type=Path,
        metavar="TSV",
        help="somatic profile: purity of samples (columns 'sample' and 'purity', in (0, 1])",
    )
    calls.add_argument(
        "--thresholds",
        type=_thresholds,
        default=call_defaults.thresholds,
        metavar="T0,T1,T2,T3",
        help=(
            "somatic profile: upper log2 ratios of a deep deletion, a loss, a neutral level "
            "and a gain; join the option and its value with '=', as the value starts with '-' "
            f"(default: --thresholds={','.join(map(str, call_defaults.thresholds))})"
        ),
    )
    calls.add_argument(
        "--max-noise-factor",
        type=float,
        default=call_defaults.max_noise_factor,
        metavar="K",
        help="flag the calls of samples with a higher noise factor (default: %(default)s)",
    )
    calls.add_argument(
        "--recurrent-samples",
        type=_positive_int,
        default=call_defaults.recurrent_samples,
        metavar="N",
        help=(
            "flag the calls matched by calls of the same type in this many samples, "
            "their own included (default: %(default)s)"
        ),
    )
    calls.add_argument(
        "--annotation",
        type=Path,
        metavar="BED",
        help="features (chrom, start, end, name) whose names are reported for each call",
    )
    calls.add_argument(
        "--vcf",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="write one VCF 4.4 file per sample, in vcf/ (default: on)",
    )
    calls.add_argument(
        "--report",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="write report.html, a self-contained HTML report of the run (default: on)",
    )
    calls.add_argument(
        "--lod",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "germline profile: write lod.tsv, the probability of calling a deletion or a "
            "duplication of one copy of each exon in each sample, its limit of detection "
            "and the likelihood ratio of its level (default: on)"
        ),
    )
    calls.add_argument(
        "--lod-level",
        type=float,
        default=call_defaults.lod_level,
        metavar="P",
        help=(
            "probability of a call at which the limits of detection are given "
            "(default: %(default)s)"
        ),
    )

    segmentation = parser.add_argument_group("segmentation")
    segmentation.add_argument(
        "--simulations",
        type=_positive_int,
        default=None,
        metavar="N",
        help=(
            f"profiles simulated to set the breakpoint penalty: by default "
            f"{segment_defaults.simulations}, or {MIN_EXCEEDANCES * ALPHA_PARTS} / alpha "
            f"({MIN_EXCEEDANCES * (ALPHA_PARTS + 1)} / alpha with arms) if more; the time "
            "grows with the square of the number of targets per gene"
        ),
    )
    add_logging_options(parser)
    parser.set_defaults(handler=run_call)


def run_call(args: argparse.Namespace) -> int:
    """``ifcnv call``: count matrix to copy-number calls."""
    import pandas as pd

    from ifcnv.call import alpha_parts, call_run, read_annotation, read_purity, run_arms
    from ifcnv.counts import read_counts, write_matrix
    from ifcnv.noise import fit_noise
    from ifcnv.normalize import normalize
    from ifcnv.pon import select_pon
    from ifcnv.qc import run_qc
    from ifcnv.segment import segment_run, target_blocks
    from ifcnv.targets import annotate_gc, read_bed

    target_config = TargetConfig(
        region_sep=args.region_sep, region_field=args.region_field, exon_field=args.exon_field
    )
    qc_config = QCConfig(
        min_target_median=args.min_target_median,
        min_sample_median=args.min_sample_median,
        exclude_samples=args.exclude_samples,
        exclude_targets=args.exclude_targets,
    )
    normalize_config = NormalizeConfig(gc_correction=args.gc_correction)
    pon_config = PonConfig(seed=args.seed, threshold=args.pon_threshold)
    noise_config = NoiseConfig()
    call_config = CallConfig(
        profile=args.profile,
        alpha=args.alpha,
        thresholds=args.thresholds,
        max_noise_factor=args.max_noise_factor,
        recurrent_samples=args.recurrent_samples,
        lod_level=args.lod_level,
        genome=args.genome,
    )
    # The parts of alpha depend on the arms the targets cover, known after the
    # quality control: check the number of simulations for the most parts now.
    most_parts = ALPHA_PARTS + int(args.genome is not None)
    call_config.segment_config(args.simulations, args.seed, most_parts)
    if args.purity is not None and args.profile != "somatic":
        raise InputError("--purity applies to the somatic profile only")
    purity = None if args.purity is None else read_purity(args.purity)
    annotation = None if args.annotation is None else read_annotation(args.annotation)

    bed = None if args.bed is None else read_bed(args.bed, target_config)
    run = read_counts(args.counts, targets=bed, config=target_config)
    log.info(
        "Read %d targets and %d samples from %s", len(run.targets), len(run.samples), args.counts
    )
    if args.fasta is not None:
        run = run.with_targets(annotate_gc(run.targets, args.fasta))
    qc = run_qc(run, qc_config)
    kept = run.subset(qc.kept_targets, qc.kept_samples)
    arms = run_arms(
        kept.targets, call_config, target_blocks(kept.targets, SegmentConfig().block_gap)
    )
    segment_config = call_config.segment_config(args.simulations, args.seed, alpha_parts(arms))
    normalized = normalize(kept, normalize_config)
    pon = select_pon(normalized.log2_depth, kept.targets, pon_config)
    noise = fit_noise(pon.log2_ratio, normalized.log2_depth, kept.targets, pon, noise_config)
    segmentation = segment_run(pon.log2_ratio, noise, kept.targets, pon, segment_config)
    result = call_run(
        pon.log2_ratio,
        kept.targets,
        pon,
        noise,
        segmentation,
        call_config,
        target_config=target_config,
        purity=None if purity is None else purity.to_dict(),
        annotation=annotation,
    )
    lod = None
    sample_table = result.samples
    if args.lod and args.profile == "germline":
        from ifcnv.lod import lod_run, lod_summary

        lod = lod_run(
            pon.log2_ratio,
            kept.targets,
            pon,
            noise,
            segmentation,
            result,
            call_config,
            target_config=target_config,
        )
        sample_table = sample_table.join(lod_summary(lod, list(sample_table.index)))
    elif args.lod:
        log.info("Limits of detection: germline profile only, none written")

    output = _output_directory(args.output)
    qc_targets = qc.targets
    if "gc" in run.targets.columns:
        qc_targets = qc_targets.join(run.targets[["gc"]])
    qc_targets.to_csv(output / "qc_targets.tsv", sep="\t", index=False, float_format="%.4f")
    qc.samples.join(normalized.size_factors).to_csv(
        output / "qc_samples.tsv", sep="\t", float_format="%.4f"
    )
    write_matrix(
        kept.targets, normalized.log2_depth, output / "log2_depth.tsv", float_format="%.4f"
    )
    pon.samples.join(noise.factors).join(segmentation.samples).to_csv(
        output / "pon.tsv", sep="\t", float_format="%.4f"
    )
    write_matrix(kept.targets, pon.log2_ratio, output / "log2_ratio.tsv", float_format="%.4f")
    located = kept.targets.iloc[noise.targets["target"]][["chrom", "start", "end", "name"]]
    noise_targets = pd.concat(
        [located.reset_index(drop=True), noise.targets.drop(columns="target")], axis=1
    )
    noise_targets.to_csv(output / "noise_targets.tsv", sep="\t", index=False, float_format="%.4g")
    write_matrix(kept.targets, noise.z, output / "z_score.tsv", float_format="%.3f")
    names = kept.targets["name"].to_numpy()
    pairs = segmentation.correlation.pairs.assign(
        first=lambda table: names[table["first"]], second=lambda table: names[table["second"]]
    )
    pairs.to_csv(output / "correlation.tsv", sep="\t", index=False, float_format="%.4g")
    segmentation.offsets.to_csv(output / "offsets.tsv", sep="\t", index=False, float_format="%.4g")
    result.segments.to_csv(output / "segments.tsv", sep="\t", index=False, float_format="%.4g")
    result.calls.to_csv(output / "calls.tsv", sep="\t", index=False, float_format="%.4g")
    result.genes.to_csv(output / "genes.tsv", sep="\t", index=False, float_format="%.4g")
    if args.genome is not None:
        result.arms.to_csv(output / "arms.tsv", sep="\t", index=False, float_format="%.4g")
    sample_table.to_csv(output / "samples.tsv", sep="\t", float_format="%.4g")
    if lod is not None:
        lod.to_csv(output / "lod.tsv", sep="\t", index=False, float_format="%.4g")
    if args.vcf:
        _write_vcfs(
            result.calls,
            list(result.samples.index),
            kept.targets,
            output / "vcf",
            args.profile,
            args.fasta,
        )

    inputs = {
        "counts": describe_file(args.counts, checksum=True),
        "bed": None if args.bed is None else describe_file(args.bed, checksum=True),
        "fasta": None if args.fasta is None else describe_file(args.fasta),
        "purity": None if args.purity is None else describe_file(args.purity, checksum=True),
        "annotation": None
        if args.annotation is None
        else describe_file(args.annotation, checksum=True),
    }
    parameters = {
        "targets": target_config,
        "qc": qc_config,
        "normalize": normalize_config,
        "pon": pon_config,
        "noise": noise_config,
        "segment": segment_config,
        "call": call_config,
    }
    results = {
        "pon_members": len(pon.members),
        "pon_passes": pon.passes,
        "noise_prior_df": noise.prior_df,
        "noise_autocorrelation": round(noise.autocorrelation, 4),
        "neighbour_correlation": [
            {
                key: round(value, 4) if isinstance(value, float) else value
                for key, value in row.items()
            }
            for row in segmentation.correlation.classes.to_dict("records")
        ],
        "offset_prior_df": round(segmentation.offset_prior.df, 3),
        "offset_prior_sd": round(math.sqrt(segmentation.offset_prior.scale), 4),
        "offset_factor_outside_pon": round(segmentation.selection, 3),
        "alpha_parts": result.alpha_parts,
        "arms_covered": []
        if arms is None
        else arms.table.loc[arms.table["covered"], "arm"].tolist(),
        "breakpoint_penalty": round(segmentation.penalty, 3),
        "pon_members_with_breakpoints": int(
            (segmentation.samples["breakpoints"][pon.samples["in_pon"]] > 0).sum()
        ),
        "calls": len(result.calls),
        "arm_calls": int((result.calls["source"] == "arm").sum()) if len(result.calls) else 0,
        "samples_with_calls": int((result.samples["calls"] > 0).sum()),
        "pon_members_with_calls": int(
            ((result.samples["calls"] > 0) & result.samples["in_pon"]).sum()
        ),
    }
    if lod is not None:
        results["lod_exons"] = int(lod["first_target"].nunique())
        results["lod_negative_del"] = round(float((lod["status_del"] == "negative").mean()), 4)
        results["lod_negative_dup"] = round(float((lod["status_dup"] == "negative").mean()), 4)
    record = build_record("call", args.argv, parameters=parameters, inputs=inputs, results=results)
    write_record(record, output / "provenance_call.json")
    if args.report:
        from ifcnv.report import report_data, write_report

        data = report_data(
            targets=kept.targets,
            qc=qc,
            pon=pon,
            noise=noise,
            segmentation=segmentation,
            result=result,
            record=record,
            target_config=target_config,
            run_name=output.resolve().name,
            lod=lod,
        )
        write_report(output / "report.html", data)
    return 0


def _write_vcfs(
    calls: pd.DataFrame,
    samples: list[str],
    targets: pd.DataFrame,
    directory: Path,
    profile: str,
    fasta: Path | None,
) -> None:
    """One VCF file per sample of the run, calls or not."""
    from ifcnv.vcf import write_vcf

    names = {sample: _file_name(sample) for sample in samples}
    if len(set(names.values())) < len(names):
        raise InputError(
            "two samples get the same VCF file name once their characters other than "
            "letters, digits, '.', '-' and '_' are replaced: rename them, or use --no-vcf"
        )
    directory = _output_directory(directory)
    contigs: dict[str, int | None] = dict.fromkeys(dict.fromkeys(targets["chrom"]))
    if fasta is None:
        for sample in samples:
            write_vcf(
                calls,
                sample,
                targets,
                directory / f"{names[sample]}.vcf",
                profile=profile,
                contigs=contigs,
            )
        return
    import pysam

    with pysam.FastaFile(str(fasta)) as reference:
        for contig in contigs:
            contigs[contig] = reference.get_reference_length(contig)

        def base(chrom: str, position: int) -> str:
            letter = reference.fetch(chrom, position - 1, position).upper()
            return letter if letter in ("A", "C", "G", "T") else "N"

        for sample in samples:
            write_vcf(
                calls,
                sample,
                targets,
                directory / f"{names[sample]}.vcf",
                profile=profile,
                contigs=contigs,
                reference=f"file://{Path(fasta).resolve()}",
                reference_base=base,
            )


# --- entry point --------------------------------------------------------------


def configure_logging(level: int) -> None:
    """Send the ``ifcnv`` loggers' messages to standard error."""
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(
        logging.Formatter("%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    )
    logger = logging.getLogger("ifcnv")
    for old in list(logger.handlers):
        logger.removeHandler(old)
    logger.addHandler(handler)
    logger.setLevel(level)


def main(argv: Sequence[str] | None = None) -> int:
    """Run one command and return its exit status."""
    arguments = list(sys.argv[1:] if argv is None else argv)
    parser = build_parser()
    args = parser.parse_args(arguments)
    args.argv = arguments
    configure_logging(args.verbosity)
    handler: Handler = args.handler
    try:
        return handler(args)
    except InputError as exc:
        log.error("%s", exc)
        log.debug("Traceback", exc_info=True)
        return 1
