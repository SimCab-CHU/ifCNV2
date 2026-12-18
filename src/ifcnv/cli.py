"""Command-line interface: ``ifcnv COMMAND [options]``."""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Callable, Sequence
from pathlib import Path

from ifcnv import __version__
from ifcnv.config import CountConfig
from ifcnv.errors import InputError
from ifcnv.provenance import build_record, describe_file, write_record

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
