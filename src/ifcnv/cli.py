"""Command-line interface: ``ifcnv COMMAND [options]``."""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Callable, Sequence

from ifcnv import __version__
from ifcnv.errors import InputError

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
    parser.add_subparsers(title="commands", dest="command", metavar="COMMAND", required=True)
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
    parser = build_parser()
    args = parser.parse_args(argv)
    configure_logging(args.verbosity)
    handler: Handler = args.handler
    try:
        return handler(args)
    except InputError as exc:
        log.error("%s", exc)
        log.debug("Traceback", exc_info=True)
        return 1
