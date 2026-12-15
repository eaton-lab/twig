#!/usr/bin/env python

"""Command-line interface for twig.

Examples
--------
twig -h
twig [subcommand]
"""

import importlib
import os
import sys
from argparse import SUPPRESS, Action, ArgumentParser
from textwrap import dedent

from .help import WorkflowHelpFormatter

THREAD_ENV_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)

DISPATCH = {
    "locus-validate": "..locus",
    "locus-export": "..locus",
    "locus-summary": "..locus",
    "locus-revise": "..locus",
    "hgt-evidence": "..hgt",
    "homolog-recover": "..locus",
    "align": "..seqlab",
    "align-resolve": "..seqlab",
    "align-pre": "..seqlab",
    "isoform-map": "..seqlab",
    "prepare": "..seqlab",
    "reference-map": "..locus",
    "align-calibrate": "..seqlab",
    "align-roles": "..seqlab",
    "review": "..review",
    "align-rescue": "..seqlab",
    "align-cds": "..seqlab",
    "align-post": "..seqlab",
    "align-refine": "..seqlab",
    "consensus-fasta": "..seqlab",
    "csubst": "..seqlab",
    "diamond-bl": "..seqlab",
    "diamond-pw": "..seqlab",
    "families": "..seqlab",
    "families-refine": "..seqlab",
    "filter-concat": "..seqlab",
    "format-fasta": "..synteny",
    "format-gff": "..synteny",
    "genome-table": "..synteny",
    # "hyphy-relax": "..seqlab",
    # "isoform-prune": "..seqlab",
    # "macse-trim": "..seqlab",
    # "macse-align": "..seqlab",
    # "macse-refine": "..seqlab",
    "partition-cds": "..seqlab",
    "tree-root": "..treelab",
    "species-tree": "..treelab",
    "tree-infer": "..treelab",
    "tree-filter": "..treelab",
    "tree-rooter": "..treelab",
    "tree-skeleton": "..treelab",
}


class _ShowVersion(Action):
    """Load package metadata only when reporting the version."""

    def __call__(self, parser, namespace, values, option_string=None):
        from twig import __version__

        print(f"twig {__version__}")
        parser.exit()


def setup_parsers() -> ArgumentParser:
    """Setup and return an ArgumentParser w/ subcommands."""
    parser = ArgumentParser(
        "twig",
        usage="twig COMMAND [options]",
        formatter_class=WorkflowHelpFormatter,
        description="Tree-based workflows for comparative genomics.",
        epilog=dedent("""\
            Getting started
              twig diamond-pw --help    Search protein FASTAs by sample
              twig families --help      Cluster a completed search
              twig prepare --help       Prepare CDS and isoform maps for alignment

            Tutorials: https://eaton-lab.org/twig/
        """),
    )
    parser.add_argument(
        "-v",
        "--version",
        action=_ShowVersion,
        nargs=0,
        default=SUPPRESS,
        help="Show the installed Twig version and exit",
    )
    return parser


def main(cmd: str | None = None) -> int:
    """Command line tool."""
    # in cli pin numpy to single-threading
    for k in THREAD_ENV_VARS:
        os.environ.setdefault(k, "1")

    argv = cmd.split() if cmd else sys.argv[1:]
    selected = argv[0] if argv else None
    parser = setup_parsers()
    if selected not in {"-v", "--version"}:
        from . import subcommands

        subparsers = parser.add_subparsers(
            prog=parser.prog,
            required=True,
            title=SUPPRESS,
            dest="subcommand",
            metavar="COMMAND",
        )
        # Top-level help and errors need the full command index. A normal
        # invocation only needs the parser for the selected subcommand.
        commands = (selected,) if selected in DISPATCH else sorted(DISPATCH)
        for name in commands:
            make_parser = getattr(subcommands, "get_parser_" + name.replace("-", "_"))
            make_parser(subparsers)

    args = parser.parse_args(argv)
    if args.subcommand in {
        "align",
        "align-calibrate",
        "diamond-pw",
        "families",
        "families-refine",
        "prepare",
        "reference-map",
        "locus-revise",
        "review",
        "tree-infer",
    }:
        args._command = [parser.prog if cmd else sys.argv[0], *argv]

    # run subcommand
    if args.subcommand in DISPATCH:
        from loguru import logger

        from twig.utils import TwigError

        meth = args.subcommand.replace("-", "_")
        path = DISPATCH[args.subcommand]
        mod = importlib.import_module(f"{path}.{meth}", package=__package__)
        run_func = getattr(mod, f"run_{meth}")
        try:
            run_func(args)
            return 0
        except KeyboardInterrupt:
            logger.warning("interrupted by user")
        except TwigError as exc:
            logger.error(exc)
        except Exception as exc:
            logger.error(exc)
            raise
        return 1

    # unreachable
    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
