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
from .names import (
    RENAMED,
    deprecation_notice,
    internal_name,
    public_name,
    public_text,
    rename_options,
)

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
    "align": "..seqlab",
    "align-resolve": "..seqlab",
    "align-pre": "..seqlab",
    "prepare": "..seqlab",
    "align-calibrate": "..seqlab",
    "review": "..review",
    "align-cds": "..seqlab",
    "align-post": "..seqlab",
    "align-refine": "..seqlab",
    "consensus-fasta": "..seqlab",
    "csubst": "..seqlab",
    "diamond-bl": "..seqlab",
    "diamond-pw": "..seqlab",
    "extract": "..seqlab",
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
    "tree-skeleton": "..treelab",
}


# Specialist modes reuse the same parsers as the individual pipeline stages.
_MODES = {
    ("prepare", "parents"): (
        "isoform-map",
        "..seqlab",
        "Resolve GFF parents from a protein crosswalk.",
    ),
    ("align", "roles"): (
        "align-roles",
        "..seqlab",
        "Inspect copy roles for one pretrimmed family.",
    ),
    ("locus-revise", "add-copies"): (
        "align-rescue",
        "..seqlab",
        "Test additions to a saved backbone.",
    ),
    ("locus-revise", "recover"): (
        "homolog-recover",
        "..locus",
        "Search genomes using validated reference proteins.",
    ),
    ("tree-root", "newick"): (
        "tree-rooter",
        "..treelab",
        "Root Newick trees by outgroup or MAD.",
    ),
}


def _mode_parser(module, mode, name):
    parser = getattr(module, "get_parser_" + name.replace("-", "_"))()
    words = (public_name(mode[0]), mode[1])
    label = "twig " + " ".join(words)
    parser.prog = label
    for field in ("usage", "description", "epilog"):
        if text := getattr(parser, field):
            setattr(
                parser,
                field,
                public_text(
                    text.replace("twig " + name, label).replace(
                        name + ":", " ".join(words) + ":"
                    )
                ),
            )
    return parser


def _public_help(parser):
    """Show public command names in a parser's usage and examples.

    Descriptions are rewritten by ``_command_outline`` before boxing.
    """
    for field in ("usage", "epilog"):
        setattr(parser, field, public_text(getattr(parser, field)))
    return parser


class _ShowVersion(Action):
    """Load package metadata only when reporting the version."""

    def __call__(self, parser, namespace, values, option_string=None):
        from twig import __version__

        print(f"twig {__version__}")
        parser.exit()


def setup_parsers() -> ArgumentParser:
    """Create the top-level Twig parser.

    Args
    ----
    None

    Returns
    -------
    argparse.ArgumentParser
        The argument parser before command registration.

    Raises
    ------
    argparse.ArgumentError
        If a global option is registered twice.
    """
    parser = ArgumentParser(
        "twig",
        usage="twig COMMAND [options]",
        formatter_class=WorkflowHelpFormatter,
        description="Tree-based workflows for comparative genomics.",
        epilog=dedent("""\
            Run twig --help-all to list specialist tools and modes.

            Getting started
              twig ingest --help        Check inputs and write a clean samples.tsv
              twig search --help        Search protein FASTAs by sample
              twig families --help      Cluster a completed search
              twig graft --help         Place family members in their genomes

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
    """Run a workflow command or a specialist mode.

    Args
    ----
    cmd : str, optional
        Whitespace-separated test invocation. The CLI reads sys.argv by default.

    Returns
    -------
    int
        Zero on success or one for a handled workflow error.

    Raises
    ------
    SystemExit
        For help, version output or invalid command syntax.
    """
    # in cli pin numpy to single-threading
    for k in THREAD_ENV_VARS:
        os.environ.setdefault(k, "1")

    argv = cmd.split() if cmd else sys.argv[1:]
    typed = list(argv)
    # Deprecated names keep working until the alias cleanup after the next
    # stable release; they are rewritten to the public name before parsing.
    if argv and argv[0] in RENAMED:
        from loguru import logger

        from twig.utils import set_log_level

        set_log_level("INFO")
        logger.warning(deprecation_notice(argv[0]))
        argv[0] = RENAMED[argv[0]]
    argv, notices = rename_options(argv)
    if notices:
        from loguru import logger

        from twig.utils import set_log_level

        set_log_level("INFO")
        for notice in notices:
            logger.warning(notice)
    selected = argv[0] if argv else None
    parser = setup_parsers()
    # Modes are keyed by internal parent names.
    mode = (internal_name(argv[0]), argv[1]) if len(argv) > 1 else tuple(argv)
    if mode in _MODES:
        from . import subcommands

        name, path, _ = _MODES[mode]
        args = _mode_parser(subcommands, mode, name).parse_args(argv[2:])
        args.subcommand = name
    elif selected not in {"-v", "--version"}:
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
        from .help import WORKFLOW_COMMANDS

        internal = internal_name(selected) if selected else None
        commands = (internal,) if internal in DISPATCH else sorted(DISPATCH)
        if selected in {"--help", "-h"}:
            commands = tuple(map(internal_name, WORKFLOW_COMMANDS))
        if selected == "--help-all":
            argv[0] = "--help"
            parser.epilog += "\nSpecialist modes\n" + "\n".join(
                f"  {public_name(key[0]) + ' ' + key[1]:25s} {spec[2]}"
                for key, spec in _MODES.items()
            )
        for name in commands:
            make_parser = getattr(subcommands, "get_parser_" + name.replace("-", "_"))
            child = _public_help(make_parser(subparsers))
            for (parent, action), (_, _, summary) in _MODES.items():
                if name == parent:
                    child.epilog = (
                        child.epilog or ""
                    ) + f"\n  twig {public_name(parent)} {action} --help    {summary}"
    if mode not in _MODES:
        args = parser.parse_args(argv)
        # Downstream code, receipts and module lookup use internal names.
        args.subcommand = internal_name(args.subcommand)
    if args.subcommand in {
        "align",
        "align-calibrate",
        "diamond-pw",
        "extract",
        "families",
        "families-refine",
        "prepare",
        "locus-revise",
        "review",
        "tree-infer",
    }:
        args._command = [parser.prog if cmd else sys.argv[0], *typed]

    # run subcommand
    if mode in _MODES or args.subcommand in DISPATCH:
        from loguru import logger

        from twig.utils import TwigError, set_log_level

        # One log format for every command; commands that configure their own
        # level later reuse the same format.
        set_log_level(getattr(args, "log_level", None) or "INFO")
        meth = args.subcommand.replace("-", "_")
        if mode not in _MODES:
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
