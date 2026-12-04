"""Argument parsers for report-only locus workflows."""

from argparse import ArgumentParser
from pathlib import Path


def get_parser_locus_summary(parser=None) -> ArgumentParser:
    """Create the evidence and actual alignment participation summary parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent CLI collection, or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser requiring an explicit join manifest and output directory.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    result = (
        ArgumentParser(prog="twig locus-summary")
        if parser is None
        else parser.add_parser(
            "locus-summary",
            help="join genomic evidence to actual alignment participation",
        )
    )
    result.add_argument("--manifest", type=Path, required=True)
    result.add_argument("-o", "--outdir", type=Path, required=True)
    result.add_argument(
        "--read-evidence",
        type=Path,
        help="reviewed version-bound DNA/RNA and competing-copy evidence JSON",
    )
    return result


def get_parser_locus_validate(parser=None) -> ArgumentParser:
    """Create the baseline/contextual parser or attach it to Twig's CLI.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Existing subcommand collection, or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser exposing implemented report-only validation operations.

    Raises
    ------
    argparse.ArgumentError
        If a conflicting parser is registered.
    """
    if parser is None:
        result = ArgumentParser(prog="twig locus-validate")
    else:
        result = parser.add_parser(
            "locus-validate",
            help="audit genome/GFF/CDS/PEP consistency without filtering",
        )
    result.add_argument(
        "--manifest", type=Path, required=True, help="versioned JSON input manifest"
    )
    result.add_argument(
        "--stage", choices=["baseline", "contextual"], default="baseline"
    )
    result.add_argument(
        "--taxa", default="all", help="all, or a file of exact taxon IDs"
    )
    result.add_argument("-o", "--outdir", type=Path, required=True)
    result.add_argument(
        "--read-evidence",
        type=Path,
        help="reviewed version-bound DNA/RNA and competing-copy evidence JSON",
    )
    result.add_argument(
        "--dry-run",
        action="store_true",
        help="validate manifest paths without scanning genomes",
    )
    context = result.add_argument_group("contextual stage (report only)")
    context.add_argument("--miniprot", default="miniprot")
    context.add_argument("--cache-dir", type=Path)
    context.add_argument(
        "--cache-mode", choices=["reuse", "refresh", "off"], default="reuse"
    )
    context.add_argument("--threads", type=int, default=4)
    context.add_argument("--timeout", type=int, default=180)
    context.add_argument("--flank", type=int, default=10000)
    context.add_argument("--splice-model", type=int, choices=[0, 1], default=1)
    context.add_argument("--frameshift-penalty", type=int)
    context.add_argument(
        "--sensitivity",
        action="store_true",
        help="compare the five frozen benchmark settings",
    )
    return result


def get_parser_locus_export(parser=None) -> ArgumentParser:
    """Create the explicit reviewed-export command parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent CLI collection, or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser for immutable verified-phase exports.

    Raises
    ------
    argparse.ArgumentError
        If the command is registered twice.
    """
    result = (
        ArgumentParser(prog="twig locus-export")
        if parser is None
        else parser.add_parser(
            "locus-export", help="export verified CDS/PEP and retain unresolved records"
        )
    )
    result.add_argument("--validation", type=Path, required=True)
    result.add_argument("--policy", choices=["verified-phase"], required=True)
    result.add_argument("-o", "--outdir", type=Path, required=True)
    return result


def get_parser_homolog_recover(parser=None) -> ArgumentParser:
    """Create the reference-driven genomic recovery command parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent CLI collection, or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser exposing the implemented miniprot recovery stage.

    Raises
    ------
    argparse.ArgumentError
        If the command is registered twice.
    """
    result = (
        ArgumentParser(prog="twig homolog-recover")
        if parser is None
        else parser.add_parser(
            "homolog-recover",
            help="propose genomic homologs from validated reference proteins",
        )
    )
    for name in ("manifest", "references", "targets"):
        result.add_argument("--" + name, type=Path, required=True)
    result.add_argument("--miniprot", default="miniprot")
    result.add_argument("--threads", type=int, default=4)
    result.add_argument("--flank", type=int, default=10000)
    result.add_argument("--near-complete", type=float, default=0.8)
    result.add_argument(
        "--timeout", type=int, default=1800, help="maximum seconds per backend command"
    )
    result.add_argument("--cache-dir", type=Path, required=True)
    result.add_argument(
        "--cache-mode", choices=["reuse", "refresh", "off"], default="reuse"
    )
    result.add_argument(
        "--allow-self-reference",
        action="store_true",
        help="explicit technical controls only; not independent recovery validation",
    )
    result.add_argument("--dry-run", action="store_true")
    result.add_argument("-o", "--outdir", type=Path, required=True)
    return result


def get_parser_locus_revise(parser=None) -> ArgumentParser:
    """Create the bounded locus-revision comparison parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent command collection or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser for isolated revision trials without automatic promotion.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    result = (
        ArgumentParser(prog="twig locus-revise")
        if parser is None
        else parser.add_parser(
            "locus-revise",
            help="compare bounded revision candidates without replacing inputs",
        )
    )
    result.add_argument("--manifest", type=Path, required=True)
    result.add_argument("-o", "--outdir", type=Path, required=True)
    result.add_argument("--macse", type=Path, required=True)
    result.add_argument("--trimal", type=Path, required=True)
    result.add_argument(
        "--tool-resource",
        type=Path,
        action="append",
        default=[],
        help="additional backend dependency to fingerprint, e.g. MACSE jar",
    )
    result.add_argument("--cache-dir", type=Path)
    result.add_argument("--cache-mode", choices=["reuse", "refresh"], default="reuse")
    sensitivity = result.add_mutually_exclusive_group()
    sensitivity.add_argument(
        "--coverage-test",
        type=int,
        choices=[2],
        help="also test coverage 2 in isolated sensitivity trials",
    )
    sensitivity.add_argument(
        "--mem-length-test",
        type=int,
        metavar="N",
        help="also test one pretrim exact-match anchor length in an isolated trial",
    )
    result.add_argument(
        "--max-genomic-candidates", type=int, choices=[0, 1, 2], default=2
    )
    result.add_argument(
        "--timeout", type=int, default=600, help="seconds per alignment trial"
    )
    return result
