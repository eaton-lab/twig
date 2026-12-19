"""Command-line interface for neighborhood searches and evidence reports."""

from argparse import SUPPRESS, ArgumentParser
from pathlib import Path

from twig.cli.help import _command_outline, command_parser

_DEFAULTS = {
    "copies_per_assembly": 3,
    "walk_genes": 0,
    "miniprot": "miniprot",
    "near_best": 0.9,
    "max_span": 1000000,
    "min_identity": 40,
    "min_coverage": 65,
    "threads": 1,
    "workers": 1,
}


def _option(group, flag, *, help, **kwargs):
    # Suppress absent options so export can reject explicitly supplied analysis settings.
    default = _DEFAULTS[flag[2:].replace("-", "_")]
    group.add_argument(flag, help=f"{help} [{default}]", default=SUPPRESS, **kwargs)


def get_parser_hgt_evidence(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure comparative genomic neighborhood evidence collection.

    Args
    ----
    parser : ArgumentParser, optional
        Parent subparser registry or None for standalone parsing.

    Returns
    -------
    ArgumentParser
        Parser for the neighborhood comparison.

    Raises
    ------
    argparse.ArgumentError
        If the command has already been registered.
    """
    result = command_parser(
        parser,
        "hgt-evidence",
        "Trace genomic neighborhoods and compare the trees of neighboring genes.",
        epilog=(
            "Examples\n"
            "  twig hgt-evidence --anchors anchors.tsv --samples samples.tsv \\\n"
            "      --parent-maps prepared/isoform-parents -o neighborhoods\n"
            "  twig hgt-evidence --compare-block neighborhoods --neighborhood candidate \\\n"
            "      --affinity-assembly Species_D --samples samples.tsv --parent-maps maps -o block\n"
            "  twig hgt-evidence --export-report block -o supplement.zip\n"
            "  twig hgt-evidence --export-report block --validate-iqtree q04 q07 -o validated.zip\n\n"
            "Extract the ZIP and open index.html offline. Use Print / Save PDF for a static copy."
        ),
    )
    result.description = _command_outline(
        "Twig | HGT evidence",
        "Trace a focal gene between two flanking genes across assemblies. "
        "Look for conserved gene order, missing annotations and genomic hits.",
        "Compare a resolved neighborhood across genomes to locate DNA "
        "boundaries and test whether neighboring genes group with a proposed "
        "affinity assembly. Inspect the evidence for each copy before inferring "
        "horizontal transfer. AleRax is optional.",
        "Export a completed block comparison for publication, including the "
        "HTML report, evidence tables, protein alignments and labeled unrooted trees. "
        "Add --validate-iqtree to test selected splits on their saved alignments.",
    )
    mode = result.add_argument_group(
        "Action (choose one)"
    ).add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--anchors",
        type=Path,
        metavar="TSV",
        help="Trace brackets using neighborhood, assembly, left, focal and right PEP IDs",
    )
    mode.add_argument(
        "--compare-block",
        type=Path,
        metavar="TRACE_DIR",
        help="Compare DNA boundaries and neighboring trees in a traced bracket",
    )
    mode.add_argument(
        "--export-report",
        type=Path,
        metavar="BLOCK_DIR",
        help="Package a completed block comparison as an offline supplement",
    )
    io = result.add_argument_group("Files")
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="New analysis directory, or new .zip file for report export",
    )
    io.add_argument(
        "--samples",
        type=Path,
        metavar="TSV",
        help="Twig sample manifest for either analysis action",
    )
    io.add_argument(
        "--parent-maps",
        type=Path,
        metavar="DIR",
        help="Reviewed <assembly>.tsv[.gz] protein-to-gene maps for either analysis",
    )
    block = result.add_argument_group("Block comparison")
    block.add_argument(
        "--neighborhood", help="Exact resolved bracket label from intervals.tsv"
    )
    block.add_argument(
        "--affinity-assembly",
        help="Sample to test for an exclusive unrooted split with an interval protein",
    )
    _option(
        block,
        "--copies-per-assembly",
        type=int,
        help="Maximum homolog loci per sample per tree, plus qualifying block baits",
    )
    validation = result.add_argument_group(
        "Optional IQ-TREE split checks (block comparison or export)"
    )
    choice = validation.add_mutually_exclusive_group()
    choice.add_argument(
        "--validate-iqtree",
        nargs="+",
        metavar="QUERY",
        help="Infer an independent ML tree for each listed query, e.g. q04 q07",
    )
    choice.add_argument(
        "--iqtree-results",
        type=Path,
        metavar="DIR",
        help="Check and reuse saved trees from a validation receipt",
    )
    validation.add_argument(
        "--iqtree", metavar="EXE", help="Executable for fresh validation [iqtree2]"
    )
    validation.add_argument(
        "--iqtree-threads",
        type=int,
        metavar="N",
        help="Threads per IQ-TREE test, run sequentially [1]",
    )
    group = result.add_argument_group("Anchor tracing")
    _option(
        group,
        "--walk-genes",
        type=int,
        metavar="N",
        help="Also test wider brackets up to N source genes on each side",
    )
    _option(group, "--miniprot", help="Miniprot executable")
    _option(
        group,
        "--near-best",
        type=float,
        help="Retain competing anchor loci within this fraction of best bitscore",
    )
    _option(
        group,
        "--max-span",
        type=int,
        help="Maximum inter-anchor span in bp",
    )
    group = result.add_argument_group("Shared search settings")
    _option(
        group,
        "--min-identity",
        type=float,
        help="Minimum protein identity, percent",
    )
    _option(
        group,
        "--min-coverage",
        type=float,
        help="Minimum query and target protein coverage, percent",
    )
    _option(group, "--threads", type=int, help="Threads per search")
    _option(group, "--workers", type=int, help="Concurrent samples or neighbor trees")
    return result
