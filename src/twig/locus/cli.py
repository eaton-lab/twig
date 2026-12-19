"""Argument parsers for report-only locus workflows."""

from argparse import ArgumentParser, BooleanOptionalAction
from pathlib import Path

from twig.cli.help import _command_outline, command_parser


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
    result = command_parser(
        parser,
        "locus-summary",
        "Join genomic evidence to actual alignment participation.",
    )
    result.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="JSON manifest linking validation and alignment runs.",
        metavar="JSON",
    )
    result.add_argument(
        "-o",
        "--outdir",
        type=Path,
        required=True,
        help="Directory for the new run and its evidence.",
        metavar="DIR",
    )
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
    result = command_parser(
        parser,
        "locus-validate",
        "Check genome, GFF, CDS and protein consistency.",
    )
    io = result.add_argument_group("Input and output")
    mode = result.add_argument_group("Validation")
    io.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="versioned JSON input manifest",
        metavar="JSON",
    )
    mode.add_argument(
        "--stage",
        choices=["baseline", "contextual"],
        default="baseline",
        help="Validation stage [%(default)s].",
    )
    mode.add_argument(
        "--samples", default="all", help="all, or a file of exact sample IDs"
    )
    io.add_argument(
        "-o",
        "--outdir",
        type=Path,
        required=True,
        help="Directory for the new run and its evidence.",
        metavar="DIR",
    )
    io.add_argument(
        "--read-evidence",
        type=Path,
        help="reviewed version-bound DNA/RNA and competing-copy evidence JSON",
    )
    mode.add_argument(
        "--dry-run",
        action="store_true",
        help="validate manifest paths without scanning genomes",
    )
    context = result.add_argument_group("Contextual validation")
    context.add_argument(
        "--miniprot",
        default="miniprot",
        help="Protein-to-genome aligner [%(default)s].",
        metavar="EXE",
    )
    context.add_argument(
        "--cache-dir",
        type=Path,
        help="Directory for cached backend results.",
        metavar="DIR",
    )
    context.add_argument(
        "--cache-mode",
        choices=["reuse", "refresh", "off"],
        default="reuse",
        help="Policy for cached results [%(default)s].",
    )
    context.add_argument(
        "--threads", type=int, default=4, help="Threads per miniprot run [%(default)s]."
    )
    context.add_argument(
        "--timeout",
        type=int,
        default=180,
        help="Time limit in seconds per backend command [%(default)s].",
    )
    context.add_argument(
        "--flank",
        type=int,
        default=10000,
        help="Flanking sequence to inspect on each side, in bases [%(default)s].",
    )
    context.add_argument(
        "--splice-model",
        type=int,
        choices=[0, 1],
        default=1,
        help="miniprot splice model [%(default)s].",
    )
    context.add_argument(
        "--frameshift-penalty",
        type=int,
        help="Override the miniprot frameshift penalty.",
    )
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
    result = command_parser(
        parser,
        "locus-export",
        "Export verified CDS and proteins and record unresolved models.",
    )
    result.add_argument(
        "--validation",
        type=Path,
        required=True,
        help="Completed locus-validate run directory.",
        metavar="DIR",
    )
    result.add_argument(
        "--policy",
        choices=["verified-phase"],
        required=True,
        help="Model acceptance policy for the reviewed export.",
    )
    result.add_argument(
        "-o",
        "--outdir",
        type=Path,
        required=True,
        help="Directory for the new run and its evidence.",
        metavar="DIR",
    )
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
    result = command_parser(
        parser,
        "homolog-recover",
        "Propose genomic homologs from validated reference proteins.",
    )
    io = result.add_argument_group("Input and output")
    match = result.add_argument_group("Recovery criteria")
    runtime = result.add_argument_group("Execution and cache")
    io.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="JSON manifest of target genomes and assembly releases.",
        metavar="JSON",
    )
    io.add_argument(
        "--references",
        type=Path,
        required=True,
        help="JSON manifest of validated reference proteins and families.",
        metavar="JSON",
    )
    io.add_argument(
        "--targets",
        type=Path,
        required=True,
        help="TSV with family_id, sample_id and reason.",
        metavar="TSV",
    )
    runtime.add_argument(
        "--miniprot",
        default="miniprot",
        help="Protein-to-genome aligner [%(default)s].",
        metavar="EXE",
    )
    runtime.add_argument(
        "--threads", type=int, default=4, help="Threads per miniprot run [%(default)s]."
    )
    match.add_argument(
        "--flank",
        type=int,
        default=10000,
        help="Flanking sequence to inspect on each side, in bases [%(default)s].",
    )
    match.add_argument(
        "--near-complete",
        type=float,
        default=0.8,
        help="Minimum query coverage for a near-complete model [%(default)s].",
    )
    runtime.add_argument(
        "--timeout",
        type=int,
        default=1800,
        help="Time limit in seconds per backend command [%(default)s].",
    )
    runtime.add_argument(
        "--cache-dir",
        type=Path,
        required=True,
        help="Directory for cached backend results.",
        metavar="DIR",
    )
    runtime.add_argument(
        "--cache-mode",
        choices=["reuse", "refresh", "off"],
        default="reuse",
        help="Policy for cached results [%(default)s].",
    )
    match.add_argument(
        "--allow-self-reference",
        action="store_true",
        help="explicit technical controls only; not independent recovery validation",
    )
    runtime.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate manifests and report the planned targets.",
    )
    io.add_argument(
        "-o",
        "--outdir",
        type=Path,
        required=True,
        help="Directory for the new run and its evidence.",
        metavar="DIR",
    )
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
    result = command_parser(
        parser,
        "locus-revise",
        "Compare bounded revision candidates without replacing inputs.",
    )
    result.description = _command_outline(
        "twig locus-revise",
        "For a missing assembly, select an alignment project, families and target "
        "assemblies. Search each target genome and compare its annotated CDS and "
        "protein-guided projections in separate family alignments. "
        "With --rna-libraries, examine flagged transcript switches and test "
        "read-supported alternatives or local codon masks for review. "
        "Each trial uses the baseline alignment settings and coverage rule.",
        "Test a coding model or transcript choice in the context of its family. "
        "Manifest mode runs the alignment stages for the original CDS and each "
        "eligible replacement. The target must already occur in the family input.",
        "External-reference mode reuses the completed baseline and realigns "
        "families with a proposed alternative. Retained-copy review reads saved "
        "placements only. Inspect the comparison before choosing an alignment "
        "for a separate twig tree-infer run.",
    )
    result.epilog = r"""Examples
  twig locus-revise \
    -i aligned-profile-05/ \
    --groups OG0012322 \
    --rescue-assemblies Lactuca_sativa \
    -o rescue/

  twig locus-revise \
    -i aligned/ --rna-libraries libraries.tsv --workers 4 -o revision/

  twig locus-revise \
    --manifest revision.json \
    --macse /path/to/macse \
    --trimal /path/to/trimal \
    -o revisions/

  twig locus-revise \
    --reference-baseline aligned/ \
    -o reference-review/

  twig locus-revise \
    --retained-copy-review reference-review/ \
    -o retained-copies/

Guide
  https://eaton-lab.org/twig/revise/"""
    io = result.add_argument_group("Input and output")
    tools = result.add_argument_group("Executables and cache")
    trial = result.add_argument_group("Revision trials")
    source = io.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "-i",
        "--aligned",
        type=Path,
        metavar="DIR",
        help="Completed alignment project for genome rescue or RNA revision",
    )
    rna = result.add_argument_group("RNA evidence for copy switches")
    rna.add_argument(
        "--rna-libraries",
        type=Path,
        metavar="TSV",
        help="Paired FASTQ libraries with assembly, library, r1, r2 columns. Requires -i. Default skips RNA review.",
    )
    rna.add_argument(
        "--rna-mask",
        action=BooleanOptionalAction,
        default=None,
        help="Propose masking short, read-supported tracts when no unique replacement is available. Enabled by default with --rna-libraries. Use --no-rna-mask to skip masking.",
    )
    rna.add_argument(
        "--workers",
        type=int,
        metavar="N",
        help="Concurrent samples during RNA review (default: 1).",
    )
    targets = result.add_argument_group("Targeted genome search")
    targets.add_argument(
        "--groups",
        nargs="+",
        metavar="FAMILY",
        help="Select families for targeted rescue, RNA or placement-only review",
    )
    targets.add_argument(
        "--rescue-assemblies",
        nargs="+",
        metavar="ASSEMBLY",
        help="Search these prepared assemblies for each family",
    )
    targets.add_argument(
        "--targets",
        type=Path,
        metavar="TSV",
        help="Explicit pairs with family and assembly columns",
    )
    targets.add_argument(
        "--one-per-locus",
        action="store_true",
        help="Prefer distinct loci when selecting the top two projections",
    )
    targets.add_argument(
        "--miniprot",
        type=Path,
        help="Protein-to-genome search executable (default: miniprot on PATH)",
    )
    source.add_argument(
        "--manifest",
        type=Path,
        help="Cases with an existing family member and its validated source CDS",
        metavar="JSON",
    )
    targets.add_argument(
        "--reference-map",
        type=Path,
        metavar="DIR",
        help="Reuse all checked placements with --reference-baseline without new searches.",
    )
    targets.add_argument(
        "--placements-only",
        action="store_true",
        help="Map completed families from --reference-baseline without realignment",
    )
    targets.add_argument(
        "--reference-prepared",
        type=Path,
        metavar="DIR",
        help="Verified PREP directory for placements or relocated RNA revision inputs",
    )
    source.add_argument(
        "--reference-baseline",
        type=Path,
        metavar="DIR",
        help="Completed twig align run whose prepared inputs register an external genome",
    )
    source.add_argument(
        "--retained-copy-review",
        metavar="DIR",
        type=Path,
        help="Report overlapping retained transcript spans from a completed external reference review",
    )
    io.add_argument(
        "-o",
        "--outdir",
        type=Path,
        required=True,
        help="Directory for the new run and its evidence.",
        metavar="DIR",
    )
    tools.add_argument(
        "--macse", type=Path, help="MACSE executable for genomic manifest mode"
    )
    tools.add_argument(
        "--trimal", type=Path, help="trimAl executable for genomic manifest mode"
    )
    tools.add_argument(
        "--diamond", type=Path, help="DIAMOND executable for external reference review"
    )
    tools.add_argument(
        "--minimap2",
        type=Path,
        help="minimap2 executable for external reference review",
    )
    tools.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Threads for genome or external-reference searches (default: %(default)s)",
    )
    tools.add_argument(
        "--tool-resource",
        type=Path,
        action="append",
        default=[],
        help="additional backend dependency to fingerprint, e.g. MACSE jar",
    )
    tools.add_argument(
        "--cache-dir",
        type=Path,
        help="Directory for cached backend results.",
        metavar="DIR",
    )
    tools.add_argument(
        "--cache-mode",
        choices=["reuse", "refresh"],
        default="reuse",
        help="Policy for cached results (default: %(default)s).",
    )
    sensitivity = trial.add_mutually_exclusive_group()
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
    trial.add_argument(
        "--max-genomic-candidates",
        type=int,
        choices=[0, 1, 2],
        default=2,
        help="Maximum projected exon chains per case (default: %(default)s)",
    )
    trial.add_argument(
        "--timeout",
        type=int,
        default=600,
        help="Time limit per genome backend or alignment trial, in seconds (default: %(default)s)",
    )
    return result
