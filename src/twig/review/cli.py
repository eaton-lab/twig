"""Arguments for interactive and batch reviews."""

import getpass
import socket
from pathlib import Path

from twig.cli.help import _command_outline, command_parser


def get_parser_review(parsers):
    """Register session, batch and export commands.

    Args
    ----
    parsers : argparse._SubParsersAction
        Twig top-level commands.

    Returns
    -------
    argparse.ArgumentParser
        Registered review parser.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    parser = command_parser(
        parsers, "review", "Review copy membership and export versioned tree handoffs"
    )
    parser.usage = (
        "twig review -i DIR [DIR ...] -o DIR [options] | twig review ACTION [options]"
    )
    parser.description = _command_outline(
        "review alignments and gene trees",
        "Start once twig align creates its output directory. Finished "
        "families appear in the browser as their receipts are published.",
        "Ready families can proceed with advisory copy flags. Inspect a flag "
        "or hold a family with a reason. Publish tree inputs when ready.",
    )
    parser.epilog = "Examples\n  twig review \\\n    -i aligned-profile-05/ \\\n    -o review-profile-05/ \\\n    --ssh-host brain\n\nGuide\n  https://eaton-lab.org/twig/align-review/"
    parser.add_argument(
        "-i",
        "--align",
        nargs="+",
        type=Path,
        metavar="DIR",
        help="Alignment project(s) to watch; selected families must be distinct",
    )
    parser.add_argument(
        "-o",
        "--output",
        dest="session",
        type=Path,
        metavar="DIR",
        help="Create or resume this review directory",
    )
    parser.add_argument(
        "--groups", nargs="+", metavar="ID", help="Review only these families"
    )
    parser.add_argument(
        "--trees",
        nargs="+",
        type=Path,
        metavar="DIR",
        help="Also watch existing tree-infer directories",
    )
    evidence = parser.add_argument_group("Optional biological evidence")
    evidence.add_argument(
        "--rescue",
        type=Path,
        metavar="DIR",
        help="Show family homology and native gene checks for targeted locus-revise candidates",
    )
    evidence.add_argument(
        "--conserved-neighborhoods",
        type=Path,
        metavar="DIR",
        help="Assess rescue placement using a conserved hgt-evidence neighborhood run",
    )
    evidence.add_argument(
        "--native-neighborhoods",
        type=Path,
        metavar="DIR",
        help="Show native flank and neighboring gene evidence from review neighborhoods",
    )
    evidence.add_argument(
        "--splice-junctions",
        type=Path,
        metavar="TSV",
        help="RNA libraries for terminal exon review (assembly, genome_sha256, library, star_junctions)",
    )
    evidence.add_argument(
        "--placements", type=Path, help="Reference placement report or placements.tsv"
    )
    evidence.add_argument(
        "--species-tree", type=Path, help="Species Newick with matching assembly labels"
    )
    evidence.add_argument(
        "--outgroup", help="Assembly for rooting the species or lineage view"
    )
    parser.add_argument(
        "--reviewer",
        default=getpass.getuser(),
        help="Reviewer name (default: login name).",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8765,
        help="Loopback port (default: %(default)s).",
    )
    parser.add_argument(
        "--ssh-host",
        default=socket.gethostname(),
        help="SSH host name for forwarding (default: local hostname).",
    )
    parser.add_argument(
        "--genetic-code",
        type=int,
        choices=[1],
        help="Assess original CDS stops using this code",
    )
    actions = parser.add_subparsers(
        prog=parser.prog,
        dest="action",
        title="Batch and frozen-session tools",
        metavar="ACTION",
    )
    packet = command_parser(
        actions, "packet", "Export checksummed evidence from a live review session"
    )
    packet.description = _command_outline(
        "export review evidence",
        "Read an existing live session and write a family index, grouped evidence cases, and a proposal template. Use the template to suggest decisions against this snapshot.",
    )
    packet.epilog = r"""Example
  twig review packet \
    -i review/ \
    -o packet/"""
    packet.add_argument(
        "-i",
        "--session",
        type=Path,
        required=True,
        metavar="DIR",
        help="Existing live review session",
    )
    packet.add_argument(
        "--groups", nargs="+", metavar="ID", help="Export only these families"
    )
    packet.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="New packet directory",
    )
    preview = command_parser(
        actions, "preview", "Preview proposals against a frozen review packet"
    )
    preview.description = _command_outline(
        "preview review proposals",
        "Read a frozen packet and proposed decisions. Report the combined effect on full-family membership, coverage, and readiness for tree inference.",
    )
    preview.epilog = r"""Example
  twig review preview \
    -i packet/ \
    --proposals proposals.jsonl \
    -o preview/"""
    preview.add_argument(
        "-i",
        "--packet",
        type=Path,
        required=True,
        metavar="DIR",
        help="Review packet directory",
    )
    preview.add_argument(
        "--proposals",
        type=Path,
        required=True,
        metavar="JSONL",
        help="Reasoned decisions to simulate",
    )
    preview.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="New preview directory",
    )
    native = command_parser(
        actions,
        "neighborhoods",
        "Compare native flanks and neighboring genes for tied copies",
    )
    native.description = _command_outline(
        "compare native genomic neighborhoods",
        "Compare up to 20 kb of flanking DNA and three neighboring genes on each side of identical filtered rows from one sample on different contigs. These comparisons require blastn and blastp.",
        "For phased inputs, compare retained native loci across haplotypes of the same individual, even when their rows differ. Uses the genome and GFF recorded by prepare.",
        "Supply the report to live review with --native-neighborhoods. The screen produces advisory evidence and preserves every copy.",
    )
    native.add_argument(
        "-i",
        "--align",
        type=Path,
        required=True,
        metavar="DIR",
        help="Alignment project with completed family receipts",
    )
    native.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="New directory for the report and raw comparisons",
    )
    native.add_argument(
        "--groups",
        nargs="+",
        metavar="ID",
        help="Limit comparisons to selected completed families",
    )
    worksheet = command_parser(
        actions,
        "worksheet",
        "Screen retained CDS alignments and issue an advisory review worksheet",
    )
    apply = command_parser(
        actions, "apply", "Export family alignments from a worksheet or decision table"
    )
    screen = command_parser(
        actions, "screen", "Screen rescued copies in a tree-infer run"
    )
    for cmd in (worksheet, apply):
        cmd.add_argument(
            "--align",
            type=Path,
            required=cmd is worksheet,
            help="Completed twig align project",
        )
        cmd.add_argument("--copy-evidence", type=Path, help="Per-copy evidence TSV")
        cmd.add_argument(
            "-o", "--output", type=Path, required=True, help="New output directory"
        )
    worksheet.set_defaults(write_exceptions=True, exceptions=None)
    worksheet.add_argument(
        "--candidates", type=Path, help="Nominated rescue or revision trials TSV"
    )
    worksheet.add_argument(
        "--retained-copy-review", type=Path, help="Retained-copy review directory"
    )
    worksheet.add_argument(
        "--flag-family", nargs="+", metavar="ID", help="Additional families to review"
    )
    source = apply.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--worksheet",
        dest="exceptions",
        type=Path,
        help="Edited exceptions.tsv beside its issued.json receipt (requires --align)",
    )
    source.add_argument("--reviews", type=Path, help="Direct family decision TSV")
    apply.set_defaults(
        write_exceptions=False,
        candidates=None,
        retained_copy_review=None,
        flag_family=None,
    )
    screen.add_argument(
        "--inferred", type=Path, required=True, help="Completed tree-infer directory"
    )
    screen.add_argument(
        "-o", "--output", type=Path, required=True, help="New advisory TSV"
    )
    serve = command_parser(
        actions, "serve", "Open or resume a private SSH-forwarded session"
    )
    export = command_parser(actions, "export", "Replay decisions and export alignments")
    batch = command_parser(
        actions, "import", "Apply reasoned TSV decisions as the named reviewer"
    )
    for cmd in (serve, export, batch):
        cmd.add_argument(
            "--session", type=Path, required=True, help="Private session directory"
        )
    for cmd in (serve, batch):
        cmd.add_argument(
            "--reviewer",
            required=True,
            metavar="NAME",
            help="Reviewer name recorded with each decision.",
        )
    evidence = serve.add_argument_group("Evidence for a new session")
    rules = serve.add_argument_group("Review settings")
    connection = serve.add_argument_group("SSH connection")
    for option, description in (
        ("align", "Frozen twig align project"),
        ("worksheet", "Issued or edited exceptions.tsv"),
        ("trees", "twig infer-gtrees output directory"),
        ("placements", "Reference-review directory or placements.tsv"),
        ("species-tree", "Species Newick with exact assembly labels"),
        ("roots", "Minimal-DLC tree-root output directory"),
        ("splice-junctions", "Sample and assembly manifest for STAR junction tables"),
    ):
        evidence.add_argument("--" + option, type=Path, help=description)
    evidence.add_argument(
        "--rescue-trees",
        action="append",
        type=Path,
        help="Additional rescue tree-infer run, including held families (repeatable).",
    )
    rules.add_argument(
        "--outgroup", help="Species-tree tip label for lineage outgroups"
    )
    rules.add_argument(
        "--genetic-code",
        type=int,
        choices=[1],
        help="Evaluate original-CDS stops under the standard nuclear code (otherwise unassessed)",
    )
    rules.add_argument(
        "--min-ufboot",
        type=float,
        help="Minimum projected support for review priority (default 95)",
    )
    connection.add_argument(
        "--port",
        type=int,
        default=8765,
        help="Local listening port (default: %(default)s).",
    )
    connection.add_argument(
        "--ssh-host",
        default=socket.gethostname(),
        help="Host alias to print in forwarding instructions (default: local hostname).",
    )
    export.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="Write versioned alignments and per-copy decisions here.",
    )
    export.add_argument(
        "--revision", type=int, help="Replay through this revision (0 exports baseline)"
    )
    batch.add_argument(
        "--revision", type=int, required=True, help="Expected current session revision"
    )
    batch.add_argument(
        "--input",
        type=Path,
        required=True,
        help="Decision TSV with evidence, family, scope, target, JSON value and reason",
    )
    return parser
