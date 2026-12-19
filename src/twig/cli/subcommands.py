#!/usr/bin/env python

from argparse import SUPPRESS, ArgumentParser
from pathlib import Path
from tempfile import gettempdir
from textwrap import dedent

from twig.cli.help import TwigHelpFormatter, _command_outline, command_parser
from twig.seqlab.enrichment_options import _HYBRID_DEFAULTS, TERMINAL_MODES, _cli_method

TMPDIR = gettempdir()


TMPDIR_HELP = (
    "Directory for large temporary files. Default: TWIG_TMPDIR, then "
    "SLURM_TMPDIR, TMPDIR or /tmp, skipping shared network filesystems."
)


def _add_tmpdir(group):
    """Add the shared --tmpdir option (see twig.utils.scratch)."""
    group.add_argument("--tmpdir", type=Path, metavar="DIR", help=TMPDIR_HELP)


def get_parser_csubst(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    KWARGS = dict(
        prog="csubst",
        usage="twig csubst -a MSA -t TREE [-g FG] [options]",
        help="Test molecular convergence with CSUBST",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
        -------------------------------------------------------------------
        | csubst: A simple wrapper to run and extract results from csubst
        -------------------------------------------------------------------
        |
        |
        |
        -------------------------------------------------------------------
    """),
        epilog=dedent("""
        Examples
        --------
        $ twig csubst -a MSA -t NWK -g FG -o OUT/PRE   # OUT/PRE.cb...
        $ ...
    """),
    )

    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    # path args
    io = parser.add_argument_group("Input and output")
    tests = parser.add_argument_group("Branch combinations")
    tables = parser.add_argument_group("Output tables")
    runtime = parser.add_argument_group("Execution")
    io.add_argument(
        "-a",
        "--alignment",
        type=Path,
        metavar="path",
        required=True,
        help="input CDS alignment",
    )
    io.add_argument(
        "-t",
        "--tree",
        type=Path,
        metavar="path",
        required=True,
        help="input rooted tree file",
    )
    io.add_argument(
        "-g", "--foreground", type=Path, metavar="path", help="foreground file"
    )
    # parser.add_argument("-o", "--out", type=Path, metavar="path", help="out prefix; default is input path [{input}]")
    io.add_argument(
        "-o",
        "--outdir",
        type=Path,
        metavar="path",
        default="./csubst",
        help="Out directory will be created at this path [%(default)s]",
    )
    # parser.add_argument("-p", "--prefix", type=str, metavar="str", help="optional outfile prefix. If None the cds filename is used")

    tests.add_argument(
        "-m",
        "--max-arity",
        type=int,
        metavar="int",
        default=2,
        help="max combinatorial number of branches (K) [%(default)s]",
    )
    tests.add_argument(
        "-u",
        "--exhaustive-until",
        type=int,
        metavar="int",
        default=2,
        help="perform exhaustive (non-heuristic) search up N branch combs [%(default)s]",
    )
    tests.add_argument(
        "-c",
        "--cutoff-stat",
        type=str,
        metavar="str",
        default="OCNany2spe,2.0|omegaCany2spe,5.0",
        help="Cutoff stats for searching higher-order branch combs [%(default)s]",
    )

    tests.add_argument(
        "-b",
        "--foreground-table",
        action="store_true",
        help="foreground file is a table (fg_format=2)",
    )
    tests.add_argument(
        "-w",
        "--fg-exclude-wg",
        action="store_true",
        help="sets 'yes' to exclude within-group comparisons",
    )
    tests.add_argument(
        "-s",
        "--fg-stem-only",
        action="store_true",
        help="sets 'yes' to only stem comparisons",
    )

    # other outputs
    tables.add_argument(
        "--write-cbs",
        action="store_true",
        help="sets 'yes' to generate combinatorial-branch-site output",
    )
    tables.add_argument(
        "--write-cs",
        action="store_true",
        help="sets 'yes' to generate combinatorial-site output",
    )
    tables.add_argument(
        "--write-s", action="store_true", help="sets 'yes' to generate site output"
    )

    # others
    runtime.add_argument(
        "-e",
        "--env",
        type=Path,
        metavar="path",
        default="csubst",
        help="conda env name where 'csubst' in installed [csubst]",
    )
    runtime.add_argument(
        "-j",
        "--threads",
        type=int,
        metavar="int",
        default=1,
        help="Threads per search [%(default)s].",
    )
    runtime.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="print macse progress info to stderr",
    )
    runtime.add_argument(
        "-f",
        "--force",
        action="store_true",
        help="overwrite existing result files in outdir",
    )
    runtime.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    # parser.add_argument("-L", "--log-file", type=Path, metavar="path", help="append stderr log to a file")
    return parser


def get_parser_diamond_bl(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for diamond-bl."""
    KWARGS = dict(
        prog="diamond-bl",
        usage="twig diamond-bl -q query.fa -t target.fa [options]",
        help="Search one proteome against a target FASTA or DIAMOND database",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            ----------------------------------------------------------------
            | diamond-bl: simple DIAMOND BLASTP wrapper for tabular output |
            ----------------------------------------------------------------
            | Searches a query protein FASTA against a target FASTA or a
            | prebuilt DIAMOND database, writes tabular hits, and supports
            | optional filtering and annotation joins for downstream analyses.
            ----------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            # basic query-vs-target search to file
            $ twig diamond-bl -q query.fa -t target.fa -o hits.tsv

            # reuse a prebuilt target DB
            $ twig diamond-bl -q sample.fa -t arabidopsis.dmnd --target-is-db -o sample_vs_at.tsv

            # apply coverage filters and append annotations
            $ twig diamond-bl -q sample.fa -t arabidopsis.dmnd --target-is-db --min-qcov 0.5 --min-scov 0.5 --target-annotations at_go.tsv -o annotated_hits.tsv

            # transfer GO terms directly from a GAF/GPA file
            $ twig diamond-bl -q sample.fa -t Araport11_pep.fa --best-hit-only --target-annotations tair.gaf.gz -o sample_go.tsv

            # write a consensus GO vote table across all query sequences
            $ twig diamond-bl -q group.fa -t Araport11_pep.fa --best-hit-only --target-annotations tair.gaf.gz --consensus-go-out group_go_consensus.tsv --consensus-go-id OG_9999 --consensus-go-min-support 0.5
        """),
    )

    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    io = parser.add_argument_group("Input/Output")
    io.add_argument(
        "-q",
        "--query",
        type=Path,
        metavar="path",
        required=True,
        help="query protein FASTA",
    )
    io.add_argument(
        "-t",
        "--target",
        type=Path,
        metavar="path",
        required=True,
        help="target protein FASTA or DIAMOND DB",
    )
    io.add_argument(
        "-o",
        "--out",
        type=Path,
        metavar="path",
        default=None,
        help="write TSV output to file (default: stdout)",
    )
    io.add_argument(
        "-H", "--header", action="store_true", help="write a header row to output TSV"
    )
    io.add_argument(
        "-c",
        "--compress",
        action="store_true",
        help="gzip-compress output (requires --out)",
    )

    search = parser.add_argument_group("Search")
    search.add_argument(
        "-e",
        "--evalue",
        type=float,
        metavar="float",
        default=1e-3,
        help="max e-value threshold [%(default)s]",
    )
    search.add_argument(
        "-b",
        "--bitscore",
        type=float,
        metavar="float",
        default=None,
        help="min bit-score threshold (overrides --evalue)",
    )
    search.add_argument(
        "-k",
        "--max-target-seqs",
        type=int,
        metavar="int",
        default=25,
        help="Candidate hits per query before ranking [%(default)s].",
    )
    search.add_argument(
        "--target-is-db",
        action="store_true",
        help="treat --target as an existing DIAMOND database file",
    )
    search.add_argument(
        "-u",
        "--ultra-sensitive",
        action="store_true",
        help="enable DIAMOND ultra-sensitive mode",
    )
    search.add_argument(
        "--outfmt",
        type=str,
        metavar="field",
        nargs="*",
        default=None,
        help="DIAMOND fields. Omit for extended output or pass the flag alone for outfmt 6.",
    )

    filtering = parser.add_argument_group("Filtering and Ranking")
    filtering.add_argument(
        "--min-qcov",
        type=float,
        metavar="float",
        default=None,
        help="minimum query coverage fraction (0-1)",
    )
    filtering.add_argument(
        "--min-scov",
        type=float,
        metavar="float",
        default=None,
        help="minimum subject coverage fraction (0-1)",
    )
    rank = filtering.add_mutually_exclusive_group()
    rank.add_argument(
        "--best-hit-only",
        action="store_true",
        help="Keep the best hit per query after target and coverage filters.",
    )
    rank.add_argument(
        "--top-hits",
        type=int,
        metavar="int",
        default=None,
        help="Keep the top N hits per query after target and coverage filters.",
    )

    ann = parser.add_argument_group("Target Annotation Join")
    ann.add_argument(
        "--target-annotations",
        type=Path,
        metavar="path",
        default=None,
        help="annotation table to append by target ID (TSV, GAF(.gz), GPA(.gz)); GAF/GPA joins use exact ID then fallback from isoform suffix .<digits> to gene ID",
    )
    ann.add_argument(
        "--annotation-format",
        choices=["auto", "tsv", "gaf", "gpa"],
        metavar="format",
        default="auto",
        help="annotation file format [%(default)s]",
    )
    ann.add_argument(
        "--annotation-key",
        type=str,
        metavar="str",
        default="sseqid",
        help="join key column for TSV annotations only [%(default)s]",
    )
    ann.add_argument(
        "--annotation-cols",
        type=str,
        metavar="str",
        nargs="*",
        default=None,
        help="annotation columns to append (TSV=any non-key cols; GPA=go_* cols; GAF=go_* plus db_object_id/db_object_symbol/db_object_name)",
    )

    consensus = parser.add_argument_group("Consensus GO Vote")
    consensus.add_argument(
        "--consensus-go-out",
        type=Path,
        metavar="path",
        default=None,
        help="optional TSV path to write consensus GO-term support across distinct query IDs",
    )
    consensus.add_argument(
        "--consensus-go-id",
        type=str,
        metavar="str",
        default=None,
        help="Label for consensus GO rows (required with --consensus-go-out).",
    )
    consensus.add_argument(
        "--consensus-go-min-support",
        type=float,
        metavar="float",
        default=0.0,
        help="keep GO terms with support fraction >= this threshold [%(default)s]",
    )
    consensus.add_argument(
        "--consensus-go-include-failed",
        action="store_true",
        help="include GO terms that fail --consensus-go-min-support in consensus output",
    )

    runtime = parser.add_argument_group("Runtime")
    runtime.add_argument(
        "-j",
        "--threads",
        type=int,
        metavar="N",
        default=4,
        help="Threads for this search (legacy alias: -j) [%(default)s].",
    )
    runtime.add_argument(
        "-d",
        "--tmpdir",
        type=Path,
        metavar="path",
        default=None,
        help="Directory for temporary databases, hits and ranking files. "
        "Default: TWIG_TMPDIR, then SLURM_TMPDIR, TMPDIR or /tmp.",
    )
    runtime.add_argument(
        "-f",
        "--force",
        action="store_true",
        help="Replace an existing --save-db database.",
    )
    runtime.add_argument(
        "-s",
        "--save-db",
        action="store_true",
        help="Save the target DB as <tmpdir>/<target filename>.diamond.dmnd.",
    )
    runtime.add_argument(
        "-B",
        "--binary",
        type=Path,
        metavar="path",
        default=None,
        help="path to DIAMOND executable",
    )
    runtime.add_argument(
        "--kwargs-makedb",
        type=str,
        nargs="*",
        default=None,
        help="additional passthrough argument tokens for 'diamond makedb'",
    )
    runtime.add_argument(
        "--kwargs-blastp",
        type=str,
        nargs="*",
        default=None,
        help="additional passthrough argument tokens for 'diamond blastp'",
    )
    runtime.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "EXCEPTION"],
        metavar="level",
        default="INFO",
        help="stderr logging level [DEBUG|INFO|WARNING|EXCEPTION] [%(default)s]",
    )
    return parser


def get_parser_extract(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure CDS and protein extraction from genome and GFF inputs.

    Parameters
    ----------
    parser : ArgumentParser, optional
        Parent subparser collection.

    Returns
    -------
    ArgumentParser
        Configured command.

    Raises
    ------
    argparse.ArgumentError
        If registration conflicts with another command.
    """
    parser = command_parser(
        parser,
        "extract",
        "Check every input in samples.tsv and derive missing CDS and proteins.",
        usage="twig ingest -i TSV -o DIR [options]",
        epilog=dedent(r"""
            Examples
            --------
              twig ingest \
                -i samples.tsv \
                -o ingested/

              twig ingest \
                -i samples.tsv \
                -o ingested-all/ \
                --derive all \
                --workers 4

            Sample sheet
              Rows with genome and gff but no cds or pep get both derived.
              Rows that already supply cds and pep, and transcriptome rows,
              are checked and passed through unless --derive all is given.
              An optional seqid_map column points to a two-column TSV
              (gff_seqid, fasta_seqid) for GFFs whose contig names differ
              from the genome FASTA. CDS rows without a Parent (CoGe exports)
              are grouped by Alias and given a transcript, and missing phases
              are inferred from the reading frame. Twig then writes a
              normalized GFF to derived/ and uses it in samples.tsv.

            Output
              samples.tsv          checked sheet for twig search and twig graft
              derived/S.cds.fa.gz  phase-trimmed CDS, one record per CDS model
              derived/S.pep.fa.gz  code-1 translation without terminal stop
              derived/S.models.tsv per-model status, flags and comparison
                                   with any provided CDS or PEP
              review/              organelle contigs, protein-to-CDS links and
                                   translation QC tables
              ingest.json          checksums of every file, counts and checks
        """),
    )
    parser.description = _command_outline(
        "check inputs and derive CDS and proteins",
        "Start every analysis here. Twig checks each sample's files, "
        "protein IDs and protein-to-CDS links, rebuilds CDS models from the "
        "genome and GFF where CDS or proteins are missing, and writes a "
        "checked samples.tsv. twig search and twig graft accept only a sheet "
        "written by ingest.",
        "Models with missing contigs, out-of-bounds or overlapping CDS are "
        "excluded and listed. Partial models and internal stops are kept and "
        "flagged. Provided CDS or PEP files are compared by sequence. If any "
        "protein lacks a matching CDS, the output is still written for "
        "review but the sheet is marked as failed.",
    )
    io = parser.add_argument_group("Input and output")
    options = parser.add_argument_group("Extraction")
    runtime = parser.add_argument_group("Execution")
    io.add_argument(
        "-i",
        "--samples",
        type=Path,
        required=True,
        metavar="TSV",
        help="Sample sheet with genome, gff, cds or pep paths.",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="New directory for derived/, review/, samples.tsv and ingest.json.",
    )
    options.add_argument(
        "--derive",
        choices=("missing", "all"),
        default="missing",
        metavar="MODE",
        help="missing (default) derives rows lacking cds or pep; all rebuilds every genome row and compares with provided files.",
    )
    options.add_argument(
        "--exclude-seqids",
        nargs="+",
        metavar="ID",
        help="Skip models on these genome contigs (after any seqid_map). Organelle contigs are found without this; use it for other contigs. They are listed as excluded.",
    )
    options.add_argument(
        "--keep-organelles",
        action="store_true",
        help="Keep genes on chloroplast and mitochondrial contigs. By default they are removed from derived and supplied CDS, proteins and GFFs and listed in review/organelles.tsv.",
    )
    runtime.add_argument(
        "--workers",
        type=int,
        default=1,
        metavar="N",
        help="Samples processed concurrently (default: %(default)s).",
    )
    runtime.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    return parser


def get_parser_diamond_pw(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure all-pairs protein search and preflight.

    Parameters
    ----------
    parser : ArgumentParser, optional
        Parent subparser collection.

    Returns
    -------
    ArgumentParser
        Configured command.

    Raises
    ------
    argparse.ArgumentError
        If registration conflicts with another command.
    """
    parser = command_parser(
        parser,
        "diamond-pw",
        "Validate protein IDs and run all-pairs DIAMOND BLASTP.",
        usage="twig diamond-pw -i TSV [-o DIR] [options] | twig diamond-pw -o DIR --status",
        epilog=dedent(r"""
            Examples
            --------
              twig diamond-pw \
                -i samples.tsv \
                --check-only

              twig diamond-pw \
                -i samples.tsv \
                -o search/ \
                --jobs 4 \
                --threads 8

              twig diamond-pw \
                -i expanded.tsv \
                --extend-from search/ \
                -o search-v2/ \
                --plan

              twig diamond-pw \
                -o search/ \
                --status

            Workflow and output files
              https://eaton-lab.org/twig/search/
        """),
    )
    parser.description = _command_outline(
        "search proteins across samples with DIAMOND",
        "Pass the sample sheet written by twig ingest. Twig runs DIAMOND "
        "blastp in both directions between assemblies and within each "
        "assembly by default (N^2 searches).",
        "Twig uses --more-sensitive with an E-value cutoff of 0.001. "
        "DIAMOND applies its target limit per query protein in each target "
        "assembly. The hit tables store query IDs, target IDs and bit scores.",
        "Each haplotype of a phased sample is searched as its own assembly.",
        "Pass the completed search directory to twig families. Use the same "
        "output directory and settings to resume an interrupted search.",
    )
    io = parser.add_argument_group("Input and output")
    search = parser.add_argument_group("DIAMOND search")
    runtime = parser.add_argument_group("Execution and cache")
    io.add_argument(
        "-i",
        "--samples",
        type=Path,
        help="Sample sheet written by twig ingest.",
        metavar="TSV",
    )
    io.add_argument(
        "-o",
        "--outdir",
        type=Path,
        default=Path("blast"),
        help="Write hit tables, inventory.tsv and search.json (default: %(default)s/).",
        metavar="DIR",
    )
    io.add_argument(
        "--extend-from",
        type=Path,
        metavar="DIR",
        help="Reuse verified pairs from a completed search in a new directory.",
    )
    mode = io.add_mutually_exclusive_group()
    mode.add_argument(
        "--plan",
        action="store_true",
        help="Preview a new search, resume, or extension. Check the DIAMOND version and report reusable and pending pairs without running BLASTP or writing output.",
    )
    mode.add_argument(
        "--check-only",
        action="store_true",
        help="Validate sample and protein IDs. Print protein counts and SHA-256 digests. No DIAMOND executable or search directory needed.",
    )
    mode.add_argument(
        "--slurm-init",
        nargs="*",
        metavar="KEY=VALUE",
        help="Freeze the inventory and pair batches, then write and validate a Slurm template.",
    )
    mode.add_argument(
        "--batch",
        type=int,
        metavar="ID",
        help="Run or resume one batch of an initialized Slurm search.",
    )
    mode.add_argument(
        "--finalize",
        action="store_true",
        help="Report pair progress and publish search.json once every Slurm batch succeeds.",
    )
    mode.add_argument(
        "--status",
        action="store_true",
        help="Read Slurm search progress without publishing results.",
    )
    runtime.add_argument(
        "--batches",
        type=int,
        metavar="N",
        help="Maximum number of target batches for --slurm-init (default: 64).",
    )
    search.add_argument(
        "-e",
        "--evalue",
        type=float,
        default=0.001,
        help="Maximum DIAMOND hit E-value (default: %(default)s).",
    )
    search.add_argument(
        "-m",
        "--min-bitscore",
        type=float,
        help="Pass a minimum bit score to DIAMOND --min-score in place of --evalue.",
    )
    search.add_argument(
        "-k",
        "--max-target-seqs",
        type=int,
        metavar="N",
        help="Target proteins per query per sample (DIAMOND default: 25). Use 0 for unlimited.",
    )
    runtime.add_argument(
        "-t",
        "--threads",
        type=int,
        default=4,
        help="DIAMOND threads per search (default: %(default)s).",
    )
    runtime.add_argument(
        "-j",
        "--jobs",
        type=int,
        default=1,
        help="Concurrent searches (default: %(default)s). Total search threads are jobs times threads.",
        metavar="N",
    )
    runtime.add_argument(
        "--stall-minutes",
        type=int,
        default=30,
        metavar="N",
        help="Stop and retry a DIAMOND search (twice) that uses no CPU for N minutes; 0 disables (default: %(default)s).",
    )
    _add_tmpdir(runtime)
    runtime.add_argument(
        "-d",
        "--dbdir",
        type=Path,
        help="DIAMOND database cache directory (default: databases/ under the output directory).",
        metavar="DIR",
    )
    search.add_argument(
        "-n",
        "--no-self",
        action="store_true",
        help="Omit within-sample searches. Twig families requires them.",
    )
    runtime.add_argument(
        "-f", "--force", action="store_true", help="Rebuild cached DIAMOND databases."
    )
    runtime.add_argument(
        "--binary",
        type=Path,
        help="DIAMOND executable (default: diamond on PATH, then the Python environment).",
        metavar="EXE",
    )
    return parser


def get_parser_families(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure protein-family inference from a completed search.

    Parameters
    ----------
    parser : ArgumentParser, optional
        Parent subparser collection.

    Returns
    -------
    ArgumentParser
        Configured command.

    Raises
    ------
    argparse.ArgumentError
        If registration conflicts with another command.
    """
    parser = command_parser(
        parser,
        "families",
        "Cluster an all-pairs DIAMOND search into protein families with MCL.",
        usage="twig families -i DIR -o DIR [options]",
        epilog=dedent(r"""
            Examples
            --------
              twig families \
                -i search/ \
                -o families/

              twig families \
                -i search/ \
                -o families-geometric/ \
                --scoring geometric-rbh

            Search directory
              Keep search.json, inventory.tsv and every hits-I-J.tsv.gz together.
              The inventory maps the numeric hit IDs back to each sample's proteins.

            Workflow and output files
              https://eaton-lab.org/twig/families/
        """),
    )
    parser.description = _command_outline(
        "cluster proteins into families with MCL",
        "Start with a completed twig diamond-pw search that includes "
        "within-sample searches. Twig normalizes DIAMOND bit scores and uses "
        "reciprocal best hits to set thresholds for the graph that MCL clusters.",
        "The default pair-fit scoring estimates a length correction for each "
        "ordered sample pair. For phased inputs Twig pools assembly hits by "
        "sample before scoring and preserves assembly IDs. MCL inflation defaults to 1.2.",
        "Use memberships.tsv with twig prepare --groups. It includes "
        "unassigned proteins with a blank family ID.",
    )
    io = parser.add_argument_group("Input and output")
    scoring = parser.add_argument_group("Family clustering")
    runtime = parser.add_argument_group("Execution")
    io.add_argument(
        "-i",
        "--search",
        "-s",
        type=Path,
        required=True,
        help="Completed twig diamond-pw directory.",
        metavar="DIR",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Write memberships.tsv, twig-families.json and unassigned.tsv.",
        metavar="DIR",
    )
    scoring.add_argument(
        "--scoring",
        choices=("pair-fit", "geometric-rbh"),
        default="pair-fit",
        metavar="MODE",
        help="Bit-score scaling (default: %(default)s). geometric-rbh divides by the geometric mean of the two protein lengths.",
    )
    scoring.add_argument(
        "--inflation",
        type=float,
        default=1.2,
        help="MCL inflation (default: %(default)s). Higher values favor smaller families.",
    )
    runtime.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Workers for score blocks and MCL (default: %(default)s).",
    )
    runtime.add_argument(
        "--mcl",
        default="mcl",
        help="MCL executable (default: %(default)s on PATH).",
        metavar="EXE",
    )
    return parser


def get_parser_families_refine(
    parser: ArgumentParser | None = None,
) -> ArgumentParser:
    """Configure global MCL inflation calibration.

    Parameters
    ----------
    parser : ArgumentParser, optional
        Parent subparser collection.

    Returns
    -------
    ArgumentParser
        Configured command.

    Raises
    ------
    argparse.ArgumentError
        If registration conflicts with another command.
    """
    parser = command_parser(
        parser,
        "families-refine",
        "Compare family partitions and suggest alignment groups.",
        usage="twig families-refine -i DIR -o DIR [options]",
        epilog=dedent(r"""
            Examples
            --------
              twig families-refine \
                -i search/ \
                -f families/ \
                -o calibration/ \
                --min-samples 6

              twig families-refine \
                -i prepared/ \
                -o refined/ \
                --study-design study.tsv \
                --inflation 1.1 1.4 1.8 2.5 \
                --threads 4

            Study design
              Give one named contrast per row and comma-separated sample IDs.
              Terminal mode includes the other focal samples among relatives.
              Ancestral mode omits them from both hit pools. Focal samples may
              recur in different contrasts. All copies stay in the family.

            Cross-clade comparison groups
              A and B are focal samples. Each uses the other and C,D as
              relatives. Remaining samples supply the distant comparisons.
              Alternatively pass four protein IDs per row in --hgt-cases.

            Workflow and output files
              https://eaton-lab.org/twig/families-refine/
        """),
    )
    parser.description = _command_outline(
        "refine alignment groups within MCL families",
        "Compare alternative partitions of one verified search graph. The original families remain the baseline and are always included.",
        "Inspect large-family splits within their original boundaries. Use prepared neighborhoods to compare paralogs and test nested recipient groups. Co-clustering cannot establish HGT.",
        "Recommendations are advisory. This command never replaces memberships, runs DIAMOND or changes filtering settings.",
    )
    io = parser.add_argument_group("Input and output")
    io.add_argument(
        "-i",
        "--search",
        type=Path,
        required=True,
        metavar="DIR",
        help="Search directory, or a prepared directory with linked inputs.",
    )
    io.add_argument(
        "-f",
        "--families",
        type=Path,
        metavar="DIR",
        help="Original families directory. Required with a search input.",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="New directory for comparisons and recommendations.",
    )
    io.add_argument(
        "-p",
        "--prepared",
        type=Path,
        metavar="DIR",
        help="Matching twig prepare output with native GFFs.",
    )
    _reference_option(io)
    h = io.add_mutually_exclusive_group()
    h.add_argument(
        "--study-design",
        type=Path,
        metavar="TSV",
        help="Nested comparisons with contrast, mode, focal and relatives columns.",
    )
    h.add_argument(
        "--hgt-group",
        action="append",
        metavar="FOCAL=RELATIVES",
        help="Repeat for disjoint focal sets. Requires prepared genomic maps.",
    )
    h.add_argument(
        "--hgt-cases",
        type=Path,
        metavar="TSV",
        help="Comparison sets with query, distant, native and relative columns.",
    )
    grid = parser.add_argument_group("Calibration")
    grid.add_argument(
        "--inflation",
        type=float,
        nargs="+",
        default=[1.1, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5],
        metavar="I",
        help="MCL grid (default: %(default)s).",
    )
    grid.add_argument(
        "--min-samples",
        type=int,
        default=2,
        help="Samples per eligible group (default: %(default)s).",
    )
    grid.add_argument(
        "--large",
        type=int,
        default=101,
        help="Minimum parent size for split advice (default: %(default)s proteins).",
    )
    grid.add_argument(
        "--min-retained",
        type=float,
        default=0.8,
        help="Required copy and available conserved-link retention for splits (default: %(default)s).",
    )
    exe = parser.add_argument_group("Execution")
    exe.add_argument(
        "--reuse",
        type=Path,
        metavar="DIR",
        help="Reuse matching partitions from a prior calibration.",
    )
    exe.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Threads for graph construction and each sequential MCL run.",
    )
    exe.add_argument(
        "--mcl",
        default="mcl",
        metavar="EXE",
        help="MCL executable (default: %(default)s).",
    )
    return parser


def get_parser_consensus_fasta(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for consensus-fasta tool."""
    KWARGS = dict(
        prog="consensus-fasta",
        usage="twig consensus-fasta -i ALIGN.fa -o CONS.fa [options]",
        help="write a consensus sequence from an aligned AA or CDS fasta",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | consensus-fasta: write one consensus sequence from an alignment
            -------------------------------------------------------------------
            | Reads an aligned AA or CDS fasta, computes a per-column consensus,
            | and writes one FASTA record to output.
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            $ twig consensus-fasta -i MSA.fa -o consensus.fa
            $ twig consensus-fasta -i MSA.fa -o consensus.fa -n geneA_consensus
            $ twig consensus-fasta -i MSA.fa -o consensus.fa -a N -m 0.6
            $ twig consensus-fasta -i MSA.fa -o consensus.fa --ignore-chars '-?.NnXx'
        """),
    )

    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    io = parser.add_argument_group("Input/Output")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="input aligned fasta (AA or CDS)",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="path",
        required=True,
        help="output fasta containing one consensus sequence",
    )

    opts = parser.add_argument_group("Consensus")
    opts.add_argument(
        "-n",
        "--name",
        type=str,
        metavar="str",
        default="consensus",
        help="header name for consensus sequence [%(default)s]",
    )
    opts.add_argument(
        "-a",
        "--ambiguous-char",
        type=str,
        metavar="char",
        default=None,
        help="character used for ties/no-data/low-support (default: auto N or X)",
    )
    opts.add_argument(
        "-m",
        "--min-majority",
        type=float,
        metavar="float",
        default=0.5,
        help="minimum top-character fraction required at a site [%(default)s]",
    )
    opts.add_argument(
        "--ignore-chars",
        type=str,
        metavar="str",
        default="-?.NnXx",
        help="characters ignored when voting consensus [%(default)s]",
    )

    runtime = parser.add_argument_group("Runtime")
    runtime.add_argument(
        "-f", "--force", action="store_true", help="overwrite existing output file"
    )
    runtime.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    return parser


def get_parser_format_fasta(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for format-fasta tool."""
    KWARGS = dict(
        prog="format-fasta",
        usage="twig format-fasta FASTA [options]",
        help="Sort, filter or relabel FASTA records",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | format-fasta: sort/filter/subset/relabel/modify headers or seqs |
            -------------------------------------------------------------------
            | This tool is used to modify a fasta file by performing one or   |
            | more of the following operations in order: (1) sorting; (2)     |
            | filtering; (3) sub-selecting; (4) relabeling; and (5) modifying |
            | headers and sequences. A modified fasta is written to STDOUT.   |
            | A subset of sequences/scaffolds can be returned in any order    |
            | with --subset-idx or --subset-names but note that --sort-alpha  |
            | or --sort-len override the ordering. This tool can be useful    |
            | for modifying genome fasta files or CDS or PEP sequence files.  |
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            # operations on genome scaffolds
            $ twig format-fasta GENOME --subset 3 --relabel-list A B C > genome.fa
            $ twig format-fasta GENOME --subset-idx 1 2 3 --relabel-prefix-idx A_ > subgenomeA.fa
            $ twig format-fasta GENOME --subset-names Chr1 Chr2 --relabel-list chromosome_1 chromosome_2 > genome.fa
            $ twig format-fasta GENOME --sort-len --subset 8 --max-width 80 > chromosomes.fa

            # operations on sequences (e.g., cds, pep)
            $ twig format-fasta FA --relabel-prefix-idx spp --map NAME.map.tsv > NAME.fa
            $ twig format-fasta FA --sort-len --min-len 200 --subset 50 > NAME.fa
            $ twig format-fasta FA --max-width 80 --unmask > NAME.fa

            # complex operations: select sequences from a subset of scaffolds
            $ ids=$(twig format-gff GFF --subset-names Chr1 --features mRNA --to ids)
            $ twig format-fasta FA --subset-names $ids > Chr1.pep.fa
        """),
    )

    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    # add arguments
    order = parser.add_argument_group("Sorting and selection")
    labels = parser.add_argument_group("Sequence labels")
    seq = parser.add_argument_group("Sequence output")
    parser.add_argument("fasta", type=Path, help="a fasta sequence file (can be .gz)")

    sort_options = order.add_mutually_exclusive_group()
    sort_options.add_argument(
        "--sort-alpha",
        action="store_true",
        help="sort chromosomes by name alphanumerically",
    )
    sort_options.add_argument(
        "--sort-len",
        action="store_true",
        help="sort chromosomes by length (longest to shortest)",
    )

    relabel_options = labels.add_mutually_exclusive_group()
    relabel_options.add_argument(
        "--relabel-prefix",
        type=str,
        metavar="str",
        default="",
        help="Prepend a prefix to each sequence ID.",
    )
    relabel_options.add_argument(
        "--relabel-prefix-idx",
        type=str,
        metavar="str",
        default="",
        help="Replace IDs with a prefix and an incrementing number.",
    )
    relabel_options.add_argument(
        "--relabel-list",
        type=str,
        metavar="str",
        nargs="+",
        help="Replace IDs with the supplied names, in order.",
    )
    # relabel_options.add_argument("--relabel-from-map", type=str, metavar="str", nargs="+", help="Replace IDs with the supplied names, in order.")
    labels.add_argument(
        "--map",
        type=Path,
        metavar="Path",
        default=None,
        help="Write the original headers and new labels to a TSV.",
    )

    sub_options = order.add_mutually_exclusive_group()
    sub_options.add_argument(
        "--subset",
        type=int,
        metavar="int",
        default=None,
        help="subselect the first N sequences after optional sorting",
    )
    sub_options.add_argument(
        "--subset-idx",
        type=int,
        metavar="int",
        nargs="+",
        help="subselect one or more sequences by 1-based index after optional sorting",
    )
    sub_options.add_argument(
        "--subset-names",
        type=str,
        metavar="str",
        nargs="+",
        help="subselect one or more sequences by name before optional relabeling",
    )

    order.add_argument(
        "--min-len",
        type=int,
        metavar="int",
        default=None,
        help="Exclude sequences shorter than this length.",
    )
    seq.add_argument(
        "--max-width",
        type=int,
        metavar="int",
        default=None,
        help="write sequences with max width textwrapping (e.g., 80)",
    )
    seq.add_argument(
        "--unmask",
        action="store_true",
        help="convert any soft-masked sequences to upper case",
    )
    seq.add_argument(
        "--revcomp",
        action="store_true",
        help="reverse complement DNA sequences, or reverse AA sequences",
    )

    # compress?
    parser.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "EXCEPTION"],
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, INFO, WARNING, ERROR; default=INFO)",
    )
    return parser


def get_parser_format_gff(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for format-gff tool."""
    KWARGS = dict(
        prog="format-gff",
        # usage="%(prog)s fasta [options]",
        usage="twig format-gff GFF [options]",
        help="Filter or relabel GFF features and scaffolds",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | format-gff: filter/relabel genome annotation table              |
            -------------------------------------------------------------------
            | This tool is used to ...
            -------------------------------------------------------------------
        """),
        epilog=dedent(r"""
            Examples
            --------
            # select a subset of scaffolds by name
            $ twig format-gff GFF --subset-names Chr1 > Chr1.gff

            # sort scaffolds by length and select first 10
            $ twig format-gff GFF --sort-len --subset 10 > Chr1-10.gff

            # relabel sorted scaffold names using str subst, save map of old names to new
            $ twig format-gff GFF --sort-len --relabel {idx}_Chr{sidx}.{gidx} --relabel-map scaff-map.tsv > relabeled.gff

            # filter to include only gene features
            $ twig format-gff GFF --features gene > genes.gff

            # subset to genes on Chr1, keep only ID attrs, and relabel IDs with spp prefix
            $ twig format-gff GFF --subset-names Chr1 --features gene --attrs ID --relabel-ids spp_{id} > relabeled.gff

            # export GFF data to bed format and remove overlapping/duplicate features
            $ twig format-gff GFF --subset-names Chr1 --features mRNA --to bed --filter-duplicates > Chr1-transcripts.bed

            # get all sequence IDs of mRNAs on Chr1
            $ twig format-gff GFF --subset-names Chr1 --features mRNA --attrs ID --to ids > Chr1-ids.txt
        """),
    )

    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    # add arguments
    select = parser.add_argument_group("Scaffold and feature selection")
    labels = parser.add_argument_group("Scaffold and feature labels")
    output = parser.add_argument_group("Output")
    parser.add_argument(
        "GFF", type=Path, help="a gff/gtf annotation table (can be .gz)"
    )

    sort_options = select.add_mutually_exclusive_group()
    sort_options.add_argument(
        "--sort-alpha",
        action="store_true",
        help="sort scaffolds by name alphanumerically",
    )
    sort_options.add_argument(
        "--sort-len",
        action="store_true",
        help="sort scaffolds by length (longest to shortest)",
    )

    # relabel scaffolds. If you relabel in GFF you need to relabel same way in FA file using format-fasta --relabel-map MAP
    relabel_options = labels.add_mutually_exclusive_group()
    relabel_options.add_argument(
        "--relabel",
        type=str,
        metavar="str",
        default="",
        help=r"relabel scaffs using str subst w/ {scaff},{sidx}. Applies after sorting/subset",
    )
    relabel_options.add_argument(
        "--relabel-names",
        type=str,
        metavar="str",
        default="",
        help=r"relabel scaffs with list of new names. Applies after sorting/subset",
    )
    relabel_options.add_argument(
        "--relabel-map",
        type=str,
        metavar="str",
        default="",
        help=r"optional path to write tsv mapping old scaff names to new",
    )

    # select a subset of scaffolds
    sub_options = select.add_mutually_exclusive_group()
    sub_options.add_argument(
        "--subset",
        type=int,
        metavar="int",
        default=None,
        help="subselect the first N scaffolds. Applies after sorting",
    )
    sub_options.add_argument(
        "--subset-idx",
        type=int,
        metavar="int",
        nargs="+",
        help="subselect one or more scaffolds by 1-based index. Applies after sorting",
    )
    sub_options.add_argument(
        "--subset-names",
        type=str,
        metavar="str",
        nargs="+",
        help="subselect one or more scaffolds by name. Applies before relabeling/sorting",
    )

    select.add_argument(
        "--features",
        type=str,
        metavar="str",
        nargs="+",
        help="subselect one or more features (e.g., gene) to keep (default=all)",
    )
    select.add_argument(
        "--attrs",
        type=str,
        metavar="str",
        nargs="+",
        help="subselect one or more attributes (e.g., ID) to keep (default=all)",
    )

    # relabel IDs. If you relabel in GFF you need to relabel same way in PEP, CDS files using format-fasta --relabel-map MAP
    labels.add_argument(
        "--relabel-ids",
        type=str,
        metavar="str",
        default="",
        help=r"relabel attr IDs using str subst w/ {scaff},{sidx},{gidx},{idx},{type}",
    )
    labels.add_argument(
        "--relabel-ids-map",
        type=str,
        metavar="str",
        default="",
        help=r"optional path to write tsv mapping old IDS to new",
    )

    output.add_argument(
        "--exclude-comments",
        action="store_true",
        help="exclude comments from the output",
    )
    output.add_argument(
        "--add-to-comments",
        action="store_true",
        help="add this cmd to comments section",
    )
    select.add_argument(
        "--filter-duplicates",
        action="store_true",
        help="keep only the highest score, or first, of duplicates coordinate features",
    )

    output.add_argument(
        "--to",
        type=str,
        metavar="{gff, bed, ids}",
        default="gff",
        help="output format (default=gff)",
    )
    # export_options.add_argument("--to-gff2", action="store_true", help="write BED format selected features")
    # export_options.add_argument("--to-gff3", action="store_true", help="write BED format selected features")
    # export_options.add_argument("--to-gtf", action="store_true", help="write BED format selected features")

    parser.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "EXCEPTION"],
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, INFO, WARNING, ERROR; default=INFO)",
    )
    return parser


def get_parser_genome_table(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    kwargs = dict(
        prog="genome-table",
        usage="twig genome-table FA [GFF] [options]",
        help="Report scaffold lengths and optional gene counts",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | genome-table: get table of chrom/scaff [names, lengths, ngenes] |
            -------------------------------------------------------------------
            | Parses the genome fasta (and annotation) files to extract       |
            | scaffold names, lengths, and gene numbers and write as a tsv    |
            | to stdout. This table is useful for downstream analysis such as |
            | dotplots and other synteny analyses. If an annotation file is   |
            | not provided then only names and lengths are extracted. Options |
            | can be used to sort and/or subselect scaffolds for inclusion.   |
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            $ twig genome-table FA > genome.info.tsv
            $ twig genome-table FA GFF > genome.info.tsv
            $ twig genome-table FA GFF --sort-len --subset 8 > genome.info.tsv
            $ twig genome-table FA GFF --subset-names chr1 chr2 > genome.info.tsv
        """),
    )

    # create parser or connect as subparser to cli parser
    if parser:
        kwargs["name"] = kwargs.pop("prog")
        parser = parser.add_parser(**kwargs)
    else:
        kwargs.pop("help")
        parser = ArgumentParser(**kwargs)

    # add arguments
    parser.add_argument("genome", type=Path, help="fasta genome sequence (can be .gz)")
    parser.add_argument(
        "annotation",
        type=Path,
        nargs="?",
        default=None,
        help="gff annotation file (optional; can be .gz)",
    )
    sort_options = parser.add_mutually_exclusive_group()
    sort_options.add_argument(
        "--sort-alpha",
        action="store_true",
        help="sort chromosomes by name alphanumerically",
    )
    sort_options.add_argument(
        "--sort-len", action="store_true", help="sort chromosomes by length"
    )
    # parser.add_argument("--subset", type=int, metavar="int", default=None, help="write only the first N scaffolds after sorting")
    sub_options = parser.add_mutually_exclusive_group()
    sub_options.add_argument(
        "--subset",
        type=int,
        metavar="int",
        default=None,
        help="subselect the first N scaffolds after optional sorting",
    )
    sub_options.add_argument(
        "--subset-idx",
        type=int,
        metavar="int",
        nargs="+",
        help="subselect one or more scaffolds by 1-based index after optional sorting",
    )
    sub_options.add_argument(
        "--subset-names",
        type=str,
        metavar="str",
        nargs="+",
        help="subselect one or more scaffolds by name",
    )

    parser.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "EXCEPTION"],
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, INFO, WARNING, ERROR; default=INFO)",
    )
    return parser


def get_parser_align_pre(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure fragment trimming and isoform selection for one CDS family.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Optional registry for the Twig CLI.

    Returns
    -------
    argparse.ArgumentParser
        Parser with direct pretrim, evidence and parent-grouping options.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    parser = command_parser(
        parser,
        "align-pre",
        "Trim weakly supported CDS fragments and choose isoform representatives.",
        usage="twig align-pre -i CDS -o OUT.nt.fa [options]",
        epilog=dedent(r"""
            Examples
            --------
              twig align-pre -i input.cds.fa -o pre.nt.fa
              twig align-pre -i input.cds.fa -o trial.nt.fa \
                --trim-method homolog-blocks --fragment-policy reviewed \
                --isoform-parent-map parents.tsv --prepared prepared

            Guide
              https://eaton-lab.org/twig/macse-prep/
        """),
    )
    parser.description = _command_outline(
        "align-pre: trim CDS and choose isoform representatives",
        "Run on one family after twig prepare and before twig align-cds. "
        "For a full run, twig align calls this step for each eligible family.",
        "Homolog-blocks uses evidence from other assemblies to trim poorly supported "
        "sequence. For MACSE pretrimming, use --trim-method macse.",
    )

    io = parser.add_argument_group("Input/Output")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="input CDS fasta (aligned or unaligned)",
    )
    io.add_argument(
        "-o",
        "--outpath",
        type=Path,
        metavar="path",
        required=True,
        help="output path for retained nucleotide fasta",
    )
    io.add_argument(
        "-e",
        "--exclude",
        type=str,
        metavar="str",
        nargs="*",
        help="exclude names matching one or more regex patterns",
    )
    io.add_argument(
        "-s",
        "--subsample",
        type=str,
        metavar="str",
        nargs="*",
        help="keep only names matching one or more regex patterns",
    )

    trim = parser.add_argument_group("Fragment trimming")
    trim.add_argument(
        "--trim-method",
        choices=("macse", "homolog-blocks"),
        default=None,
        help="Fragment trimmer (default: homolog-blocks). Homolog-blocks uses DIAMOND hits from other assemblies.",
    )
    trim.add_argument(
        "--prepared",
        type=Path,
        metavar="DIR",
        help="Optional sample and external reference evidence for homolog-blocks.",
    )
    trim.add_argument("--locus-evidence", type=Path, help=SUPPRESS)
    trim.add_argument(
        "--fragment-policy",
        choices=["original", "reviewed", "reviewed-short"],
        default=None,
        help="Homolog-blocks mask policy (default: reviewed). Experimental reviewed-short also trims short, stop-associated intervals with strong independent flanks. Terminal proposals otherwise remain advisory.",
    )
    trim.add_argument(
        "--hit-cache",
        type=Path,
        metavar="DIR",
        help="Reuse verified DIAMOND tracebacks for homolog-blocks [off by default].",
    )
    trim.add_argument(
        "--reuse-identical-cds",
        action="store_true",
        help="Trim each identical CDS once per sample and mapped parent [off by default]. Requires MACSE trimming and --isoform-parent-map.",
    )
    trim.add_argument(
        "--reference-cache",
        type=Path,
        metavar="DIR",
        help="DIAMOND reference index directory for homolog-blocks [default: .twig-reference-cache beside the output].",
    )
    trim.add_argument(
        "-A",
        "--skip-macse-trim",
        action="store_true",
        help="Skip MACSE trimming and use existing .trim_info if available [off by default].",
    )
    trim.add_argument(
        "-hf",
        "--min-homology-full",
        type=float,
        metavar="float",
        default=0.1,
        help="min full-length homology required to keep a sequence [%(default)s]",
    )
    trim.add_argument(
        "-hi",
        "--min-homology-internal",
        type=float,
        metavar="float",
        default=0.5,
        help="min internal homology required to keep a sequence [%(default)s]",
    )
    trim.add_argument(
        "-hc",
        "--min-homology-coverage",
        type=int,
        metavar="int",
        default=3,
        help="Homology quorum (distinct peer assemblies with homolog-blocks) [%(default)s].",
    )
    trim.add_argument(
        "-ti",
        "--min-trim-length-homology-internal",
        type=int,
        metavar="int",
        default=50,
        help="Minimum internal low-homology interval length in nt [%(default)s].",
    )
    trim.add_argument(
        "-te",
        "--min-trim-length-homology-external",
        type=int,
        metavar="int",
        default=50,
        help="Minimum terminal low-homology interval length in nt [%(default)s].",
    )
    trim.add_argument(
        "-mm",
        "--mem-length",
        type=int,
        metavar="int",
        default=6,
        help="Amino-acid anchor length for homology evidence [%(default)s].",
    )

    pruning = parser.add_argument_group("Isoform Pruning and Scope")
    pruning.add_argument(
        "-x",
        "--isoform-group-split",
        metavar=("str", "int"),
        nargs=2,
        default=None,
        help="global grouping rule: split names on <delim>; keep text left of idx-th delimiter",
    )
    pruning.add_argument(
        "-X",
        "--isoform-group-rules",
        type=Path,
        metavar="path",
        help=r"per-assembly TSV (<assembly> <delim> <idx>); group by text left of that idx-th delimiter",
    )
    pruning.add_argument(
        "--isoform-naming-rules",
        type=Path,
        metavar="path",
        help="TSV with assembly/pattern columns; full-match source protein IDs using a named gene capture",
    )
    pruning.add_argument(
        "--isoform-parent-map",
        type=Path,
        metavar="path",
        help="TSV with protein_id, assembly, contig, and gene_id columns; keep unmapped IDs separate",
    )
    pruning.add_argument(
        "-d",
        "--assembly-delim",
        type=str,
        metavar="str",
        help="optional assembly-scope delimiter before isoform grouping; affects per-assembly grouping only",
    )
    pruning.add_argument(
        "-di",
        "--assembly-delim-idxs",
        type=int,
        metavar="int",
        nargs="+",
        default=[0],
        help="token indices used to build assembly scope keys after --assembly-delim split",
    )
    pruning.add_argument(
        "-dj",
        "--assembly-delim-join",
        type=str,
        metavar="str",
        default="-",
        help="join string for assembly scope keys (used only when --assembly-delim is set)",
    )
    pruning.add_argument(
        "-ml",
        "--min-retained-nt-length",
        type=int,
        metavar="int",
        default=0,
        help="exclude retained isoform reps shorter than this nt length [%(default)s]",
    )
    pruning.add_argument(
        "-mc",
        "--min-retained-seqs",
        type=int,
        metavar="int",
        default=0,
        help="write output only if this many sequences remain after isoform pruning [%(default)s]",
    )

    runtime = parser.add_argument_group("Runtime")
    runtime.add_argument(
        "-v", "--verbose", action="store_true", help="print MACSE progress to stderr"
    )
    runtime.add_argument(
        "-f", "--force", action="store_true", help="overwrite existing output files"
    )
    runtime.add_argument(
        "-k", "--keep", action="store_true", help="keep temporary files for debugging"
    )
    runtime.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    return parser


def get_parser_align(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure the family alignment workflow.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Optional registry for the main command.

    Returns
    -------
    argparse.ArgumentParser
        Parser accepting prepared groups, a new output directory and execution limits.

    Raises
    ------
    argparse.ArgumentError
        If already registered.
    """
    from twig.seqlab.align_settings import _PRESETS

    parser = command_parser(
        parser,
        "align",
        "Align coding sequences by family and record which copies pass filtering.",
        usage="twig align -i DIR -o DIR [options] | twig align -o DIR --status",
        epilog=dedent(r"""
            Examples
            --------
              twig align \
                -i prepared/ \
                -o baseline/

              twig align \
                -i prepared/ \
                -o guided/ \
                --family-calibration calibrated/

              twig align \
                -i prepared/ \
                -o legacy/ \
                --preset macse

              twig align \
                -i prepared/ \
                -o tuned/ \
                --settings calibration/

              twig align \
                -i prepared/ \
                -o specific-profile/ \
                --settings calibration/settings/profile-02.json

              twig align \
                -o aligned/ \
                --status

            Workflow and profile settings
              https://eaton-lab.org/twig/align/
        """),
    )
    parser.description = _command_outline(
        "align coding sequences across gene families",
        "Run after twig prepare and optional twig align-calibrate. "
        "Pass the alignments to twig tree-infer directly or inspect them in twig review first.",
        "The default hybrid preset uses reviewed homolog-blocks to trim CDS, "
        "MAFFT for intact copies, and MACSE for uncertain copies or "
        "families with an inadequate backbone. Twig uses trimAl and "
        "rechecks sample coverage.",
        "With copy evidence, Twig screens transcript switches before isoform "
        "selection and withholds strong candidates. See locus-inputs/copy-switches.tsv.",
        "Inspect families.tsv and copies.tsv for alignment outcomes.",
    )
    io = parser.add_argument_group("Input and output")
    scientific = parser.add_argument_group("Alignment profile")
    runtime = parser.add_argument_group("Execution")
    io.add_argument(
        "-i",
        "--prepared",
        type=Path,
        help="Completed twig prepare directory. Required when creating a project.",
        metavar="DIR",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Alignment project directory. Choose a new directory to start a run.",
        metavar="DIR",
    )
    _reference_option(io)
    scientific.add_argument(
        "--split-copies",
        action="store_true",
        help="Align supported candidate copies separately using native neighborhoods or --reference-map. Default keeps the parent family.",
    )
    scientific.add_argument(
        "--core-first",
        action="store_true",
        help="With --split-copies, recheck alternative frames after representative selection, align supported copies first and screen additions against the fixed core. See core-audit.tsv for placement and coverage warnings (experimental, default off).",
    )
    scientific.add_argument(
        "--add-after-core",
        nargs="+",
        metavar="SAMPLE",
        help="Hold these exact study sample IDs for --core-first profile addition (default: none).",
    )
    scientific.add_argument(
        "--core-min-overlap",
        type=float,
        metavar="FRACTION",
        help="Require this fraction of both the informative core and the query for additions (default: 0.5).",
    )
    scientific.add_argument(
        "--core-min-identity",
        type=float,
        metavar="FRACTION",
        help="Minimum amino acid identity to the shared core consensus for additions (default: 0.4).",
    )
    selection = io.add_mutually_exclusive_group()
    selection.add_argument(
        "--groups",
        nargs="+",
        help="Exact eligible group IDs (default: all eligible families).",
        metavar="ID",
    )
    selection.add_argument(
        "--group-range",
        metavar="START:END",
        help="Select eligible OG IDs by their numeric suffix, including both endpoints.",
    )
    selection.add_argument(
        "--batch",
        type=int,
        metavar="ID",
        help="Select one zero-based batch from the prepared eligible work list.",
    )
    scientific.add_argument(
        "--selection-copy-mask",
        nargs="?",
        const=True,
        default=False,
        choices=("indels",),
        metavar="indels",
        help="Mask unstable codons in separate selection FASTAs. Use 'indels' for internal gaps only. Bare flag includes ends.",
    )
    scientific.add_argument(
        "--selection-insertions",
        nargs="?",
        const=True,
        default=False,
        choices=("boundaries", "discontinuous", "shift", "realign", "guarded", "scan"),
        metavar="MODE",
        help=(
            "Test a separate selection alignment. Expand windows (realign), protect conserved edges "
            "(guarded), or also check ungapped windows (scan). Other modes shift gaps (shift) or "
            "separate insertions by span (boundaries), run (discontinuous) or whole gap (bare flag)."
        ),
    )
    filtering = scientific.add_mutually_exclusive_group()
    filtering.add_argument(
        "--local-post",
        action="store_true",
        help="Experimental. Screen weak codon blocks after edge trimming, protecting supported lineages. Skip trimAl.",
    )
    filtering.add_argument(
        "--adaptive-post",
        action="store_true",
        help="Compare configured trimAl with skipping it per family. Rank by coverage, shared codons and occupancy.",
    )
    checks = scientific.add_mutually_exclusive_group()
    checks.add_argument(
        "--check-recovered-blocks",
        action="store_true",
        help="With --adaptive-post, trim weak recovered blocks using local amino-acid agreement.",
    )
    checks.add_argument(
        "--check-alignment-blocks",
        action="store_true",
        help="With --adaptive-post, scan the winner for weak blocks and protect signal from closely related samples.",
    )
    checks.add_argument(
        "--homology-preview",
        metavar="MODE",
        choices=(
            "insertions",
            *TERMINAL_MODES,
            "blocks",
            "copies",
            "combined",
            "paralog-insertions",
            "connected-insertions",
            "codon-confidence",
            "local-realign",
            "selection-mask",
            "paralog-blocks",
        ),
        help="Use terminals or paralog-terminals to preview ends with configured filtering. Other modes require --adaptive-post. Modes include %(choices)s.",
    )
    checks.add_argument(
        "--review-alignment-blocks",
        action="store_true",
        help="With --adaptive-post, flag divergent intervals and preview refined cuts without applying them.",
    )
    guides = scientific.add_mutually_exclusive_group()
    guides.add_argument(
        "--neighborhood-anchors",
        action="store_true",
        help="Experimental hybrid profiles from conserved native neighborhoods. Keep all parent families.",
    )
    guides.add_argument(
        "--family-calibration",
        type=Path,
        metavar="DIR",
        help="Use families-refine guides for the hybrid protein backbone. Keep one alignment per parent.",
    )
    profile = scientific.add_mutually_exclusive_group()
    profile.add_argument(
        "--preset",
        choices=tuple(_PRESETS),
        help="Use the hybrid preset (default) or MACSE pretrim and joint MACSE.",
    )
    profile.add_argument(
        "--settings",
        type=Path,
        metavar="DIR|JSON",
        help="Use the recommendation from a calibration directory or select a specific profile JSON.",
    )
    for key, unit in (
        ("copies", "retained copies"),
        ("additions", "predicted hybrid additions"),
        ("nt", "total CDS bases"),
    ):
        scientific.add_argument(
            "--defer-over-" + key,
            type=int,
            metavar="N",
            help=f"Defer before alignment when {unit} exceed N [off].",
        )
    scientific.add_argument(
        "--shared-core-warning",
        action="store_true",
        help="Write a guide-overlap advisory after pretrimming and before codon alignment (requires MAFFT).",
    )
    runtime.add_argument(
        "--resume",
        action="store_true",
        help="Verify stage outputs and evidence, then resume at the first incomplete stage.",
    )
    runtime.add_argument(
        "--resume-source",
        type=Path,
        metavar="DIR",
        help="Original Twig package directory (src/twig/) for verifying legacy runs with --resume.",
    )
    runtime.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Families to align concurrently (default: %(default)s).",
        metavar="N",
    )
    _add_tmpdir(runtime)
    runtime.add_argument(
        "--timeout",
        type=int,
        help="Wall-clock seconds per family (default: no time limit).",
    )
    distributed = runtime.add_mutually_exclusive_group()
    distributed.add_argument(
        "--slurm-init",
        nargs="*",
        metavar="KEY=VALUE",
        help="Write a Slurm batch plan and template. Validate with sbatch --test-only when available.",
    )
    distributed.add_argument(
        "--finalize",
        action="store_true",
        help="Publish tables for an initialized Slurm project after all batches finish.",
    )
    distributed.add_argument(
        "--status",
        action="store_true",
        help="Count individual family outcomes and report Slurm batch progress.",
    )
    distributed.add_argument(
        "--retry-plan",
        action="store_true",
        help="Print a TSV of unfinished families, failed stages and suggested actions.",
    )
    runtime.add_argument(
        "--enrichment-heap-gb",
        type=int,
        metavar="N",
        help="Hybrid MACSE heap per worker in GiB. On retry reuse verified pretrim.",
    )
    runtime.add_argument(
        "--enrichment-workers",
        type=int,
        metavar="N",
        help="Hybrid: parallel MACSE calls per family placing uncertain copies, one copy each.",
    )
    runtime.add_argument(
        "--retry-fallback",
        choices=["joint", "edges"],
        help="Reuse verified pretrim for joint MACSE, or verified alignment for edge-index recovery.",
    )
    runtime.add_argument(
        "--retry-from",
        type=Path,
        metavar="DIR",
        help="Use an earlier Slurm run's settings for explicit failed --groups in a new project.",
    )
    runtime.add_argument(
        "--families-per-task",
        type=int,
        metavar="N",
        help="Repack groups into Slurm tasks with at most N families each.",
    )
    return parser


def get_parser_align_calibrate(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the parser for multi-stage family alignment calibration.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Optional parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        The configured calibration parser.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    from twig.seqlab.align_settings import _PRESETS

    parser = command_parser(
        parser,
        "align-calibrate",
        "Compare scientific settings across all three family alignment stages.",
        usage="twig align-calibrate (-i DIR -o DIR | --rank-only DIR) [options]",
        epilog=dedent(r"""
            Examples
            --------
              twig align-calibrate \
                -i prepared/ \
                --workers 4 \
                -o calibration/

              twig align-calibrate \
                -i prepared/ \
                --vary align-cds.engine=hybrid,macse \
                --vary align-post.trimal-algorithm=automated1,gappyout \
                -o grid/

              twig align \
                --prepared prepared/ \
                --settings calibration/ \
                -o aligned/

            Passing the calibration directory selects its saved recommendation.
            Pass a profile JSON to select a specific profile.

            Calibration and profile settings
              https://eaton-lab.org/twig/align-calibrate/
        """),
    )
    parser.description = _command_outline(
        "align-calibrate: compare settings on an alignment panel",
        "Run optionally after twig prepare and before twig align. "
        "Test settings on a sample of eligible families.",
        "By default, tune homolog-blocks quorum, hybrid backbone sites "
        "and compare three trimAl filters, adaptive and local filtering. "
        "The default grid tests 20 profiles on four raw alignments per family.",
        "Use --vary to test settings within each engine. Read "
        "recommendation.json for overall, filter, engine and placement winners, "
        "their coverage scores and estimated serial stage times.",
    )
    io = parser.add_argument_group("Input and output")
    sampling = parser.add_argument_group("Family sampling")
    trials = parser.add_argument_group("Alignment profiles")
    runtime = parser.add_argument_group("Execution")
    source = io.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "-i",
        "--prepared",
        type=Path,
        metavar="DIR",
        help="Completed twig prepare directory.",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="DIR",
        help="New directory for trials and comparisons (required with --prepared).",
    )
    _reference_option(trials)
    source.add_argument(
        "--rank-only",
        type=Path,
        metavar="DIR",
        help="Read an existing calibration and print the ranking as JSON.",
    )
    panel = sampling.add_mutually_exclusive_group()
    panel.add_argument(
        "--groups", nargs="+", metavar="ID", help="use these eligible groups"
    )
    panel.add_argument(
        "--sample-size",
        type=int,
        metavar="N",
        help="Number of groups in the reproducible sample (default: 8).",
    )
    sampling.add_argument(
        "--seed",
        type=int,
        default=0,
        help="Seed used to rank the eligible groups (default: %(default)s).",
    )
    sampling.add_argument(
        "--max-members",
        type=int,
        default=32,
        help="Maximum members in an automatically sampled group (default: %(default)s).",
    )
    sampling.add_argument(
        "--max-cds-bases",
        type=int,
        default=3000,
        help="Maximum CDS length in bases in an automatically sampled group (default: %(default)s).",
    )
    trials.add_argument(
        "--preset",
        choices=tuple(_PRESETS),
        help="Tune the hybrid or MACSE preset (default: hybrid).",
    )
    trials.add_argument(
        "--compare-guarded",
        action="store_true",
        help="Pair each hybrid profile with guarded placement (twice as many trials).",
    )
    search = trials.add_mutually_exclusive_group()
    search.add_argument(
        "--vary",
        action="append",
        metavar="STAGE.OPTION=V1,V2",
        help="Replace the default grid. Repeat for axes to test in combination.",
    )
    search.add_argument(
        "--mem-lengths",
        type=int,
        nargs="+",
        metavar="N",
        help="MACSE pretrim anchor lengths, starting with the reference.",
    )
    search.add_argument(
        "--pretrim-grid",
        type=Path,
        metavar="TSV",
        help="MACSE pretrim settings TSV. First row is the reference. Blank cells use MACSE defaults.",
    )
    trials.add_argument(
        "--shared-codon-weight",
        type=float,
        default=0.5,
        metavar="0..1",
        help="Recommendation weight for shared codons versus occupancy (default: %(default)s).",
    )
    runtime.add_argument(
        "--workers",
        type=int,
        default=1,
        metavar="N",
        help="Independent alignment trials to run concurrently (default: %(default)s).",
    )
    return parser


def get_parser_align_roles(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure reporting and optional profile inputs for alignment roles.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection, or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser for prepared and pretrimmed CDS inputs and associated evidence.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    description = (
        "Assign alignment roles to prepared CDS copies using pretrim evidence."
    )
    parser = command_parser(parser, "align-roles", description)
    io = parser.add_argument_group("Input and output")
    evidence = parser.add_argument_group("Copy assessment")
    io.add_argument(
        "-i", "--input", type=Path, required=True, help="prepared orthogroup CDS FASTA"
    )
    io.add_argument(
        "--pre",
        type=Path,
        required=True,
        help="align-pre FASTA with its .trim_info sidecar",
    )
    io.add_argument(
        "--isoform-parent-map",
        type=Path,
        required=True,
        help="prepared parent map for the group",
    )
    evidence.add_argument(
        "--candidates",
        type=Path,
        help="additional original CDS records recovered outside the prepared group",
    )
    evidence.add_argument(
        "--evidence",
        type=Path,
        help="TSV of sequence checksums and independent model and homology assessments",
    )
    evidence.add_argument(
        "--min-internal-homology",
        type=float,
        default=0.8,
        help="backbone homology minimum (default: %(default)s)",
    )
    evidence.add_argument(
        "--min-retained-fraction",
        type=float,
        default=0.6,
        help="minimum source fraction retained for the backbone (default: %(default)s)",
    )
    io.add_argument(
        "-o",
        "--outpath",
        type=Path,
        required=True,
        help="new directory for role table and profile inputs",
    )
    return parser


def get_parser_align_rescue(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure an evidence-gated rescue trial on the default alignment.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser for prepared inputs, a baseline and its retry evidence.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    description = "Test evidence-backed additions to the original codon backbone."
    parser = command_parser(parser, "align-rescue", description)
    io = parser.add_argument_group("Input and output")
    trial = parser.add_argument_group("Rescue trial")
    coverage = parser.add_argument_group("Sample coverage")
    io.add_argument(
        "-i", "--input", type=Path, required=True, help="prepared orthogroup CDS FASTA"
    )
    io.add_argument(
        "--pre",
        type=Path,
        required=True,
        help="align-pre FASTA with its trim_info sidecar",
    )
    io.add_argument(
        "--baseline",
        type=Path,
        required=True,
        help="align-post nucleotide FASTA with its provenance directory",
    )
    io.add_argument(
        "--baseline-manifest",
        type=Path,
        help="select an align-post run if multiple manifests match the baseline",
    )
    io.add_argument(
        "--isoform-parent-map",
        type=Path,
        required=True,
        help="prepared parent map for the group",
    )
    trial.add_argument(
        "--review-all-loci",
        action="store_true",
        help="Review excluded gene parents across all samples, including represented samples",
    )
    trial.add_argument(
        "--candidates",
        type=Path,
        help="independently reviewed CDS records outside the prepared group",
    )
    trial.add_argument(
        "--evidence",
        type=Path,
        help="checksum-bound evidence TSV as used by twig align roles",
    )
    coverage.add_argument(
        "--samples",
        type=Path,
        help="coverage sample roster (default: use the baseline's archived roster)",
    )
    coverage.add_argument(
        "--min-samples-map",
        type=Path,
        help="TSV: group, min_samples, samples (names or @others).",
    )
    trial.add_argument(
        "--mafft",
        type=Path,
        help="MAFFT executable for independent intact-copy placement (default: find on PATH)",
    )
    io.add_argument(
        "-o",
        "--outpath",
        type=Path,
        required=True,
        help="new directory for the trial and decision record",
    )
    return parser


def get_parser_align_cds(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the parser for joint and backbone-based codon alignment.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Optional parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        The configured alignment parser.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    KWARGS = dict(
        prog="align-cds",
        usage="twig align-cds -i CDS -o OUT.msa.nt.fa [options]",
        help="align CDS with joint MACSE or an experimental protein backbone",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | align-cds: align homologous coding sequences
            -------------------------------------------------------------------
            | By default, MACSE jointly aligns CDS and models frameshifts.
            | The experimental hybrid engine aligns intact proteins with MAFFT,
            | projects the original codons and places uncertain copies with
            | MACSE. Supply homolog-blocks evidence to check reading frames
            | and copy quality. Inspect the engine receipt for fallback.
            | Pass the resulting nucleotide alignment to twig align-post.
            |
            | Hybrid additions default to macse. Guarded placement uses
            | protein addition only for intact copies with local support.
            | independent-local places copies against single anchors and
            | aligns similar insertions. Check for inflated alignment width.
            | With shared or checked, keep the engine JSON with the FASTA.
            | It stores private codons and their original CDS coordinates.
            | --audit-frames records peer support for missed frame changes
            | in the engine JSON without altering the alignment.
            | Inspect placements and frame markers before drawing conclusions.
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            $ twig align-cds -i CDS -o OUT.msa.nt.fa
            $ twig align-cds -i CDS -o OUT.msa.nt.fa -m 100
            $ twig align-cds -i CDS -o OUT.msa.nt.fa --seq-lr '^pseudo_' '^partial_'
            $ twig align-cds -i CDS -o OUT.msa.nt.fa --seq-lr seq_lr_patterns.txt
            $ twig align-cds -i CDS -o hybrid.fa --engine hybrid --pre-evidence pre.fa.homolog-blocks.json
            $ twig align-cds -i ADDITIONS -o OUT.msa.nt.fa --backbone BACKBONE
            $ twig align-cds -i CDS -o OUT.msa.nt.fa -v
        """),
    )
    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    io = parser.add_argument_group("Input/Output")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="input CDS fasta (aligned or unaligned)",
    )
    io.add_argument(
        "-o",
        "--outpath",
        type=Path,
        metavar="path",
        required=True,
        help="output path for aligned nucleotide fasta",
    )

    align = parser.add_argument_group("Alignment")
    align.add_argument(
        "-m",
        "--max-refine-iter",
        type=int,
        metavar="int",
        default=-1,
        help="maximum MACSE refinement iterations (-1 uses MACSE default) [%(default)s]",
    )
    align.add_argument(
        "--backbone-strategy",
        choices=("auto", "fast"),
        default="auto",
        help="MAFFT protein backbone [auto]. Fast uses one guide tree and no refinement.",
    )
    align.add_argument(
        "--backbone-min-samples",
        type=int,
        default=_HYBRID_DEFAULTS["backbone-min-samples"],
        metavar="N",
        help="Hybrid: minimum independent backbone samples [%(default)s].",
    )
    align.add_argument(
        "--backbone-min-sites",
        type=int,
        default=_HYBRID_DEFAULTS["backbone-min-sites"],
        metavar="N",
        help="Hybrid: supported amino-acid positions required per row [%(default)s].",
    )
    align.add_argument(
        "--enrichment-heap-gb",
        type=int,
        default=0,
        metavar="N",
        help="MACSE Java heap in GiB for adding sequences (0 uses launcher default).",
    )
    align.add_argument(
        "--enrichment-workers",
        type=int,
        default=1,
        metavar="N",
        help="Parallel MACSE calls placing added copies on a backbone, one copy each [%(default)s].",
    )
    align.add_argument(
        "--fallback-on-enrichment-error",
        action="store_true",
        help="Hybrid only: retry a failed MACSE enrichment with joint MACSE (can be slow).",
    )
    align.add_argument(
        "--fallback-max-refine-iter",
        type=int,
        default=_HYBRID_DEFAULTS["fallback-max-refine-iter"],
        metavar="N",
        help="Hybrid: joint MACSE fallback refinement limit (-1: MACSE default).",
    )
    align.add_argument(
        "--enrichment-method",
        type=_cli_method,
        metavar="METHOD",
        default="macse",
        help="Hybrid additions [%(default)s]. See experimental methods above.",
    )
    align.add_argument(
        "--insertion-policy",
        choices=("all", "shared", "checked"),
        default="all",
        help="Independent-local [all]. Shared stores private sense codons separately. Checked also sends conflicts to MACSE.",
    )
    align.add_argument(
        "--audit-frames",
        action="store_true",
        help="Hybrid: recheck alternate frames using homolog-blocks --pre-evidence.",
    )
    align.add_argument(
        "--traceback-mb",
        type=int,
        default=0,
        metavar="MB",
        help="Local traceback limit per pair in decimal MB (0 uses 32).",
    )
    align.add_argument(
        "--engine",
        choices=["macse", "mafft-protein", "hybrid"],
        default=None,
        help="Hybrid with --pre-evidence, joint MACSE otherwise. Set explicitly to override.",
    )
    align.add_argument(
        "--pre-evidence",
        type=Path,
        metavar="JSON",
        help="checksummed homolog-blocks copy evidence for protein or hybrid alignment",
    )
    align.add_argument(
        "--backbone",
        type=Path,
        metavar="FASTA",
        help="add the input CDSs to this existing codon alignment and record the tested copies",
    )
    placement = align.add_mutually_exclusive_group()
    placement.add_argument(
        "--allow-backbone-insertions",
        action="store_true",
        help="allow additional columns while preserving the original backbone column alignment",
    )
    placement.add_argument(
        "--project-backbone",
        action="store_true",
        help="place additions with insertion columns, then export only the original backbone columns",
    )
    align.add_argument(
        "-s",
        "--seq-lr",
        type=str,
        metavar="str",
        nargs="+",
        help=(
            "designate set of 'less-reliable' seqs by name/regex or in file path"
            # .selectors passed to MACSE -seq_lr; "
            # "provide regex patterns directly or one selector-file path"
        ),
    )

    runtime = parser.add_argument_group("Runtime")
    runtime.add_argument(
        "-v", "--verbose", action="store_true", help="print MACSE progress to stderr"
    )
    runtime.add_argument(
        "-f", "--force", action="store_true", help="overwrite existing output files"
    )
    runtime.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    return parser


# def get_parser_align_post_trim(parser: ArgumentParser | None = None) -> ArgumentParser:
#     """Return a parser for relabel tool.
#     """
#     KWARGS = dict(
#         prog="align-post-trim",
#         usage="align-post-trim -i CDS [options]",
#         help="trim/filter/convert alignments",
#         formatter_class=lambda prog: RawDescriptionHelpFormatter(prog, width=120, max_help_position=120),
#         description=dedent("""
#             -------------------------------------------------------------------
#             | align-post-trim: trim aligned CDS of poorly aligned sites or seqs
#             -------------------------------------------------------------------
#             | Trims rows and columns of an alignment while retaining coding frame.
#             | Runs 'macse -prog TrimAlignment' to trim terminal CDS edges by min
#             | coverage; runs trimal on the AA translation to trim internal gappy
#             | columns and sequences with too few high quality sites; and runs
#             | terrace filter to iteratiely remove sequences with too little overlap
#             | with other sequences. The filtered alignment is written to both
#             | .nt and .aa with frameshift and stop codons masked.
#             -------------------------------------------------------------------
#         """),
#         epilog=dedent("""
#             Examples
#             --------
#             $ twig align-post-trim -i CDS -o PATH/PRE -ac 0.5
#             $ twig align-post-trim -i CDS -o PATH/PRE -t NWK -R
#             $ twig align-post-trim -i CDS -o PATH/PRE

#             # run parallel jobs on many cds files
#             $ parallel -j 10 "twig align-post-trim -i {} ..." ::: CDS/*.msa.nt.fa

#             # full pipeline
#             $ twig align-post-trim -i CDS -o TRIM    # {TRIM}
#             $ twig align-post-trim -i TRIM -o ALN    # {ALN}
#             $ twig align-post-trim -i ALN -o MSA     # {MSA}.nt.fa, {MSA}.aa.fa
#         """)
#     )

#     # create parser or connect as subparser to cli parser
#     if parser:
#         KWARGS['name'] = KWARGS.pop("prog")
#         parser = parser.add_parser(**KWARGS)
#     else:
#         KWARGS.pop("help")
#         parser = ArgumentParser(**KWARGS)

#     # path args
#     parser.add_argument("-i", "--input", type=Path, metavar="path", required=True, help="input aligned CDS")
#     parser.add_argument("-o", "--outprefix", type=Path, metavar="path", required=True, help="out prefix; creates {prefix}.nt.fa and {prefix}.aa.fa")
#     parser.add_argument("-e", "--exclude", type=str, metavar="str", nargs="*", help="optional names or glob to exclude one or more sequences")
#     parser.add_argument("-s", "--subsample", type=str, metavar="str", nargs="*", help="optional names or glob to include only a subset sequences")
#     parser.add_argument("-t", "--tree", type=Path, metavar="path", help="optional newick file to subsample genes present in tree")
#     # options
#     parser.add_argument("-mo", "--min-overlap", type=int, metavar="int", default=0, help="min sites shared by each pair of samples, else iter prune lowest [%(default)s]")
#     parser.add_argument("-ms", "--min-samples", type=int, metavar="int", default=0, help="min samples after filtering else error [%(default)s]")
#     # parser.add_argument("-ml", "--min-length", type=int, metavar="int", default=0, help="min length of non-missing sequence in a sample [%(default)s]")
#     parser.add_argument("-ac", "--aln-trim-ends-min-coverage", type=float, metavar="float", default=0.4, help="trim alignment edges to where a min percent of samples have data [%(default)s]")
#     parser.add_argument("-as", "--aln-trim-window-size", type=int, metavar="int", default=5, help="trim alignment edges using a sliding 'half_window_size' [%(default)s]")
#     parser.add_argument("-if", "--codon-int-fs", type=str, metavar="str", default="NNN", help="codon to sub for internal frame shift [NNN]")
#     parser.add_argument("-ef", "--codon-ext-fs", type=str, metavar="str", default="NNN", help="codon to sub for external frame shift [NNN]")
#     parser.add_argument("-fs", "--codon-final-stop", type=str, metavar="str", default="NNN", help="codon to sub for final stop [NNN]")
#     parser.add_argument("-is", "--codon-int-stop", type=str, metavar="str", default="NNN", help="codon to sub for internal stop [NNN]")

#     parser.add_argument("-r", "--refine-alignment", action="store_true", help="refine alignment")
#     parser.add_argument("-R", "--refine-alignment-if", action="store_true", help="refine alignment only if >=1 sequences are filtered out")
#     parser.add_argument("-ri", "--max-iter-refine-alignment", type=int, metavar="int", default=-1, help="max iterations in refine alignment [%(default)s]")

#     # others
#     parser.add_argument("-v", "--verbose", action="store_true", help="print macse progress info to stderr")
#     parser.add_argument("-f", "--force", action="store_true", help="overwrite existing result files in outdir")
#     parser.add_argument("-k", "--keep", action="store_true", help="keep tmp files (for debugging)")
#     parser.add_argument("-l", "--log-level", type=str, metavar="level", default="INFO", help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)")
#     # parser.add_argument("-L", "--log-file", type=Path, metavar="path", help="append stderr log to a file")
#     return parser


def get_parser_align_refine(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Build the optional codon boundary review command.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent command registry, or None for a standalone parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser for one pre-filter codon alignment.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    cmd = command_parser(
        parser,
        "align-refine",
        "Audit insertion boundaries and test local codon realignment.",
        usage="twig align-refine -i aligned.nt.fa -o OUT/ [--realign]",
        epilog=dedent("""\
            Examples
            --------
            twig align-refine -i aligned.nt.fa -o audit/
            twig align-refine -i aligned.nt.fa -o trial/ --realign
            twig align-post -i trial/refined.nt.fa -o trial/post
        """),
    )
    cmd.description = _command_outline(
        "align-refine  |  Experimental insertion boundary review",
        "Audit one unfiltered CDS alignment between conserved codons. "
        "Compare local gap placements using flanking similarity and "
        "independent pairs of samples. Each assembly prefix before __ counts "
        "as one sample. Unscoped identifiers count as separate samples.",
        "Inspect intervals.tsv and audit.json first. Request --realign "
        "to write a separate candidate FASTA. No residues are removed. "
        "This trial does not change twig align or its defaults.",
    )
    cmd.add_argument(
        "-i",
        "--input",
        type=Path,
        required=True,
        metavar="FASTA",
        help="Codon alignment from align-cds",
    )
    cmd.add_argument(
        "-o",
        "--out",
        type=Path,
        required=True,
        metavar="DIR",
        help="New directory for evidence and optional FASTA",
    )
    cmd.add_argument(
        "--realign", action="store_true", help="Also write refined.nt.fa for comparison"
    )
    return cmd


def get_parser_align_post(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    KWARGS = dict(
        prog="align-post",
        usage="twig align-post -i CDS -o OUT [options]",
        help="trim and filter alignments of gappy edges, columns, and sequences",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | align-post: trim gappy alignments and low overlap sequences
            -------------------------------------------------------------------
            | This method takes a CDS alignment from `twig align-cds`, first
            | runs MACSE trimAlignment to trim gappy edges, then runs trimal
            | to trim internal gappy columns (default algorithm: automated1).
            | Use --local-post to test local conservation in place of trimAl.
            | A pairwise overlap filter can further remove low-overlap samples.
            | Final cleaned alignments are exported to NT and AA and remain in
            | coding frame.
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            $ twig align-post -i CDS -o PATH/PRE
            $ twig align-post -i CDS -o PATH/PRE -ec 0.5 -ew 7
            $ twig align-post -i CDS -o PATH/PRE --skip-trimal
            $ twig align-post -i CDS -o PATH/PRE --local-post
            $ twig align-post -i CDS -o PATH/PRE -t TREE.nwk -ms 8
        """),
    )

    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    io = parser.add_argument_group("Input/Output")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="input aligned CDS fasta",
    )
    io.add_argument(
        "-o",
        "--out-prefix",
        type=Path,
        metavar="path",
        required=True,
        help="output prefix; writes {prefix}.nt.fa and {prefix}.aa.fa",
    )

    coverage = parser.add_argument_group("Final sample coverage")
    coverage.add_argument(
        "--min-samples-map",
        type=Path,
        metavar="TSV",
        help="report final coverage using the same named coverage rules as twig prepare",
    )
    coverage.add_argument(
        "--samples",
        type=Path,
        metavar="TSV",
        help="original twig prepare sample manifest, required with --min-samples-map",
    )

    select = parser.add_argument_group("Selection")
    select.add_argument(
        "-e",
        "--exclude",
        type=str,
        metavar="str",
        nargs="*",
        help="exclude names matching one or more regex patterns",
    )
    select.add_argument(
        "-s",
        "--subsample",
        type=str,
        metavar="str",
        nargs="*",
        help="keep only names matching one or more regex patterns",
    )
    select.add_argument(
        "-t",
        "--subsample-tree",
        type=Path,
        metavar="path",
        help="keep only names present in this Newick tree",
    )

    edge = parser.add_argument_group("MACSE Edge Trimming")
    edge.add_argument(
        "-ec",
        "--edge-min-coverage",
        type=float,
        metavar="float",
        default=0.4,
        help="trim alignment ends to minimum non-gap coverage [%(default)s]",
    )
    edge.add_argument(
        "--edge-index-fallback",
        action="store_true",
        help="On MACSE edge indexing failure only, use supported whole-codon bounds.",
    )
    edge.add_argument(
        "-ew",
        "--edge-window-size",
        type=int,
        metavar="int",
        default=5,
        help="half-window size used for MACSE edge trimming [%(default)s]",
    )

    trimal = parser.add_argument_group("Trimal Filtering")
    trimal.add_argument(
        "-ta",
        "--trimal-algorithm",
        type=str,
        metavar="str",
        default="automated1",
        help="trimal auto mode ['automated1','gappyout','strict','strictplus']",
    )
    trimal.add_argument(
        "-tr",
        "--trimal-res-overlap",
        type=float,
        metavar="float",
        default=0.25,
        help="minimum non-gap proportion to keep a column [%(default)s]",
    )
    trimal.add_argument(
        "-ts",
        "--trimal-seq-overlap",
        type=float,
        metavar="float",
        default=0.25,
        help="minimum kept-site proportion required per sequence [%(default)s]",
    )
    filtering = trimal.add_mutually_exclusive_group()
    filtering.add_argument(
        "--local-post",
        action="store_true",
        help="Experimental. Replace trimAl with local homology checks. Save PREFIX.local-post.json.",
    )
    filtering.add_argument(
        "-tx",
        "--skip-trimal",
        action="store_true",
        help="skip trimal column/sequence filtering",
    )

    retain = parser.add_argument_group("Overlap and Retention")
    retain.add_argument(
        "-mo",
        "--min-pair-overlap",
        type=int,
        metavar="int",
        default=10,
        help="minimum non-missing site overlap required for every pair [%(default)s]",
    )
    retain.add_argument(
        "-ms",
        "--min-retained-seqs",
        type=int,
        metavar="int",
        default=4,
        help="require at least this many sequences after filtering [%(default)s]",
    )
    retain.add_argument(
        "-ml",
        "--min-retained-nt-length",
        type=int,
        metavar="int",
        default=25,
        help="require final alignment length >= this nt length [%(default)s]",
    )
    # parser.add_argument("-if", "--codon-int-fs", type=str, metavar="str", default="NNN", help="codon to sub for internal frame shift [NNN]")
    # parser.add_argument("-ef", "--codon-ext-fs", type=str, metavar="str", default="NNN", help="codon to sub for external frame shift [NNN]")
    # parser.add_argument("-fs", "--codon-final-stop", type=str, metavar="str", default="NNN", help="codon to sub for final stop [NNN]")
    # parser.add_argument("-is", "--codon-int-stop", type=str, metavar="str", default="NNN", help="codon to sub for internal stop [NNN]")

    runtime = parser.add_argument_group("Runtime")
    runtime.add_argument(
        "-v", "--verbose", action="store_true", help="print tool progress to stderr"
    )
    runtime.add_argument(
        "-f", "--force", action="store_true", help="overwrite existing output files"
    )
    runtime.add_argument(
        "-k", "--keep", action="store_true", help="keep temporary files for debugging"
    )
    runtime.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    # parser.add_argument("-L", "--log-file", type=Path, metavar="path", help="append stderr log to a file")
    return parser


def get_parser_tree_root(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure reconciliation against a rooted species tree.

    Args
    ----
    parser : ArgumentParser, optional
        Parent subparser registry or None for standalone use.

    Returns
    -------
    ArgumentParser
        Configured tree-root command.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    result = command_parser(
        parser,
        "tree-root",
        "Root gene trees by reconciliation against a rooted species tree.",
        usage="twig tree-root -i DIR -s NEWICK -o DIR [options]",
        epilog=dedent(r"""
            Examples
            --------
            Score all root edges with the default duplication and loss costs:
              twig tree-root \
                -i gene-trees-profile-05/ \
                -s species-rooted.nwk \
                -o gene-roots/

            Include extra lineages in a separate sensitivity run:
              twig tree-root \
                -i gene-trees-profile-05/ \
                -s species-rooted.nwk \
                --weights 3 1 1 \
                -o gene-roots-extra/

            https://eaton-lab.org/twig/root-gtrees/
        """),
    )
    result.description = _command_outline(
        "root full-family gene trees against a rooted species tree",
        "Start with a completed twig tree-infer project. Twig maps each retained copy to its sample and scores every candidate root edge using ToyTree reconciliation.",
        "Each family receives one displayed rooted tree and a table of costs for every edge. Inspect tied minima before using the displayed root to interpret duplications or discordance.",
    )
    io = result.add_argument_group("Input and output")
    io.add_argument(
        "-i",
        "--input",
        "--inferred",
        dest="inferred",
        type=Path,
        metavar="DIR",
        required=True,
        help="Completed tree-infer project with gene trees and copy assignments.",
    )
    io.add_argument(
        "-s",
        "--species-tree",
        type=Path,
        metavar="NEWICK",
        required=True,
        help="Rooted species tree whose tips are sample IDs.",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="DIR",
        required=True,
        help="New directory for rooted trees and edge scores.",
    )
    scoring = result.add_argument_group("Reconciliation")
    scoring.add_argument(
        "--weights",
        nargs=3,
        type=float,
        default=(3, 1, 0),
        metavar=("DUP", "LOSS", "EXTRA"),
        help="Costs for duplication, loss and extra lineages (default: 3 1 0).",
    )
    return result


def get_parser_tree_infer(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure family gene-tree inference from alignment or review handoffs.

    Args
    ----
    parser : ArgumentParser, optional
        Parent subparser registry. Omit for standalone parsing.

    Returns
    -------
    ArgumentParser
        Configured tree inference command.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    result = command_parser(
        parser,
        "tree-infer",
        "Infer one unrooted maximum-likelihood tree per eligible family.",
        usage="twig tree-infer -i DIR [DIR ...] -o DIR [options]",
        epilog=dedent(r"""
            Examples
            --------
            Fit nucleotide trees for families that passed alignment coverage:
              twig tree-infer \
                -i project/aligned/ \
                -o project/gene-trees/

            Honor published review decisions and select a protein model per family:
              twig tree-infer \
                -i project/reviewed/ \
                --sequence-type pep \
                --model MFP \
                --iqtree iqtree3 \
                -o project/protein-trees/

            Workflow and output files
              https://eaton-lab.org/twig/infer-gtrees/
        """),
    )
    result.description = _command_outline(
        "infer full-family gene trees with IQ-TREE",
        "Give -i one or more disjoint twig align projects to infer trees for loci that have passed coverage so far. "
        "Twig applies each alignment project’s saved review exclusions. A published review handoff remains available for alternative alignments.",
        "Twig verifies the selected alignments and copy IDs, then fits one unrooted tree per family "
        "from nucleotides or translated proteins. See trees.tsv for outcomes and copies.tsv for tip membership.",
    )
    io = result.add_argument_group("Input and output")
    io.add_argument(
        "-i",
        "--input",
        "--reviewed",
        type=Path,
        metavar="DIR",
        nargs="+",
        action="extend",
        help="One or more disjoint alignment projects, their twig-post/ directories, or a single published review handoff.",
    )
    infer = result.add_argument_group("IQ-TREE inference")
    infer.add_argument(
        "--sequence-type",
        choices=("cds", "pep"),
        default="cds",
        help="Fit aligned nucleotides (cds) or translated proteins (pep) (default: %(default)s).",
    )
    infer.add_argument(
        "--model",
        metavar="MODEL",
        help="Fixed IQ-TREE model or MFP for ModelFinder (defaults: GTR+G4 for cds, LG+G4 for pep).",
    )
    infer.add_argument(
        "--block-sensitivity",
        action="store_true",
        help="Compare the selected tree with eligible --review-alignment-blocks or --homology-preview alternatives.",
    )
    infer.add_argument(
        "--codon-partitions",
        choices=("none", "12+3", "1+2+3"),
        default="none",
        help="Group codon positions for edge-proportional inference (default: %(default)s).",
    )
    infer.add_argument(
        "--bootstrap",
        type=int,
        default=1000,
        metavar="N",
        help="Replicates each for UFBoot and SH-aLRT (default: %(default)s). Use 0 to disable both.",
    )
    infer.add_argument(
        "--iqtree",
        default="iqtree2",
        help="IQ-TREE executable name or path (default: %(default)s).",
    )
    infer.add_argument(
        "--threads",
        type=int,
        default=1,
        help="IQ-TREE threads per family (default: %(default)s).",
    )
    infer.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Concurrent families (default: %(default)s).",
        metavar="N",
    )
    _add_tmpdir(infer)
    infer.add_argument(
        "--seed",
        type=int,
        default=91357,
        help="Random seed for each family (default: %(default)s).",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="New gene-tree output directory",
    )
    io.add_argument(
        "--extend",
        type=Path,
        metavar="PRIOR_DIR",
        help="Reuse verified trees from a prior Slurm run in a new --slurm-init output.",
    )
    distributed = result.add_argument_group("Slurm").add_mutually_exclusive_group()
    distributed.add_argument(
        "--slurm-init",
        nargs="*",
        metavar="KEY=VALUE",
        help="Freeze the tree inputs and write a Slurm batch plan and template.",
    )
    distributed.add_argument(
        "--batch",
        type=int,
        metavar="ID",
        help="Run or resume a batch of an initialized Slurm project.",
    )
    distributed.add_argument(
        "--finalize",
        action="store_true",
        help="Publish tables for an initialized Slurm project after all batches finish.",
    )
    return result


def get_parser_species_tree(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure species-tree inference from Twig family trees.

    Args
    ----
    parser : ArgumentParser, optional
        Parent CLI registry or None for standalone help.

    Returns
    -------
    ArgumentParser
        Configured command parser.

    Raises
    ------
    argparse.ArgumentError
        If already registered.
    """
    p = command_parser(
        parser,
        "species-tree",
        "Infer species trees from single-copy and multicopy families.",
        usage="twig species-tree -i DIR -o DIR [options]",
        epilog=dedent(r"""
            Examples
            --------
            Compare the single-copy and all-family estimates:
              twig species-tree \
                -i gene-trees/ \
                -o species-trees/

            Fit only ASTRAL-Pro and root on a named sample:
              twig species-tree \
                -i gene-trees/ \
                --method astral-pro \
                --outgroup Amborella_trichopoda \
                --threads 4 \
                -o species-trees-pro/

            https://eaton-lab.org/twig/infer-sptree/
        """),
    )
    p.description = _command_outline(
        "estimate a species tree across gene families",
        "Start with a completed twig tree-infer project. Twig verifies each gene tree and reads the sample for every included tip from copies.tsv.",
        "ASTRAL uses families with one retained copy per represented sample. ASTRAL-Pro includes both single-copy and multicopy families. Each fit requires at least four distinct samples per family.",
        "Inspect families.tsv for inclusion decisions and each method's species.nwk for the inferred tree.",
    )
    io = p.add_argument_group("Input and output")
    io.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        metavar="DIR",
        help="Completed tree-infer project.",
    )
    io.add_argument(
        "-o",
        "--output",
        required=True,
        type=Path,
        metavar="DIR",
        help="New species-tree output directory.",
    )
    fit = p.add_argument_group("Family selection and rooting")
    fit.add_argument(
        "--method",
        choices=("both", "astral", "astral-pro"),
        default="both",
        help="Species-tree estimator (default: %(default)s runs ASTRAL and ASTRAL-Pro).",
    )
    fit.add_argument(
        "--min-samples",
        type=int,
        default=4,
        metavar="N",
        help="Minimum distinct samples per gene tree (default: %(default)s).",
    )
    fit.add_argument(
        "--outgroup",
        metavar="ASSEMBLY",
        help="Root each estimate on this exact sample (default: unrooted).",
    )
    exe = p.add_argument_group("Execution")
    exe.add_argument(
        "--threads",
        type=int,
        default=1,
        metavar="N",
        help="Threads per fit (default: %(default)s). Fits run sequentially.",
    )
    exe.add_argument(
        "--astral",
        default="astral4",
        metavar="EXE",
        help="ASTER ASTRAL-IV executable (default: %(default)s).",
    )
    exe.add_argument(
        "--astral-pro",
        default="astral-pro3",
        metavar="EXE",
        help="ASTER ASTRAL-Pro executable (default: %(default)s).",
    )
    return p


def get_parser_tree_filter(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    KWARGS = dict(
        prog="tree-filter",
        usage="twig tree-filter [options]",
        help="filter and relabel a set of trees for downstream analyses",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | tree-filter: Filter/Relabel a set of trees for downstream analyses
            -------------------------------------------------------------------
            | The order of [optional] operations is (1) parse names from delim
            | split tip labels; (2) subsample and/or relabel names by imap;
            | (3) exclude outlier edges; (4) collapse outgroups; (5) exclude
            | trees w/ < min-tips; (6) exclude trees w/ > min-copies in any name.
            | Note that if names are parsed by delim, then the imap should contain
            | the parsed names. The labels on output trees will be the same as in
            | the inputs unless --relabel-delim or --relabel-imap is used. But
            | parsing shorter names can be useful to match names to imap even
            | if keeping full names. Filtering stats are written to stderr, which
            | can be redirected to a log file with `2> log.txt`.
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            # relabel by split-select-join on tip names
            $ twig tree-filter -i NWK -d '-' -di 0 2 -dj '-rd' > relabeled-trees.nwk

            # get only single-copy gene trees
            $ twig tree-filter -i NWK -c 1 > single-copy-trees.nwk

            # get only trees w/ >20 tips
            $ twig tree-filter -i NWK -m 20 > min20-trees.nwk

            # exclude outlier edges
            $ twig tree-filter -i NWK --exclude -ei 4 > cleaned-trees.nwk

            Examples using IMAP/MINMAP
            --------------------------
            # subsample to names in imap
            $ twig tree-filter -i NWK -I IMAP > subsample-trees.nwk

            # subsample and relabel to pop names in imap
            $ twig tree-filter -i NWK -I IMAP -ri > relabeled-trees.nwk

            # subsample, relabel, and keep only one outgroup (best to root before)
            $ twig tree-filter -i NWK -I IMAP -ri --collapse > final-trees.nwk

            Example on a many trees in different paths
            -------------------------------------------
            $ parallel "twig tree-filter -i {} ... > {}.filtered" ::: TREES/*.nwk

            Example IMAP                       Example MINMAP
            --------------------               ----------------
            sampleA     pop1                   pop1       1
            sampleB     pop1                   pop2       1
            sampleC     pop2                   outgroup   1
            sampleD     pop2
            sampleE     outgroup
            sampleF     outgroup
        """),
    )
    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    # path i/o args
    io = parser.add_argument_group("Input and output")
    labels = parser.add_argument_group("Assembly labels and maps")
    filters = parser.add_argument_group("Tree filters")
    og = parser.add_argument_group("Outgroups")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="newick or multi-newick trees file",
    )
    io.add_argument(
        "-o",
        "--out",
        type=Path,
        metavar="path",
        help="outfile name else printed to stdout",
    )

    # parsing names
    labels.add_argument(
        "-d", "--delim", type=str, metavar="str", help="delimiter to split tip labels"
    )
    labels.add_argument(
        "-di",
        "--delim-idxs",
        type=int,
        metavar="int",
        nargs="+",
        default=[0],
        help="index of delimited name items to keep",
    )
    labels.add_argument(
        "-dj",
        "--delim-join",
        type=str,
        metavar="str",
        default="-",
        help="join character on delimited name items",
    )

    # filter on names
    # parser.add_argument("-i", "--include", type=str, metavar="str", nargs="+", help="subset of names to keep")
    labels.add_argument(
        "-I",
        "--imap",
        type=Path,
        metavar="path",
        help=r"filepath listing names to keep, or assigning (name population)",
    )
    labels.add_argument(
        "-M",
        "--minmap",
        type=Path,
        metavar="path",
        help=r"filepath listing (population mincov) for filters",
    )

    # filter on tree data
    filters.add_argument(
        "-m",
        "--min-tips",
        type=int,
        metavar="int",
        default=4,
        help="min tips after pruning [4]",
    )
    filters.add_argument(
        "-c",
        "--max-copies",
        type=int,
        metavar="int",
        help="filter trees with >c gene copies from a assembly [None]",
    )
    filters.add_argument(
        "-s",
        "--min-support",
        type=int,
        metavar="int",
        default=0,
        help="collapse edges w/ support <s into polytomies [0]",
    )
    filters.add_argument(
        "-e",
        "--min-edges",
        type=int,
        metavar="int",
        default=0,
        help="filter trees with <e non-zero edges [0]",
    )
    filters.add_argument(
        "-eo",
        "--edge-outlier-outgroup",
        type=float,
        metavar="float",
        default=10,
        help="exclude 'outgroup' population edges if >eo stdev from mean [10]",
    )
    filters.add_argument(
        "-ei",
        "--edge-outlier-ingroup",
        type=float,
        metavar="float",
        default=5,
        help="exclude non 'outgroup' population edges if >ei stdev from mean [5]",
    )

    # actions
    labels.add_argument(
        "-rd",
        "--relabel-delim",
        action="store_true",
        help="relabel tips by their delim parsed names",
    )
    labels.add_argument(
        "-ri",
        "--relabel-imap",
        action="store_true",
        help="relabel tips to their imap mapped names",
    )
    # parser.add_argument("-x", "--nexus", action="store_true", help="export in NEXUS format. Retains path/tree names")
    filters.add_argument(
        "-S",
        "--subsample",
        action="store_true",
        help="subsample to include only tips in imap",
    )
    filters.add_argument(
        "-E",
        "--exclude-outliers",
        action="store_true",
        help="exclude tips with outlier edge lengths (>ei or >eo)",
    )
    og.add_argument(
        "-R",
        "--require-outgroups",
        action="store_true",
        help="require at least one 'outgroup' sample",
    )
    og.add_argument(
        "-C",
        "--collapse-outgroups",
        action="store_true",
        help="keep only the most distant 'outgroup' (assumes rooted trees)",
    )
    og.add_argument(
        "-O",
        "--outgroups",
        type=Path,
        metavar="path",
        help=r"path listing outgroups for -R (overrides IMAP group 'outgroup')",
    )
    parser.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    # parser.add_argument("-L", "--log-file", type=Path, metavar="path", help="append stderr log to a file")
    return parser


def get_parser_tree_rooter(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    KWARGS = dict(
        prog="tree-rooter",
        usage="twig tree-rooter [options]",
        help="Re-root gene trees by outgroup, species tree, and/or MAD",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | tree-rooter: re-root gene trees by outgroups, species tree or MAD
            -------------------------------------------------------------------
            | Root trees by designating one or more outgroups. If a species tree
            | is provided an iterative process is used to try to root on ordered
            | outgroup subclades. If the ingroup (all non-outgroup samples) is
            | not monophyletic after attempted rooting, the tree is not returned.
            | Stats are printed to stderr. Input can be a multinewick with many
            | trees in it. Use -x to return only the trees that could not be
            | rooted, which can be rooted by alternative methods, like --mad,
            | or manually.
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            # root trees on a specific outgroup
            $ twig tree-root newick -i NWK -r A > rooted-trees.nwk

            # root trees on an ordered set of options of outgroup clades
            $ twig tree-root newick -i NWK -r A B A,B > rooted-trees.nwk

            # root trees using minimal ancestor deviation (MAD)
            $ twig tree-root newick -i NWK --mad > rooted-trees.nwk

            # root trees on outgroups if present and mad root the rest
            $ twig tree-root newick -i NWK -r A B --mad > rooted-trees.nwk

            # root trees on outgroups in order of a rooted species tree
            $ twig tree-root newick -i NWK -s SPTREE > rooted-trees.nwk

            # root trees on a restricted set of outgroups from a rooted species tree
            $ twig tree-root newick -i NWK -s SPTREE -r Z Y > rooted-trees.nwk

            # root trees on outgroups defined in IMAP given a rooted species tree
            $ twig tree-root newick -i NWK -s SPTREE -I IMAP > rooted-trees.nwk

            # return trees that could not be rooted given the options
            $ twig tree-root newick -i NWK -s SPTREE -x > unrooted-trees.nwk

            # parallel process many files individually
            $ parallel -j 10 "twig tree-rooter -i {} -s SPTREE > ROOTED/{}" ::: TREES/*.nwk
        """),
    )
    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    # path i/o args
    io = parser.add_argument_group("Input and output")
    mapping = parser.add_argument_group("Tip labels and mapping")
    root = parser.add_argument_group("Rooting")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="newick or multi-newick trees file",
    )
    io.add_argument(
        "-o",
        "--out",
        type=Path,
        metavar="path",
        help="outfile name else printed to stdout",
    )

    # parsing names
    mapping.add_argument(
        "-d", "--delim", type=str, metavar="str", help="delimiter to split tip labels"
    )
    mapping.add_argument(
        "-di",
        "--delim-idxs",
        type=int,
        metavar="int",
        nargs="+",
        default=[0],
        help="index of delimited name items to keep",
    )
    mapping.add_argument(
        "-dj",
        "--delim-join",
        type=str,
        metavar="str",
        default="-",
        help="join character on delimited name items",
    )

    # rooting options
    root.add_argument(
        "-s", "--sptree", type=Path, metavar="path", help="rooted species tree"
    )
    root.add_argument(
        "-r",
        "--outgroups",
        type=str,
        metavar="str",
        nargs="+",
        help="list outgroup tip labels",
    )
    mapping.add_argument(
        "-I",
        "--imap",
        type=Path,
        metavar="path",
        help="get outgroup assignment from tabular imap file w/ rows '{sample}\toutgroup'",
    )

    # return option
    # parser.add_argument("-a", "--allow", action="store_true", help="allow ")
    root.add_argument(
        "-m",
        "--mad",
        action="store_true",
        help="use minimal ancestor deviation to estimate root of remaining unrooted trees",
    )
    root.add_argument(
        "-x",
        "--not-rooted",
        action="store_true",
        help="return the trees that could not be rooted given the options",
    )
    mapping.add_argument(
        "-rd",
        "--relabel-delim",
        action="store_true",
        help="relabel tips by their delim parsed names",
    )
    # logging
    parser.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    # parser.add_argument("-L", "--log-file", type=Path, metavar="path", help="append stderr log to a file")
    return parser


def get_parser_tree_skeleton(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    KWARGS = dict(
        prog="tree-skeleton",
        usage="twig tree-skeleton [options]",
        help="Force gene tree to match species tree topology",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | tree-skeleton
            -------------------------------------------------------------------
            | ...
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            $ twig tree-skeleton -i NWK1 -s NWK2 > NWK3
            $ twig tree-skeleton -i NWK1 -s NWK2 -d "|" -di 0 > NWK3
        """),
    )
    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    # path i/o args
    io = parser.add_argument_group("Input and output")
    mapping = parser.add_argument_group("Tip labels")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="newick or multi-newick gene trees file",
    )
    io.add_argument(
        "-s",
        "--sptree",
        type=Path,
        metavar="path",
        required=True,
        help="newick species tree file",
    )
    io.add_argument(
        "-o",
        "--out",
        type=Path,
        metavar="path",
        help="outfile name else printed to stdout",
    )

    # parsing names
    mapping.add_argument(
        "-d", "--delim", type=str, metavar="str", help="delimiter to split tip labels"
    )
    mapping.add_argument(
        "-di",
        "--delim-idxs",
        type=int,
        metavar="int",
        nargs="+",
        default=[0],
        help="index of delimited name items to keep",
    )
    mapping.add_argument(
        "-dj",
        "--delim-join",
        type=str,
        metavar="str",
        default="-",
        help="join character on delimited name items",
    )

    # ...
    mapping.add_argument(
        "-rd",
        "--relabel-delim",
        action="store_true",
        help="relabel tips by their delim parsed names",
    )
    parser.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="CRITICAL",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    return parser


def get_parser_partition_cds(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    kwargs = dict(
        prog="partition-cds",
        usage="twig partition-cds [options]",
        help="write a partition file for phylogenetic inference",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | partition-cds: write a partition file for phylogenetic analysis |
            -------------------------------------------------------------------
            | Write a partition file for a CDS alignment to specify substitution
            | models for phylogenetic inference based on codon position and the
            | length of the CDS. Writes to stdout.
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            $ twig partition-cds -i ALN.fa -n 2 -m GTR+G GTR+G > ALN.partition
            $ twig partition-cds -i ALN.fa -n 3 -m GTR+G GTR+G GTR+G > ALN.partition
        """),
    )

    # create parser or connect as subparser to cli parser
    if parser:
        kwargs["name"] = kwargs.pop("prog")
        parser = parser.add_parser(**kwargs)
    else:
        kwargs.pop("help")
        parser = ArgumentParser(**kwargs)

    # add arguments
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        required=True,
        help="fasta CDS sequence",
    )
    parser.add_argument(
        "-n",
        "--number",
        choices=[2, 3],
        type=int,
        metavar="int",
        default=3,
        help="number of partitions (2 or 3) [3]",
    )
    parser.add_argument(
        "-m",
        "--model",
        type=str,
        metavar="str",
        nargs="+",
        default=["GTR+G"],
        help="subst model for each position (1+2,3) or (1,2,3) for 2 or 3 partitions",
    )
    parser.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    return parser


def get_parser_filter_concat(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return a parser for relabel tool."""
    KWARGS = dict(
        prog="filter-concat",
        usage="twig filter-concat -i LOCI.fa [...] -o OUT [options]",
        help="Filter loci and concatenate the retained alignments",
        formatter_class=TwigHelpFormatter,
        description=dedent("""
            -------------------------------------------------------------------
            | filter-concat: filter loci and concatenate to .fa/.phy/.nex
            -------------------------------------------------------------------
            | Reads aligned fasta loci, parses sample names from sequence labels,
            | excludes non-single-copy loci, filters loci by sample coverage,
            | and concatenates retained loci into one supermatrix. If IMAP is
            | provided, filters can be applied over IMAP groups/populations.
            -------------------------------------------------------------------
        """),
        epilog=dedent("""
            Examples
            --------
            $ twig filter-concat -i loci/*.fa -o out.fa
            $ twig filter-concat -i loci/*.fa -I imap.tsv -o out.fa
            $ twig filter-concat -i A.fa B.fa C.fa -I imap.tsv -o out.phy -F phylip
            $ twig filter-concat -i loci/*.fa -I imap.tsv -M minmap.tsv -o out.fa
            $ twig filter-concat -i loci/*.fa -I imap.tsv -o out.nex -F nexus -d "|" -di 0
            $ twig filter-concat -i loci/*.fa -o out.fa --partition-file out.partitions.txt
        """),
    )
    # create parser or connect as subparser to cli parser
    if parser:
        KWARGS["name"] = KWARGS.pop("prog")
        parser = parser.add_parser(**KWARGS)
    else:
        KWARGS.pop("help")
        parser = ArgumentParser(**KWARGS)

    io = parser.add_argument_group("Input/Output")
    io.add_argument(
        "-i",
        "--input",
        type=Path,
        metavar="path",
        nargs="+",
        required=True,
        help="input aligned fasta locus files",
    )
    io.add_argument(
        "-I",
        "--imap",
        type=Path,
        metavar="path",
        help=r"IMAP TSV with rows: <name>\t<pop>",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="path",
        required=True,
        help="output concatenated alignment file",
    )
    io.add_argument(
        "-F",
        "--format",
        choices=["fasta", "phylip", "nexus"],
        default="fasta",
        help="output format [%(default)s]",
    )
    io.add_argument(
        "-P",
        "--partition-file",
        type=Path,
        metavar="path",
        help="optional output file listing per-locus partition ranges",
    )

    parsing = parser.add_argument_group("Sample name parsing")
    parsing.add_argument(
        "-d",
        "--delim",
        type=str,
        metavar="str",
        help="delimiter used to parse sample names from sequence labels",
    )
    parsing.add_argument(
        "-di",
        "--delim-idxs",
        type=int,
        metavar="int",
        nargs="+",
        default=[0],
        help="token indices retained after split by --delim",
    )
    parsing.add_argument(
        "-dj",
        "--delim-join",
        type=str,
        metavar="str",
        default="-",
        help="join string used for parsed sample names",
    )

    filt = parser.add_argument_group("Locus Filters")
    mx = filt.add_mutually_exclusive_group()
    mx.add_argument(
        "-m",
        "--min-present",
        type=int,
        metavar="int",
        default=4,
        help="minimum samples (or IMAP groups) required for a retained locus [%(default)s]",
    )
    mx.add_argument(
        "-M",
        "--minmap",
        type=Path,
        metavar="path",
        help=r"TSV per-pop minima: <imap-pop>\t<min-samples> (used instead of -m)",
    )

    runtime = parser.add_argument_group("Runtime")
    runtime.add_argument(
        "-f", "--force", action="store_true", help="overwrite existing output file"
    )
    runtime.add_argument(
        "-l",
        "--log-level",
        type=str,
        metavar="level",
        default="INFO",
        help="stderr logging level (DEBUG, [INFO], WARNING, ERROR)",
    )
    return parser


# ...


def get_parser_isoform_map(parser=None) -> ArgumentParser:
    """Return the GFF isoform parent-map parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        The configured command parser.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    description = "Resolve exported protein IDs to GFF parent genes by sample."
    parser = command_parser(parser, "isoform-map", description)
    annotations = parser.add_mutually_exclusive_group(required=True)
    annotations.add_argument(
        "--gff",
        action="append",
        metavar="SAMPLE=PATH",
        help="annotation path for one sample; repeat for multiple samples",
    )
    annotations.add_argument(
        "--samples",
        type=Path,
        metavar="TSV",
        help="manifest with id and gff columns; paths relative to the manifest",
    )
    parser.add_argument(
        "--protein-crosswalk",
        type=Path,
        required=True,
        metavar="TSV",
        help="TSV with exported_protein_id, sample and source_protein_id.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="Write the parent map and unresolved ID report here.",
    )
    return parser


def _reference_option(io):
    io.add_argument(
        "--reference-map",
        type=Path,
        metavar="DIR",
        help="Override the prepared placements with a verified map directory.",
    )


def get_parser_prepare(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the downstream handoff parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Optional parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        The configured command parser.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    description = (
        "Link family members to CDS and genomes and write the alignment work list."
    )
    parser = command_parser(
        parser,
        "prepare",
        description,
        usage="twig prepare [-i TSV | --prepared DIR] -o DIR [options]",
        epilog=dedent(r"""
            Examples
            --------
              twig prepare \
                -i samples.tsv \
                -g families/memberships.tsv \
                -e references.tsv \
                -o prepared/

              twig prepare \
                -i samples.tsv \
                -g families/memberships.tsv \
                -o native/

              twig prepare \
                --prepared prepared/ \
                -e additional-references.tsv \
                -o updated-placements/

              twig prepare -o prepared/ --resume
              twig prepare -o prepared/ --finalize

            Sample manifest
              Pass the sample sheet written by twig ingest. Each id is one
              sample; give each haplotype of a phased sample its own row with
              the same id and a haplotype label. Coverage rules count each
              sample once across its assemblies.
              Use source_kind=transcriptome for assemblies of expressed transcripts.
              Optional columns include transcripts and assembler_parent_map.
              A reference row takes id, genome, gff, cds, pep and optional id_map.
              Use reference_role=anchor or supplemental for automatic mapping.
              Mark study genomes directly in samples.tsv to keep them as study samples.
              If GFF aliases do not link the reference FASTAs, supply an id_map TSV
              with transcript_id, cds_id and protein_id columns.

            Family membership
              Twig memberships.tsv already includes unassigned proteins.
              With native genomic annotations, Twig builds neighborhoods/
              for reuse by families-refine, independent of the study design.
              For separate OrthoFinder tables, pass both --groups and --unassigned.

            Input guide and worked example
              https://eaton-lab.org/twig/graft/
        """),
    )
    parser.description = _command_outline(
        "link proteins to CDS and export families",
        "Start with one manifest row per sample. Check which coding sequence "
        "matches each protein and recover isoform parents from the supplied annotations.",
        "Supply family memberships to write a CDS FASTA per family. Use the "
        "eligible work list to start align-calibrate or align. Omit memberships "
        "to review identity and translation evidence first. Map all eligible copies "
        "to declared references before isoform selection.",
    )
    io = parser.add_argument_group("Input and output")
    groups = parser.add_argument_group("Family membership")
    rules = parser.add_argument_group("Sample coverage")
    runtime = parser.add_argument_group("Execution")
    source = io.add_mutually_exclusive_group()
    source.add_argument(
        "--prepared",
        type=Path,
        metavar="DIR",
        help="Map an existing project to a new output without repeating CDS export.",
    )
    source.add_argument(
        "-i",
        "--samples",
        type=Path,
        metavar="TSV",
        help="Sample sheet written by twig ingest.",
    )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="Write sample maps, CDS and the family work list.",
    )
    io.add_argument(
        "-e",
        "--external-reference",
        type=Path,
        metavar="TSV",
        help="Annotated reference genomes TSV. Optional reference_role is anchor (default) or supplemental.",
    )
    groups.add_argument(
        "-g",
        "--groups",
        type=Path,
        metavar="PATH",
        help="Membership TSV, MCL TSV or OrthoFinder directory.",
    )
    unassigned = groups.add_mutually_exclusive_group()
    unassigned.add_argument(
        "--unassigned",
        type=Path,
        metavar="TSV",
        help="Unassigned-genes TSV paired with a grouped MCL TSV.",
    )
    unassigned.add_argument(
        "--infer-unassigned",
        action="store_true",
        help="Find unassigned proteins in the PEP inventory.",
    )
    coverage = rules.add_mutually_exclusive_group()
    coverage.add_argument(
        "--min-samples",
        type=int,
        metavar="N",
        help="Minimum samples per eligible family (default: 1 without --min-samples-map).",
    )
    coverage.add_argument(
        "--min-samples-map",
        type=Path,
        metavar="TSV",
        help="TSV: group, min_samples, samples (names or @others).",
    )
    runtime.add_argument(
        "--batches",
        type=int,
        default=64,
        choices=range(1, 129),
        metavar="1–128",
        help="Maximum local CDS export batches with --groups (default: %(default)s). More batches can reduce memory per worker. --workers controls concurrency.",
    )
    runtime.add_argument(
        "--workers",
        type=int,
        default=1,
        metavar="N",
        help="Concurrent preparation, export or mapping batches (default: %(default)s).",
    )
    _add_tmpdir(runtime)
    ref = parser.add_argument_group("Reference mapping")
    ref.add_argument(
        "--skip-mapping",
        action="store_true",
        help="Register references without searching.",
    )
    ref.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Threads per mapping worker (default: 1).",
    )
    for tool in ("diamond", "minimap2"):
        ref.add_argument(
            "--" + tool,
            type=Path,
            metavar="PATH",
            help=f"Override the {tool} executable.",
        )
    pick = ref.add_mutually_exclusive_group()
    pick.add_argument(
        "--map-groups",
        nargs="+",
        metavar="ID",
        help="Map only these eligible families.",
    )
    pick.add_argument(
        "--group-range",
        metavar="START:END",
        help="Map an inclusive range of OG numbers.",
    )
    pick.add_argument(
        "--batch",
        type=int,
        help="Run one Slurm batch or select an existing batch with --prepared.",
    )
    ref.add_argument(
        "--slurm-scripts",
        type=Path,
        metavar="DIR",
        help="With --slurm-init, write setup and verification jobs. Defer preparation to a compute node.",
    )
    mode = ref.add_mutually_exclusive_group()
    mode.add_argument(
        "--resume",
        action="store_true",
        help="Resume verified local mapping batches using -o DIR.",
    )
    mode.add_argument(
        "--slurm-init",
        nargs="*",
        metavar="KEY=VALUE",
        help="Write a reference array script without submitting.",
    )
    mode.add_argument(
        "--finalize",
        action="store_true",
        help="Verify all Slurm mapping batches and publish placements.",
    )
    return parser


def get_parser_locus_summary(parser=None):
    """Return the genomic and alignment evidence summary parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        Supported command parser.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    from twig.locus.cli import get_parser_locus_summary as make_parser

    return make_parser(parser)


def get_parser_locus_validate(parser=None):
    """Return the baseline locus-validation parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        Baseline validator parser.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    from twig.locus.cli import get_parser_locus_validate as make_parser

    return make_parser(parser)


def get_parser_locus_export(parser=None):
    """Return the reviewed sequence export parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        Supported command parser.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    from twig.locus.cli import get_parser_locus_export as make_parser

    return make_parser(parser)


def get_parser_homolog_recover(parser=None):
    """Return the reference-driven homolog recovery parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        Supported command parser.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    from twig.locus.cli import get_parser_homolog_recover as make_parser

    return make_parser(parser)


def get_parser_locus_revise(parser=None):
    """Return the bounded locus revision comparison parser.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Parent subcommand collection.

    Returns
    -------
    argparse.ArgumentParser
        Supported command parser.

    Raises
    ------
    argparse.ArgumentError
        If the subcommand is already registered.
    """
    from twig.locus.cli import get_parser_locus_revise as make_parser

    return make_parser(parser)


def get_parser_review(parser):
    """Register interactive review commands without loading analysis modules.

    Args
    ----
    parser : argparse._SubParsersAction
        Top-level parser collection.

    Returns
    -------
    argparse.ArgumentParser
        Review command parser.

    Raises
    ------
    argparse.ArgumentError
        If the command was previously registered.
    """
    from twig.review.cli import get_parser_review as register

    return register(parser)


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
    from twig.hgt.cli import get_parser_hgt_evidence as register

    return register(parser)


def get_parser_align_resolve(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Configure the exploratory large-family command.

    Args
    ----
    parser : argparse._SubParsersAction or None
        Main CLI registry, or None to build an independent parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser for a pretrimmed family and an independent output directory.

    Raises
    ------
    argparse.ArgumentError
        If the command is already registered.
    """
    p = command_parser(
        parser,
        "align-resolve",
        "Preview smaller blocks of a deferred family.",
        epilog="Examples\n--------\n  twig align-resolve \\\n    -i aligned/twig-pre/OG1/pre.nt.fa \\\n    -o previews/OG1/ \\\n    --align-blocks\n\n  twig align-resolve \\\n    -i aligned/ \\\n    --deferred \\\n    --species-tree species/guide.nwk \\\n    -o previews/ \\\n    --align-blocks",
    )
    p.description = _command_outline(
        "align-resolve",
        "Group intact pretrimmed copies using a protein word distance guide. Keep uncertain copies in the ledger. Blocks are computational proposals only. No family tree, alignment or review decision is replaced.",
        "Optionally favor cuts that preserve the same species branches in both blocks. Use a Newick tree whose tips are sample IDs. Tip placement remains sequence-based. Review members.tsv and preview.json before interpreting any subdivision.",
    )
    p.add_argument(
        "-i",
        "--input",
        type=Path,
        required=True,
        metavar="FASTA|DIR",
        help="Single pre.nt.fa or an alignment project with --deferred.",
    )
    p.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        metavar="DIR",
        help="New preview directory.",
    )
    p.add_argument(
        "--deferred",
        action="store_true",
        help="Preview only deferred family receipts in the input project.",
    )
    p.add_argument(
        "--species-tree",
        type=Path,
        metavar="NWK",
        help="Use shared species splits to rank protein guide cuts [off].",
    )
    p.add_argument(
        "--target",
        type=int,
        default=100,
        help="Target copies per block, not a strict cap [100].",
    )
    p.add_argument(
        "--landmarks", type=int, default=64, help="Maximum guide tips, 3 to 256 [64]."
    )
    p.add_argument(
        "--align-blocks",
        action="store_true",
        help="Realign intact groups with MAFFT and project original codons.",
    )
    return p
