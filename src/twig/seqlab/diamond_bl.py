#!/usr/bin/env python

"""Run DIAMOND BLASTP with optional filtering and annotation joins."""

import gzip
import json
import math
import os
import shutil
import sqlite3
import sys
from collections import defaultdict
from collections.abc import Iterable
from contextlib import ExitStack, closing, nullcontext
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from typing import TextIO

from loguru import logger

from ..utils.exceptions import TwigError
from ..utils.logger_setup import set_log_level
from ..utils.scratch import resolve_scratch
from .diamond_bl_annotate import (
    detect_annotation_format,
    expand_rows_with_annotations,
    load_annotations,
)

DEFAULT_EXTENDED_FIELDS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "corrected_bitscore",
    "qlen",
    "slen",
]

CONSENSUS_GO_FIELDS = [
    "consensus_qseqid",
    "go_id",
    "support_n_queries",
    "n_queries_total",
    "support_frac_queries",
    "passes_min_support",
]


def split_raw_kwargs(kwargs: list[str] | None) -> list[str]:
    """Split raw CLI kwargs into tokenized arg lists."""
    if not kwargs:
        return []
    out = []
    for arg in kwargs:
        if " " in arg:
            out.extend(arg.split())
        else:
            out.append(arg)
    return out


def resolve_diamond_binary(binary: Path | None) -> Path:
    """Resolve DIAMOND binary from user arg, PATH, or env prefix fallback."""
    if binary is not None:
        if binary.is_file() and os.access(binary, os.X_OK):
            return binary.resolve()
        found = shutil.which(str(binary))
        if found:
            return Path(found).resolve()
        raise ValueError(f"DIAMOND binary not found: {binary}")

    from_path = shutil.which("diamond")
    if from_path:
        return Path(from_path)

    fallback = Path(sys.prefix) / "bin" / "diamond"
    if fallback.is_file() and os.access(fallback, os.X_OK):
        return fallback
    raise ValueError(
        "DIAMOND binary not found; set --binary or install diamond in $PATH"
    )


def parse_float(value: str, field: str) -> float:
    """Parse float fields while allowing sparse TSV rows."""
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ValueError(
            f"cannot parse numeric field '{field}' from value: {value!r}"
        ) from None


def is_db_target(path: Path, target_is_db: bool) -> bool:
    """Infer whether target is already a DIAMOND DB."""
    return target_is_db or path.suffix in {".dmnd", ".db"}


def make_db_prefix(target_fasta: Path, tmpdir: Path) -> Path:
    """Set deterministic DB prefix for auto-created DBs."""
    return tmpdir / f"{target_fasta.name}.diamond"


def call_diamond_makedb(
    diamond_bin: Path,
    fasta: Path,
    db_prefix: Path,
    threads: int,
    kwargs: list[str] | None,
) -> Path:
    """Create a DIAMOND database file from target FASTA and return .dmnd path."""
    cmd = [
        str(diamond_bin),
        "makedb",
        *split_raw_kwargs(kwargs),
        "--ignore-warnings",
        "--in",
        str(fasta),
        "--db",
        str(db_prefix),
        "--threads",
        str(threads),
    ]

    logger.debug(" ".join(cmd))
    proc = run(cmd, stdout=PIPE, stderr=PIPE, text=True)
    if proc.returncode:
        raise ValueError(
            proc.stderr.strip() or proc.stdout.strip() or "diamond makedb failed"
        )

    db_path = Path(str(db_prefix) + ".dmnd")
    if not db_path.exists():
        raise ValueError(
            f"diamond makedb completed but DB file was not found: {db_path}"
        )
    return db_path


def run_blastp(
    diamond_bin: Path,
    query: Path,
    db_path: Path,
    threads: int,
    evalue: float,
    bitscore: float | None,
    max_target_seqs: int,
    ultra_sensitive: bool,
    internal_fields: list[str],
    kwargs: list[str] | None,
    stdout: TextIO | None = None,
    tmpdir: Path | None = None,
) -> str:
    """Run BLASTP and optionally stream the TSV into an open file.

    Parameters
    ----------
    diamond_bin, query, db_path : Path
        Executable, query FASTA and target database.
    threads, max_target_seqs : int
        DIAMOND thread and target limits.
    evalue, bitscore : float
        Significance cutoffs. A supplied bit score takes precedence.
    ultra_sensitive : bool
        Request ultra-sensitive search mode.
    internal_fields, kwargs : list of str
        Tabular fields and additional backend options.
    stdout : text stream, optional
        Destination for large searches.

    Returns
    -------
    str
        TSV text when captured, or an empty string when streamed.

    Raises
    ------
    ValueError
        If DIAMOND reports a failure.
    """
    cmd = [
        str(diamond_bin),
        "blastp",
        *split_raw_kwargs(kwargs),
        "--ignore-warnings",
        "--quiet",
        "--query",
        str(query),
        "--db",
        str(db_path),
        "--threads",
        str(threads),
        "--max-target-seqs",
        str(max_target_seqs),
        "--outfmt",
        "6",
        *internal_fields,
    ]

    if bitscore is not None:
        cmd += ["--min-score", str(bitscore)]
    else:
        cmd += ["--evalue", str(evalue)]

    if ultra_sensitive:
        cmd += ["--ultra-sensitive"]
    if tmpdir is not None:
        # Keep DIAMOND scratch out of the working directory (often shared disk).
        cmd += ["--tmpdir", str(tmpdir)]
    logger.debug(" ".join(cmd))

    proc = run(
        cmd, stdout=stdout if stdout is not None else PIPE, stderr=PIPE, text=True
    )
    if proc.returncode != 0:
        err = (
            proc.stderr.strip()
            or (proc.stdout or "").strip()
            or "diamond blastp failed"
        )
        raise ValueError(err)
    return proc.stdout or ""


def filter_and_rank_rows(
    rows: list[dict[str, str]],
    min_qcov: float | None,
    min_scov: float | None,
    best_hit_only: bool,
    top_hits: int | None,
) -> list[dict[str, str]]:
    """Filter and rank in-memory hit rows using the CLI's stable ordering.

    Parameters
    ----------
    rows : list of dict
        DIAMOND hits in backend order.
    min_qcov, min_scov : float, optional
        Minimum query and subject coverage fractions.
    best_hit_only : bool
        Keep one eligible row per query.
    top_hits : int, optional
        Maximum eligible rows per query.

    Returns
    -------
    list of dict
        Selected hits in original order.

    Raises
    ------
    ValueError
        If a required numeric field cannot be parsed.
    """
    with TemporaryDirectory() as tmp:
        return list(
            _selected_rows(
                rows, min_qcov, min_scov, 1 if best_hit_only else top_hits, Path(tmp)
            )
        )


def _selected_rows(rows, min_qcov, min_scov, top, work):
    eligible = (
        r
        for r in rows
        if (min_qcov is None or parse_float(r["qcovhsp"], "qcovhsp") >= min_qcov * 100)
        and (min_scov is None or parse_float(r["scovhsp"], "scovhsp") >= min_scov * 100)
    )
    if top is None:
        yield from eligible
        return
    # Queries can recur in nonadjacent rows. Rank on disk, then restore the
    # original row order to preserve ties and downstream annotation semantics.
    with closing(sqlite3.connect(work / "ranking.sqlite")) as db:
        db.execute(
            "CREATE TABLE hits (id INTEGER PRIMARY KEY, query TEXT, score REAL, evalue REAL, data TEXT)"
        )
        db.executemany(
            "INSERT INTO hits(query,score,evalue,data) VALUES (?,?,?,?)",
            (
                (
                    r["qseqid"],
                    parse_float(r["bitscore"], "bitscore"),
                    parse_float(r["evalue"], "evalue"),
                    json.dumps(r),
                )
                for r in eligible
            ),
        )
        cursor = db.execute(
            """SELECT data FROM (
            SELECT id, data, ROW_NUMBER() OVER (
                PARTITION BY query ORDER BY score DESC,evalue,id
            ) AS rank FROM hits
        ) WHERE rank <= ? ORDER BY id""",
            (top,),
        )
        for (data,) in cursor:
            yield json.loads(data)


def write_output(
    rows: Iterable[dict[str, str]],
    output_fields: list[str],
    outpath: Path | None,
    compress: bool,
    header: bool,
    annot_cols: list[str] | None,
) -> None:
    """Write tab-separated hits or consensus records as they arrive.

    Parameters
    ----------
    rows : iterable of dict
        Records keyed by output column name.
    output_fields, annot_cols : list of str
        Primary fields followed by any annotation columns.
    outpath : Path, optional
        Output file. Omit to write standard output.
    compress, header : bool
        Enable gzip and include column names, respectively.

    Returns
    -------
    None
        Writes the requested records.

    Raises
    ------
    ValueError
        If compression is requested for standard output.
    """
    if compress and outpath is None:
        raise ValueError("--compress requires --out path")
    columns = [*output_fields, *(annot_cols or ())]
    if outpath is not None:
        outpath.parent.mkdir(parents=True, exist_ok=True)
    with (
        nullcontext(sys.stdout)
        if outpath is None
        else gzip.open(outpath, "wt")
        if compress
        else outpath.open("w")
    ) as stream:
        if header:
            stream.write("\t".join(columns) + "\n")
        for row in rows:
            stream.write("\t".join(row.get(key, "") for key in columns) + "\n")


def build_go_consensus_rows(
    rows: list[dict[str, str]],
    consensus_id: str,
    n_queries_total: int,
    min_support: float,
    include_failed: bool,
) -> list[dict[str, str]]:
    """Aggregate GO-term support across distinct query IDs."""
    votes: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        go_id = row.get("go_id", "")
        qseqid = row.get("qseqid", "")
        if go_id and qseqid:
            # Count support per distinct query ID to avoid over-weighting duplicated rows.
            votes[go_id].add(qseqid)

    counts = sorted(
        ((go, len(qids)) for go, qids in votes.items()),
        key=lambda pair: (-pair[1], pair[0]),
    )
    return list(
        _consensus_records(
            counts, consensus_id, n_queries_total, min_support, include_failed
        )
    )


def _consensus_records(counts, consensus_id, total, minimum, include_failed):
    for go_id, support in counts:
        fraction = support / total if total else 0
        passes = fraction >= minimum
        if passes or include_failed:
            yield dict(
                consensus_qseqid=consensus_id,
                go_id=go_id,
                support_n_queries=str(support),
                n_queries_total=str(total),
                support_frac_queries=f"{fraction:.6f}",
                passes_min_support="true" if passes else "false",
            )


def _preflight(args, saved_db, binary):
    inputs = [args.query, args.target, binary]
    if args.target_annotations:
        inputs.append(args.target_annotations)
    for path in inputs:
        if not path.is_file():
            raise ValueError(f"Missing input file: {path}")
    destinations = [
        p.resolve() for p in (args.out, args.consensus_go_out, saved_db) if p
    ]
    paths = [p.resolve() for p in inputs]
    for path in destinations:
        if args.tmpdir.resolve().is_relative_to(path):
            raise ValueError(f"Output overlaps temporary directory: {path}")
        if any(
            path == other
            or path in other.parents
            or other in path.parents
            or (path.exists() and other.exists() and path.samefile(other))
            for other in paths
        ):
            raise ValueError(f"Overlapping input or output path: {path}")
        if path.exists() and not path.is_file():
            raise ValueError(f"Expected an output file: {path}")
        paths.append(path)
    if saved_db and saved_db.exists() and not args.force:
        raise ValueError(
            f"Saved database already exists: {saved_db}. Use --force to replace it."
        )
    # Backend passthrough must not redirect files around the staged publishers.
    managed = {
        "--in",
        "--db",
        "--query",
        "--out",
        "--outfmt",
        "--compress",
        "--threads",
        "--header",
        "--un",
        "--al",
        "--unal",
        "--unfmt",
        "--alfmt",
        "--log",
        "--tmpdir",
    }
    for option in split_raw_kwargs(args.kwargs_makedb) + split_raw_kwargs(
        args.kwargs_blastp
    ):
        if option.partition("=")[0] in managed or (
            not option.startswith("--") and option[:2] in {"-o", "-d", "-q", "-p", "-f"}
        ):
            raise ValueError(f"Pass {option} through the corresponding Twig option")
    if args.compress and args.out is None:
        raise ValueError("--compress requires --out")
    if args.consensus_go_out and not args.target_annotations:
        raise ValueError("--consensus-go-out requires --target-annotations")
    if args.threads < 1 or args.max_target_seqs < 0:
        raise ValueError("Require positive --threads and nonnegative --max-target-seqs")
    if (
        not math.isfinite(args.evalue)
        or args.evalue <= 0
        or (
            args.bitscore is not None
            and (not math.isfinite(args.bitscore) or args.bitscore < 0)
        )
    ):
        raise ValueError("Invalid DIAMOND score or E-value")
    if args.min_qcov is not None and not (0.0 <= args.min_qcov <= 1.0):
        raise ValueError("--min-qcov must be between 0 and 1")
    if args.min_scov is not None and not (0.0 <= args.min_scov <= 1.0):
        raise ValueError("--min-scov must be between 0 and 1")
    if args.top_hits is not None and args.top_hits < 1:
        raise ValueError("--top-hits must be >= 1")
    if args.consensus_go_min_support is not None and not (
        0.0 <= args.consensus_go_min_support <= 1.0
    ):
        raise ValueError("--consensus-go-min-support must be between 0 and 1")
    if args.consensus_go_out is not None and not args.consensus_go_id:
        raise ValueError("--consensus-go-id is required when --consensus-go-out is set")


def _parse_hits(stream, fields):
    for number, line in enumerate(stream, 1):
        values = line.rstrip("\r\n").split("\t")
        if len(values) != len(fields):
            raise ValueError(
                f"DIAMOND row {number}: expected {len(fields)} fields, found {len(values)}"
            )
        yield dict(zip(fields, values))


def _publish(staged, exclusive):
    """Publish staged files and restore earlier outputs on a rename failure."""
    published = []
    try:
        for dest, tmp in staged.items():
            backup = None
            if dest == exclusive:
                # Another simultaneous --save-db may have finished since preflight.
                os.link(tmp, dest)
            else:
                if dest.exists():
                    backup = tmp.parent / (tmp.name + ".previous")
                    os.link(dest, backup)
                tmp.replace(dest)
            published.append((dest, backup))
    except OSError:
        for dest, backup in reversed(published):
            if backup is None:
                dest.unlink()
            else:
                backup.replace(dest)
        raise


def _run_diamond_bl(args):
    set_log_level(args.log_level)
    # --tmpdir is created if named; otherwise TWIG_TMPDIR, Slurm or system temp.
    if args.tmpdir is not None:
        args.tmpdir.mkdir(parents=True, exist_ok=True)
    chosen = resolve_scratch(args.tmpdir)
    args.tmpdir = chosen.base
    saved_db = (
        Path(str(make_db_prefix(args.target, args.tmpdir)) + ".dmnd").resolve()
        if args.save_db and not is_db_target(args.target, args.target_is_db)
        else None
    )
    diamond_bin = resolve_diamond_binary(args.binary)
    _preflight(args, saved_db, diamond_bin)
    for message in chosen.warnings:
        logger.warning(message)
    annotation = _annotations(args)
    fields = _fields(args)

    args.tmpdir.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        work = Path(stack.enter_context(TemporaryDirectory(dir=args.tmpdir)))
        staged = {}
        for dest in (args.out, args.consensus_go_out):
            if dest is not None:
                dest = dest.resolve()
                dest.parent.mkdir(parents=True, exist_ok=True)
                folder = Path(stack.enter_context(TemporaryDirectory(dir=dest.parent)))
                staged[dest] = folder / "result"
        database = args.target
        if not is_db_target(args.target, args.target_is_db):
            database = call_diamond_makedb(
                diamond_bin,
                args.target,
                work / "target",
                args.threads,
                args.kwargs_makedb,
            )
            if saved_db:
                staged[saved_db] = database
        raw = work / "hits.tsv"
        with raw.open("w") as output:
            run_blastp(
                diamond_bin,
                args.query,
                database,
                args.threads,
                args.evalue,
                args.bitscore,
                args.max_target_seqs,
                args.ultra_sensitive,
                fields[1],
                args.kwargs_blastp,
                stdout=output,
                tmpdir=work,
            )
        hits_output = staged[args.out.resolve()] if args.out else work / "stdout.tsv"
        go_output = (
            staged[args.consensus_go_out.resolve()] if args.consensus_go_out else None
        )
        _write_tables(args, stack, raw, hits_output, go_output, fields, annotation)
        _publish(staged, saved_db if not args.force else None)
        if args.out is None:
            with hits_output.open() as stream:
                shutil.copyfileobj(stream, sys.stdout)


def _annotations(args):
    annotations, annotation_cols, match_mode = None, None, "exact"
    if args.target_annotations:
        fmt = detect_annotation_format(args.target_annotations, args.annotation_format)
        annotations, annotation_cols = load_annotations(
            args.target_annotations, fmt, args.annotation_key, args.annotation_cols
        )
        if fmt in {"gaf", "gpa"}:
            match_mode = "exact_then_gene_fallback"
    if args.consensus_go_out and "go_id" not in (annotation_cols or []):
        raise ValueError("--consensus-go-out requires an annotation column named go_id")
    return annotations, annotation_cols, match_mode


def _fields(args):
    if args.outfmt is None:
        output_fields = list(DEFAULT_EXTENDED_FIELDS)
    elif len(args.outfmt) == 0:
        output_fields = [
            "qseqid",
            "sseqid",
            "pident",
            "length",
            "mismatch",
            "gapopen",
            "qstart",
            "qend",
            "sstart",
            "send",
            "evalue",
            "bitscore",
        ]
    else:
        output_fields = list(args.outfmt)
    internal_fields = list(output_fields)

    # Ensure fields needed for ranking/filtering are always present internally.
    for needed in ("qseqid", "sseqid", "bitscore", "evalue"):
        if needed not in internal_fields:
            internal_fields.append(needed)
    if args.min_qcov is not None and "qcovhsp" not in internal_fields:
        internal_fields.append("qcovhsp")
    if args.min_scov is not None and "scovhsp" not in internal_fields:
        internal_fields.append("scovhsp")

    return output_fields, internal_fields


def _write_tables(args, stack, raw, hits_output, go_output, fields, annotation):
    output_fields, internal_fields = fields
    annotations, annotation_cols, match_mode = annotation
    work = raw.parent
    votes = None
    if go_output:
        # Count distinct queries before annotation expansion, even those
        # without any GO terms. Store votes on disk for large annotated runs.
        votes = stack.enter_context(closing(sqlite3.connect(work / "go.sqlite")))
        votes.execute("CREATE TABLE queries (id TEXT PRIMARY KEY)")
        votes.execute(
            "CREATE TABLE votes (go_id TEXT, query TEXT, PRIMARY KEY(go_id,query))"
        )

    def annotated(rows):
        for row in rows:
            qid = row["qseqid"]
            if votes is not None and qid:
                votes.execute("INSERT OR IGNORE INTO queries VALUES (?)", (qid,))
            for hit in expand_rows_with_annotations(
                [row], annotations, annotation_cols, match_mode=match_mode
            ):
                if votes is not None and qid and hit.get("go_id"):
                    votes.execute(
                        "INSERT OR IGNORE INTO votes VALUES (?,?)",
                        (hit["go_id"], qid),
                    )
                yield hit

    with raw.open() as stream:
        rows = _selected_rows(
            _parse_hits(stream, internal_fields),
            args.min_qcov,
            args.min_scov,
            1 if args.best_hit_only else args.top_hits,
            work,
        )
        write_output(
            annotated(rows),
            output_fields,
            hits_output,
            args.compress,
            args.header,
            annotation_cols,
        )
    if votes is not None:
        total = votes.execute("SELECT COUNT(*) FROM queries").fetchone()[0]
        counts = votes.execute(
            "SELECT go_id,COUNT(*) AS n FROM votes GROUP BY go_id ORDER BY n DESC,go_id"
        )
        consensus = _consensus_records(
            counts,
            args.consensus_go_id,
            total,
            args.consensus_go_min_support,
            args.consensus_go_include_failed,
        )
        write_output(
            consensus,
            CONSENSUS_GO_FIELDS,
            go_output,
            args.consensus_go_out.suffix == ".gz",
            True,
            None,
        )


def run_diamond_bl(args):
    """Search a protein database and publish the requested hit and GO tables.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed diamond-bl options.

    Returns
    -------
    None
        Writes the requested output files or prints hits on standard output.

    Raises
    ------
    TwigError
        If inputs overlap outputs, the configuration is invalid or a backend fails.
    """
    try:
        _run_diamond_bl(args)
    except (OSError, ValueError, sqlite3.Error) as exc:
        raise TwigError(f"DIAMOND search failed: {exc}") from exc


def main():
    from ..cli.subcommands import get_parser_diamond_bl

    parser = get_parser_diamond_bl()
    args = parser.parse_args()
    run_diamond_bl(args)


if __name__ == "__main__":
    main()
