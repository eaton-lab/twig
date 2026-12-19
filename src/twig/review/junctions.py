"""Index optional native STAR junction counts by sample, assembly and stranded intron."""

import gzip
import sqlite3
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.review.pins import _digest, _pin
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader


def _junction_index(manifest, directory, pins, *, read_only=False):
    if not manifest:
        return None
    manifest = _pin(manifest, pins)
    sources = []
    seen = set()
    paths = set()
    with manifest.open() as stream:
        rows = DictReader(stream, delimiter="\t")
        fields = {"assembly", "genome_sha256", "library", "star_junctions"}
        if not fields <= set(rows.fieldnames or []):
            raise TwigError("Splice manifest requires " + ", ".join(sorted(fields)))
        for row in rows:
            assembly, genome, lib = (
                (row[k] or "").strip() for k in ("assembly", "genome_sha256", "library")
            )
            path = (manifest.parent / (row["star_junctions"] or "").strip()).resolve()
            if (
                not assembly
                or not lib
                or len(genome) != 64
                or any(c not in "0123456789abcdef" for c in genome)
                or (assembly, genome, lib) in seen
                or path in paths
                or not path.is_file()
            ):
                raise TwigError(
                    f"Invalid or repeated splice library at {manifest}:{rows.line_num}"
                )
            seen.add((assembly, genome, lib))
            paths.add(path)
            _pin(path, pins)
            sources.append((assembly, genome, lib, path, pins[str(path)]))
    if not sources:
        raise TwigError("Empty splice library manifest")
    signature = _digest(
        [
            [assembly, genome, lib, str(path), sha]
            for assembly, genome, lib, path, sha in sources
        ]
    )
    target = directory / ("junctions-v1-" + signature + ".sqlite")
    if read_only and not target.is_file():
        raise TwigError("Saved splice evidence index is missing")
    if not target.exists():
        # Build in private storage before publication so a failed import or a
        # concurrent reader cannot see an incomplete set of libraries.
        with TemporaryDirectory(dir=directory) as temporary:
            tmp = Path(temporary) / "index.sqlite"
            with closing(sqlite3.connect(tmp)) as db, db:
                db.execute(
                    "CREATE TABLE libraries (id INTEGER PRIMARY KEY, assembly, genome, library)"
                )
                db.execute(
                    "CREATE TABLE counts (lib INTEGER, contig TEXT, start INTEGER, end INTEGER, strand TEXT, uniq INTEGER, multi INTEGER, overhang INTEGER)"
                )
                for assembly, genome, lib, path, sha in sources:
                    key = db.execute(
                        "INSERT INTO libraries(assembly,genome,library) VALUES(?,?,?)",
                        (assembly, genome, lib),
                    ).lastrowid
                    db.executemany(
                        "INSERT INTO counts VALUES (?,?,?,?,?,?,?,?)",
                        _star_records(key, path),
                    )
                    if digest_file(path) != sha:
                        raise TwigError(
                            f"Splice evidence changed during import: {path}"
                        )
                try:
                    db.execute(
                        "CREATE UNIQUE INDEX lookup ON counts(lib,contig,start,end,strand)"
                    )
                except sqlite3.IntegrityError as exc:
                    raise TwigError(
                        "Repeated stranded intron in a STAR library"
                    ) from exc
            tmp.replace(target)
    _pin(target, pins)
    return target


def _star_records(key, path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for i, line in enumerate(stream, 1):
            try:
                contig, start, end, strand, motif, annot, uniq, multi, over = (
                    line.split()
                )
                start, end, strand, motif, annot, uniq, multi, over = map(
                    int, (start, end, strand, motif, annot, uniq, multi, over)
                )
                if (
                    start < 1
                    or end < start
                    or strand not in (0, 1, 2)
                    or not 0 <= motif <= 6
                    or annot not in (0, 1)
                    or min(uniq, multi, over) < 0
                ):
                    raise ValueError
            except ValueError as exc:
                raise TwigError(f"Invalid STAR SJ.out.tab row at {path}:{i}") from exc
            if strand:
                yield (
                    key,
                    contig,
                    start - 1,
                    end,
                    "+" if strand == 1 else "-",
                    uniq,
                    multi,
                    over,
                )


def _splice_counts(db, assembly, genome, own):
    if not own or own.get("status") != "verified_genomic_sequence":
        return {
            "status": "unassessed",
            "reason": "no verified projection on the sample genome",
        }
    intron = own.get("terminal_intron")
    if not intron:
        return {
            "status": "unassessed",
            "reason": "no archived terminal coding-exon junction",
        }
    result = dict(contig=own["contig"], strand=own["strand"], intron=intron)
    if db is None or not genome:
        return dict(
            **result, status="unassessed", reason="no matching RNA evidence supplied"
        )
    # A left join distinguishes a surveyed library with zero observations from
    # a assembly or assembly for which the reviewer supplied no RNA evidence.
    rows = db.execute(
        """SELECT library, coalesce(uniq,0),coalesce(multi,0),coalesce(overhang,0)
      FROM libraries LEFT JOIN counts ON lib=libraries.id AND contig=? AND strand=? AND start=? AND end=?
      WHERE assembly=? AND genome=? ORDER BY library""",
        (own["contig"], own["strand"], *intron, assembly, genome),
    ).fetchall()
    if not rows:
        return dict(
            **result,
            status="unassessed",
            reason="no libraries for this assembly and assembly",
        )
    return dict(
        **result,
        status="assessed",
        unique_reads=sum(r[1] for r in rows),
        libraries=[
            dict(
                library=r[0],
                unique_reads=r[1],
                multimapping_reads=r[2],
                max_overhang=r[3],
            )
            for r in rows
        ],
    )
