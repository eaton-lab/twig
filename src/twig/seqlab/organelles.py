"""Find organelle contigs in a genome and GFF, and drop their genes.

Organelle genes are high-copy, conserved and often transferred to the
nucleus, so they form large spurious families and duplicate annotation IDs.
twig ingest removes them by default; ``--keep-organelles`` keeps them.

Three signals mark a contig as an organelle:

1. A GFF ``region`` row with ``genome=chloroplast``, ``mitochondrion`` or a
   similar value (NCBI RefSeq and GenBank exports).
2. A genome FASTA description that names the organelle, for example
   ``>NC_000932.1 Arabidopsis thaliana chloroplast, complete genome``.
3. A contig name such as ChrC, ChrM, Pt, Mt or chloroplast (TAIR, Phytozome
   and many assembler conventions).
"""

from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

from twig.locus.annotation import _annotation, _fasta, _open
from twig.seqlab.isoform_map import _NCBI_CDS, _keys
from twig.seqlab.prepare_ids import _ID_FIELDS, _PROTEIN_ISOFORM

# Values of the GFF3 ``genome`` attribute and FASTA description words.
_KINDS = {
    "chloroplast": "plastid",
    "plastid": "plastid",
    "plastome": "plastid",
    "apicoplast": "plastid",
    "chromoplast": "plastid",
    "leucoplast": "plastid",
    "cyanelle": "plastid",
    "mitochondrion": "mitochondrion",
    "mitochondrial": "mitochondrion",
    "mitochondria": "mitochondrion",
    "kinetoplast": "mitochondrion",
}
_DESCRIPTION = re.compile(r"\b(" + "|".join(_KINDS) + r")\b", re.I)
# Whole-name matches only, so chromosome names such as Chr1 or C01 never hit.
_NAME = re.compile(
    r"(?:chr)?(?P<kind>c|m|cp|pt|mt|mito|chloroplast|plastid|plastome|"
    r"mitochondrion|mitochondria)",
    re.I,
)
_NAME_KINDS = {"c": "plastid", "cp": "plastid", "pt": "plastid", "m": "mitochondrion"}
_NAME_KINDS.update(mt="mitochondrion", mito="mitochondrion")

CONTIG_FIELDS = ("assembly", "seqid", "kind", "evidence", "action", "models")
PROTEIN_FIELDS = ("assembly", "file", "record_id", "status")


def _name_kind(seqid: str) -> str | None:
    match = _NAME.fullmatch(seqid)
    if not match:
        return None
    # A bare C or M is only accepted with the chr prefix.
    word = match["kind"].lower()
    if word in {"c", "m"} and not seqid.lower().startswith("chr"):
        return None
    return _NAME_KINDS.get(word) or _KINDS.get(word)


def detect(genome: Path | None, gff: Path | None, aliases: dict | None = None) -> dict:  # noqa: E501
    """Find organelle contigs in one sample.

    Parameters
    ----------
    genome : pathlib.Path or None
        Genome FASTA whose headers are scanned.
    gff : pathlib.Path or None
        GFF3 whose region rows and seqids are scanned.
    aliases : dict, optional
        GFF seqid to FASTA seqid, from the sample's seqid_map.

    Returns
    -------
    dict
        ``{seqid: (kind, evidence)}`` keyed by every name the contig has in
        the GFF or the FASTA, so callers can match either namespace.
        ``evidence`` joins the signals found: ``gff_region``,
        ``fasta_description`` and ``seqid_name``.
    """
    aliases = aliases or {}
    reverse = {fasta: gff_id for gff_id, fasta in aliases.items()}
    found = defaultdict(lambda: [None, set()])

    def mark(seqid, kind, evidence):
        entry = found[seqid]
        entry[0] = entry[0] or kind
        entry[1].add(evidence)

    seqids = set()
    if gff:
        with _open(gff) as stream:
            for line in stream:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 9:
                    continue
                seqids.add(fields[0])
                if fields[2] != "region":
                    continue
                for part in fields[8].split(";"):
                    key, _, value = part.partition("=")
                    if key == "genome" and unquote(value).lower() in _KINDS:
                        mark(fields[0], _KINDS[unquote(value).lower()], "gff_region")
    if genome:
        # Read headers only; the sequence lines are skipped without storing.
        with _open(genome) as stream:
            for line in stream:
                if not line.startswith(">"):
                    continue
                name, _, description = line[1:].strip().partition(" ")
                seqids.add(name)
                if word := _DESCRIPTION.search(description):
                    mark(name, _KINDS[word[1].lower()], "fasta_description")
    for seqid in seqids:
        if kind := _name_kind(seqid):
            mark(seqid, kind, "seqid_name")
    # Report each contig under both of its names.
    result = {}
    for seqid, (kind, evidence) in found.items():
        for name in {seqid, aliases.get(seqid, seqid), reverse.get(seqid, seqid)}:
            old = result.get(name)
            merged = set(evidence) | (set(old[1].split(",")) if old else set())
            result[name] = (kind, ",".join(sorted(merged)))
    return result


def filter_gff(source: Path, dest: Path, seqids) -> int:
    """Copy a GFF3 without rows or sequence-region pragmas on the given seqids.

    Parameters
    ----------
    source : pathlib.Path
        GFF3, plain or gzipped.
    dest : pathlib.Path
        Gzipped output.
    seqids : collection of str
        Contigs to drop.

    Returns
    -------
    int
        Feature rows removed.
    """
    removed = 0
    with _open(source) as inp, gzip.open(dest, "wt", compresslevel=6) as out:
        for line in inp:
            if line.startswith("##FASTA"):
                # Embedded sequences are not used by Twig; drop them with the
                # organelle records rather than parse them.
                break
            if line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) > 1 and parts[1] in seqids:
                    continue
            elif not line.startswith("#"):
                seqid = line.split("\t", 1)[0]
                if seqid in seqids:
                    removed += 1
                    continue
            out.write(line)
    return removed


def _model_contigs(gff: Path, organelles) -> tuple[dict, dict]:
    """Map model aliases to placements and count models per organelle contig."""
    places, models = defaultdict(set), defaultdict(int)
    for transcript, model in _annotation(gff).items():
        if not model["features"]:
            continue
        contig = model["features"][0]["contig"]
        place = "organelle" if contig in organelles else "nuclear"
        if place == "organelle":
            models[contig] += 1
        rows = [model["attributes"], *(f["attributes"] for f in model["features"])]
        aliases = _keys(transcript)
        aliases.update(
            alias
            for row in rows
            for key in _ID_FIELDS
            if row.get(key)
            for alias in _keys(unquote(row[key]))
        )
        for alias in aliases:
            places[alias].add(place)
    return places, dict(models)


def _record_hints(identifier: str, kind: str) -> set:
    """Aliases under which a FASTA record may appear in the GFF."""
    hints = _keys(identifier)
    if kind == "pep":
        # Provider protein suffixes, as in the CDS link check.
        if identifier.endswith(".p"):
            hints.add(identifier.removesuffix(".p"))
        if _PROTEIN_ISOFORM.search(identifier):
            hints.add(_PROTEIN_ISOFORM.sub(r"_T\1", identifier))
    elif insdc := _NCBI_CDS.fullmatch(identifier):
        hints.add(insdc[2])
    return hints


def filter_fasta(source: Path, dest: Path, kind: str, places: dict) -> dict:
    """Copy a supplied CDS or protein FASTA without organelle records.

    Parameters
    ----------
    source : pathlib.Path
        Author-supplied FASTA.
    dest : pathlib.Path
        Gzipped output.
    kind : {"cds", "pep"}
        Which file this is; selects the ID conventions to try.
    places : dict
        From ``_model_contigs``: GFF alias to placements.

    Returns
    -------
    dict
        ``removed`` count and ``records``: list of ``(record_id, status)`` for
        records that were removed (``organelle``), kept although they match
        both kinds of model (``ambiguous``), or kept because they match no GFF
        model (``unplaced``).
    """
    removed, records = 0, []
    with gzip.open(dest, "wt", compresslevel=6) as out:
        for header, sequence in _fasta(source, preserve_case=True):
            name = header.split()[0]
            found = set()
            for hint in _record_hints(name, kind):
                found |= places.get(hint, set())
            if found == {"organelle"}:
                removed += 1
                records.append((name, "organelle"))
                continue
            if len(found) > 1:
                records.append((name, "ambiguous"))
            elif not found:
                records.append((name, "unplaced"))
            out.write(f">{header}\n{sequence}\n")
    return dict(removed=removed, records=records)


def filter_supplied(task) -> tuple:
    """Detect organelles for a sample that supplied its own CDS or proteins.

    Parameters
    ----------
    task : tuple
        ``(name, genome, gff, seqid_map, supplied, folder, keep)`` where
        ``supplied`` maps ``cds``/``pep`` to paths and ``keep`` disables
        filtering.

    Returns
    -------
    tuple
        ``(name, organelles, outputs, report, models, only)``: the
        ``detect`` result, the written files by column, per-file counts and
        record statuses, the number of GFF models on each organelle contig,
        and whether the sample is an organelle genome with no nuclear models.
    """
    from twig.seqlab.extract import _seqid_map

    name, genome, gff, seqid_map, supplied, folder, keep = task
    aliases = _seqid_map(Path(seqid_map)) if seqid_map else {}
    organelles = detect(
        Path(genome) if genome else None, Path(gff) if gff else None, aliases
    )
    outputs, report = {}, {}
    if not organelles or not gff:
        return name, organelles, outputs, report, {}, False
    places, models = _model_contigs(Path(gff), organelles)
    # No nuclear model at all: this is an organelle genome, kept whole.
    only = not any("nuclear" in kinds for kinds in places.values())
    if keep or only:
        return name, organelles, outputs, report, models, only
    folder = Path(folder)
    for kind, path in sorted(supplied.items()):
        dest = folder / f"{name}.{kind}.fa.gz"
        report[kind] = filter_fasta(Path(path), dest, kind, places)
        outputs[kind] = dest
    dest = folder / f"{name}.gff3.gz"
    report["gff"] = dict(removed=filter_gff(Path(gff), dest, organelles))
    outputs["gff"] = dest
    return name, organelles, outputs, report, models, False


def write_report(path: Path, contigs, proteins) -> None:
    """Write the organelle contig table and the supplied-record table.

    Parameters
    ----------
    path : pathlib.Path
        ``organelles.tsv``; records go to ``organelle-records.tsv`` beside it.
    contigs : iterable of dict
        Rows with ``CONTIG_FIELDS``.
    proteins : iterable of dict
        Rows with ``PROTEIN_FIELDS``.
    """
    for target, fields, rows in (
        (path, CONTIG_FIELDS, contigs),
        (path.with_name("organelle-records.tsv"), PROTEIN_FIELDS, proteins),
    ):
        with target.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
