"""Build explicit isoform parent maps from sample annotations and a crosswalk."""

import csv
import gzip
import hashlib
import io
import json
import re
import shutil
from argparse import Namespace
from collections import Counter, defaultdict
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import unquote

from loguru import logger

from twig.locus.gene_parts import _OrderedGenes
from twig.utils.exceptions import TwigError
from twig.utils.legacy import DictReader

PARENT_TABLE_COLUMNS = ("protein_id", "source_protein_id", "contig", "source_gene_id")
_REQUIRED_CROSSWALK = {"exported_protein_id", "assembly", "source_protein_id"}
_GTF_ATTRIBUTE = re.compile(r'(\S+)\s+"([^"]*)"')
_SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
_NCBI_CDS = re.compile(r"lcl\|([^|]+)_cds_(.+)_[0-9]+")
_FEATURE_PREFIX = re.compile(r"^(?:transcript:|mRNA:|rna-|cds-|CDS:)")
_TRANSCRIPT_KEYS = ("ID", "Name", "transcript_id", "Accession", "transcript_accession")
_CDS_KEYS = (
    "ID",
    "Name",
    "protein_id",
    "Protein_Accession",
    "Parent_Accession",
    "transcript_id",
)
_PARTIAL_BRAKER_ID = re.compile(r"(g[0-9]+\.t[0-9]+)$")


def _open_text(path):
    return (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8", newline=""
    )


def _reader(stream, path, required):
    reader = DictReader(stream, delimiter="\t")
    header = reader.fieldnames or []
    if not required <= set(header) or len(set(header)) != len(header):
        raise TwigError(
            f"{path}: expected unique TSV columns including {sorted(required)}"
        )
    return reader


def _input_pin(path, before):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    after = path.stat()
    if (before.st_ino, before.st_dev, before.st_size, before.st_mtime_ns) != (
        after.st_ino,
        after.st_dev,
        after.st_size,
        after.st_mtime_ns,
    ):
        raise TwigError(f"{path}: input changed while the parent maps were built")
    return digest.hexdigest()


def _samples(args):
    sources = {}

    def add(sample, value, base):
        if not _SAMPLE.fullmatch(sample) or not value.strip() or sample in sources:
            raise TwigError(
                f"Invalid or repeated sample or annotation path for {sample!r}"
            )
        path = base / value
        if not path.is_file():
            raise TwigError(f"{sample}: annotation file not available at {path}")
        sources[sample] = path.absolute()

    if args.samples is not None:
        with _open_text(args.samples) as stream:
            reader = _reader(stream, args.samples, {"assembly", "gff"})
            for row in reader:
                if None in row or None in row.values():
                    raise TwigError(
                        f"{args.samples}:{reader.line_num}: incomplete manifest row"
                    )
                add(row["assembly"], row["gff"], args.samples.parent)
    else:
        for item in args.gff:
            sample, _, value = item.partition("=")
            add(sample, value, Path.cwd())
    if not sources:
        raise TwigError("Supply at least one sample and annotation")
    return sources


def _crosswalk(path, sources):
    rows = {sample: [] for sample in sources}
    seen = set()
    with _open_text(path) as stream:
        reader = _reader(stream, path, _REQUIRED_CROSSWALK)
        for row in reader:
            if None in row or None in row.values():
                raise TwigError(f"{path}:{reader.line_num}: incomplete crosswalk row")
            sample = row["assembly"]
            if sample not in rows:
                continue
            protein = row["exported_protein_id"]
            source = row["source_protein_id"]
            namespace, separator, _ = protein.partition("__")
            if (
                not protein
                or any(char.isspace() for char in protein)
                or not source.strip()
                or protein in seen
                or (separator and namespace != sample)
            ):
                raise TwigError(
                    f"{path}:{reader.line_num}: invalid or repeated protein ID {protein!r}"
                )
            seen.add(protein)
            rows[sample].append(
                (
                    protein,
                    source,
                    row.get("source_cds_id", ""),
                    row.get("source_transcript_id", ""),
                    row.get("source_gene_id", ""),
                )
            )
    if missing := [sample for sample, entries in rows.items() if not entries]:
        raise TwigError(f"No crosswalk records for assemblies: {', '.join(missing)}")
    return rows


def _keys(identifier):
    if not identifier:
        return set()
    keys = {identifier, _FEATURE_PREFIX.sub("", identifier)}
    if "|PACid:" in identifier:
        accession, pacid = identifier.split("|PACid:", 1)
        keys.update((accession, f"PACid:{pacid}"))
    return keys


def _query(source, cds, transcript):
    evidence = [_keys(value) for value in (transcript, cds, source) if value]
    ncbi = _NCBI_CDS.fullmatch(cds)
    if ncbi:
        evidence.append(_keys(ncbi[2]))
    return evidence, ncbi[1] if ncbi else None


def _attributes(text):
    if "=" not in text:
        return dict(_GTF_ATTRIBUTE.findall(text))
    return {
        key: value if key == "Parent" else unquote(value)
        for key, value in (
            part.split("=", 1) for part in text.split(";") if "=" in part
        )
    }


def _aliases(info, fields):
    aliases = {alias for field in fields for alias in _keys(info.get(field))}
    aliases.update(f"PACid:{info[key]}" for key in ("pacid", "PACid") if key in info)
    return aliases


def _annotation_index(path, wanted):
    """Index only relevant aliases and record disjoint or opposite-strand gene features."""
    parents = defaultdict(set)
    aliases = defaultdict(set)
    coordinates = {}
    ordered = _OrderedGenes(path)
    gtf_genes = set()
    with _open_text(path) as stream:
        for line_no, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith(("#", "track ", "browser ")) or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t", 8)
            if len(fields) != 9:
                raise TwigError(f"{path}:{line_no}: expected nine annotation columns")
            contig, _, feature, start, end, _, strand, _, text = fields
            feature = feature.lower()
            if feature not in {"cds", "transcript"} and not feature.endswith(
                ("gene", "rna", "_transcript")
            ):
                continue
            info = _attributes(text)
            gene = info.get("gene_id")
            if feature.endswith("gene"):
                if ordered._add(fields, info, line_no):
                    continue
                if gid := info.get("ID") or gene:
                    key = (contig, gid)
                    try:
                        interval = (int(start), int(end), strand)
                    except ValueError as exc:
                        raise TwigError(
                            f"{path}:{line_no}: invalid gene coordinates"
                        ) from exc
                    if not 1 <= interval[0] <= interval[1]:
                        raise TwigError(f"{path}:{line_no}: invalid gene interval")
                    # Keep repeated coordinates for reporting without allocating a set per gene.
                    first = coordinates.setdefault(key, interval)
                    if isinstance(first, set):
                        first.add(interval)
                    elif first != interval:
                        coordinates[key] = {first, interval}
                continue

            declared_parents = [
                unquote(value) for value in info.get("Parent", "").split(",") if value
            ]
            if gene and "Parent" not in info:
                gtf_genes.add((contig, gene))
            names = _aliases(info, _CDS_KEYS if feature == "cds" else _TRANSCRIPT_KEYS)
            if feature == "cds":
                targets = declared_parents or [
                    info.get("transcript_id") or gene or text.rstrip(";")
                ]
            else:
                targets = [info.get("ID") or info.get("transcript_id")]
            for target in filter(None, targets):
                key = (contig, target)
                if feature == "cds":
                    linked = [gene] if gene else []
                    target_aliases = names | _keys(target)
                else:
                    linked = declared_parents or ([gene] if gene else [])
                    target_aliases = names
                if linked:
                    parents[key].update((contig, parent) for parent in linked)
                if short := _PARTIAL_BRAKER_ID.search(target):
                    target_aliases = target_aliases | {short[1]}
                for alias in target_aliases & wanted:
                    aliases[alias].add(key)

    # An ordered feature is a single parent even when it has disjoint parts.
    # Other repeated IDs still go through the existing ambiguity checks.
    for contig, gid, strand, intervals in ordered._intervals():
        if (contig, gid) in coordinates:
            raise TwigError(f"{path}: mixed ordered and ordinary rows for gene {gid!r}")
        coordinates[contig, gid] = (intervals[0][0], intervals[-1][1], strand)
    genes = coordinates.keys() | gtf_genes
    index = {}
    for alias, targets in aliases.items():
        index[alias] = {
            gene
            for target in targets
            for gene in (
                parents.get(target, set()) | ({target} if target in genes else set())
            )
            if gene in genes
        }
    disjoint = {
        key: sorted(intervals)
        for key, intervals in coordinates.items()
        if isinstance(intervals, set)
        and (
            max(interval[0] for interval in intervals)
            > min(interval[1] for interval in intervals)
            or len({interval[2] for interval in intervals}) > 1
        )
    }
    return index, disjoint


def _resolve(index, query, contig, gene):
    matches = []
    observed = set()
    for aliases in query:
        candidates = set().union(*(index.get(alias, ()) for alias in aliases))
        if candidates:
            observed.update(candidates)
            matches.append(candidates)
    if not matches:
        return None, "no_gff_parent", []
    candidates = set.intersection(*matches)
    candidates = {
        parent
        for parent in candidates
        if (not contig or parent[0] == contig) and (not gene or parent[1] == gene)
    }
    if len(candidates) == 1:
        return next(iter(candidates)), "resolved", []
    if candidates:
        return None, "multiple_gff_parents", sorted(candidates)
    return None, "conflicting_parent_evidence", sorted(observed)


def _write_sample(sample, path, rows, output, unresolved):
    before = path.stat()
    queries = [
        _query(source, cds, transcript) for _, source, cds, transcript, _ in rows
    ]
    wanted = {alias for query, _ in queries for keys in query for alias in keys}
    index, disjoint = _annotation_index(path, wanted)
    decisions = [
        _resolve(index, query, contig, gene)
        for (_, _, _, _, gene), (query, contig) in zip(rows, queries, strict=True)
    ]
    count = Counter(parent for parent, _, _ in decisions if parent)
    reasons = Counter()
    destination = output / f"{sample}.tsv.gz"
    with (
        destination.open("xb") as raw,
        gzip.GzipFile(
            filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=3
        ) as compressed,
        io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream,
    ):
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(PARENT_TABLE_COLUMNS)
        for (protein, source, cds, transcript, gene), (
            parent,
            reason,
            candidates,
        ) in zip(rows, decisions, strict=True):
            intervals = []
            if parent in disjoint and count[parent] > 1:
                # A multipart feature or reused ID cannot establish that its
                # separately exported proteins are alternative transcripts.
                intervals = disjoint[parent]
                candidates = [parent]
                parent, reason = None, "disjoint_gene_features"
            if parent is None:
                unresolved.writerow(
                    (
                        sample,
                        protein,
                        source,
                        cds,
                        transcript,
                        gene,
                        reason,
                        json.dumps(candidates),
                        json.dumps(intervals),
                    )
                )
            reasons[reason] += 1
            writer.writerow((protein, source, *(parent or ("", ""))))
    logger.info(
        f"{sample}: {reasons['resolved']:,}/{len(rows):,} protein parents resolved"
    )
    return {
        "gff": str(path),
        "gff_sha256": _input_pin(path, before),
        "map": destination.name,
        "map_sha256": _input_pin(destination, destination.stat()),
        "proteins": len(rows),
        "decisions": dict(reasons),
    }


def run_isoform_map(args: Namespace) -> None:
    """Build exporter-compatible annotation parent tables and an evidence log.

    Args
    ----
    args : argparse.Namespace
        Sample GFF arguments or a two-column manifest, plus a protein
        crosswalk and new output directory.

    Returns
    -------
    None
        Writes one compressed parent table per sample, an unresolved TSV,
        and a checksum receipt.

    Raises
    ------
    TwigError
        If the sample inputs or crosswalk are malformed, or the destination exists.
    OSError
        If input or output files cannot be accessed.
    """
    _build_maps(
        _samples(args), args.protein_crosswalk.absolute(), args.output.absolute()
    )


def _write_sample_shard(sample, annotation, rows, *, staging, work):
    # Each worker owns its evidence file, then the parent merges in roster order.
    with (work / f"{sample}.unresolved").open(
        "x", encoding="utf-8", newline=""
    ) as stream:
        unresolved = csv.writer(stream, delimiter="\t", lineterminator="\n")
        return _write_sample(sample, annotation, rows, staging, unresolved)


def _build_maps(sources, path, output, crosswalk_reference=None, *, execute=map):
    """Resolve the given sample annotations and publish the maps together."""
    if output.exists() or output.is_symlink():
        raise TwigError(f"Output already exists: {output}")
    before = path.stat()
    rows = _crosswalk(path, sources)
    crosswalk_pin = _input_pin(path, before)
    with TemporaryDirectory(prefix=".isoform-map-", dir=output.parent) as temporary:
        work = Path(temporary)
        staging = work / "maps"
        staging.mkdir()
        with (staging / "unresolved.tsv").open(
            "x", encoding="utf-8", newline=""
        ) as stream:
            unresolved = csv.writer(stream, delimiter="\t", lineterminator="\n")
            unresolved.writerow(
                (
                    "assembly",
                    "protein_id",
                    "source_protein_id",
                    "source_cds_id",
                    "source_transcript_id",
                    "source_gene_hint",
                    "reason",
                    "candidate_parents",
                    "gene_intervals",
                )
            )
            write_sample = partial(_write_sample_shard, staging=staging, work=work)
            summaries = dict(
                zip(
                    sources,
                    execute(
                        write_sample,
                        sources,
                        sources.values(),
                        (rows.pop(sample) for sample in sources),
                    ),
                    strict=True,
                )
            )
            for sample in summaries:
                with (work / f"{sample}.unresolved").open(
                    encoding="utf-8", newline=""
                ) as shard:
                    shutil.copyfileobj(shard, stream)
        receipt = {
            "crosswalk": str(crosswalk_reference or path),
            "crosswalk_sha256": crosswalk_pin,
            "assemblies": summaries,
        }
        (staging / "receipt.json").write_text(
            json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
        )
        if output.exists() or output.is_symlink():
            raise TwigError(f"Output already exists: {output}")
        staging.rename(output)
    logger.info(f"Wrote {len(sources)} assembly maps to {output}")
    return receipt
