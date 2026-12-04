"""Build source crosswalks from FASTA IDs and explicit annotation links."""

import csv
import gzip
import io
import json
import re
import shutil
from collections import Counter, defaultdict
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import unquote

from twig.locus.annotation import _annotation, _fasta
from twig.seqlab.isoform_map import _NCBI_CDS, _keys
from twig.seqlab.orthogroup_cds import MAP
from twig.utils.exceptions import TwigError

_CROSSWALK = (
    "exported_protein_id",
    "sample",
    "source_protein_id",
    "source_cds_id",
    "source_transcript_id",
    "exported_gene_id",
    "source_gene_id",
    "source_protein_header",
)
_ID_FIELDS = (
    "ID",
    "Name",
    "protein_id",
    "Protein_Accession",
    "transcript_id",
    "cds_id",
    "Accession",
    "transcript_accession",
)
_SAFE = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789."
_ESCAPE = re.compile(rb"_([0-9a-f]{2})")
_PROTEIN_ISOFORM = re.compile(r"_P([0-9]+)$")


def _encode(identifier):
    # Escape underscores as well, so the byte encoding is reversible and
    # the only reserved double underscore is the sample separator.
    return "".join(
        chr(byte) if byte in _SAFE else f"_{byte:02x}" for byte in identifier.encode()
    )


def _fasta_ids(path):
    """Read exact first-token identifiers and reject duplicate or empty records."""
    identifiers = set()
    for header, sequence in _fasta(path, preserve_case=True):
        name = header.split()[0]
        if not sequence or name in identifiers:
            raise TwigError(f"{path}: empty FASTA record or repeated identifier {name}")
        identifiers.add(name)
    if not identifiers:
        raise TwigError(f"{path}: no FASTA identifiers")
    return identifiers


def _source_id(taxon, identifier):
    """Recover a source token from a canonical sample-scoped export."""
    prefix = taxon + "__"
    if identifier.startswith(prefix):
        encoded = identifier.removeprefix(prefix)
        try:
            source = _ESCAPE.sub(
                lambda match: bytes([int(match[1], 16)]), encoded.encode()
            ).decode()
        except UnicodeDecodeError:
            return identifier
        if source and _encode(source) == encoded:
            return source
    return identifier


def _cds_aliases(ids):
    aliases = defaultdict(set)
    for identifier in ids:
        keys = _keys(identifier)
        # INSDC CDS FASTAs embed a stable protein accession in the record ID.
        if insdc := _NCBI_CDS.fullmatch(identifier):
            keys.add(insdc[2])
        for key in keys:
            aliases[key].add(identifier)
    return aliases


def _model_links(gff, pep_ids, cds_aliases):
    """Collect exact CDS and gene aliases that share an annotated coding model."""
    links = defaultdict(set)
    proteins_by_alias = defaultdict(set)
    for protein in pep_ids:
        hints = _keys(protein)
        # Resolve provider protein/transcript suffixes only through a real
        # GFF transcript alias. An absent annotation supplies no such link.
        if protein.endswith(".p"):
            hints.add(protein.removesuffix(".p"))
        if _PROTEIN_ISOFORM.search(protein):
            hints.add(_PROTEIN_ISOFORM.sub(r"_T\1", protein))
        for hint in hints:
            proteins_by_alias[hint].add(protein)
    for transcript, model in _annotation(gff).items():
        fields = [
            model["attributes"],
            *(feature["attributes"] for feature in model["features"]),
        ]
        aliases = _keys(transcript)
        aliases.update(
            alias
            for row in fields
            for key in _ID_FIELDS
            if row.get(key)
            for alias in _keys(unquote(row[key]))
        )
        gene_hints = {unquote(row["gene_id"]) for row in fields if row.get("gene_id")}
        parent = model["attributes"].get("Parent", "")
        gene_hints.update(unquote(value) for value in parent.split(",") if value)
        identity = ""
        if not {"duplicate_annotation_id", "multi_contig_or_strand_model"}.intersection(
            model["issues"]
        ):
            identity = transcript
        gene = next(iter(gene_hints)) if identity and len(gene_hints) == 1 else ""
        candidates = tuple(
            sorted({cds for alias in aliases for cds in cds_aliases.get(alias, ())})
        )
        for protein in {
            protein for alias in aliases for protein in proteins_by_alias.get(alias, ())
        }:
            links[protein].add((identity, gene, candidates))
    return links


def _decisions(taxon, files):
    """Recover source IDs and keep ambiguous CDS candidates for review."""
    proteins = {}
    source_path = files.get("pep") or files["cds"]
    for header, sequence in _fasta(source_path, preserve_case=True):
        protein = header.split()[0]
        if not sequence or protein in proteins:
            raise TwigError(
                f"{source_path}: empty FASTA record or repeated identifier {protein}"
            )
        proteins[protein] = (header, sequence, _source_id(taxon, protein))
    if not proteins:
        raise TwigError(f"{source_path}: no sequence records")
    cds_ids = _fasta_ids(files["cds"]) if "cds" in files else set()
    aliases = _cds_aliases(cds_ids)
    links = (
        _model_links(files["gff"], {row[2] for row in proteins.values()}, aliases)
        if "gff" in files
        else {}
    )

    decisions = {}
    for protein, (_, _, source) in proteins.items():
        models = sorted(links.get(source, ()))
        candidates = {protein, source} & cds_ids
        candidates.update(aliases.get(source, ()))
        candidates.update(cds for _, _, values in models for cds in values)
        cds = next(iter(candidates)) if len(candidates) == 1 else ""
        transcript, gene = "", ""
        if len(models) == 1:
            transcript, gene, _ = models[0]
        if cds:
            status = "matched"
        elif len(candidates) > 1:
            status = "multiple_cds_candidates"
        elif "cds" in files:
            status = "no_matching_cds"
        else:
            status = "cds_unavailable"
        decisions[protein] = (cds, transcript, gene, status, sorted(candidates), models)

    use = Counter(cds for cds, *_ in decisions.values() if cds)
    for protein, (cds, transcript, gene, _, candidates, models) in decisions.items():
        if cds and use[cds] > 1:
            decisions[protein] = (
                "",
                transcript,
                gene,
                "shared_cds_candidate",
                candidates,
                models,
            )
    return proteins, decisions


def _write_id_sample(taxon, files, *, pep_dir, shards):
    """Build one sample's FASTA and the rows for each combined identity table."""
    proteins, decisions = _decisions(taxon, files)
    statuses = Counter()
    with (
        (shards / f"{taxon}.source").open("x", encoding="utf-8", newline="") as source,
        (shards / f"{taxon}.cds").open("x", encoding="utf-8", newline="") as mapping,
        (shards / f"{taxon}.review").open("x", encoding="utf-8", newline="") as review,
    ):
        cross_rows, cds_rows, review_rows = [
            csv.writer(handle, delimiter="\t", lineterminator="\n")
            for handle in (source, mapping, review)
        ]
        with (
            (pep_dir / f"{taxon}.fa").open("x") if "pep" in files else io.StringIO()
        ) as stream:
            seen = set()
            for protein, (header, sequence, identifier) in proteins.items():
                exported = f"{taxon}__{_encode(identifier)}"
                if exported in seen:
                    raise TwigError(
                        f"{taxon}: source identifiers collapse to {exported}"
                    )
                seen.add(exported)
                cds, transcript, gene, status, candidates, models = decisions[protein]
                if "pep" in files:
                    stream.write(f">{exported}\n{sequence}\n")
                cross_rows.writerow(
                    (
                        exported,
                        taxon,
                        identifier,
                        cds,
                        transcript,
                        f"{taxon}__{_encode(gene)}" if gene else "",
                        gene,
                        header if "pep" in files else "",
                    )
                )
                statuses[status] += 1
                if cds:
                    cds_rows.writerow((taxon, exported, cds))
                if not cds or (models and not transcript):
                    review_rows.writerow(
                        (
                            taxon,
                            exported,
                            identifier,
                            status,
                            json.dumps(candidates),
                            json.dumps(models),
                        )
                    )
    return dict(statuses)


def _build_id_tables(root, samples, *, include_cds_only=False, execute=map):
    """Publish sample-scoped PEP exports, source maps, and unresolved links."""
    pep_dir = root / "pep"
    pep_dir.mkdir()
    crosswalk = root / "protein-to-source.tsv.gz"
    mapping = root / "protein-to-cds.tsv"
    review = root / "id-link-review.tsv"
    inputs = {
        taxon: files
        for taxon, (files, _) in samples.items()
        if "pep" in files or (include_cds_only and "cds" in files)
    }
    with (
        TemporaryDirectory(prefix=".identity-", dir=root) as temporary,
        crosswalk.open("xb") as raw,
        gzip.GzipFile(
            filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=3
        ) as compressed,
        io.TextIOWrapper(compressed, encoding="utf-8", newline="") as source,
        mapping.open("x", encoding="utf-8", newline="") as destination,
        review.open("x", encoding="utf-8", newline="") as evidence,
    ):
        cross_rows, cds_rows, review_rows = [
            csv.writer(handle, delimiter="\t", lineterminator="\n")
            for handle in (source, destination, evidence)
        ]
        cross_rows.writerow(_CROSSWALK)
        cds_rows.writerow(MAP)
        review_rows.writerow(
            (
                "taxon",
                "exported_protein_id",
                "source_protein_id",
                "cds_status",
                "cds_candidates",
                "annotation_models",
            )
        )
        shards = Path(temporary)
        write_sample = partial(_write_id_sample, pep_dir=pep_dir, shards=shards)
        totals = dict(
            zip(inputs, execute(write_sample, inputs, inputs.values()), strict=True)
        )
        # Merge in roster order so worker completion order cannot change the tables.
        for taxon in totals:
            for role, handle in (
                ("source", source),
                ("cds", destination),
                ("review", evidence),
            ):
                with (shards / f"{taxon}.{role}").open(
                    encoding="utf-8", newline=""
                ) as shard:
                    shutil.copyfileobj(shard, handle)
    return crosswalk, mapping, totals
