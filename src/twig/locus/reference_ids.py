"""Resolve external-reference protein IDs identically at preparation and projection."""

import csv
from collections import Counter

from loguru import logger

from twig.locus.annotation import _annotation
from twig.seqlab.isoform_map import _open_text, _reader
from twig.seqlab.prepare_ids import _cds_aliases, _fasta_ids, _model_links
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_MAP_FIELDS = ("transcript_id", "cds_id", "protein_id")


def _reference_links(models, cds, pep, id_map):
    """Return the GFF model, CDS ID and linkage status for every submitted protein."""
    links = {}
    mapped_models = set()
    if id_map:
        with _open_text(id_map) as stream:
            rows = _reader(stream, id_map, set(_MAP_FIELDS))
            for row in rows:
                location = f"{id_map}:{rows.line_num}"
                if None in row or None in row.values():
                    raise TwigError(f"{location}: malformed id_map row")
                tx, cid, pid = (row[key] for key in _MAP_FIELDS)
                for key, value, inventory in zip(
                    _MAP_FIELDS, (tx, cid, pid), (models, cds, pep)
                ):
                    if value not in inventory:
                        raise TwigError(
                            f"{location}: unknown {key} {value!r} in external reference"
                        )
                if tx in mapped_models or pid in links:
                    raise TwigError(
                        f"{location}: repeated transcript_id {tx!r} or protein_id {pid!r} in id_map"
                    )
                mapped_models.add(tx)
                links[pid] = (tx, cid, "linked_id_map")
                if "duplicate_annotation_id" in models[tx]["issues"]:
                    links[pid] = ("", "", "ambiguous_gff_model")
            if not links:
                raise TwigError(f"{id_map}: empty external-reference id_map")

    # A partial map overrides the specified models. Other proteins can still use
    # the provider's GFF aliases; sharing a FASTA name alone never ties it to a locus.
    remaining = set(pep).difference(links)
    if remaining:
        available = {tx: m for tx, m in models.items() if tx not in mapped_models}
        inferred = _model_links(available, remaining, _cds_aliases(cds))
        for pid in remaining:
            candidates = inferred.get(pid, ())
            if not candidates:
                result = ("", "", "missing_gff_model")
            elif len(candidates) != 1:
                result = ("", "", "ambiguous_gff_model")
            else:
                tx, _, ids = next(iter(candidates))
                if not tx:
                    result = ("", "", "ambiguous_gff_model")
                elif len(ids) == 1:
                    result = (tx, ids[0], "linked_annotation")
                else:
                    result = (tx, "", "ambiguous_cds" if ids else "missing_cds")
            links[pid] = result
    return links


def _check_reference_ids(files, name, manifest, output):
    """Check identifier linkage without extracting genomic sequence or translating CDS."""
    models = _annotation(files["gff"])
    if not models:
        raise TwigError(f"{name}: no coding models in reference GFF {files['gff']}")
    cds, pep = _fasta_ids(files["cds"]), _fasta_ids(files["pep"])
    links = _reference_links(models, cds, pep, files.get("id_map"))
    counts = Counter(status for _, _, status in links.values())
    linked = counts["linked_id_map"] + counts["linked_annotation"]
    if linked < len(pep):

        def examples(ids):
            return ", ".join(sorted(ids)[:3])

        missing = [pid for pid, (_, cid, _) in links.items() if not cid]
        advice = (
            "Check the supplied id_map and the release identifiers"
            if files.get("id_map")
            else "Check the releases and add an id_map column to the external-reference manifest"
        )
        message = (
            f"{name}: linked {linked}/{len(pep)} reference proteins to a unique GFF model and CDS. "
            f"Unresolved PEP examples: {examples(missing)}. GFF examples: {examples(models)}. "
            f"CDS examples: {examples(cds)}. {advice} ({manifest}). "
            "The map is a TSV with transcript_id, cds_id, protein_id columns."
        )
        if not linked:
            raise TwigError(message)
        logger.warning(f"{message} See {output.name} for each protein's status.")

    with output.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("protein_id", "transcript_id", "cds_id", "status"))
        writer.writerows((pid, *links[pid]) for pid in sorted(links))
    return dict(
        proteins=len(pep),
        linked=linked,
        unresolved=len(pep) - linked,
        gff_models=len(models),
        cds_records=len(cds),
        by_status=dict(sorted(counts.items())),
        path=output.name,
        sha256=digest_file(output),
    )
