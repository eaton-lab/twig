"""Resolve external-reference protein IDs identically at preparation and projection."""

import csv
from collections import Counter, defaultdict

from loguru import logger

from twig.hgt.neighborhood import _genes
from twig.locus.annotation import (
    _IUPAC,
    _annotation,
    _extract,
    _pair_agreement,
    _records,
    _translate,
)
from twig.locus.phase import _resolve_phases
from twig.seqlab.isoform_map import _open_text, _reader
from twig.seqlab.prepare_ids import _cds_aliases, _model_links
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_MAP_FIELDS = ("transcript_id", "cds_id", "protein_id")
_LINKED = frozenset(
    {
        "linked_id_map",
        "linked_annotation",
        "linked_prefix_sequence",
        "linked_prefix_terminal_padding",
    }
)


def _reference_records(path):
    records = _records(path)
    if not records:
        raise TwigError(f"{path}: no FASTA identifiers")
    for name, values in records.items():
        if len(values) != 1 or not values[0]["sequence"]:
            raise TwigError(f"{path}: empty FASTA record or repeated identifier {name}")
    return records


def _prefix_sequence_status(model, cds, peptide):
    """Check locus identity independently of start and stop completeness."""
    features = model["features"]
    if model["issues"] or not all("sequence" in f for f in features):
        return None
    raw = "".join(f["sequence"] for f in features)
    phase = features[0]["phase"]
    if not raw or phase not in (0, 1, 2) or set(cds) - _IUPAC.keys():
        return None
    coding = raw[phase:]
    if not coding:
        return None

    if cds in (raw, coding):
        if _pair_agreement(cds, peptide, _translate(cds))[0] != "mismatch":
            return "linked_prefix_sequence"
        if (
            phase
            and cds == raw
            and _pair_agreement(coding, peptide, _translate(coding))[0] != "mismatch"
        ):
            return "linked_prefix_sequence"
        return None

    # Allow only N padding at annotated partial codons. Every genomic base,
    # including the bases in the incomplete start codon, must still agree.
    padded_start = "N" * (-phase % 3) + raw
    if (
        cds
        in (
            padded_start,
            raw + "N" * (-len(raw) % 3),
            padded_start + "N" * (-len(padded_start) % 3),
        )
        and _pair_agreement(cds, peptide, _translate(cds))[0] != "mismatch"
    ):
        return "linked_prefix_terminal_padding"
    return None


def _prefix_links(models, cds, pep, links, mapped_models, genome):
    """Recover unambiguous prefixed GFF IDs with sequence support."""
    used_models = mapped_models | {tx for tx, cid, _ in links.values() if cid}
    used_cds = {cid for _, cid, _ in links.values() if cid}
    remaining = {
        pid
        for pid, (_, _, status) in links.items()
        if status == "missing_gff_model"
        and pid in cds
        and pid not in used_cds
        and len(cds[pid]) == len(pep[pid]) == 1
    }
    if not remaining:
        return
    candidates = [
        (tx, tx[:start], tx[start:])
        for tx in models.keys() - used_models
        for start in range(1, len(tx))
        if tx[start:] in remaining
    ]
    tx_counts = Counter(tx for tx, _, _ in candidates)
    pid_counts = Counter(pid for _, _, pid in candidates)
    for tx, _, pid in candidates:
        if tx_counts[tx] != 1 or pid_counts[pid] != 1:
            links[pid] = ("", "", "ambiguous_prefix_match")
    unique = [
        (tx, prefix, pid)
        for tx, prefix, pid in candidates
        if tx_counts[tx] == pid_counts[pid] == 1 and not models[tx]["issues"]
    ]
    if unique and genome is not None:
        _extract(genome, {tx: models[tx] for tx, _, _ in unique})

    # Padded records need corroboration that the prefix is systematic.
    # Distinct exact genomic CDS matches keep repeated sequences from supplying it.
    exact = defaultdict(set)
    padded = []
    for tx, prefix, pid in unique:
        sequence = cds[pid][0]["sequence"]
        protein = pep[pid][0]["sequence"]
        if not sequence or not protein:
            continue
        status = _prefix_sequence_status(models[tx], sequence, protein)
        if status == "linked_prefix_sequence":
            links[pid] = (tx, pid, status)
            exact[prefix].add(sequence)
        elif status == "linked_prefix_terminal_padding":
            padded.append((tx, prefix, pid))
        else:
            links[pid] = ("", "", "prefix_sequence_unverified")
    for tx, prefix, pid in padded:
        if len(exact[prefix]) >= 2:
            links[pid] = (tx, pid, "linked_prefix_terminal_padding")
        else:
            links[pid] = ("", "", "unverified_prefix_padding")


def _reference_links(models, cds, pep, id_map, *, genome=None):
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
    _prefix_links(models, cds, pep, links, mapped_models, genome)
    return links


def _phase_diagnostic(model):
    """Report the first conflict in transcript order without changing the reading frame."""
    features = model["features"]
    for feature in features:
        if feature["phase"] is None:
            return "missing_or_invalid", feature["line"], "", ""
    if set(model["issues"]) - {"unsupported_convention"}:
        # Overlapping or mixed-strand segments cannot define a reliable codon path.
        return "invalid_structure", features[0]["line"], "", ""
    resolution = _resolve_phases(features)
    conflicts = resolution["candidates"]["gff3"]["conflicts"]
    if not conflicts:
        return "consistent", "", "", ""
    # A 1/2 reversal is suggestive only if it explains the *entire* model.
    # In particular, never choose a different initial offset for a partial CDS.
    status = (
        "possible_codon_offset"
        if resolution["selected_encoding"] == "codon_offset"
        else "inconsistent"
    )
    first = conflicts[0]
    return status, first["line"], first["observed"], first["expected"]


def _reference_phases(models, pairs):
    """Check only the reference proteins that actually linked to a model and CDS."""
    rows = {}
    examples = []
    for pid, tx in pairs:
        rows[pid] = _phase_diagnostic(models[tx])
        status, line, observed, expected = rows[pid]
        if status != "consistent" and len(examples) < 3:
            detail = f"{tx} at line {line}"
            if expected != "":
                detail += f" (observed {observed}, expected {expected})"
            examples.append(detail)
    counts = Counter(row[0] for row in rows.values())
    return rows, dict(
        checked=len(rows),
        flagged=len(rows) - counts["consistent"],
        by_status=dict(sorted(counts.items())),
        examples=examples,
    )


def _report_reference_phases(name, gff, summary, table):
    """Surface phase problems before preparing or launching a mapping project."""
    flagged = summary["flagged"]
    if not flagged:
        return
    checked = summary["checked"]
    counts = summary["by_status"]
    breakdown = ", ".join(
        f"{counts[key]:,} {label}"
        for key, label in (
            ("possible_codon_offset", "consistent with a 1/2 codon-offset convention"),
            ("inconsistent", "other conflicts"),
            ("missing_or_invalid", "missing or invalid phases"),
            ("invalid_structure", "invalid model structures"),
        )
        if counts.get(key)
    )
    message = (
        f"{name}: GFF CDS phase check failed for {flagged:,}/{checked:,} "
        f"linked reference proteins ({flagged / checked:.1%}) in {gff}. "
        f"{breakdown}. Examples include {', '.join(summary['examples'])}. "
        "These models cannot verify placements and may block copy assignments. "
        "Check the release and phase convention before mapping. Twig did not change any phases."
    )
    if flagged == checked:
        raise TwigError(message)
    logger.warning(
        "{} {}",
        message,
        f"See {table}." if table else "Run twig graft again for per-protein diagnostics.",
    )


def _check_reference_ids(files, name, manifest, output):
    """Write reference links, using genome and translation to verify prefix matches."""
    # Reference links use unqualified gene IDs. Validate the ordering units
    # before a compute job starts building genome indexes.
    genes = _genes(files["gff"], reference=True)
    multipart = sum(len(g.parts) > 1 for rows in genes.values() for g in rows)
    del genes
    if multipart:
        logger.info(
            "{}: recognized {:,} multipart genes for reference order", name, multipart
        )
    models = _annotation(files["gff"])
    if not models:
        raise TwigError(f"{name}: no coding models in reference GFF {files['gff']}")
    cds, pep = _reference_records(files["cds"]), _reference_records(files["pep"])
    links = _reference_links(
        models, cds, pep, files.get("id_map"), genome=files.get("genome")
    )
    counts = Counter(status for _, _, status in links.values())
    linked = sum(counts[status] for status in _LINKED)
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

    phases, phase_check = _reference_phases(
        models,
        ((pid, links[pid][0]) for pid in sorted(links) if links[pid][2] in _LINKED),
    )
    _report_reference_phases(name, files["gff"], phase_check, output.name)
    with output.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "protein_id",
                "transcript_id",
                "cds_id",
                "status",
                "phase_status",
                "phase_line",
                "phase_observed",
                "phase_expected",
            )
        )
        for pid in sorted(links):
            writer.writerow((pid, *links[pid], *phases.get(pid, ("", "", "", ""))))
    return dict(
        proteins=len(pep),
        linked=linked,
        unresolved=len(pep) - linked,
        gff_models=len(models),
        multipart_genes=multipart,
        phase_check=phase_check,
        cds_records=len(cds),
        by_status=dict(sorted(counts.items())),
        path=output.name,
        sha256=digest_file(output),
    )
