"""Report-only comparison of inferred homologs with an explicitly bound locus.

These observations describe alignment hypotheses, not orthology, functional
intactness, validated mutations, or pseudogene status. Original records are never
repaired or filtered. Coordinates are zero-based, half-open throughout.
"""

from __future__ import annotations

import copy
import hashlib
import json
import re
from collections import Counter, defaultdict

from twig.locus.annotation import _segments, _strip_stop, _translate
from twig.utils import TwigError

CONTEXT_RULE_VERSION = "locus-context-2"


def _features(features):
    """Reject ambiguous coordinate models rather than summing incompatible exons."""
    if not features:
        return []
    if len({(f["contig"], f["strand"]) for f in features}) != 1:
        raise TwigError("Context requires one contig and strand per CDS model")
    ordered = sorted(features, key=lambda f: f["start"])
    for index, f in enumerate(ordered):
        if (
            f["strand"] not in {"+", "-"}
            or not isinstance(f["start"], int)
            or not isinstance(f["end"], int)
            or not 0 <= f["start"] < f["end"]
            or f.get("phase") not in {None, 0, 1, 2}
        ):
            raise TwigError("Invalid CDS interval, strand, or phase")
        if index and ordered[index - 1]["end"] > f["start"]:
            raise TwigError("Overlapping CDS intervals cannot provide phase support")
    return ordered if ordered[0]["strand"] == "+" else ordered[::-1]


def _union(intervals):
    total, end = 0, -1
    for a, b in sorted(intervals):
        total += max(0, b - max(a, end))
        end = max(end, b)
    return total


def _phase_support(original, recovered):
    """Compare raw transcript indices without removing internal split-codon bases."""
    weights = Counter()
    original_index = 0
    for o in original:
        recovered_index = -(recovered[0].get("phase") or 0)
        for r in recovered:
            a, b = max(o["start"], r["start"]), min(o["end"], r["end"])
            if o["contig"] == r["contig"] and o["strand"] == r["strand"] and a < b:
                oi = original_index + (
                    a - o["start"] if o["strand"] == "+" else o["end"] - b
                )
                ri = recovered_index + (
                    a - r["start"] if r["strand"] == "+" else r["end"] - b
                )
                weights[(oi - ri) % 3] += b - a
            recovered_index += r["end"] - r["start"]
        original_index += o["end"] - o["start"]
    total = sum(weights.values())
    offset = max(weights, key=weights.get) if total else None
    return {
        "shared_bases": total,
        "offset_bases": dict(weights),
        "dominant_offset": offset,
        "agreement": weights[offset] / total if total else 0,
    }


def lift_window_alignment(model: dict, window: dict) -> dict:
    """Lift an inferred alignment while preserving its raw window coordinates.

    Args
    ----
    model : dict
        Parsed miniprot model with attached genomic/exon evidence.
    window : dict
        Forward genomic window with contig, start, and end. Negative-strand
        alignments still use the forward window origin.

    Returns
    -------
    dict
        Independent copy with lifted feature coordinates and original PAF/GFF.

    Raises
    ------
    TwigError
        If the interval is invalid, an alignment is outside the window, or an
        already lifted alignment would be lifted twice.
    """
    if "search_window" in model or "window_alignment" in model:
        raise TwigError("Alignment already has window coordinates; refuse double lift")
    if not 0 <= window["start"] < window["end"]:
        raise TwigError("Invalid source window")
    result = copy.deepcopy(model)
    result["window_alignment"] = copy.deepcopy(
        {k: model[k] for k in ("location", "features", "stop_features")}
    )
    source_contig = model["location"]["contig"]
    for feature in [
        result["location"],
        *result["features"],
        *result["stop_features"],
        result["genomic_window"],
    ]:
        if (
            feature["contig"] != source_contig
            or not 0
            <= feature["start"]
            < feature["end"]
            <= window["end"] - window["start"]
        ):
            raise TwigError("Alignment evidence outside source window")
        feature["start"] += window["start"]
        feature["end"] += window["start"]
        feature["contig"] = window["contig"]
    result["search_window"] = copy.deepcopy(window)
    result["search_scope"] = "original_locus_window"
    return result


def frameshift_events(model: dict) -> list[dict]:
    """Decode miniprot F/G operations into unmodified genomic coordinates.

    Args
    ----
    model : dict
        Miniprot model retaining its protein CIGAR, PAF, and optional source
        window origin. F/G describe alignment operations, not inferred ancestry.

    Returns
    -------
    list of dict
        Genomic intervals, operator, and query amino-acid positions.

    Raises
    ------
    TwigError
        If CIGAR operations or consumed query/genome lengths are inconsistent.
    """
    paf, cigar = model["paf_fields"], model["protein_cigar"]
    if not isinstance(cigar, str) or not cigar:
        raise TwigError("Missing protein CIGAR")
    operations = re.findall(r"(\d+)([MIDFGNUV])", cigar)
    if "".join(n + op for n, op in operations) != cigar or any(
        int(n) <= 0 for n, _ in operations
    ):
        raise TwigError("Invalid protein CIGAR")
    start, end = int(paf[7]), int(paf[8])
    origin = model.get("search_window", {}).get("start", 0)
    if paf[4] != model["location"]["strand"] or paf[4] not in {"+", "-"}:
        raise TwigError("PAF strand differs from inferred model")
    genomic, protein, events = 0, 0, []
    # U/V cross a splice junction and consume one amino acid; they are not
    # frameshifts. Walking the oriented PAF span avoids reverse-strand off-by-one.
    for value, op in operations:
        n = int(value)
        consumed = 3 * n if op in {"M", "D"} else 0 if op == "I" else n
        if op in {"F", "G"}:
            a, b = (
                (start + genomic, start + genomic + consumed)
                if paf[4] == "+"
                else (end - genomic - consumed, end - genomic)
            )
            events.append(
                {
                    "kind": "alignment_frameshift",
                    "operator": op,
                    "contig": model["location"]["contig"],
                    "strand": paf[4],
                    "segments": [[a + origin, b + origin]],
                    "query_amino_acid_position_0based": int(paf[2]) + protein,
                }
            )
        genomic += consumed
        protein += n if op in {"M", "I"} else 1 if op in {"G", "U", "V"} else 0
    if genomic != end - start or protein != int(paf[3]) - int(paf[2]):
        raise TwigError("Protein CIGAR does not consume the reported PAF spans")
    return events


def _event_context(event, original, inferred, window):
    """Keep exon boundaries, model extensions, and ambiguous bases observable."""
    spans = event["segments"]
    matching = [
        f
        for f in original
        if f["contig"] == event["contig"] and f["strand"] == event["strand"]
    ]
    inside = bool(matching) and all(
        any(f["start"] <= a and b <= f["end"] for f in matching) for a, b in spans
    )
    length = sum(f["end"] - f["start"] for f in matching)
    terminal = _segments(matching, length - 3) if length >= 3 else []

    def distance(features):
        values = [
            min(a - f["start"], f["end"] - b)
            for a, b in spans
            for f in features
            if f["contig"] == event["contig"] and f["start"] <= a and b <= f["end"]
        ]
        return min(values) if values else None

    if window["contig"] != event["contig"] or any(
        not window["start"] <= a < b <= window["end"] for a, b in spans
    ):
        raise TwigError("Lesion cannot be inspected in the retained genome window")
    bases = [
        window["sequence"][a - window["start"] : b - window["start"]] for a, b in spans
    ]
    return {
        "inside_original_CDS": inside,
        "matches_annotated_terminal_codon": spans == terminal,
        "original_feature_edge_distance": distance(matching) if inside else None,
        "inferred_feature_edge_distance": distance(inferred),
        "forward_genome_segments": bases,
        "ambiguous_bases": any(set(s.upper()) - set("ACGT") for s in bases),
    }


def evaluate_locus_context(
    original: dict, candidates: list[dict], references: dict
) -> dict:
    """Assess locus-specific evidence without changing sequences or eligibility.

    Args
    ----
    original : dict
        Baseline locus record including version-scoped ``entity`` and CDS features.
    candidates : list of dict
        All reported inferred models for this requested family and target, with
        assembly/assembly bindings, reference IDs, retained windows, and raw PAF.
    references : dict
        Reference-ID mapping to sample_id and protein_id. Self-assembly references
        remain technical evidence and cannot vote as independent support.

    Returns
    -------
    dict
        Separate coverage, frame, strand, lesion, and uncertainty observations.
        No pseudogene, orthology, or functional-intactness call is made.

    Raises
    ------
    TwigError
        If assembly/assembly bindings, reference identities, coordinates, or retained
        sequence evidence are inconsistent. Malformed evidence is not a no-hit.
    """
    entity = original["entity"]
    features = _features(original["features"])
    length = sum(f["end"] - f["start"] for f in features)
    original_ambiguous = sum(
        base.upper() not in "ACGT" for f in features for base in f.get("sequence", "")
    )
    metrics, events = [], {}
    supports = defaultdict(set)
    for c in candidates:
        if (
            c.get("assembly_id") != entity["assembly_id"]
            or c.get("sample_id") != entity["sample_id"]
        ):
            raise TwigError(
                "Candidate is not bound to the original assembly and assembly"
            )
        if c.get("reference_id") not in references:
            raise TwigError("Missing explicit reference identity")
        ref = references[c["reference_id"]]
        independent = ref["sample_id"] != entity["sample_id"]
        fs = _features(c["features"])
        if not fs:
            raise TwigError("Candidate has no inferred CDS")
        window = c["genomic_window"]
        if len(window["sequence"]) != window["end"] - window["start"]:
            raise TwigError("Retained genome window length mismatch")
        if len(c["inferred_exon_concatenation"]) != sum(
            f["end"] - f["start"] for f in fs
        ):
            raise TwigError("Retained inferred CDS length mismatch")
        reconstructed = []
        for f in fs:
            if (
                f["contig"] != window["contig"]
                or not window["start"] <= f["start"] < f["end"] <= window["end"]
            ):
                raise TwigError("Inferred CDS outside retained genomic evidence")
            sequence = window["sequence"][
                f["start"] - window["start"] : f["end"] - window["start"]
            ]
            if f["strand"] == "-":
                sequence = sequence.translate(
                    str.maketrans(
                        "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
                        "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
                    )
                )[::-1]
            reconstructed.append(sequence)
        if "".join(reconstructed).upper() != c["inferred_exon_concatenation"].upper():
            raise TwigError("Inferred CDS does not match retained genome bases")
        same, opposite = [], []
        for o in features:
            for f in fs:
                a, b = max(o["start"], f["start"]), min(o["end"], f["end"])
                if o["contig"] == f["contig"] and a < b:
                    (same if o["strand"] == f["strand"] else opposite).append((a, b))
        shared = _union(same)
        phase = _phase_support(features, fs)
        sequence = c["inferred_exon_concatenation"].upper()
        initial = fs[0].get("phase") or 0
        protein = _strip_stop(_translate(sequence[initial:]))
        ambiguous = sum(base not in "ACGT" for base in sequence)
        undisrupted = not (
            c["backend_frameshifts"] or c["backend_internal_stops"] or "*" in protein
        )
        strong = bool(
            length
            and shared >= 60
            and shared / length >= 0.8
            and c["query_coverage"] >= 0.8
            and phase["agreement"] >= 0.95
            and undisrupted
            and not ambiguous
        )
        # IDs include the alignment structure: equal bounding boxes can conceal
        # distinct exon models, and repeated search scopes are not independent samples.
        evidence_id = hashlib.sha256(
            json.dumps(
                [
                    c["candidate_id"],
                    c["reference_id"],
                    [(f["contig"], f["start"], f["end"], f["strand"]) for f in fs],
                    c["protein_cigar"],
                    c.get("search_scope"),
                ],
                sort_keys=True,
            ).encode()
        ).hexdigest()
        metric = {
            "evidence_id": evidence_id,
            "candidate_id": c["candidate_id"],
            "reference_id": c["reference_id"],
            "reference_assembly": ref["sample_id"],
            "independent_reference": independent,
            "search_scope": c.get("search_scope", "whole_genome"),
            "location": copy.deepcopy(c["location"]),
            "shared_original_coding_bases": shared,
            "original_CDS_coverage": shared / length if length else None,
            "opposite_strand_overlap_bases": _union(opposite),
            "query_coverage": c["query_coverage"],
            "phase_support": phase,
            "ambiguous_inferred_CDS_bases": ambiguous,
            "backend_frameshifts": c["backend_frameshifts"],
            "backend_internal_stops": c["backend_internal_stops"],
            "unrepaired_translation_internal_stops": protein.count("*"),
            "no_alignment_disruption_observed": undisrupted,
            "strong_frame_support": strong,
            "overlapping_annotation_models": copy.deepcopy(
                c.get("overlapping_annotation_models", [])
            ),
        }
        metrics.append(metric)
        if strong and independent:
            supports[phase["dominant_offset"]].add(ref["sample_id"])
        lesions = frameshift_events(c)
        # A frameshift changes translation indexing. Stops from naive exon
        # concatenation are not localized as independent lesions in such models.
        if not c["backend_frameshifts"]:
            for index, aa in enumerate(protein):
                if aa == "*":
                    offset = initial + index * 3
                    lesions.append(
                        {
                            "kind": "inferred_translation_stop",
                            "operator": None,
                            "contig": fs[0]["contig"],
                            "strand": fs[0]["strand"],
                            "segments": _segments(fs, offset),
                            "coding_strand_codon": sequence[offset : offset + 3],
                        }
                    )
        adequate = bool(
            independent
            and length
            and shared / length >= 0.5
            and c["query_coverage"] >= 0.8
        )
        for lesion in lesions:
            context = _event_context(lesion, features, fs, window)
            key = json.dumps(
                [
                    lesion[k]
                    for k in ("kind", "operator", "contig", "strand", "segments")
                ]
            )
            if key not in events:
                events[key] = {
                    **{
                        k: v
                        for k, v in lesion.items()
                        if k != "query_amino_acid_position_0based"
                    },
                    "observations": [],
                    "supporting_reference_samples": set(),
                }
            event = events[key]
            event["observations"].append(
                {
                    **context,
                    "evidence_id": evidence_id,
                    "reference_id": c["reference_id"],
                    "adequate_coverage": adequate,
                    # Different reference proteins can place the same genomic
                    # lesion at different query positions. Keep each pairing.
                    "query_amino_acid_position_0based": lesion.get(
                        "query_amino_acid_position_0based"
                    ),
                }
            )
            # This is a screening priority only. Multi-assembly agreement can share
            # an alignment artifact, so it never becomes mutation confirmation.
            if (
                adequate
                and context["inside_original_CDS"]
                and not context["matches_annotated_terminal_codon"]
                and not context["ambiguous_bases"]
                and context["original_feature_edge_distance"] >= 6
                and (context["inferred_feature_edge_distance"] or 0) >= 6
            ):
                event["supporting_reference_samples"].add(ref["sample_id"])
    for event in events.values():
        event["observations"].sort(key=lambda row: json.dumps(row, sort_keys=True))
        event["supporting_reference_samples"] = sorted(
            event["supporting_reference_samples"]
        )
        event["interior_concordant_candidate"] = (
            len(event["supporting_reference_samples"]) >= 2
        )
        event["DNA_read_validation"] = "not_assessed"
    flags = []
    if not features:
        flags.append("missing_original_coordinates")
    if not candidates:
        flags.append("no_reported_candidates_not_an_absence_call")
    if any(m["opposite_strand_overlap_bases"] >= 30 for m in metrics):
        flags.append("opposite_strand_homology")
    if not any(m["shared_original_coding_bases"] >= 30 for m in metrics):
        flags.append("original_locus_without_same_strand_support")
    if original_ambiguous or any(m["ambiguous_inferred_CDS_bases"] for m in metrics):
        flags.append("ambiguous_genomic_sequence")
    if len(supports) > 1:
        flags.append("conflicting_frame_support")
    priority = sum(e["interior_concordant_candidate"] for e in events.values())
    if priority and supports:
        flags.append("intact_alignment_and_disruption_evidence_conflict")
    if features and not supports:
        flags.append("insufficient_independent_coverage_for_frame_support")
    return {
        "schema_version": 2,
        "rule_version": CONTEXT_RULE_VERSION,
        "entity": copy.deepcopy(entity),
        "original_CDS_ambiguous_bases": original_ambiguous,
        "candidate_metrics": metrics,
        "lesions": list(events.values()),
        "strong_frame_support_by_offset": {
            str(k): sorted(v) for k, v in supports.items()
        },
        "priority_interior_lesions": priority,
        "uncertainty_flags": flags,
        "biological_classification": None,
        "analysis_eligibility": "not_evaluated",
        "orthology": "not_established",
        "DNA_read_validation": "not_assessed",
    }


def compare_locus_contexts(contexts: dict[str, dict]) -> dict:
    """Expose sensitivity to search settings without choosing a favorable result.

    Args
    ----
    contexts : dict of str to dict
        Named results from evaluate_locus_context for exactly the same source
        model. Callers must supply every intended variant, including no-hit
        results; omitted variants cannot be inferred.

    Returns
    -------
    dict
        Per-variant evidence, shared priority lesion coordinates, and explicit
        evidence changes. Stability is limited to the supplied settings.

    Raises
    ------
    TwigError
        If no variants are supplied, or models, assemblies, or rule versions differ.
    """
    if not contexts:
        raise TwigError("Require at least one context variant")
    first = next(iter(contexts.values()))
    profiles, sets = {}, []
    for name, result in contexts.items():
        if (
            not name
            or result["entity"] != first["entity"]
            or result["rule_version"] != first["rule_version"]
        ):
            raise TwigError("Sensitivity comparison requires the same model and rules")
        keys = {
            json.dumps(
                [e[k] for k in ("kind", "operator", "contig", "strand", "segments")]
            )
            for e in result["lesions"]
            if e["interior_concordant_candidate"]
        }
        sets.append(keys)
        profiles[name] = {
            "priority_lesions": [json.loads(k) for k in sorted(keys)],
            "frame_support": result["strong_frame_support_by_offset"],
            "uncertainty_flags": result["uncertainty_flags"],
        }
    shared = set.intersection(*sets)
    return {
        "rule_version": first["rule_version"],
        "entity": copy.deepcopy(first["entity"]),
        "variants": profiles,
        "priority_lesions_shared_by_all_variants": [
            json.loads(k) for k in sorted(shared)
        ],
        "evidence_changes_across_variants": len(
            {json.dumps(p, sort_keys=True) for p in profiles.values()}
        )
        > 1,
        "biological_classification": None,
        "stability_scope": "supplied_settings_only",
    }
