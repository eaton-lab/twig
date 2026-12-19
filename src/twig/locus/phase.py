"""Explicit, source-bound interpretation of mixed CDS phase encodings."""

from __future__ import annotations

import json
from pathlib import Path

from twig.utils import TwigError

PHASE_POLICY = "mixed_standard_and_codon_offset"


def _load_phase_review(path, row, sources):
    """Reject a reviewed convention if any source or release identity has changed."""
    review = json.loads(Path(path).read_text())
    if (
        not isinstance(review, dict)
        or review.get("schema_version") != 1
        or review.get("policy") != PHASE_POLICY
        or not isinstance(review.get("evidence"), dict)
        or not review["evidence"]
        or not isinstance(review.get("source_sha256"), dict)
    ):
        raise TwigError("Invalid phase review: require supported policy and evidence")
    for key in ("sample_id", "assembly_release", "annotation_release"):
        if review.get(key) != row[key]:
            raise TwigError(f"Phase review release mismatch: {key}")
    expected = {
        role: source["sha256"]
        for role, source in sources.items()
        if role != "phase_review"
    }
    if review["source_sha256"] != expected:
        raise TwigError("Phase review source checksum mismatch")
    parent = review.get("parent_run_id")
    if parent is not None and (not isinstance(parent, str) or not parent):
        raise TwigError("Phase review parent_run_id must be a nonempty string")
    return review


def _phase_conflicts(features, phases):
    """Check whole-model continuity without deleting internal split-codon bases."""
    length = -phases[0]
    conflicts = []
    for index, (feature, phase) in enumerate(zip(features, phases)):
        expected = phases[0] if index == 0 else (-length) % 3
        if phase != expected:
            conflicts.append(
                {"line": feature["line"], "observed": phase, "expected": expected}
            )
        length += feature["end"] - feature["start"]
    return conflicts


def _resolve_phases(features):
    """Compare two fixed encodings; sequence translations never select a frame."""
    original = [f["phase"] for f in features]
    candidates = {}
    for name, phases in (
        ("gff3", original),
        ("codon_offset", [(-p) % 3 for p in original]),
    ):
        candidates[name] = {
            "phases": phases,
            "initial_bases": phases[0],
            "conflicts": _phase_conflicts(features, phases),
        }
    valid = [name for name, value in candidates.items() if not value["conflicts"]]
    selected = None
    if len(valid) == 1:
        status, selected = "resolved", valid[0]
    elif (
        len(valid) == 2
        and candidates[valid[0]]["phases"] == candidates[valid[1]]["phases"]
    ):
        status, selected = "equivalent", "gff3"
    else:
        # Both coherent but different initial offsets remain ambiguous, even if
        # one translation looks intact. No continuity information distinguishes them.
        status = "ambiguous" if valid else "conflicting"
    return {
        "policy": PHASE_POLICY,
        "status": status,
        "selected_encoding": selected,
        "candidates": candidates,
        "effective_phases": candidates[selected]["phases"] if selected else None,
    }
