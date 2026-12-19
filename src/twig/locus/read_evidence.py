"""Reviewed, version-bound read evidence; never a sequence-repair policy."""

from __future__ import annotations

import copy
import json
from pathlib import Path

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

READ_RULE = "reviewed-read-evidence-1"
READ_FLAGS = (
    "read_evidence_assessed",
    "dna_supported_disruption",
    "conflicting_disruption_evidence",
    "unresolved_homopolymer",
    "competing_copy_evidence",
    "copy_relationship_unresolved",
    "ambiguous_transcript_evidence",
    "intact_homolog_evidence",
)
STATUSES = {
    "disruption": {"supported", "refuted", "unresolved"},
    "homopolymer_discrepancy": {"unresolved"},
    "competing_copy": {
        "duplicate_favored",
        "alternative_representation_favored",
        "unresolved",
    },
    "transcript_assignment": {"ambiguous", "copy_assigned", "not_demonstrated"},
}


def _require(value, message):
    if not value:
        raise TwigError("Read evidence: " + message)


def _strings(row, keys):
    _require(
        isinstance(row, dict)
        and all(isinstance(row.get(k), str) and row[k].strip() for k in keys),
        f"require nonempty strings: {keys}",
    )


def _location(location):
    _strings(location, ("assembly_id", "contig", "strand", "coordinate_space"))
    _require(
        location["coordinate_space"] == "genome_0based_half_open"
        and location["strand"] in {"+", "-"}
        and type(location.get("start")) is int
        and type(location.get("end")) is int
        and 0 <= location["start"] < location["end"],
        "invalid genomic coordinates",
    )


def _validate_review(review, source_ids):
    """Validate reviewed assertions and their explicit scope, not raw read quality."""
    _strings(review, ("review_id", "reviewed_by", "reviewed_at", "rationale"))
    _strings(
        review.get("entity"), ("sample_id", "model_id", "assembly_id", "annotation_id")
    )
    _require(
        isinstance(review.get("limitations"), list)
        and all(isinstance(v, str) for v in review["limitations"]),
        "limitations must be an explicit array",
    )
    observations = review.get("observations")
    _require(isinstance(observations, list) and observations, "require observations")
    seen = set()
    for obs in observations:
        _strings(obs, ("observation_id", "kind", "status", "rationale"))
        _require(obs["observation_id"] not in seen, "duplicate observation_id")
        seen.add(obs["observation_id"])
        _require(obs["kind"] in STATUSES, "unknown observation kind")
        _require(
            obs["status"] in STATUSES[obs["kind"]], "unsupported observation status"
        )
        links = obs.get("evidence_ids")
        _require(
            isinstance(links, list)
            and links
            and all(isinstance(v, str) and v in source_ids for v in links),
            "unknown or empty evidence links",
        )
        _require(isinstance(obs.get("details"), dict), "require measurement details")
        _location(obs.get("location"))
        _require(
            obs["location"]["assembly_id"] == review["entity"]["assembly_id"],
            "observation is not in the selected assembly coordinate system",
        )
        if obs["kind"] in {
            "disruption",
            "homopolymer_discrepancy",
            "transcript_assignment",
        }:
            _require(obs.get("molecule") in {"DNA", "RNA"}, "declare DNA or RNA")
            _require(
                obs.get("assignment")
                in {
                    "cross_reference_consistent",
                    "single_reference",
                    "ambiguous",
                    "not_assessed",
                },
                "declare copy assignment scope",
            )
            _require(
                obs.get("specimen_match") in {"same", "different", "unknown"},
                "declare specimen relationship",
            )
            _require(
                obs.get("count_unit")
                in {"subread", "fragment", "molecule", "not_counted"},
                "declare counting unit (subreads are not independent molecules)",
            )
        if obs["kind"] == "disruption":
            _require(obs.get("lesion") in {"stop", "frameshift"}, "declare lesion kind")
            for key in ("supporting_count", "callable_count"):
                _require(
                    type(obs.get(key)) is int and obs[key] >= 0, "invalid read count"
                )
            _require(
                obs["supporting_count"] <= obs["callable_count"],
                "support exceeds callable count",
            )
            if obs["status"] == "supported":
                _require(
                    obs["supporting_count"] > 0,
                    "supported lesion requires observations",
                )
        if obs["kind"] == "competing_copy":
            _location(obs.get("other_location"))
            _require(
                type(obs.get("intact_coding_model")) is bool,
                "declare intact model evidence",
            )
            _require(
                obs.get("relationship")
                in {"distinct_locus", "alternative_representation", "unresolved"},
                "declare whether the biological copy relationship is resolved",
            )


def _load_read_evidence(path, run):
    """Retain a review and checksum-bound evidence before interpreting any claims."""
    if path is None:
        return []
    path = Path(path).resolve()
    aid = run.artifact(path, "reviewed_read_evidence")
    retained = run.root / run.manifest["artifacts"][-1]["retained_path"]
    data = json.loads(retained.read_text())
    _require(
        isinstance(data, dict)
        and data.get("schema_version") == 1
        and isinstance(data.get("sources"), list)
        and isinstance(data.get("reviews"), list)
        and data["reviews"],
        "require schema_version=1, sources and nonempty reviews",
    )
    sources = {}
    for source in data["sources"]:
        _strings(source, ("evidence_id", "path", "sha256", "role"))
        _require(source["evidence_id"] not in sources, "duplicate evidence_id")
        source_path = (path.parent / source["path"]).resolve()
        sid = run.artifact(source_path, "read_evidence_" + source["role"])
        _require(
            run.manifest["artifacts"][-1]["sha256"] == source["sha256"],
            f"checksum mismatch: {source_path}",
        )
        sources[source["evidence_id"]] = sid
    seen = set()
    reviews = []
    for review in data["reviews"]:
        _validate_review(review, sources)
        _require(review["review_id"] not in seen, "duplicate review_id")
        seen.add(review["review_id"])
        retained_review = copy.deepcopy(review)
        retained_review["sources"] = [
            {**s, "path": str((path.parent / s["path"]).resolve())}
            for s in data["sources"]
        ]
        retained_review["review_file_sha256"] = digest_file(retained)
        reviews.append(retained_review)
        run.event(
            "read_evidence",
            "import_review",
            review["entity"],
            {"rule_version": READ_RULE, "review": review},
            [
                aid,
                *sorted(
                    {
                        sources[e]
                        for o in review["observations"]
                        for e in o["evidence_ids"]
                    }
                ),
            ],
        )
    run.artifact(Path(__file__), "read_evidence_implementation")
    return reviews


def _retain_inherited_read_evidence(records, run):
    """Reverify and retain inherited sources so summaries keep inspectable evidence."""
    retained = {}
    for record in records:
        bundle = record.get("read_evidence")
        if bundle is None:
            continue
        _require(bundle.get("rule_version") == READ_RULE, "unsupported inherited rule")
        for review in bundle["reviews"]:
            _require(review["entity"] == record["entity"], "inherited entity mismatch")
            _require(
                isinstance(review.get("sources"), list),
                "missing inherited source bindings",
            )
            _validate_review(review, {s["evidence_id"] for s in review["sources"]})
            aids = []
            for source in review["sources"]:
                key = (source["path"], source["sha256"])
                if key in retained:
                    aids.append(retained[key])
                    continue
                aid = run.artifact(
                    Path(source["path"]), "inherited_read_evidence_" + source["role"]
                )
                _require(
                    run.manifest["artifacts"][-1]["sha256"] == source["sha256"],
                    "inherited checksum mismatch",
                )
                retained[key] = aid
                aids.append(aid)
            run.event(
                "read_evidence",
                "inherit_review",
                review["entity"],
                {"rule_version": READ_RULE, "review": review},
                aids,
            )


def _attach_read_evidence(records, reviews):
    """Attach only to exact version-scoped identities; never change baseline fields."""
    records = list(records)
    used = set()
    for record in records:
        existing = copy.deepcopy(record.get("read_evidence", {}).get("reviews", []))
        by_id = {r["review_id"]: r for r in existing}
        for review in reviews:
            if review["entity"] == record["entity"]:
                rid = review["review_id"]
                _require(
                    rid not in by_id or by_id[rid] == review, "conflicting review_id"
                )
                by_id[rid] = copy.deepcopy(review)
                used.add(rid)
        if by_id:
            record["read_evidence"] = {
                "rule_version": READ_RULE,
                "reviews": list(by_id.values()),
            }
            record["read_evidence"]["assessment"] = _read_flags(record)
    _require(
        used == {r["review_id"] for r in reviews},
        "review entity absent or version mismatch",
    )


def _read_flags(record):
    """Keep supported lesions, uncertainty, and copy context on independent axes."""
    reviews = record.get("read_evidence", {}).get("reviews", [])
    observations = [o for r in reviews for o in r["observations"]]
    lesions = [o for o in observations if o["kind"] == "disruption"]

    def site(obs):
        return json.dumps([obs["location"], obs["lesion"]], sort_keys=True)

    # Contradictory reviews at a site must remain visible instead of allowing the
    # most recent assertion to silently win. A separate supported site can still
    # support disruption while an unresolved homopolymer blocks exact repair.
    supported = {
        site(o)
        for o in lesions
        if o["status"] == "supported"
        and o["molecule"] == "DNA"
        and o["assignment"] == "cross_reference_consistent"
        and o["specimen_match"] != "different"
    }
    refuted = {site(o) for o in lesions if o["status"] == "refuted"}
    copies = [o for o in observations if o["kind"] == "competing_copy"]
    return {
        "read_evidence_assessed": bool(reviews),
        "dna_supported_disruption": bool(supported - refuted),
        "conflicting_disruption_evidence": bool(supported & refuted),
        "unresolved_homopolymer": any(
            o["kind"] == "homopolymer_discrepancy" for o in observations
        ),
        "competing_copy_evidence": bool(copies),
        "copy_relationship_unresolved": any(
            o["relationship"] == "unresolved" for o in copies
        ),
        "ambiguous_transcript_evidence": any(
            o["kind"] == "transcript_assignment"
            and (o["status"] == "ambiguous" or o["assignment"] == "ambiguous")
            for o in observations
        ),
        "intact_homolog_evidence": any(o["intact_coding_model"] for o in copies),
    }
