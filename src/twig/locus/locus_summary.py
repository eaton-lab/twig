"""Join versioned genomic evidence to actual alignment attempts and participation."""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from twig.locus.alignment_evidence import (
    _alignment_attempt,
    _fasta_records,
    _sequence_attempt,
    _sequence_hash,
)
from twig.locus.read_evidence import (
    READ_FLAGS,
    _attach_read_evidence,
    _load_read_evidence,
    _read_flags,
    _retain_inherited_read_evidence,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file

RULE_VERSION = "locus-summary-2"
PARTICIPATION = (
    "retained",
    "excluded",
    "locus_rejected",
    "not_supplied",
    "not_linked",
    "failed",
    "unvalidated_skip",
    "incomplete",
    "mixed",
)


def _rows(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def _unique(rows, keys, label):
    result = {}
    for row in rows:
        if not isinstance(row, dict) or any(
            not isinstance(row.get(k), str) or not row[k] for k in keys
        ):
            raise TwigError(f"Require explicit {label} identities: {keys}")
        key = tuple(row[k] for k in keys)
        if key in result:
            raise TwigError(f"Duplicate {label}: {key}")
        result[key] = row
    return result


def _bundle(root, workflow, names, retain):
    """Read exactly selected completed runs; never pick whichever output is newest."""
    root = root.resolve()
    manifest = json.loads((root / "manifest.json").read_text())
    if (
        manifest.get("schema_version") != 2
        or manifest.get("workflow") != workflow
        or manifest.get("status") != "completed"
    ):
        raise TwigError(f"Require an explicit completed {workflow} run directory")
    retain(root / "manifest.json", "source_manifest")
    for name in names:
        entries = [a for a in manifest["artifacts"] if a["role"] == "output_" + name]
        if len(entries) != 1 or digest_file(root / name) != entries[0]["sha256"]:
            raise TwigError(f"Missing or modified {workflow} output: {name}")
        retain(root / name, "source_" + name)
    return manifest


def _context_subject(spec, bundles, base, retain):
    root = (base / spec["context_run"]).resolve()
    if root not in bundles:
        manifest = _bundle(
            root,
            "locus-context",
            ("originals.jsonl", "contexts.jsonl", "sensitivity.jsonl"),
            retain,
        )
        originals = _unique(
            [
                {"case_id": r["case"]["case_id"], **r}
                for r in _rows(root / "originals.jsonl")
            ],
            ("case_id",),
            "original case",
        )
        contexts = _unique(
            _rows(root / "contexts.jsonl"), ("case_id", "variant"), "context"
        )
        sensitivity = _unique(
            _rows(root / "sensitivity.jsonl"), ("case_id",), "sensitivity case"
        )
        bundles[root] = (manifest, originals, contexts, sensitivity)
    manifest, originals, contexts, sensitivity = bundles[root]
    try:
        item = originals[(spec["case_id"],)]
        wrapper = contexts[(spec["case_id"], spec["variant"])]
    except KeyError as exc:
        raise TwigError("Requested context case/variant was not recorded") from exc
    record = item["record"]
    entity = record["entity"]
    if (
        entity["sample_id"] != spec["sample_id"]
        or entity["model_id"] != spec["source_model_id"]
        or item["case"]["family_id"] != spec["family_id"]
    ):
        raise TwigError(
            "Summary subject does not match the context model, family, or assembly"
        )
    context = wrapper["context"]
    if context and (
        context["entity"] != entity
        or context["rule_version"] not in {"locus-context-1", "locus-context-2"}
    ):
        raise TwigError("Conflicting context identity or unsupported assessment rule")
    priority = (context or {}).get("priority_interior_lesions", 0)
    intact = bool(
        context
        and context["strong_frame_support_by_offset"]
        and record["model_integrity"] == "no_disruption_detected"
    )
    # Context priority is an alignment-supported candidate, not confirmation of
    # a genomic mutation, loss of function, orthology, or loss of every copy.
    assessment = (
        "candidate_disruption"
        if priority
        else "intact_coding_model_supported"
        if intact
        else "unresolved"
    )
    issue = (
        record["pair_consistency"] == "mismatch"
        or record["extraction_consistency"] == "mismatch"
    )
    return {
        **spec,
        "context_run": str(root),
        "context_run_id": manifest["run_id"],
        "entity": entity,
        "original_record": record,
        "context": context,
        "context_status": wrapper["status"],
        "context_reason": wrapper.get("reason"),
        "genomic_assessment": assessment,
        "context_assessed": context is not None,
        "coding_assessable": bool(
            context
            and any(
                m["independent_reference"]
                and (m["original_CDS_coverage"] or 0) >= 0.5
                and m["query_coverage"] >= 0.8
                and not m["ambiguous_inferred_CDS_bases"]
                for m in context["candidate_metrics"]
            )
        ),
        "annotation_or_extraction_problem": issue,
        "priority_interior_lesions": priority,
        "sensitivity": sensitivity.get((spec["case_id"],), {}).get("comparison"),
        "biological_classification": None,
        "loss_status": "not_assessed",
    }


def _bound_sequence(binding, subject, base, exports, retain):
    record = subject["original_record"]
    if binding["source_kind"] == "original_cds":
        matches = [
            r["sequence"]
            for r in record["original_cds_records"]
            if r["header"] == binding["source_header"]
        ]
    elif binding["source_kind"] == "reviewed_cds":
        root = (base / binding["export_run"]).resolve()
        if root not in exports:
            _bundle(root, "locus-export", ("records.jsonl", "reviewed.cds.fa"), retain)
            exports[root] = (
                _rows(root / "records.jsonl"),
                _fasta_records(root / "reviewed.cds.fa"),
            )
        decisions, sequences = exports[root]
        decisions = [
            r
            for r in decisions
            if r["entity"] == subject["entity"] and r["disposition"] == "reviewed"
        ]
        if len(decisions) != 1:
            raise TwigError("Reviewed sequence has no matching source model decision")
        value = sequences.get(binding["source_header"])
        if (
            value is None
            or _sequence_hash(value) != decisions[0]["exported_sequence_sha256"]["cds"]
        ):
            raise TwigError("Reviewed sequence does not match the export decision")
        matches = [value]
    else:
        raise TwigError(
            "Unsupported sequence derivation; require original_cds or reviewed_cds"
        )
    if len(matches) != 1 or _sequence_hash(matches[0]) != binding["sequence_sha256"]:
        raise TwigError("Source header/hash does not uniquely identify the bound CDS")
    return matches[0]


def _participation(values):
    values = set(values)
    # A family can be represented by one copy while a different copy is excluded.
    # Keep every component state alongside this any-sequence representation flag.
    if "retained" in values:
        return "retained"
    return (
        next(iter(values)) if len(values) == 1 else "mixed" if values else "not_linked"
    )


def _write_table(path, rows, fields):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    key: json.dumps(value, sort_keys=True)
                    if isinstance(value, (dict, list))
                    else value
                    for key, value in row.items()
                    if key in fields
                }
            )


def run_locus_summary(args) -> Path:
    """Summarize genomic evidence and explicitly linked alignment participation.

    Args
    ----
    args : argparse.Namespace
        JSON manifest and output directory from the locus-summary parser. The
        manifest supplies a requested family/assembly universe, versioned subjects,
        selected and historical attempts, and exact sequence/header bindings.

    Returns
    -------
    pathlib.Path
        Immutable summary bundle with sequence, copy, locus/sample, and sample
        tables, detailed evidence JSONL, and checksum-verified retained inputs.

    Raises
    ------
    TwigError
        If identities are ambiguous, hashes disagree, or stage linkage is invalid.
    OSError
        If evidence cannot be read or retained.
    ValueError
        If JSON is malformed.
    """
    run = EvidenceRun(
        args.outdir,
        "locus-summary",
        {
            "rule_version": RULE_VERSION,
            "input_manifest": str(args.manifest.resolve()),
            "filtering": "unchanged",
        },
    )
    sources = {}

    def retain(path, role):
        path = Path(path).resolve()
        if path not in sources:
            aid = run.artifact(path, role)
            sources[path] = (aid, run.manifest["artifacts"][-1]["sha256"])
        return sources[path][0]

    try:
        retain(args.manifest, "input_manifest")
        for name in ("locus_summary.py", "alignment_evidence.py", "read_evidence.py"):
            retain(Path(__file__).with_name(name), "implementation_source")
        data = json.loads(args.manifest.read_text())
        if (
            data.get("schema_version") != 1
            or any(
                not isinstance(data.get(k), list)
                for k in ("universe", "subjects", "attempts", "sequences")
            )
            or not data["universe"]
        ):
            raise TwigError(
                "Summary manifest requires schema_version=1 and explicit universe, subjects, attempts, sequences arrays"
            )
        base = args.manifest.resolve().parent
        universe = _unique(
            data["universe"], ("family_id", "sample_id"), "requested locus/sample"
        )
        specs = _unique(data["subjects"], ("subject_id",), "subject")
        attempts = _unique(data["attempts"], ("attempt_id",), "attempt")
        _unique(data["sequences"], ("subject_id", "attempt_id"), "sequence binding")
        _unique(
            data["sequences"],
            ("attempt_id", "alignment_header"),
            "alignment record binding",
        )
        contexts, subjects, exports = {}, {}, {}
        sample_assemblies = {}
        # Copy IDs are explicit user assignments; names and sequence similarity
        # must not silently collapse paralogs or identify orthologous copies.
        model_copies = {}
        for (sid,), spec in specs.items():
            _unique(
                [spec],
                (
                    "family_id",
                    "sample_id",
                    "copy_id",
                    "context_run",
                    "case_id",
                    "variant",
                    "source_model_id",
                ),
                "subject model",
            )
            key = (spec["family_id"], spec["sample_id"])
            if key not in universe:
                raise TwigError("Subject is outside the requested universe")
            model_key = (*key, spec["source_model_id"])
            if model_key in model_copies:
                raise TwigError(
                    "Repeated source model must be one subject with multiple attempts"
                )
            model_copies[model_key] = spec["copy_id"]
            subjects[sid] = _context_subject(spec, contexts, base, retain)
            assembly = subjects[sid]["entity"]["assembly_id"]
            if sample_assemblies.setdefault(spec["sample_id"], assembly) != assembly:
                raise TwigError(
                    "One summary assembly cannot combine distinct assemblies; summarize samples separately"
                )
        reviews = _load_read_evidence(getattr(args, "read_evidence", None), run)
        _retain_inherited_read_evidence(
            [s["original_record"] for s in subjects.values()], run
        )
        _attach_read_evidence(
            [s["original_record"] for s in subjects.values()], reviews
        )
        for subject in subjects.values():
            record = subject["original_record"]
            subject.update(_read_flags(record))
            subject["read_evidence"] = record.get("read_evidence")
        selected, loaded = {}, {}
        for (aid,), attempt in attempts.items():
            if not isinstance(attempt.get("selected"), bool) or not isinstance(
                attempt.get("stages"), list
            ):
                raise TwigError(
                    "Attempt requires explicit selected boolean and stage list"
                )
            if attempt.get("family_id") not in {key[0] for key in universe}:
                raise TwigError("Attempt family is outside the universe")
            if attempt["selected"]:
                if attempt["family_id"] in selected:
                    raise TwigError("Select at most one alignment attempt per family")
                selected[attempt["family_id"]] = aid
            loaded[aid] = _alignment_attempt(attempt, base, retain)
            run.manifest["parent_run_ids"].extend(
                r["manifest"]["run_id"] for r in loaded[aid]
            )
        sequence_rows = []
        for binding in data["sequences"]:
            _unique(
                [binding],
                ("source_kind", "source_header", "sequence_sha256"),
                "sequence source",
            )
            if binding["source_kind"] == "reviewed_cds" and not isinstance(
                binding.get("export_run"), str
            ):
                raise TwigError("Reviewed CDS binding requires an explicit export_run")
            sid, aid = binding["subject_id"], binding["attempt_id"]
            if sid not in subjects or (aid,) not in attempts:
                raise TwigError(
                    "Unknown subject or alignment attempt in sequence binding"
                )
            subject, attempt = subjects[sid], attempts[(aid,)]
            if subject["family_id"] != attempt["family_id"]:
                raise TwigError("Sequence and attempt family identities disagree")
            sequence = _bound_sequence(binding, subject, base, exports, retain)
            row = _sequence_attempt(binding, loaded[aid], sequence)
            row.update(
                {
                    k: subject[k]
                    for k in (
                        "family_id",
                        "sample_id",
                        "copy_id",
                        "source_model_id",
                        "genomic_assessment",
                        "annotation_or_extraction_problem",
                        "priority_interior_lesions",
                        *READ_FLAGS,
                    )
                }
            )
            row.update(
                selected=attempt["selected"],
                context_run=subject["context_run"],
                case_id=subject["case_id"],
                variant=subject["variant"],
                context_status=subject["context_status"],
                baseline_model_integrity=subject["original_record"]["model_integrity"],
                baseline_pair_consistency=subject["original_record"][
                    "pair_consistency"
                ],
                baseline_extraction_consistency=subject["original_record"][
                    "extraction_consistency"
                ],
                exclusion_stages=sorted({e["stage"] for e in row["exclusions"]}),
                exclusion_reasons=sorted(
                    {e.get("reason", e["stage"]) for e in row["exclusions"]}
                ),
                locus_rejection_reasons=sorted(
                    {e.get("reason", e["stage"]) for e in row["locus_rejections"]}
                ),
                original_headers=[
                    r["header"]
                    for r in subject["original_record"]["original_cds_records"]
                ],
                original_sequence_sha256=[
                    _sequence_hash(r["sequence"])
                    for r in subject["original_record"]["original_cds_records"]
                ],
            )
            sequence_rows.append(row)
        bindings = {(r["subject_id"], r["attempt_id"]): r for r in sequence_rows}
        copy_groups = defaultdict(list)
        for sid, subject in subjects.items():
            chosen = selected.get(subject["family_id"])
            linked = bindings.get((sid, chosen))
            subject["selected_attempt_id"] = chosen
            subject["participation"] = (
                linked["participation"] if linked else "not_linked"
            )
            evidence = [
                retain(args.manifest, "input_manifest"),
                retain(
                    Path(subject["context_run"]) / "originals.jsonl",
                    "source_originals.jsonl",
                ),
                retain(
                    Path(subject["context_run"]) / "contexts.jsonl",
                    "source_contexts.jsonl",
                ),
            ]
            if linked:
                for stage in loaded[chosen]:
                    evidence.extend(
                        retain(Path(stage["root"]) / name, "alignment_" + name)
                        for name in ("manifest.json", "events.jsonl")
                    )
            subject["summary_event_id"] = run.event(
                "summary",
                "observe",
                subject["entity"],
                {
                    k: subject[k]
                    for k in (
                        "subject_id",
                        "family_id",
                        "copy_id",
                        "case_id",
                        "variant",
                        "genomic_assessment",
                        "participation",
                        "selected_attempt_id",
                        *READ_FLAGS,
                    )
                },
                evidence,
            )
            copy_groups[
                (subject["family_id"], subject["sample_id"], subject["copy_id"])
            ].append(subject)
        copy_rows = []
        models_by_locus, copies_by_locus = defaultdict(list), defaultdict(list)
        for subject in subjects.values():
            models_by_locus[(subject["family_id"], subject["sample_id"])].append(
                subject
            )
        for (family, subject_sample, copy), models in sorted(copy_groups.items()):
            assessments = sorted({m["genomic_assessment"] for m in models})
            states = sorted({m["participation"] for m in models})
            copy_rows.append(
                {
                    "family_id": family,
                    "sample_id": subject_sample,
                    "copy_id": copy,
                    "subject_ids": [m["subject_id"] for m in models],
                    "source_model_ids": [m["source_model_id"] for m in models],
                    "genomic_assessments": assessments,
                    "conflicting_model_assessments": "candidate_disruption"
                    in assessments
                    and "intact_coding_model_supported" in assessments,
                    "participation": _participation(states),
                    "component_participation": states,
                    **{k: any(m[k] for m in models) for k in READ_FLAGS},
                    "copy_count_status": "explicit_grouping_not_biological_copy_number",
                }
            )
            copies_by_locus[(family, subject_sample)].append(copy_rows[-1])
        locus_rows = []
        categories = (
            "context_assessed",
            "coding_assessable",
            "candidate_disruption",
            "intact_coding_model_supported",
            "unresolved",
            "annotation_or_extraction_problem",
            *READ_FLAGS,
        )
        for family, subject_sample in sorted(universe):
            models = models_by_locus[(family, subject_sample)]
            copies = copies_by_locus[(family, subject_sample)]
            states = sorted({m["participation"] for m in models}) or ["not_linked"]
            category_participation = {}
            for category in categories:
                matching = [
                    m
                    for m in models
                    if (m.get(category) is True or m["genomic_assessment"] == category)
                ]
                if matching or (category == "unresolved" and not models):
                    category_participation[category] = {
                        "participation": _participation(
                            m["participation"] for m in matching
                        ),
                        "subject_ids": [m["subject_id"] for m in matching],
                        "component_participation": sorted(
                            {m["participation"] for m in matching}
                        )
                        or ["not_linked"],
                    }
            locus_rows.append(
                {
                    "family_id": family,
                    "sample_id": subject_sample,
                    "selected_attempt_id": selected.get(family),
                    "copy_count": len(copies),
                    "copy_count_status": "explicit_grouping_not_biological_copy_number",
                    **{k: any(m[k] for m in models) for k in READ_FLAGS},
                    "subject_count": len(models),
                    "subject_ids": [m["subject_id"] for m in models],
                    "context_assessed": any(m["context_assessed"] for m in models),
                    "coding_assessable": any(m["coding_assessable"] for m in models),
                    "candidate_disruption": any(
                        m["genomic_assessment"] == "candidate_disruption"
                        for m in models
                    ),
                    "intact_coding_model_supported": any(
                        m["genomic_assessment"] == "intact_coding_model_supported"
                        for m in models
                    ),
                    "unresolved": not models
                    or any(m["genomic_assessment"] == "unresolved" for m in models),
                    "annotation_or_extraction_problem": any(
                        m["annotation_or_extraction_problem"] for m in models
                    ),
                    "participation": _participation(states),
                    "component_participation": states,
                    "category_participation": category_participation,
                    "loss_status": "not_assessed",
                    "absence_assessable": False,
                    "validated_disruption": None,
                }
            )
        sample_rows, cross_rows = [], []
        for subject_sample in sorted({key[1] for key in universe}):
            loci = [r for r in locus_rows if r["sample_id"] == subject_sample]
            sample_rows.append(
                {
                    "sample_id": subject_sample,
                    "requested_loci": len(loci),
                    **{k + "_loci": sum(r[k] for r in loci) for k in categories},
                    **{
                        p + "_loci": sum(r["participation"] == p for r in loci)
                        for p in PARTICIPATION
                    },
                    "absence_assessable_loci": 0,
                    "confirmed_gene_loss_loci": None,
                    "validated_disruption_loci": None,
                }
            )
            for category in categories:
                for state in PARTICIPATION:
                    cross_rows.append(
                        {
                            "sample_id": subject_sample,
                            "category": category,
                            "participation_scope": "subjects_with_this_evidence_category",
                            "participation": state,
                            "loci": sum(
                                r[category]
                                and r["category_participation"][category][
                                    "participation"
                                ]
                                == state
                                for r in loci
                            ),
                        }
                    )
        # Reason counts overlap: one removal can have a detailed decision and a
        # snapshot event, and several sequences can belong to one requested locus.
        reason_loci = defaultdict(set)
        for row in sequence_rows:
            if row["selected"]:
                for event in row["exclusions"]:
                    reason_loci[
                        (
                            row["sample_id"],
                            event["workflow"],
                            event["stage"],
                            event.get("reason", event["stage"]),
                        )
                    ].add(row["family_id"])
        reason_rows = [
            {
                "sample_id": t,
                "workflow": w,
                "stage": s,
                "reason": r,
                "distinct_loci": len(v),
            }
            for (t, w, s, r), v in sorted(reason_loci.items())
        ]
        outputs = {
            "subjects": list(subjects.values()),
            "sequence-attempts": sequence_rows,
            "copy-assessments": copy_rows,
            "locus-sample": locus_rows,
            "sample-summary": sample_rows,
            "sample-category-participation": cross_rows,
            "sample-exclusion-reasons": reason_rows,
        }
        for name, rows in outputs.items():
            path = run.root / (name + ".jsonl")
            path.write_text(
                "".join(json.dumps(row, allow_nan=False) + "\n" for row in rows)
            )
            run.artifact(path, "output_" + path.name, retain=False)
            if name != "subjects":
                fields = list(dict.fromkeys(key for row in rows for key in row))
                if not fields:
                    fields = {
                        "sequence-attempts": [
                            "subject_id",
                            "attempt_id",
                            "family_id",
                            "sample_id",
                            "participation",
                        ],
                        "copy-assessments": [
                            "family_id",
                            "sample_id",
                            "copy_id",
                            "participation",
                        ],
                        "sample-exclusion-reasons": [
                            "sample_id",
                            "workflow",
                            "stage",
                            "reason",
                            "distinct_loci",
                        ],
                    }.get(name, ["family_id", "sample_id"])
                path = run.root / (name + ".tsv")
                _write_table(path, rows, fields)
                run.artifact(path, "output_" + path.name, retain=False)
        for manifest, *_ in contexts.values():
            run.manifest["parent_run_ids"].append(manifest["run_id"])
        summary = {
            "rule_version": RULE_VERSION,
            "requested_locus_samples": len(universe),
            "subjects": len(subjects),
            "copies": len(copy_rows),
            "alignment_attempts": len(attempts),
            "sequence_attempts": len(sequence_rows),
            "participation": dict(Counter(r["participation"] for r in locus_rows)),
            "filtering": "unchanged",
            "biological_classification": None,
            "absence_assessment": "not_implemented",
            "coordinate_maps": "not_available_in_v1_alignment_provenance",
        }
        (run.root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        run.artifact(run.root / "summary.json", "output_summary.json", retain=False)
        run.artifact(run.root / "events.jsonl", "output_events.jsonl", retain=False)
        for path, (_, expected) in sources.items():
            if digest_file(path) != expected:
                raise TwigError(f"Source changed during summary: {path}")
        run.finish("completed")
        return run.root
    except BaseException as exc:
        run.finish("failed", str(exc))
        raise
