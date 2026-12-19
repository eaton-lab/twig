"""Explicit reviewed CDS/protein export with complete exclusion accounting."""

import hashlib
import json
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

from twig.locus.annotation import _strip_stop, _translate
from twig.locus.bundles import _completed_bundle
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file

EXPORT_RULE = "verified-phase-1"


def _sequence_digest(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def _write_fasta(stream, header, sequence):
    stream.write(f">{header}\n")
    for start in range(0, len(sequence), 80):
        stream.write(sequence[start : start + 80] + "\n")


def _export_reasons(record):
    """Require an assessed frame and consistent extraction, not merely a PEP match."""
    reasons = []
    for role in ("cds", "protein"):
        if len(record[f"original_{role}_records"]) != 1:
            reasons.append(f"nonunique_or_missing_{role}")
    if record.get("phase_resolution", {}).get("status", "literal") not in {
        "literal",
        "resolved",
        "equivalent",
    }:
        reasons.append("unresolved_phase")
    if record["model_integrity"] not in {"no_disruption_detected", "partial"}:
        reasons.append("integrity_" + record["model_integrity"])
    if record["extraction_consistency"] not in {
        "consistent",
        "consistent_under_convention",
    }:
        reasons.append("unresolved_extraction")
    if record["pair_consistency"] not in {"consistent", "consistent_under_convention"}:
        reasons.append("unresolved_input_pair")
    coding = record["reconstructed_phase_adjusted_CDS"]
    if not coding or set(coding) - set("ACGTRYSWKMBDHVN"):
        reasons.append("invalid_or_missing_coding_sequence")
    elif "*" in _strip_stop(_translate(coding)):
        reasons.append("internal_stop_in_reviewed_frame")
    return reasons


def run_locus_export(args) -> Path:
    """Export verified frames and retain every unresolved source record separately.

    Args
    ----
    args : argparse.Namespace
        Validation bundle, explicit verified-phase policy and output directory.

    Returns
    -------
    Path
        New immutable export run with FASTAs, decisions and provenance.

    Raises
    ------
    TwigError
        If evidence is incomplete, modified, multi-assembly, or unsupported.
    OSError
        If inputs or output artifacts cannot be accessed.
    ValueError
        If evidence JSON is malformed.
    """
    run = EvidenceRun(
        args.outdir,
        "locus-export",
        {
            "validation": str(args.validation.resolve()),
            "policy": args.policy,
            "rule_version": EXPORT_RULE,
        },
    )
    try:
        if args.policy != "verified-phase":
            raise TwigError(
                "Only the explicit verified-phase export policy is supported"
            )
        root, parent = _completed_bundle(args.validation, "locus-validate")
        lock = json.loads((root / "inputs.lock.json").read_text())
        if len(lock["samples"]) != 1 or lock["samples"][0]["genetic_code"] != 1:
            raise TwigError(
                "Export requires one validated assembly with genetic code 1"
            )
        run.manifest["parent_run_ids"] = [parent["run_id"]]
        inputs = {}
        for name in ("manifest.json", "inputs.lock.json", "loci.jsonl"):
            inputs[name] = run.artifact(
                root / name, "validation_" + name, retain=name != "loci.jsonl"
            )
        hashes = {name: digest_file(root / name) for name in inputs}
        counts, seen = Counter(), {"cds": set(), "protein": set()}
        names = [
            "reviewed.cds.fa",
            "reviewed.pep.fa",
            "unresolved.cds.fa",
            "unresolved.pep.fa",
            "unresolved.loci.jsonl",
            "records.jsonl",
        ]
        with ExitStack() as stack:
            outputs = {
                name: stack.enter_context((run.root / name).open("w")) for name in names
            }
            for line in stack.enter_context((root / "loci.jsonl").open()):
                record = json.loads(line)
                reasons = _export_reasons(record)
                counts["total_records"] += 1
                coding = record["reconstructed_phase_adjusted_CDS"]
                phases = record.get("phase_resolution", {}).get("effective_phases")
                initial = (
                    phases[0]
                    if phases
                    else (
                        record["features"][0]["phase"] if record["features"] else None
                    )
                )
                decision = {
                    "entity": record["entity"],
                    "source_run_id": parent["run_id"],
                    "disposition": "unresolved" if reasons else "reviewed",
                    "reasons": reasons,
                    "policy": EXPORT_RULE,
                    "initial_bases_removed_from_raw_genomic_CDS": initial
                    if not reasons
                    else None,
                    "original_headers": {
                        role: [r["header"] for r in record[f"original_{role}_records"]]
                        for role in ("cds", "protein")
                    },
                    "original_sequence_sha256": {
                        role: [
                            _sequence_digest(r["sequence"])
                            for r in record[f"original_{role}_records"]
                        ]
                        for role in ("cds", "protein")
                    },
                    "model_integrity": record["model_integrity"],
                    "phase_resolution": record.get("phase_resolution"),
                }
                if reasons:
                    counts["unresolved_records"] += 1
                    for role, suffix in (("cds", "cds"), ("protein", "pep")):
                        for original in record[f"original_{role}_records"]:
                            _write_fasta(
                                outputs[f"unresolved.{suffix}.fa"],
                                original["header"],
                                original["sequence"],
                            )
                    outputs["unresolved.loci.jsonl"].write(line)
                else:
                    counts["reviewed_records"] += 1
                    counts[record["model_integrity"]] += 1
                    protein = _strip_stop(_translate(coding))
                    if not protein:
                        raise TwigError("Reviewed coding model has no complete codon")
                    # Retain trailing partial bases in CDS; translation consumes only
                    # complete codons. Original full headers are in the decision ledger.
                    decision.update(
                        terminal_partial_bases_retained=len(coding) % 3,
                        terminal_stop_omitted_from_protein=_translate(coding).endswith(
                            "*"
                        ),
                        exported_sequence_sha256={
                            "cds": _sequence_digest(coding),
                            "protein": _sequence_digest(protein),
                        },
                    )
                    for role, suffix, sequence in (
                        ("cds", "cds", coding),
                        ("protein", "pep", protein),
                    ):
                        original = record[f"original_{role}_records"][0]
                        ident = original["header"].split()[0]
                        if ident in seen[role]:
                            raise TwigError(f"Duplicate reviewed {role} ID: {ident}")
                        seen[role].add(ident)
                        header = f"{ident} [twig_reviewed;code=1;source_initial_offset={initial}]"
                        _write_fasta(outputs[f"reviewed.{suffix}.fa"], header, sequence)
                        counts[f"{role}_sequences_changed"] += (
                            sequence != original["sequence"]
                        )
                    counts["nonzero_initial_offset"] += bool(initial)
                    counts["terminal_partial_models"] += bool(len(coding) % 3)
                run.event(
                    "reviewed_export",
                    "classify",
                    record["entity"],
                    decision,
                    list(inputs.values()),
                )
                outputs["records.jsonl"].write(json.dumps(decision) + "\n")
        release = {
            "schema_version": 1,
            "policy": EXPORT_RULE,
            "source_run_id": parent["run_id"],
            "source_assembly": lock["samples"][0],
            "counts": counts,
            "protein_evidence": "derived from verified genomic CDS; not independent",
            "eligibility": "reviewed frames; partial models retained, not automatically eligible for selection tests",
        }
        (run.root / "release.json").write_text(json.dumps(release, indent=2) + "\n")
        for name in [*names, "release.json", "events.jsonl"]:
            run.artifact(run.root / name, "output_" + name, retain=False)
        for name, digest in hashes.items():
            if digest_file(root / name) != digest:
                raise TwigError("Validation evidence changed during export")
        run.manifest["rule_version"] = EXPORT_RULE
        run.manifest["source_sha256"] = {
            str(p): digest_file(p)
            for p in (
                Path(__file__),
                Path(__file__).with_name("annotation.py"),
                Path(__file__).with_name("bundles.py"),
            )
        }
        run.finish("completed")
        return run.root
    except BaseException as exc:
        if run.manifest["status"] == "running":
            run.finish("failed", f"{type(exc).__name__}: {exc}")
        raise
