"""Read immutable alignment snapshots without rerunning or altering filters."""

import hashlib
import json

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

WORKFLOWS = ("align_pre", "align_cds", "align_post")
FINAL_STAGES = dict(zip(WORKFLOWS, ("sequence_filters", "alignment", "final_export")))


def _sequence_hash(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def _fasta_records(path):
    """Keep full headers and reject duplicate names rather than silently overwriting."""
    records, header = {}, None
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:].strip()
            if not header or header in records:
                raise TwigError(f"Empty or duplicate alignment header in {path}")
            records[header] = ""
        elif header is None:
            raise TwigError(f"Sequence before FASTA header in {path}")
        else:
            records[header] += line
    return records


def _alignment_run(spec, base, retain):
    if not isinstance(spec, dict) or any(
        not isinstance(spec.get(k), str) or not spec[k]
        for k in ("run", "manifest_sha256", "events_sha256")
    ):
        raise TwigError(
            "Alignment stage requires run, manifest_sha256, and events_sha256"
        )
    root = (base / spec["run"]).resolve()
    for name, field in (
        ("manifest.json", "manifest_sha256"),
        ("events.jsonl", "events_sha256"),
    ):
        if digest_file(root / name) != spec[field]:
            raise TwigError(f"Modified alignment {name}: {root}")
        retain(root / name, "alignment_" + name)
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("schema_version") != 1 or manifest.get("workflow") not in WORKFLOWS:
        raise TwigError("Require supported version-1 alignment provenance")
    if manifest.get("status") not in {
        "completed",
        "rejected",
        "failed",
        "skipped",
        "running",
    }:
        raise TwigError("Unknown alignment run status")
    artifacts = {}
    for artifact in manifest["artifacts"]:
        path = (root / artifact["path"]).resolve()
        if not path.is_relative_to(root) or artifact["path"] in artifacts:
            raise TwigError("Invalid or duplicate alignment artifact path")
        if (
            digest_file(path) != artifact["sha256"]
            or path.stat().st_size != artifact["bytes"]
        ):
            raise TwigError(f"Modified alignment artifact: {path}")
        artifacts[artifact["path"]] = {
            **artifact,
            "retained_evidence_id": retain(path, "alignment_artifact"),
        }
    events = []
    snapshots = []
    for line, value in enumerate((root / "events.jsonl").read_text().splitlines(), 1):
        event = json.loads(value)
        events.append({**event, "event_line_1based": line})
        if event.get("action") == "snapshot":
            name = event["artifact"]
            if name not in artifacts:
                raise TwigError("Snapshot references an unregistered artifact")
            records = _fasta_records(root / name)
            if len(records) != event["sequence_count"]:
                raise TwigError("Snapshot sequence count mismatch")
            snapshots.append(
                {
                    "stage": event["stage"],
                    "artifact": name,
                    "sha256": artifacts[name]["sha256"],
                    "records": records,
                    "event_line_1based": line,
                }
            )
    if not snapshots or snapshots[0]["stage"] != "input":
        raise TwigError("Alignment evidence has no input snapshot")
    return {
        "root": str(root),
        "manifest": manifest,
        "events": events,
        "snapshots": snapshots,
        "artifacts": artifacts,
    }


def _alignment_attempt(spec, base, retain):
    runs = [_alignment_run(s, base, retain) for s in spec["stages"]]
    if not runs:
        raise TwigError("An alignment attempt requires at least one stage run")
    order = [WORKFLOWS.index(r["manifest"]["workflow"]) for r in runs]
    if order != sorted(set(order)):
        raise TwigError("Alignment stages must occur once in pipeline order")
    for previous, current in zip(runs, runs[1:]):
        p = previous["manifest"]
        if (
            p["status"] != "completed"
            or previous["snapshots"][-1]["stage"] != FINAL_STAGES[p["workflow"]]
        ):
            raise TwigError(
                "Cannot link a failed, rejected, skipped, or incomplete predecessor"
            )
        if previous["snapshots"][-1]["sha256"] != current["snapshots"][0]["sha256"]:
            raise TwigError("Alignment stage output/input hashes do not match")
    return runs


def _sequence_attempt(binding, runs, sequence):
    """Separate observed removals from successful final inclusion and locus failure."""
    header = binding["alignment_header"]
    initial = runs[0]["snapshots"][0]["records"]
    if header in initial and initial[header] != sequence:
        raise TwigError(
            "Alignment input sequence differs from its explicit source binding"
        )
    supplied = header in initial
    exclusions, rejections, stages = [], [], []
    removed = False
    for run in runs:
        manifest = run["manifest"]
        snapshots = []
        for snap in run["snapshots"]:
            value = snap["records"].get(header)
            snapshots.append(
                {
                    "stage": snap["stage"],
                    "artifact": snap["artifact"],
                    "artifact_sha256": snap["sha256"],
                    "present": value is not None,
                    "sequence_sha256": _sequence_hash(value)
                    if value is not None
                    else None,
                    "length": len(value) if value is not None else None,
                    "ungapped_length": len(value.replace("-", ""))
                    if value is not None
                    else None,
                    "event_line_1based": snap["event_line_1based"],
                }
            )
        evidence = {
            "run_id": manifest["run_id"],
            "run": run["root"],
            "workflow": manifest["workflow"],
        }
        events = [
            e
            for e in run["events"]
            if e.get("action") == "exclude" and e.get("sequence_id") == header
        ]
        exclusions.extend({**evidence, **event} for event in events)
        # Snapshots independently establish removal, even if a detailed reason
        # was unavailable in an older recorder. Never count event rows as loci.
        losses = [
            after["stage"]
            for before, after in zip(snapshots, snapshots[1:])
            if before["present"] and not after["present"]
        ]
        for stage in losses:
            if not any(e["stage"] == stage for e in events):
                exclusions.append(
                    {
                        **evidence,
                        "stage": stage,
                        "reason": "snapshot_removal",
                        "sequence_id": header,
                    }
                )
        removed = removed or bool(events) or bool(losses)
        rejections.extend(
            {**evidence, **e}
            for e in run["events"]
            if e.get("action") == "reject_locus"
        )
        stages.append(
            {**evidence, "run_status": manifest["status"], "snapshots": snapshots}
        )
    last = runs[-1]
    status = last["manifest"]["status"]
    if not supplied:
        participation = "not_supplied"
    elif status in {"failed", "skipped", "running"}:
        participation = {
            "failed": "failed",
            "skipped": "unvalidated_skip",
            "running": "incomplete",
        }[status]
    elif removed:
        if (
            header in last["snapshots"][-1]["records"]
            and status == "completed"
            and not rejections
        ):
            raise TwigError(
                "Excluded sequence reappears; require an explicit new attempt"
            )
        participation = "excluded"
    elif status == "rejected":
        participation = "locus_rejected"
    elif (
        last["manifest"]["workflow"] == "align_post"
        and last["snapshots"][-1]["stage"] == "final_export"
        and header in last["snapshots"][-1]["records"]
    ):
        participation = "retained"
    else:
        participation = "incomplete"
    return {
        **binding,
        "supplied": supplied,
        "participation": participation,
        "stages": stages,
        "exclusions": exclusions,
        "locus_rejections": rejections,
        "sequence_changed": any(
            s["present"] and s["sequence_sha256"] != _sequence_hash(sequence)
            for r in stages
            for s in r["snapshots"]
        ),
        "coordinate_map_status": "unavailable_in_alignment_provenance_v1",
    }
