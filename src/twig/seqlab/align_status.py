"""Read progress from an initialized alignment project without changing it."""

import json
import re
import subprocess
from collections import Counter

from twig.utils.provenance_schema import digest_file
from twig.utils.activity import _busy
from twig.utils.slurm_plan import _array, _load_slurm


def _receipt(path):
    try:
        return json.loads(path.read_bytes())
    except FileNotFoundError:
        return {}


def _scheduler_batches(root):
    """Recognize current tasks of arrays whose generated logs are in this run."""
    job_ids = {
        match[1]
        for log in (root / "logs").glob("align-*_*.log")
        if (match := re.fullmatch(r"align-([0-9]+)_[0-9]+\.log", log.name))
    }
    if not job_ids:
        return set(), set()
    try:
        output = subprocess.check_output(
            ["squeue", "--me", "--array", "--noheader", "--format=%F|%K|%T"],
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=8,
        )
    except (OSError, subprocess.SubprocessError):
        return set(), set()
    tasks = {}
    for line in output.splitlines():
        fields = line.strip().split("|")
        if len(fields) == 3 and fields[0] in job_ids:
            tasks.setdefault(fields[2], set()).add(fields[1])
    running = tasks.get("RUNNING", set()) | tasks.get("COMPLETING", set())
    return running, tasks.get("PENDING", set())


def _show_slurm_status(root, *, retry=False):
    """Summarize successful batches, active families, and publication state."""
    root = root.resolve()
    plan, pin = _load_slurm(root, "align")
    batches = plan["batches"]
    running, queued = _scheduler_batches(root)
    active_groups = set(_busy(root))
    # Slurm can verify active tasks even where login nodes cannot see worker locks.
    markers = (
        {p.name for p in (root / ".running").iterdir()}
        if running and (root / ".running").is_dir()
        else set()
    )
    receipts = root / ".slurm-batches"
    counts = Counter()
    complete_families = active_families = 0
    failed = []

    for batch, groups in batches.items():
        if _receipt(receipts / f"{batch}.json").get("plan_sha256") == pin:
            counts["complete"] += 1
            complete_families += len(groups)
            continue
        attempt = _receipt(receipts / f"{batch}.align.json").get("status")
        active = active_groups.intersection(groups)
        if batch in running or active:
            counts["active"] += 1
            active_families += len(
                markers.intersection(groups) if batch in running else active
            )
        elif batch in queued:
            counts["queued"] += 1
        elif attempt in {"failed", "interrupted"}:
            counts["failed"] += 1
            failed.append(batch)
        elif attempt is not None:
            counts["unfinished"] += 1
        else:
            counts["unstarted"] += 1

    # A complete scan may take minutes on a high-latency shared filesystem.
    # Keep stdout machine-readable for --retry-plan.
    if sum(map(len, batches.values())) >= 1000:
        from loguru import logger

        logger.info(
            "Scanning {:,} family receipts, including incomplete batches",
            sum(map(len, batches.values())),
        )
    outcomes = list(
        _outcomes(
            root,
            batches,
            running,
            queued,
            active_groups,
            markers,
            _scheduler_failures(root) if retry else {},
        )
    )
    if retry:
        print("orthogroup\tbatch\tstage\treason\taction")
        for row in outcomes:
            if row[-1] != "-":
                print(*row, sep="\t")
        return
    print(f"Alignment: {root}")
    print(
        "Family receipts: "
        + " | ".join(
            f"{k}={v}" for k, v in sorted(Counter(row[3] for row in outcomes).items())
        )
    )
    print(
        f"Batches: {counts['complete']}/{len(batches)} complete"
        f" | {counts['active']} active | {counts['queued']} queued"
        f" | {counts['failed']} failed or interrupted"
        f" | {counts['unfinished']} started without completion"
        f" | {counts['unstarted']} not started"
    )
    print(
        f"Families: {complete_families}/{sum(map(len, batches.values()))}"
        f" in completed batches | {active_families} active"
    )
    if failed:
        print(f"Batches to retry: {_array(failed)}")
    marker = _receipt(root / ".slurm-finalized.json")
    if marker.get("plan_sha256") == pin:
        state = "published"
    elif counts["complete"] == len(batches):
        state = "ready to finalize"
    else:
        state = "waiting for batches"
    print(f"Finalization: {state}")


def _failure(stage, message):
    """Separate repeatable backend errors from interruptions worth retrying."""
    if (
        stage == "align-cds"
        and "enrichAlignment" in message
        and "Java heap space" in message
    ):
        return "java-heap", "increase-enrichment-heap"
    if "OutOfMemoryError" in message or "Cannot allocate memory" in message:
        return "memory", "review-memory"
    if "BTOP traceback" in message:
        return "btop", "retry-with-updated-parser"
    if "StringIndexOutOfBoundsException" in message and stage == "align-post":
        return "edge-index", "inspect-edge-trim"
    if stage == "align-cds" and (
        "enrichAlignment" in message or ".twig-profile-" in message
    ):
        return "enrichment", "inspect-or-use-full-macse"
    return "failed", "inspect-log"


def _scheduler_failures(root):
    """Use only the newest logged attempt per array index, never a prior timeout."""
    latest = {}
    for p in (root / "logs").glob("align-*_*.log"):
        if m := re.fullmatch(r"align-(\d+)_(\d+)\.log", p.name):
            latest[m[2]] = max(int(m[1]), latest.get(m[2], 0))
    if not latest:
        return {}
    try:
        data = subprocess.check_output(
            [
                "sacct",
                "-X",
                "-nP",
                "-j",
                ",".join(map(str, sorted(set(latest.values())))),
                "-o",
                "JobID%40,State",
            ],
            text=True,
            stderr=subprocess.DEVNULL,
            timeout=15,
        )
    except (OSError, subprocess.SubprocessError):
        return {}
    states = {}
    for line in data.splitlines():
        job, _, state = line.partition("|")
        array, _, batch = job.partition("_")
        if str(latest.get(batch)) == array:
            states[batch] = state.split()[0] if state else ""
    return states


def _outcomes(root, batches, running, queued, active, markers, accounting):
    """Inspect per-family receipts even in batches with a failed sibling."""
    for batch, groups in batches.items():
        for group in groups:
            stage = "-"
            action = "-"
            path = root / "twig-post" / group / "family.json"
            if group in active or (batch in running and group in markers):
                reason = "active"
            else:
                try:
                    doc = _receipt(path)
                    if not doc and not path.exists():
                        state = accounting.get(batch)
                        if batch in running | queued:
                            reason = "scheduled"
                        elif state in {
                            "TIMEOUT",
                            "PREEMPTED",
                            "OUT_OF_MEMORY",
                            "NODE_FAIL",
                            "CANCELLED",
                        }:
                            reason = state.lower()
                            action = {
                                "TIMEOUT": "increase-walltime",
                                "OUT_OF_MEMORY": "review-memory",
                                "CANCELLED": "inspect-log",
                            }.get(state, "resume")
                        else:
                            reason, action = "missing", "check-queue"
                    else:
                        g, status, coverage, _, _, rel, sha = doc["family"]
                        if g != group or status not in {
                            "completed",
                            "rejected",
                            "deferred",
                            "failed",
                            "timeout",
                        }:
                            raise ValueError
                        reason = status
                        if status == "completed":
                            reason = coverage
                            if coverage == "eligible" and (
                                not rel or not sha or doc["files"].get(rel) != sha
                            ):
                                raise ValueError
                        elif status == "deferred":
                            stage, action = "complexity", "inspect-or-resolve"
                        elif status == "timeout":
                            action = "increase-family-timeout"
                        elif status == "failed":
                            reason, action = "failed", "inspect-log"
                            # Only the stages bound to the latest receipt describe this attempt.
                            for rel, digest in doc["files"].items():
                                if not rel.endswith(f"twig-post/{group}/stages.json"):
                                    continue
                                source = (root / rel).resolve()
                                if (
                                    not source.is_relative_to(root)
                                    or digest_file(source) != digest
                                ):
                                    raise ValueError
                                for stage, row in _receipt(source).items():
                                    if row["status"] == "failed":
                                        reason, action = _failure(
                                            stage, row.get("error") or ""
                                        )
                                        break
                        if action != "-" and batch in running | queued:
                            action = "wait"
                except (ValueError, KeyError, TypeError, OSError, AttributeError):
                    reason, action = "invalid-receipt", "inspect-log"
            yield group, batch, stage, reason, action
