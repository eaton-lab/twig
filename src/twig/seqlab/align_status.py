"""Read progress from an initialized alignment project without changing it."""

import json
import re
import subprocess
from collections import Counter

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


def _show_slurm_status(root):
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

    print(f"Alignment: {root}")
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
