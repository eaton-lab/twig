"""Locked, immutable cache generations for expensive recovery computations."""

import json
from pathlib import Path
from uuid import uuid4

from twig.locus.locus_validate import _identity
from twig.utils.provenance_schema import _atomic_json, digest_file


def _valid_entry(path, key, outputs):
    """Incomplete or altered generations cannot stand in for completed searches."""
    try:
        data = json.loads((path / "complete.json").read_text())
        return (
            data["key"] == key
            and set(data["outputs"]) == set(outputs)
            and all(
                digest_file(path / name) == sha for name, sha in data["outputs"].items()
            )
        )
    except (OSError, ValueError, KeyError, TypeError):
        return False


def _cached_stage(root, stage, payload, outputs, producer, run_id, mode):
    """Publish a new generation atomically; preserve failures and replaced results."""
    import fcntl

    key = _identity(payload)
    directory = Path(root) / stage / key
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        pointer = directory / "latest.json"
        previous = None
        if pointer.exists():
            try:
                candidate = json.loads(pointer.read_text())["generation"]
                if not isinstance(candidate, str) or Path(candidate).name != candidate:
                    raise ValueError("Invalid generation")
                previous = directory / candidate
            except (ValueError, KeyError, TypeError):
                previous = None
        valid = previous is not None and _valid_entry(previous, key, outputs)
        if mode == "reuse" and valid:
            return previous, {
                "key": key,
                "status": "hit",
                "producer_run_id": json.loads((previous / "complete.json").read_text())[
                    "producer_run_id"
                ],
            }
        generation = directory / uuid4().hex
        generation.mkdir()
        # The completion record and pointer are written only after successful
        # execution and parsing. A killed process leaves an inspectable non-hit.
        producer(generation)
        hashes = {name: digest_file(generation / name) for name in outputs}
        record = {
            "key": key,
            "payload": payload,
            "producer_run_id": run_id,
            "outputs": hashes,
        }
        _atomic_json(generation / "complete.json", record)
        changed = valid and any(
            json.loads((previous / "complete.json").read_text())["outputs"][name] != sha
            for name, sha in hashes.items()
            if name not in {"command.json", "stderr.log", "stdout.log"}
        )
        _atomic_json(pointer, {"generation": generation.name})
        return generation, {
            "key": key,
            "status": "refreshed"
            if mode == "refresh"
            else "recomputed"
            if pointer.exists() and previous
            else "miss",
            "producer_run_id": run_id,
            "different_output_under_same_key": bool(changed),
        }
