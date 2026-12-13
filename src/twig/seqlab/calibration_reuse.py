"""Bounded operation reuse inside a single family's calibration worker."""

import csv
import hashlib
import json
import shutil
from contextlib import contextmanager
from contextvars import ContextVar
from time import perf_counter

from twig.seqlab.alignment_provenance import _tool_pins
from twig.utils.provenance import record_event

_SCOPE = ContextVar("twig_calibration_operations", default=None)
_LIMIT = 64 * 1024**2


@contextmanager
def _reuse_scope(cache, profile, receipt):
    """Publish intermediate results only when the entire stage was validated."""
    if cache is None:
        yield
        return
    store = cache.setdefault("operations", {})
    pins = _tool_pins(("macse", "trimal"), shutil.which("mafft"))
    pending = {}
    hits = []
    token = _SCOPE.set((store, pending, hits, profile, pins))
    try:
        yield
        if hits:
            receipt["reused_operations"] = hits
            receipt["source_seconds"] = round(
                receipt["seconds"] + sum(hit["saved_seconds"] for hit in hits), 3
            )
        if receipt["status"] == "completed":
            pending.pop("added", None)
            store.update(pending)
    finally:
        _SCOPE.reset(token)


def _cached_operation(operation, inputs, compute, outputs=()):
    """Memoize ordered, effective backend inputs without sharing mutable results."""
    scope = _SCOPE.get()
    if scope is None:
        return compute()
    store, pending, hits, profile, pins = scope
    start = perf_counter()
    # Input order can change tie resolution. Do not sort the sequence dictionaries.
    key = hashlib.sha256(
        json.dumps([operation, pins, inputs], separators=(",", ":")).encode()
    ).hexdigest()
    if key in store:
        source, elapsed, encoded, files = store[key]
        for path, content in zip(outputs, files, strict=True):
            path.write_bytes(content)
        result = json.loads(encoded)
        hit = dict(
            operation=operation,
            source_profile=source,
            key_sha256=key,
            source_seconds=elapsed,
            saved_seconds=round(max(0, elapsed - (perf_counter() - start)), 6),
        )
        hits.append(hit)
        record_event("calibration", "reuse", **hit)
        return result
    result = compute()
    elapsed = round(perf_counter() - start, 6)
    if all(p.is_file() for p in outputs):
        encoded = json.dumps(result, separators=(",", ":")).encode()
        size = len(encoded) + sum(p.stat().st_size for p in outputs)
        # A large family must still run even when the reuse budget is exhausted.
        if size + store.get("bytes", 0) + pending.get("added", 0) <= _LIMIT:
            pending[key] = (
                profile,
                elapsed,
                encoded,
                tuple(p.read_bytes() for p in outputs),
            )
            pending["added"] = pending.get("added", 0) + size
            pending["bytes"] = store.get("bytes", 0) + pending["added"]
    return result


def _write_reuse(path, results):
    """Report partial hits separately from reuse of a complete pipeline stage."""
    fields = [
        "orthogroup",
        "setting",
        "operation",
        "source_profile",
        "key_sha256",
        "source_seconds",
        "saved_seconds",
    ]
    count = 0
    with path.open("x", newline="") as dest:
        writer = csv.DictWriter(dest, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for result in results:
            for stage in result["stages"].values():
                if "reused_from" in stage:
                    continue
                for hit in stage.get("reused_operations", []):
                    writer.writerow(
                        dict(
                            orthogroup=result["orthogroup"],
                            setting=result["setting"],
                            **hit,
                        )
                    )
                    count += 1
    return count
