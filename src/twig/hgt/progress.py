"""Record HGT analysis phases separately from the external tools' output."""

import json
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
from datetime import datetime, timezone
from time import monotonic

from twig.utils import TwigError


@contextmanager
def _phase(root, phase, **counts):
    """Time a phase and persist its failure even if the run never reaches the receipt."""
    started = monotonic()

    def record(status, *, console=True, **info):
        event = dict(
            time=datetime.now(timezone.utc).isoformat(),
            phase=phase,
            status=status,
            **counts,
            **info,
        )
        with (root / "progress.jsonl").open("a", encoding="utf-8") as out:
            out.write(json.dumps(event) + "\n")
        if not console:
            return
        detail = ", ".join(f"{k}={v}" for k, v in {**counts, **info}.items())
        print(
            f"[hgt-evidence] {phase}: {status}" + (f" ({detail})" if detail else ""),
            file=sys.stderr,
            flush=True,
        )

    record("started")
    try:
        yield record
    except Exception as exc:
        record(
            "failed", elapsed_seconds=round(monotonic() - started, 3), error=str(exc)
        )
        raise
    record("finished", elapsed_seconds=round(monotonic() - started, 3))


def _run_items(root, phase, workers, jobs, function, **counts):
    """Log items as they finish and return results in their original scientific order."""
    total = len(jobs)
    results = {}
    with _phase(root, phase, total=total, **counts) as record, ThreadPoolExecutor(
        workers
    ) as pool:
        futures = {pool.submit(function, item): name for name, item in jobs.items()}
        for n, future in enumerate(as_completed(futures), 1):
            name = futures[future]
            try:
                results[name] = future.result()
            except Exception as exc:
                for pending in futures:
                    pending.cancel()
                raise TwigError(f"{phase} failed for {name}: {exc}") from exc
            # Keep each identifier in the log; bound terminal noise on large panels.
            record(
                "progress",
                item=name,
                completed=n,
                console=n == 1 or n == total or n % max(1, (total + 9) // 10) == 0,
            )
    return [results[name] for name in jobs]
