"""Record CLI invocations separately from checksummed scientific inputs."""

import json
from contextlib import contextmanager
from time import monotonic
from uuid import uuid4

from twig.utils.provenance_schema import _atomic_json, _now
from twig.utils.scratch import current_scratch


class _Invocation:
    def __init__(self, args):
        self.command = getattr(args, "_command", None)
        self.started_at = _now()
        self.started = monotonic()

    def fields(self, *, finished=True):
        scratch = current_scratch()
        extra = {"scratch": scratch} if scratch else {}
        return {
            **extra,
            "command": self.command,
            "started_at": self.started_at,
            "finished_at": _now() if finished else None,
            "elapsed_seconds": round(monotonic() - self.started, 3)
            if finished
            else None,
        }

    @contextmanager
    def record(self, path, *, details=None, history=False):
        """Write a started receipt and finalize it on success, failure or interruption."""
        data = {**(details or {}), **self.fields(finished=False), "status": "running"}
        attempt = None
        if history:
            directory = path.parent / "invocations"
            directory.mkdir(exist_ok=True)
            # The caller holds the project writer lock. A previous running record
            # therefore belongs to a process that exited without finalizing it.
            if path.is_file():
                previous = json.loads(path.read_text())
                prior_id = previous.get("attempt_id", "")
                if (
                    previous.get("status") == "running"
                    and len(prior_id) == 32
                    and all(c in "0123456789abcdef" for c in prior_id)
                ):
                    prior_path = directory / (prior_id + ".json")
                    if prior_path.is_file():
                        previous = json.loads(prior_path.read_text())
                    if previous.get("status") == "running":
                        previous["status"] = "interrupted"
                        _atomic_json(prior_path, previous)
            data["attempt_id"] = uuid4().hex
            attempt = directory / (data["attempt_id"] + ".json")

        def save():
            if attempt is not None:
                _atomic_json(attempt, data)
            _atomic_json(path, data)

        save()
        try:
            yield data
        except KeyboardInterrupt:
            data["status"] = "interrupted"
            raise
        except BaseException:
            data["status"] = "failed"
            raise
        else:
            data["status"] = "completed"
        finally:
            data.update(self.fields())
            save()
