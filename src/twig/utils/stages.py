"""Execution receipts for nested Twig CLI stages."""

import json
import os
import signal
import subprocess
from time import monotonic

from twig.utils import TwigError
from twig.utils.provenance import _STAGE_MANIFEST


def _run_stage(operation, parser, options, expected, prefix):
    """Distinguish a scientific rejection from an execution failure."""
    start = monotonic()
    error = None
    manifests = []
    token = _STAGE_MANIFEST.set(manifests)
    try:
        operation(parser().parse_args([str(option) for option in options]))
    except (TwigError, OSError, ValueError, subprocess.SubprocessError) as exc:
        error = str(exc)
    finally:
        _STAGE_MANIFEST.reset(token)
    status = (
        json.loads(manifests[0].read_text())["status"] if len(manifests) == 1 else None
    )
    if status == "completed" and not expected.is_file():
        status = "failed"
        error = f"Missing expected stage output {expected}"
    return {
        "status": status or "failed",
        "seconds": round(monotonic() - start, 2),
        "manifest": str(manifests[0]) if len(manifests) == 1 else None,
        "error": error,
    }


def _bounded_command(argv, cwd, env, stream, timeout, *, pass_fds=()):
    """Stop the complete tool process group at the family deadline or interruption."""
    with subprocess.Popen(
        argv,
        cwd=cwd,
        env=env,
        stdout=stream,
        stderr=subprocess.STDOUT,
        start_new_session=True,
        pass_fds=pass_fds,
    ) as proc:
        try:
            return proc.wait(timeout=timeout)
        except BaseException:
            # A Java child may outlive its Python launcher. Kill the whole session.
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
            raise
