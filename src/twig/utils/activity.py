"""Report active family workers independently of completed scientific receipts."""

import fcntl
import os
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def _working(root, group, alignment_sha=""):
    """Hold a per-family lock for the attempt; the kernel releases it on exit."""
    directory = root / ".running"
    directory.mkdir(exist_ok=True)
    marker = directory / group
    with marker.open("w") as stream:
        stream.write(alignment_sha)
        stream.flush()
        fcntl.flock(stream, fcntl.LOCK_EX)
        try:
            yield
        finally:
            marker.unlink(missing_ok=True)


def _busy(root):
    """Read locked markers only. A crashed writer can leave an unlocked file."""
    busy = {}
    for marker in (root / ".running").glob("*"):
        try:
            with marker.open() as stream:
                try:
                    fcntl.flock(stream, fcntl.LOCK_SH | fcntl.LOCK_NB)
                except BlockingIOError:
                    busy[marker.name] = stream.read().strip()
        except FileNotFoundError:
            continue
    return busy


def _legacy_worker_logs():
    """Recognize older local Linux workers by their open stdout, even after a retry."""
    proc = Path("/proc")
    if not proc.is_dir():
        return
    for entry in os.scandir(proc):
        if entry.name.isdecimal():
            try:
                target = os.readlink(entry.path + "/fd/1")
            except OSError:
                # Other accounts and processes that just exited are normal here.
                continue
            if target.endswith(("/execution.log", "/stdout.log")):
                yield Path(target)
