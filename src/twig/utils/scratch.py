"""Choose, report and clean up the directory for large temporary files.

Twig commands that run external tools (DIAMOND, MAFFT, MACSE, IQ-TREE) can
write many gigabytes of short-lived files. On clusters those files belong on
node-local disk, never on the shared project volume where outputs live: many
array tasks writing scratch files over NFS can stall every task.

The directory is chosen once per run, in this order:

1. ``--tmpdir PATH`` on the command line.
2. ``TWIG_TMPDIR`` in the environment (set by a Slurm template or a profile).
3. ``SLURM_TMPDIR``, then ``TMPDIR``, then ``/tmp``.

Explicit choices (1 and 2) are always honored: a missing or unwritable path
is an error, and a network filesystem only produces a warning. Automatic
candidates (3) on a network filesystem are skipped in favor of the next one;
if none is local, the first usable one is used with a warning.
"""

import os
import shutil
import signal
import tempfile
import threading
from contextlib import contextmanager
from dataclasses import asdict, dataclass, field
from pathlib import Path

from loguru import logger

from twig.utils import TwigError

ENV = "TWIG_TMPDIR"
# Filesystem types that are shared across nodes. Writes there are slow under
# concurrency and visible to every task, so automatic selection avoids them.
NETWORK_FILESYSTEMS = {
    "nfs",
    "nfs4",
    "cifs",
    "smb",
    "smb3",
    "smbfs",
    "lustre",
    "gpfs",
    "beegfs",
    "cephfs",
    "ceph",
    "fuse.sshfs",
    "glusterfs",
    "fuse.glusterfs",
    "panfs",
    "afs",
    "9p",
    "wekafs",
    "fuse.weka",
}
LOW_SPACE = 10 * 1024**3
# The scratch directory of the running command, recorded in invocation receipts.
_CURRENT = None


@dataclass
class Scratch:
    """The chosen temporary directory and how it was chosen."""

    base: Path
    source: str
    filesystem: str
    free_bytes: int
    shared: bool
    warnings: list = field(default_factory=list)
    run: Path | None = None

    def receipt(self):
        """Return JSON-ready fields for a run receipt."""
        data = asdict(self)
        data["base"] = str(self.base)
        data["run"] = str(self.run) if self.run else None
        return data


def _mounts():
    """Return (mount point, filesystem type) pairs, longest mount point first."""
    try:
        lines = Path("/proc/self/mountinfo").read_text().splitlines()
    except OSError:
        return []
    mounts = []
    for line in lines:
        # mountinfo: fields before " - " end with the mount point (field 5);
        # the first field after the separator is the filesystem type.
        left, sep, right = line.partition(" - ")
        if not sep:
            continue
        point = left.split()[4].replace("\\040", " ")
        mounts.append((point, right.split()[0]))
    return sorted(mounts, key=lambda item: -len(item[0]))


def filesystem_type(path):
    """Return the filesystem type holding ``path``, or ``unknown``.

    Parameters
    ----------
    path : str or pathlib.Path
        An existing path.

    Returns
    -------
    str
        A Linux filesystem type such as ``xfs`` or ``nfs4``. Platforms without
        ``/proc/self/mountinfo`` report ``unknown``, which is treated as local.
    """
    target = os.path.realpath(path)
    for point, kind in _mounts():
        if target == point or target.startswith(point.rstrip("/") + "/"):
            return kind
    return "unknown"


def _usable(path):
    return path.is_dir() and os.access(path, os.W_OK | os.X_OK)


def _describe(path, source):
    kind = filesystem_type(path)
    try:
        free = shutil.disk_usage(path).free
    except OSError:
        free = 0
    return Scratch(
        base=path,
        source=source,
        filesystem=kind,
        free_bytes=free,
        shared=kind.lower() in NETWORK_FILESYSTEMS,
    )


def resolve_scratch(requested=None, *, environ=None):
    """Choose the base directory for temporary files without creating anything.

    Parameters
    ----------
    requested : str or pathlib.Path, optional
        A directory given with ``--tmpdir``.
    environ : mapping, optional
        Environment to read instead of ``os.environ`` (for tests).

    Returns
    -------
    Scratch
        The chosen directory, its source, filesystem type, free space and any
        warnings to report.

    Raises
    ------
    TwigError
        If an explicit directory is missing or unwritable, or no candidate is
        usable.
    """
    env = os.environ if environ is None else environ
    explicit = [("--tmpdir", requested), (ENV, env.get(ENV))]
    for source, value in explicit:
        if not value:
            continue
        path = Path(value).expanduser()
        if not path.is_absolute():
            path = path.resolve()
        if not _usable(path):
            raise TwigError(
                f"Temporary directory from {source} is not a writable directory: "
                f"{path}. Create it or choose another with --tmpdir or {ENV}."
            )
        chosen = _describe(path, source)
        if chosen.shared:
            chosen.warnings.append(
                f"{path} is on a shared {chosen.filesystem} filesystem. "
                "Temporary files there can slow or stall concurrent jobs."
            )
        return _check_space(chosen)
    candidates = []
    for source in ("SLURM_TMPDIR", "TMPDIR"):
        value = env.get(source)
        if value and Path(value).is_absolute():
            candidates.append((source, Path(value)))
    candidates.append(("system", Path("/tmp")))
    usable = [_describe(path, source) for source, path in candidates if _usable(path)]
    if not usable:
        raise TwigError(
            "No writable temporary directory found. Set --tmpdir or "
            f"{ENV} to a node-local directory."
        )
    for item in usable:
        if not item.shared:
            return _check_space(item)
    chosen = usable[0]
    chosen.warnings.append(
        f"No node-local temporary directory found; using {chosen.base} on a "
        f"shared {chosen.filesystem} filesystem. Set --tmpdir or {ENV} to "
        "node-local disk to avoid slowing concurrent jobs."
    )
    return _check_space(chosen)


def _check_space(chosen):
    if chosen.free_bytes < LOW_SPACE:
        chosen.warnings.append(
            f"Only {chosen.free_bytes / 1024**3:.1f} GB free in {chosen.base}."
        )
    return chosen


class _Terminated(SystemExit):
    pass


@contextmanager
def _cleanup_on_sigterm():
    """Turn SIGTERM into SystemExit so ``finally`` blocks remove scratch files.

    Slurm sends SIGTERM at a time limit or ``scancel``; Python's default action
    would exit without unwinding. Only the main thread can install handlers.
    """
    if threading.current_thread() is not threading.main_thread():
        yield
        return

    def handler(signum, frame):
        raise _Terminated(128 + signum)

    previous = signal.signal(signal.SIGTERM, handler)
    try:
        yield
    finally:
        signal.signal(signal.SIGTERM, previous)


@contextmanager
def scratch_dir(requested=None, *, command="twig", environ=None):
    """Create a private run directory for temporary files and always remove it.

    Parameters
    ----------
    requested : str or pathlib.Path, optional
        A directory given with ``--tmpdir``.
    command : str
        Short name used in the directory prefix and log line.
    environ : mapping, optional
        Environment to read instead of ``os.environ`` (for tests).

    Yields
    ------
    Scratch
        The chosen base, with ``run`` set to the private directory.

    Raises
    ------
    TwigError
        As for :func:`resolve_scratch`.
    """
    chosen = resolve_scratch(requested, environ=environ)
    for message in chosen.warnings:
        logger.warning(message)
    with _cleanup_on_sigterm():
        run = Path(tempfile.mkdtemp(prefix=f"twig-{command}-", dir=chosen.base))
        chosen.run = run
        global _CURRENT
        outer, _CURRENT = _CURRENT, chosen
        logger.info(
            "Temporary files: {} ({}, {:.0f} GB free, from {})",
            run,
            chosen.filesystem,
            chosen.free_bytes / 1024**3,
            chosen.source,
        )
        try:
            yield chosen
        finally:
            _CURRENT = outer
            shutil.rmtree(run, ignore_errors=True)


def current_scratch():
    """Return receipt fields for the active scratch directory, or None."""
    return _CURRENT.receipt() if _CURRENT is not None else None


def diamond_tmpdir():
    """Return DIAMOND arguments that keep its scratch files off the output disk.

    DIAMOND writes temporary files beside ``--out`` unless told otherwise. This
    points them at the current temporary directory, which commands wrapped in
    :func:`process_scratch` set to their node-local run directory.

    Returns
    -------
    list of str
        ``["--tmpdir", path]``.
    """
    return ["--tmpdir", tempfile.gettempdir()]


def tool_environment(path, base=None):
    """Return an environment that sends child-process temporary files to ``path``.

    Parameters
    ----------
    path : str or pathlib.Path
        Directory for temporary files.
    base : mapping, optional
        Environment to copy (default ``os.environ``).

    Returns
    -------
    dict
        A copy with ``TMPDIR``, ``TMP``, ``TEMP`` and the Java temp directory set.
    """
    env = dict(os.environ if base is None else base)
    for name in ("TMPDIR", "TMP", "TEMP"):
        env[name] = str(path)
    java = env.get("JAVA_TOOL_OPTIONS", "")
    java = " ".join(t for t in java.split() if not t.startswith("-Djava.io.tmpdir="))
    env["JAVA_TOOL_OPTIONS"] = f"{java} -Djava.io.tmpdir={path}".strip()
    return env


@contextmanager
def process_scratch(requested=None, *, command="twig"):
    """Use one scratch directory for this process and every child it starts.

    Sets ``TMPDIR`` (and related variables) and Python's ``tempfile`` default
    for the duration, so external tools and Python temporary files land on the
    chosen disk, then restores both and removes the directory.

    Parameters
    ----------
    requested : str or pathlib.Path, optional
        A directory given with ``--tmpdir``.
    command : str
        Short name used in the directory prefix and log line.

    Yields
    ------
    Scratch
        The chosen base, with ``run`` set to the private directory.
    """
    names = ("TMPDIR", "TMP", "TEMP", "JAVA_TOOL_OPTIONS")
    saved = {name: os.environ.get(name) for name in names}
    saved_tempdir = tempfile.tempdir
    with scratch_dir(requested, command=command) as chosen:
        os.environ.update(
            {k: v for k, v in tool_environment(chosen.run).items() if k in names}
        )
        tempfile.tempdir = str(chosen.run)
        try:
            yield chosen
        finally:
            tempfile.tempdir = saved_tempdir
            for name, value in saved.items():
                if value is None:
                    os.environ.pop(name, None)
                else:
                    os.environ[name] = value
