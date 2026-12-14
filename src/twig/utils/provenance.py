"""Durable, per-run evidence for sequence workflows (schema version 1).

Evidence is independent of disposable working files. Context-local recording
keeps parallel workflows isolated and lets existing helpers retain their APIs.
"""

from __future__ import annotations

import hashlib
import json
import platform
import shutil
import subprocess
import sys
from contextvars import ContextVar
from datetime import datetime, timezone
from functools import wraps
from pathlib import Path
from uuid import uuid4

from twig import __version__

_ACTIVE = ContextVar("twig_provenance", default=None)
_STAGE_MANIFEST = ContextVar("twig_stage_manifest", default=None)
_INPUT_FLAGS = {"-seq", "-seq_lr", "-align", "-in", "-backtrans"}
_OUTPUT_FLAGS = {"-out", "-out_NT", "-out_AA", "-out_trim_info", "-out_mask_detail"}


def _now():
    return datetime.now(timezone.utc).isoformat()


def _digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _tool_version(executable):
    """Read installed Conda metadata without invoking tools or probing the network."""
    if executable.parent.resolve() != (Path(sys.prefix) / "bin").resolve():
        return None
    metadata = Path(sys.prefix) / "conda-meta"
    for path in metadata.glob(f"{executable.name}-*.json"):
        try:
            data = json.loads(path.read_text())
            if data.get("name") == executable.name:
                return {
                    "version": data.get("version"),
                    "build": data.get("build"),
                    "source": str(path),
                }
        except (OSError, ValueError):
            continue
    return None


def _headers(path):
    with path.open() as stream:
        return [line[1:].strip() for line in stream if line.startswith(">")]


class _Run:
    def __init__(self, args, workflow):
        prefix = getattr(args, "outpath", None) or args.out_prefix
        self.root = Path(f"{prefix}.provenance") / uuid4().hex
        self.root.mkdir(parents=True)
        (self.root / "events.jsonl").touch()
        self.manifest = {
            "schema_version": 1,
            "run_id": self.root.name,
            "workflow": workflow,
            "status": "running",
            "started_at": _now(),
            "twig_version": __version__,
            "python_version": platform.python_version(),
            "parameters": vars(args),
            "artifacts": [],
        }
        self.names = []
        self.previous = None
        # Source hashes distinguish development edits sharing a package version.
        package = Path(__file__).resolve().parents[1]
        sources = [
            Path(__file__),
            package / "seqlab" / f"{workflow.removeprefix('run_')}.py",
        ]
        self.manifest["source_sha256"] = {
            str(p): _digest(p) for p in sources if p.is_file()
        }
        self.save()

    def save(self):
        # Replace atomically so interrupted writes cannot masquerade as valid JSON.
        tmp = self.root / "manifest.tmp"
        tmp.write_text(json.dumps(self.manifest, indent=2, default=str) + "\n")
        tmp.replace(self.root / "manifest.json")

    def capture(self, path, role):
        path = Path(path)
        if not path.is_file():
            return None
        target = self.root / f"{len(self.manifest['artifacts']):04d}-{path.name}"
        shutil.copyfile(path, target)
        artifact = {
            "path": target.name,
            "source": str(path.resolve()),
            "role": role,
            "sha256": _digest(target),
            "bytes": target.stat().st_size,
        }
        self.manifest["artifacts"].append(artifact)
        self.save()
        return target.name

    def event(self, stage, action, details):
        with (self.root / "events.jsonl").open("a") as stream:
            stream.write(
                json.dumps(
                    {"time": _now(), "stage": stage, "action": action, **details},
                    default=str,
                )
                + "\n"
            )


def record_event(stage: str, action: str, **details) -> None:
    """Append a structured decision to the active run, if any.

    Args
    ----
    stage : str
        Pipeline stage making the decision.
    action : str
        Decision type, such as exclude, select, or reject_locus.
    **details
        JSON-compatible evidence, identifiers, metrics, and thresholds.

    Returns
    -------
    None

    Raises
    ------
    OSError
        If the evidence cannot be written.
    """
    run = _ACTIVE.get()
    if run:
        if "sequence_id" in details:
            details.setdefault("before_artifact", run.previous)
        run.event(stage, action, details)
        if action in {"reject_locus", "skip"}:
            run.manifest["status"] = (
                "rejected" if action == "reject_locus" else "skipped"
            )
            run.save()


def capture_artifact(path: Path, role: str) -> None:
    """Preserve an existing file before mutation or cleanup.

    Args
    ----
    path : Path
        File to copy; absent files are ignored.
    role : str
        Description of the evidence represented by the file.

    Returns
    -------
    None

    Raises
    ------
    OSError
        If copying or writing the manifest fails.
    """
    run = _ACTIVE.get()
    if run:
        run.capture(path, role)


def record_stage(path: Path, stage: str) -> None:
    """Snapshot a nucleotide FASTA and record IDs lost since the last stage.

    Args
    ----
    path : Path
        Existing FASTA with original sequence identifiers.
    stage : str
        Stage responsible for changes since the previous snapshot.

    Returns
    -------
    None

    Raises
    ------
    OSError
        If reading or preserving evidence fails.
    """
    run = _ACTIVE.get()
    if run and Path(path).is_file():
        artifact = run.capture(path, stage)
        names = _headers(run.root / artifact)
        remaining = set(names)
        run.event(
            stage, "snapshot", {"artifact": artifact, "sequence_count": len(names)}
        )
        for name in run.names:
            if name not in remaining:
                run.event(
                    stage,
                    "exclude",
                    {
                        "sequence_id": name,
                        "before_artifact": run.previous,
                        "after_artifact": artifact,
                        "reason": stage,
                    },
                )
        run.names, run.previous = names, artifact


def run_command(cmd: list[str], **kwargs):
    """Execute a subprocess while preserving its inputs, outputs, and diagnostics.

    Args
    ----
    cmd : list[str]
        MACSE or trimAl command and arguments.
    **kwargs
        Unmodified keyword arguments for subprocess.run.

    Returns
    -------
    subprocess.CompletedProcess
        Original subprocess result.

    Raises
    ------
    OSError
        If execution or evidence storage fails.
    subprocess.CalledProcessError
        If the caller requests checked execution and the command fails.
    """
    run = _ACTIVE.get()
    if not run:
        return subprocess.run(cmd, **kwargs)
    command_id = uuid4().hex
    executable = Path(cmd[0])
    run.event(
        "command",
        "start",
        {
            "command_id": command_id,
            "argv": cmd,
            "executable_sha256": _digest(executable) if executable.is_file() else None,
            "tool_version": _tool_version(executable),
        },
    )
    for flag, value in zip(cmd, cmd[1:]):
        if flag in _INPUT_FLAGS:
            run.capture(value, f"command:{command_id}:input:{flag}")
    result = None
    try:
        result = subprocess.run(cmd, **kwargs)
        return result
    except BaseException as exc:
        run.event("command", "error", {"command_id": command_id, "error": str(exc)})
        if isinstance(exc, subprocess.CalledProcessError):
            result = exc
        raise
    finally:
        if result is not None:
            run.event(
                "command",
                "finish",
                {
                    "command_id": command_id,
                    "returncode": result.returncode,
                    "stdout": result.stdout,
                    "stderr": result.stderr,
                },
            )
        # Preserve partial outputs too: a failed command may contain useful evidence.
        for flag, value in zip(cmd, cmd[1:]):
            if flag in _OUTPUT_FLAGS:
                run.capture(value, f"command:{command_id}:output:{flag}")


def provenance_workflow(function):
    """Wrap a CLI workflow in an isolated, durable provenance run.

    Args
    ----
    function : callable
        Workflow accepting one argparse Namespace with input and output paths.

    Returns
    -------
    callable
        Wrapped workflow preserving return values and exceptions.

    Raises
    ------
    OSError
        If evidence cannot be stored when the wrapped workflow runs.
    """

    @wraps(function)
    def wrapped(args, **context):
        run = _Run(args, function.__name__.removeprefix("run_"))
        # Preserve managed inputs such as per-family guides alongside CLI options.
        if context:
            run.manifest["context"] = context
        capture = _STAGE_MANIFEST.get()
        if capture is not None:
            capture.append(run.root / "manifest.json")
        token = _ACTIVE.set(run)
        try:
            record_stage(args.input, "input")
            for key in ("isoform_group_rules", "subsample_tree"):
                value = getattr(args, key, None)
                if value:
                    capture_artifact(value, key)
            selectors = getattr(args, "seq_lr", None)
            if selectors and len(selectors) == 1:
                capture_artifact(Path(selectors[0]), "seq_lr_selectors")
            result = function(args, **context)
            if run.manifest["status"] == "running":
                run.manifest["status"] = "completed"
            return result
        except BaseException as exc:
            if run.manifest["status"] != "rejected":
                run.manifest["status"] = "failed"
            run.manifest["error"] = {"type": type(exc).__name__, "message": str(exc)}
            raise
        finally:
            run.manifest["finished_at"] = _now()
            try:
                run.save()
            finally:
                _ACTIVE.reset(token)

    return wrapped
