"""Version 2 evidence bundles shared by genome/locus workflows.

Alignment workflows continue to use their existing version 1 recorder unchanged.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

from twig import __version__

SCHEMA_VERSION = 2


def digest_file(path: Path) -> str:
    """Calculate the SHA256 of a file without loading it into memory.

    Args
    ----
    path : Path
        File to hash.

    Returns
    -------
    str
        Hexadecimal digest of the exact bytes.

    Raises
    ------
    OSError
        If the file cannot be read.
    """
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _now():
    return datetime.now(timezone.utc).isoformat()


def _atomic_json(path, value):
    # Unique temporary names prevent concurrent publishers sharing a scratch file.
    tmp = path.with_name(f".{path.name}.{uuid4().hex}.tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


class EvidenceRun:
    """Create an immutable run directory and an append-only evidence ledger.

    Args
    ----
    outdir : Path
        Root containing runs and a successful-run pointer.
    workflow : str
        Producing method name.
    parameters : dict
        JSON-compatible effective parameters.

    Returns
    -------
    EvidenceRun
        Recorder for one invocation; does not reuse earlier outputs.

    Raises
    ------
    OSError
        If the evidence directory cannot be created or written.
    ValueError
        If parameters are not valid JSON values.
    """

    def __init__(self, outdir: Path, workflow: str, parameters: dict):
        if not isinstance(parameters, dict):
            raise ValueError("Run parameters must be an object")
        json.dumps(parameters, allow_nan=False)
        self.outdir = Path(outdir)
        self.run_id = uuid4().hex
        self.root = self.outdir / "runs" / self.run_id
        self.root.mkdir(parents=True)
        (self.root / "artifacts").mkdir()
        (self.root / "events.jsonl").touch()
        self.manifest = {
            "schema_version": SCHEMA_VERSION,
            "run_id": self.run_id,
            "workflow": workflow,
            "status": "running",
            "started_at": _now(),
            "twig_version": __version__,
            "parameters": parameters,
            "parent_run_ids": [],
            "artifacts": [],
        }
        self._save()

    def _save(self):
        _atomic_json(self.root / "manifest.json", self.manifest)

    def artifact(self, path: Path, role: str, retain: bool = True) -> str:
        """Register a checksummed artifact, optionally retaining its exact bytes.

        Args
        ----
        path : Path
            Existing source file.
        role : str
            Meaning of this artifact.
        retain : bool
            Copy small inputs/evidence; reference large genomes externally.

        Returns
        -------
        str
            Run-scoped artifact identifier.

        Raises
        ------
        OSError
            If hashing or retention fails.
        RuntimeError
            If the run has already finished.
        """
        self._check_running()
        source = Path(path).resolve()
        aid = f'artifact-{len(self.manifest["artifacts"]):06d}'
        retained = self.root / "artifacts" / f"{aid}-{source.name}"
        if retain:
            shutil.copyfile(source, retained)
        actual = retained if retain else source
        entry = {
            "artifact_id": aid,
            "role": role,
            "source_path": str(source),
            "retained_path": str(retained.relative_to(self.root)) if retain else None,
            "storage": "retained" if retain else "external",
            "sha256": digest_file(actual),
            "bytes": actual.stat().st_size,
        }
        self.manifest["artifacts"].append(entry)
        self._save()
        return aid

    def event(
        self, stage: str, action: str, entity: dict, details: dict, evidence_ids: list
    ) -> str:
        """Append an observation or interpretation with resolvable evidence links.

        Args
        ----
        stage : str
            Stage producing the record.
        action : str
            Event kind, such as observe or classify.
        entity : dict
            Version-scoped identity of the subject.
        details : dict
            JSON-compatible measurements or decision details.
        evidence_ids : list
            Artifact identifiers already registered in this run.

        Returns
        -------
        str
            Unique event ID for subsequent decision links.

        Raises
        ------
        ValueError
            If an artifact link is unknown or the event is invalid JSON.
        OSError
            If durable evidence cannot be written.
        RuntimeError
            If the run has finished.
        """
        self._check_running()
        if not isinstance(entity, dict) or not isinstance(details, dict):
            raise ValueError("Event entity and details must be objects")
        if not isinstance(evidence_ids, list) or not all(
            isinstance(x, str) for x in evidence_ids
        ):
            raise ValueError("Event evidence IDs must be a list of strings")
        known = {a["artifact_id"] for a in self.manifest["artifacts"]}
        if not set(evidence_ids) <= known:
            raise ValueError("Event references an unknown artifact")
        eid = uuid4().hex
        event = {
            "schema_version": SCHEMA_VERSION,
            "event_id": eid,
            "run_id": self.run_id,
            "time": _now(),
            "stage": stage,
            "action": action,
            "entity": entity,
            "details": details,
            "evidence_artifact_ids": evidence_ids,
        }
        encoded = json.dumps(event, allow_nan=False)
        with (self.root / "events.jsonl").open("a") as stream:
            stream.write(encoded + "\n")
        return eid

    def finish(
        self, status: str, error: str | None = None, publish: bool = True
    ) -> None:
        """Finalize a run; publish latest only after successful completion.

        Args
        ----
        status : str
            Either completed or failed.
        error : str or None
            Failure diagnostic, if applicable.
        publish : bool
            Update latest on success; False for planning-only runs.

        Returns
        -------
        None

        Raises
        ------
        ValueError
            If status is unsupported.
        OSError
            If the manifest or successful-run pointer cannot be written.
        RuntimeError
            If the run was already finalized.
        """
        self._check_running()
        if status not in {"completed", "failed"}:
            raise ValueError("Invalid terminal run status")
        self.manifest.update(status=status, finished_at=_now(), error=error)
        self._save()
        if status == "completed" and publish:
            _atomic_json(
                self.outdir / "latest.json",
                {
                    "schema_version": SCHEMA_VERSION,
                    "run_id": self.run_id,
                    "path": str(self.root.relative_to(self.outdir)),
                },
            )

    def _check_running(self):
        if self.manifest["status"] != "running":
            raise RuntimeError("Evidence run is finalized")
