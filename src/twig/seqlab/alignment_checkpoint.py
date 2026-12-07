"""Durable stage receipts for the family alignment workflow."""

import json
import shutil
from uuid import uuid4
from pathlib import Path

from twig.utils.provenance_schema import _atomic_json, digest_file


class _Checkpoints:
    """Reuse only a contiguous prefix of fully verified stages from the same run."""

    def __init__(self, project, group, identity):
        self.root = project.resolve()
        self.path = self.root / ".align-checkpoints" / (group + ".json")
        self.path.parent.mkdir(exist_ok=True)
        self.group = group
        self.identity = identity
        self.stages = {}
        if self.path.is_file():
            try:
                saved = json.loads(self.path.read_text())
                if not isinstance(saved, dict) or not isinstance(
                    saved.get("stages"), dict
                ):
                    raise ValueError("Malformed stage checkpoint")
                if saved.get("identity") == identity:
                    for stage in saved["stages"].values():
                        if not (
                            isinstance(stage, dict)
                            and isinstance(stage.get("folder"), str)
                            and isinstance(stage.get("files"), dict)
                            and isinstance(stage.get("receipt"), dict)
                            and stage["receipt"].get("status") == "completed"
                            and all(
                                isinstance(name, str) and isinstance(sha, str)
                                for name, sha in stage["files"].items()
                            )
                        ):
                            raise ValueError("Malformed stage receipt")
                    self.stages = saved["stages"]
            except (ValueError, UnicodeError):
                # Preserve unreadable evidence while allowing this family alone
                # to restart from its verified inputs.
                self.path.rename(self.path.with_suffix(f".invalid-{uuid4().hex}.json"))
        self.reusing = True

    def _write(self):
        _atomic_json(self.path, {"identity": self.identity, "stages": self.stages})

    def restore(self, name, expected, prefix):
        """Restore a verified stage into a fresh attempt or invalidate its suffix."""
        previous = self.stages.get(name) if self.reusing else None
        if previous:
            folder = (self.root / previous["folder"]).resolve()
            files = previous["files"]
            # Check the original, immutable attempt before materializing any of it.
            if (
                folder.is_relative_to(self.root)
                and folder.name == self.group
                and expected.name in files
                and all(
                    not Path(rel).is_absolute()
                    and ".." not in Path(rel).parts
                    and (folder / rel).resolve().is_relative_to(self.root)
                    and (folder / rel).is_file()
                    and digest_file(folder / rel) == sha
                    for rel, sha in files.items()
                )
            ):
                for rel in files:
                    dest = prefix.parent / rel
                    dest.parent.mkdir(exist_ok=True, parents=True)
                    shutil.copy2(folder / rel, dest)
                return dict(previous["receipt"], seconds=0, reused_from=str(folder))
        # Never reuse a later stage after an invalid predecessor, including if
        # this retry itself is interrupted before it can replace that predecessor.
        if self.reusing:
            order = ("align-pre", "align-cds", "align-post")
            self.stages = {
                s: self.stages[s]
                for s in order[: order.index(name)]
                if s in self.stages
            }
            self._write()
            self.reusing = False
        return None

    def save(self, name, expected, prefix, receipt):
        """Commit a stage only after its scientific products and evidence exist."""
        if receipt["status"] != "completed":
            return
        # Store every stage-owned file, including raw evidence, source-coordinate
        # maps and the translated post alignment. Worker logs have a different prefix.
        paths = [
            p
            for p in prefix.parent.rglob("*")
            if p.is_file()
            and (
                p.relative_to(prefix.parent).parts[0] == prefix.name
                or p.relative_to(prefix.parent).parts[0].startswith(prefix.name + ".")
            )
        ]
        files = {str(p.relative_to(prefix.parent)): digest_file(p) for p in paths}
        if expected.name not in files or (
            name == "align-post" and prefix.with_suffix(".aa.fa").name not in files
        ):
            raise ValueError(f"Incomplete {name} outputs for {self.group}")
        self.stages[name] = dict(
            folder=str(prefix.parent.relative_to(self.root)),
            files=files,
            receipt=receipt,
        )
        self._write()
