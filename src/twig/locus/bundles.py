"""Read completed, checksum-verified evidence without trusting latest filenames."""

import json
from pathlib import Path

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _completed_bundle(path, workflow):
    """Resolve a completed run and verify the evidence needed by downstream work."""
    root = Path(path).resolve()
    if not (root / "manifest.json").exists() and (root / "latest.json").exists():
        pointer = json.loads((root / "latest.json").read_text())
        root = root / pointer["path"]
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("status") != "completed" or manifest.get("workflow") != workflow:
        raise TwigError(f"Require a completed {workflow} evidence bundle")
    for name in ("loci.jsonl", "inputs.lock.json"):
        matching = [a for a in manifest["artifacts"] if a["role"] == "output_" + name]
        if len(matching) != 1 or digest_file(root / name) != matching[0]["sha256"]:
            raise TwigError(f"Missing or modified validation evidence: {name}")
    return root, manifest
