"""Compare archived peer traces with a separate build on the same synthetic inputs."""

import argparse
import json
import subprocess
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from .diamond_replay import _setup
from .local_post import _panel
from .simulate import _digest, _tsv


def _audit(root, other):
    results = []
    for group, _, folder, _ in _panel(root):
        with TemporaryDirectory() as tmp:
            project = folder.parents[1]
            cmd, names = _setup(root, Path(tmp) / group, group, project=project)
            cmd[0] = str(other)
            path = Path(tmp) / "hits.tsv"
            cmd[cmd.index("--out") + 1] = str(path)
            subprocess.run(cmd, check=True)
            hits = defaultdict(list)
            for line in path.read_text().splitlines():
                key, tail = line.split("\t", 1)
                hits[names[key]].append(tail)
            # Expand repeated protein queries the same way as the Twig cache.
            files = list(
                (project / "twig-pre" / group).glob("*.provenance/*/manifest.json")
            )
            (manifest,) = files
            (artifact,) = [
                a
                for a in json.loads(manifest.read_bytes())["artifacts"]
                if a["role"] == "family_hsps"
            ]
            source = manifest.parent / artifact["path"]
            if _digest(source) != artifact["sha256"]:
                raise ValueError("Changed evidence")
            original = defaultdict(list)
            for line in source.read_text().splitlines():
                key, tail = line.split("\t", 1)
                original[key].append(tail)
            differences = [
                q for q in names.values() if sorted(hits[q]) != sorted(original[q])
            ]
            missing = [q for q in differences if hits[q] and not original[q]]
            results.append(
                dict(
                    group=group,
                    binary_sha256=_digest(other),
                    queries=len(names),
                    different=len(differences),
                    missing=len(missing),
                    missing_ids=",".join(missing),
                    different_ids=",".join(differences),
                )
            )
            _tsv(root / "peer-audit.tsv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("other", type=Path)
    args = parser.parse_args()
    _audit(args.root, args.other)
