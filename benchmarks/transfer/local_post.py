"""Compare three post-filter policies with matched alignments, trees and site truth."""

import argparse
import json
from pathlib import Path

from .ml_trial import _handoff
from .placement import _fasta
from .score import _index, _read
from .simulate import _digest


def _panel(root, partial=False):
    project = root / "adaptive"
    for row in _read(root / "scores/panel.tsv"):
        group = row["group"]
        receipt = project / "twig-post" / group / "family.json"
        if not receipt.exists() or json.loads(receipt.read_bytes())["family"][1:3] != [
            "completed",
            "eligible",
        ]:
            if partial:
                continue
            raise ValueError(f"{group} unavailable")
        path = project / json.loads(receipt.read_bytes())["family"][5]
        d = path.parent
        report = json.loads((d / "filtered.adaptive.json").read_bytes())
        if report["candidates"]["configured"]["coverage"] != "eligible":
            raise ValueError(f"{group} failed baseline coverage")
        for name, c in report["candidates"].items():
            for kind in ["nt", "aa"]:
                if (
                    c["status"] == "completed"
                    and _digest(
                        d / "filtered.candidates" / name / f"filtered.{kind}.fa"
                    )
                    != c[f"{kind}_sha256"]
                ):
                    raise ValueError("Candidate checksum mismatch")
        if _digest(path) != report["candidates"][report["selected"]]["nt_sha256"]:
            raise ValueError("Selected checksum mismatch")
        yield group, row["families"], d, report


def _batches(root):
    paths = {}
    for t in sorted(root.glob("batch-*.tsv")):
        for r in _read(t):
            key = r["group"], r["arm"]
            if key in paths:
                raise ValueError("Duplicate tree")
            paths[key] = root / (t.stem + "-trees") / "families" / r["orthogroup"]
    # Interrupted batches may be retried into a new directory. Only use a
    # replacement for the identical alignment if the first tree was absent.
    for t in sorted(root.glob("retry-*.tsv")):
        for r in _read(t):
            key = r["group"], r["arm"]
            if (paths[key] / "inference.json").exists():
                raise ValueError("Duplicate completed tree")
            paths[key] = root / (t.stem + "-trees") / "families" / r["orthogroup"]
    return paths


def _batch(root, name, partial):
    _, copies, _ = _index(root)
    prior = _batches(root)
    variants = {}
    for g, _, folder, r in _panel(root, partial):
        for arm in dict.fromkeys(
            [
                "configured",
                r.get("local_homology", {}).get("initial", r["selected"]),
                r["selected"],
            ]
        ):
            key = g, arm
            if name.startswith("retry-"):
                include = key in prior and not (prior[key] / "inference.json").exists()
            else:
                include = key not in prior
            if include:
                variants[g, arm] = _fasta(
                    folder / "filtered.candidates" / arm / "filtered.nt.fa"
                )
    print(len(variants), "new trees")
    if variants:
        _handoff(variants, copies, root / name, root / (name + ".tsv"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("name")
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    _batch(args.root, args.name, args.partial)
