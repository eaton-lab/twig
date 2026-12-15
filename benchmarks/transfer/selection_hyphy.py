"""Fit paired HyPhy tests once per distinct labelled alignment in each family."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from .score import _read
from .placement import _fasta
from .simulate import _digest


def _jobs(root, stage):
    tree = root / "tree.nwk"
    for r in _read(root / "sources.tsv"):
        folder = root / r["group"]
        if stage == "oracle":
            arms = {"oracle": dict(path="oracle.fa", sha=r["oracle"])}
        else:
            arms = json.loads((folder / "arms.json").read_bytes())
        seen = {}
        for arm, info in arms.items():
            path = folder / info["path"]
            if _digest(path) != info["sha"]:
                raise ValueError(f"Changed source {path}")
            key = tuple(sorted(_fasta(path).items()))
            if key in seen:
                continue
            seen[key] = arm
            if stage != "oracle" and arm == "oracle":
                continue
            for method in ("relax", "busted"):
                # RELAX tests a different null from episodic diversifying selection.
                if method == "relax" and r["regime"] == "positive":
                    continue
                yield folder, arm, path, tree, method


def _fit(job):
    folder, arm, path, tree, method = job
    out = folder / "fits" / arm / method
    out.mkdir(parents=True, exist_ok=True)
    options = (
        ["--test", "Test", "--reference", "Reference", "--models", "Minimal"]
        if method == "relax"
        else ["--branches", "Test", "--srv", "No"]
    )
    cmd = [
        shutil.which("hyphy"),
        "CPU=1",
        method,
        "--alignment",
        str(path),
        "--tree",
        str(tree),
        *options,
        "--rates",
        "2",
        "--grid-size",
        "25",
        "--output",
        "result.json",
    ]
    spec = dict(command=cmd, alignment=_digest(path), tree=_digest(tree))
    receipt = out / "fit.json"
    if receipt.exists():
        old = json.loads(receipt.read_bytes())
        if old["spec"] != spec or old["sha"] != _digest(out / "result.json"):
            raise ValueError("Stale result")
        return out
    start = time.monotonic()
    with (out / "run.log").open("w") as stream:
        subprocess.run(
            cmd,
            cwd=out,
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=True,
            timeout=600,
            env=dict(os.environ, OMP_NUM_THREADS="1"),
        )
    result = json.loads((out / "result.json").read_bytes())
    tested = {
        k.lower() for k, v in result["tested"]["0"].items() if v.lower() == "test"
    }
    if tested != {"f1", "f2", "f3", "f4", "f12", "f34", "fore"}:
        raise ValueError(f"Changed foreground {tested} in {out}")
    if (
        result["input"]["number of sequences"] != 10
        or not 0 <= result["test results"]["p-value"] <= 1
    ):
        raise ValueError(f"Invalid result in {out}")
    receipt.write_text(
        json.dumps(
            dict(
                spec=spec,
                seconds=time.monotonic() - start,
                sha=_digest(out / "result.json"),
            )
        )
    )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("stage", choices=["oracle", "estimates"])
    p.add_argument("--workers", type=int, default=7)
    args = p.parse_args()
    jobs = list(_jobs(args.root.resolve(), args.stage))
    with ThreadPoolExecutor(args.workers) as pool:
        futures = [pool.submit(_fit, j) for j in jobs]
        for i, f in enumerate(as_completed(futures)):
            print(i + 1, len(jobs), f.result(), flush=True)
