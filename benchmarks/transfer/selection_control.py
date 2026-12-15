"""Hold adaptive codon retention fixed while replacing placement with known truth."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from .indel_results import _ancestry
from .placement import _column_map, _fasta
from .score import _read
from .selection_calls import _validate, _wilson
from .selection_hyphy import _fit
from .selection_panel import _write
from .simulate import _digest, _tsv


def _replace(raw, primary, truth):
    """Reassemble retained triplets in ancestral order, preserving every residue."""
    coords = _column_map(raw, primary)
    size = len(next(iter(primary.values()))) // 3
    if set(coords.values()) != set(range(1, size + 1)):
        raise ValueError("Ambiguous retained column")
    lookup = _ancestry(raw, truth["sites"])
    rows = {}
    kept = set()
    for n, row in primary.items():
        rows[n] = {}
        for i, j in coords.items():
            codon = row[3 * j - 3 : 3 * j]
            if codon != "---":
                site = lookup[n, i]
                kept.add(site)
                rows[n][site] = codon
    # Leave gaps for deleted residues, including any codons that were
    # withheld by the adaptive filter. Drop only globally empty columns.
    order = [s for s in truth["oracle_order"] if s in kept]
    out = {n: "".join(s.get(i, "---") for i in order) for n, s in rows.items()}
    for n, row in out.items():
        if row.replace("-", "") != primary[n].replace("-", ""):
            raise ValueError(f"Changed residues in {n}")
    return out


def _inputs(root):
    out = root / "control"
    (out / "inputs").mkdir(parents=True)
    tasks = []
    for r in _read(root / "sources.tsv"):
        folder = root / r["group"]
        truth = json.loads((folder / "truth.json").read_bytes())
        rows = _replace(
            _fasta(folder / "aligned.nt.fa"), _fasta(folder / "filtered.nt.fa"), truth
        )
        path = out / "inputs" / (folder.name + ".fa")
        _write(path, rows)
        tasks.append(f"{folder.name}\tbusted\t{_digest(path)}\n")
    (out / "tasks.tsv").write_text("".join(tasks))


def _control(root, workers):
    p = root / "control"
    tree = root / "tree.nwk"
    tasks = [s.split() for s in (p / "tasks.tsv").read_text().splitlines()]
    primary = {
        r["group"]: r
        for r in _read(root / "alignment-families.tsv")
        if r["arm"] == "adaptive"
    }
    if len(tasks) != 64 or {g for g, _, _ in tasks} != set(primary):
        raise ValueError("Incomplete matched panel")
    if workers:
        jobs = [
            (root / g, "control", p / "inputs" / (g + ".fa"), tree, m)
            for g, m, _ in tasks
        ]
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(_fit, jobs))
    topology = (
        tree.read_text()
        .strip()
        .rstrip(";")
        .replace("{Test}", "")
        .replace("{Reference}", "")
    )
    results = []
    for group, method, sha in tasks:
        src = p / "inputs" / (group + ".fa")
        if sha != _digest(src):
            raise ValueError(group)
        folder = root / group / "fits" / "control" / method
        if (folder / "fit.json").exists():
            stamp = json.loads((folder / "fit.json").read_bytes())
            if stamp["spec"]["alignment"] != sha or stamp["spec"]["tree"] != _digest(
                tree
            ):
                raise ValueError("Stale control")
            checksum = stamp["sha"]
        else:
            batch = root / "brain" / "control"
            if _digest(p / "tasks.tsv") != _digest(batch / "tasks.tsv") or _digest(
                tree
            ) != _digest(root / "brain/tree.nwk"):
                raise ValueError("Mismatched remote control inputs")
            folder = batch / "results" / group / method
            checksum = (folder / "done").read_text().split()[0]
        fit = folder / "result.json"
        if _digest(fit) != checksum:
            raise ValueError(fit)
        size = len(next(iter(_fasta(src).values()))) // 3
        result = _validate(json.loads(fit.read_bytes()), method, size, topology)
        results.append(
            dict(
                group=group,
                regime=primary[group]["regime"],
                codons=size,
                sha256=checksum,
                **result,
            )
        )
    _tsv(root / "matched-control.tsv", results)
    summary = []
    for regime in ("null", "relaxed", "nonpositive", "positive"):
        subset = [
            r
            for r in results
            if r["regime"] == regime
            or (regime == "nonpositive" and r["regime"] != "positive")
        ]
        n = len(subset)
        calls = sum(r["call"] for r in subset)
        low, high = _wilson(calls, n)
        summary.append(
            dict(regime=regime, n=n, calls=calls, rate=calls / n, low=low, high=high)
        )
    _tsv(root / "matched-summary.tsv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--inputs", action="store_true")
    parser.add_argument("--workers", type=int, default=0)
    args = parser.parse_args()
    if args.inputs:
        _inputs(args.root.resolve())
    else:
        _control(args.root.resolve(), args.workers)
