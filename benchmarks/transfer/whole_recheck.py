"""Repeat only families with exact-tree losses to diagnose search-seed sensitivity."""

import argparse
from pathlib import Path

import toytree

from .adaptive import _tree
from .history import TAXA, _species
from .ml_trial import _handoff
from .placement import _fasta
from .score import _read
from .simulate import _tsv
from .trees import _splits


def _repeat(root, seeds):
    taxa = {n + "__copy": n for n in TAXA}
    truth = toytree.tree(_species()._newick({(n, "A"): n for n in TAXA}))
    rows = _read(root / "paired.tsv")
    winners = {r["group"] for r in rows if r["arm"] == "adaptive" and r["exact"] == "1"}
    lost = {
        r["group"] for r in rows if r["arm"] == "whole" and r["exact"] == "0"
    } & winners
    paths = {
        (r["group"], r["arm"]): root / "inputs" / (r["orthogroup"] + ".fa")
        for r in _read(root / "design.tsv")
        if r["group"] in lost
    }
    if not seeds:
        _handoff(
            {k: _fasta(p) for k, p in paths.items()},
            {n: {"taxon": v} for n, v in taxa.items()},
            root / "repeat",
            root / "repeat.tsv",
        )
        return
    results = []
    for seed in seeds:
        for r in _read(root / "repeat.tsv"):
            g, k = r["group"], r["arm"]
            folder = root / f"repeat-{seed}" / "families" / r["orthogroup"]
            keep = set.intersection(
                *(set(_fasta(p)) for (group, _), p in paths.items() if group == g)
            )
            expected = _splits(truth, {taxa[n] for n in keep})
            observed = _tree(folder, paths[g, k], keep, taxa)
            results.append(
                dict(
                    seed=seed,
                    group=g,
                    variant=k,
                    correct=len(expected & observed),
                    possible=len(expected),
                    exact=int(expected == observed),
                )
            )
    _tsv(root / "seed-sensitivity.tsv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--seeds", type=int, nargs="+")
    args = parser.parse_args()
    _repeat(args.root, args.seeds)
