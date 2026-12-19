"""Compare post-filter variants against the known induced challenge tree."""

import argparse
from pathlib import Path

import toytree

from .adaptive import _tree
from .history import SAMPLES, _species
from .ml_trial import _handoff
from .placement import _fasta
from .score import _read
from .simulate import _tsv
from .trees import _splits


def _compare(root, score):
    aliases = {n + "__copy": n for n in SAMPLES}
    truth = toytree.tree(_species()._newick({(n, "A"): n for n in SAMPLES}))
    variants = {}
    choices = {}
    for row in _read(root / "stress.tsv"):
        g = row["regime"] + "-" + row["rep"]
        arm = row["arm"]
        pick = choices.setdefault(g, {"default": "configured"})
        if row["selected"] == "1":
            pick["adaptive"] = arm
        if row["guarded"] == "1":
            pick["checked"] = arm
        if arm in pick.values():
            variants[g, arm] = root / g / "filtered.candidates" / arm / "filtered.nt.fa"
    if not score:
        _handoff(
            {k: _fasta(v) for k, v in variants.items()},
            {k: {"assembly": v} for k, v in aliases.items()},
            root / "inputs",
            root / "design.tsv",
        )
        return
    paths = {
        (r["group"], r["arm"]): root / "trees" / "families" / r["orthogroup"]
        for r in _read(root / "design.tsv")
    }
    results = []
    for g, pick in choices.items():
        # All three comparisons must use the same set of surviving samples.
        keep = set.intersection(*(set(_fasta(variants[g, k])) for k in pick.values()))
        expected = _splits(truth, {aliases[n] for n in keep})
        if len(expected) != len(keep) - 3 or len(pick) != 3:
            raise ValueError("Incomplete stress trial")
        for label, k in pick.items():
            splits = _tree(paths[g, k], variants[g, k], keep, aliases)
            results.append(
                dict(
                    group=g,
                    arm=label,
                    choice=k,
                    tips=len(keep),
                    correct=len(expected & splits),
                    possible=len(expected),
                    exact=int(splits == expected),
                )
            )
    _tsv(root / "tree-scores.tsv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    _compare(args.root, args.score)
