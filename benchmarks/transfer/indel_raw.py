"""Fit an additional untrimmed control on the primary indel panel."""

import argparse
from pathlib import Path

from .indel_score import _cases
from .ml_trial import _handoff
from .simulate import _tsv


def _build(root):
    variants = {}
    copies = {}
    rows = []
    for g, _, raw, arms, tips in _cases(root):
        if set(tips) != set(raw):
            raise ValueError("Different raw tips")
        # Do not rerun the same input, even when a post filter retained every column.
        shared = next((k for k, v in arms.items() if raw == v), None)
        if shared is None:
            variants[g, "raw"] = {n: raw[n] for n in tips}
            copies.update({n: {"assembly": n.split("__")[0]} for n in tips})
        rows.append(dict(group=g, reuse=shared or ""))
    out = root / "raw"
    _handoff(variants, copies, out / "inputs", out / "design.tsv")
    _tsv(out / "reuse.tsv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    args = p.parse_args()
    _build(args.root)
