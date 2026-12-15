"""Attribute residual misalignment to the stage where pairs were retained."""

import argparse
import json
from collections import Counter
from math import comb
from pathlib import Path

from .indel_results import _ancestry
from .indel_score import _cases
from .placement import _column_map
from .score import _pairs
from .simulate import _tsv


def _diagnose(root):
    rows = []
    for g, truth, raw, arms, _ in _cases(root):
        report = json.loads(
            (root / "families" / g / "filtered.adaptive.json").read_bytes()
        )["local_homology"]
        bands = {
            i: b["status"]
            for b in report["blocks"]
            for i in range(b["start"], b["end"] + 1)
        }
        lookup = _ancestry(raw, truth["sites"])
        msa = arms["adaptive"]
        columns = _column_map(raw, msa)
        counts = Counter()
        # A column can contain true pairs and unrelated pairs together.
        # Whole-column masking necessarily removes both types.
        for i, j in columns.items():
            pos = 3 * (j - 1)
            ids = [
                lookup[n, i]
                for n, s in msa.items()
                if set(s[pos : pos + 3]) <= set("ACGT")
            ]
            real = [k for k in ids if k >= 0]
            foreign = comb(len(ids), 2) - comb(len(real), 2)
            good = _pairs(Counter(real))
            category = bands.get(j, "outside")
            counts[category, "true"] += good
            counts[category, "foreign"] += foreign
            counts[category, "mixed"] += foreign if good else 0
            counts[category, "misplaced"] += comb(len(real), 2) - good
        for status in ("weak", "protected", "unassessed", "supported", "outside"):
            rows.append(
                dict(
                    group=g,
                    status=status,
                    **{
                        k: counts[status, k]
                        for k in ("true", "foreign", "mixed", "misplaced")
                    },
                )
            )
    _tsv(root / "block-attribution.tsv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    _diagnose(args.root)
