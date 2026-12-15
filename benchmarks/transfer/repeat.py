"""Measure independent search repeatability without reusing any hit blocks."""

import argparse
import gzip
import json
from collections import Counter
from pathlib import Path

from .score import _read
from .simulate import _digest, _tsv


def _compare(root):
    first, second = (root / d for d in ("search", "repeated-search"))
    receipts = [json.loads((p / "search.json").read_text()) for p in (first, second)]
    for key in (
        "samples",
        "diamond",
        "inventory_sha256",
        "sensitivity",
        "evalue",
        "max_targets",
        "min_score",
    ):
        if receipts[0][key] != receipts[1][key]:
            raise ValueError(f"Changed search setting {key}")

    def files(path, info):
        matches = {}
        for r in info["hits"]:
            hit = path / r["path"]
            if _digest(hit) != r["sha256"]:
                raise ValueError(f"Search file changed {hit}")
            matches[r["query"], r["target"]] = hit
        if len(matches) != len(info["samples"]) ** 2:
            raise ValueError("Incomplete grid")
        return matches

    a, b = files(first, receipts[0]), files(second, receipts[1])
    rows = []
    for i, j in sorted(a):
        # Count distinct scored rows plus multiplicity, ignoring file order and
        # gzip headers. Score changes appear once in each direction.
        with gzip.open(a[i, j], "rt") as f, gzip.open(b[i, j], "rt") as g:
            x, y = Counter(f), Counter(g)
        only_x, only_y = x - y, y - x

        def same(c):
            return sum(
                n for k, n in c.items() if i == j and k.split()[0] == k.split()[1]
            )

        rows.append(
            dict(
                query=i,
                target=j,
                first=sum(x.values()),
                second=sum(y.values()),
                first_only=sum(only_x.values()),
                second_only=sum(only_y.values()),
                first_only_self=same(only_x),
                second_only_self=same(only_y),
            )
        )
    _tsv(root / "scores/repeat.tsv", rows)
    print(
        f"{sum(r['first_only']==r['second_only']==0 for r in rows)} of {len(rows)} identical blocks"
    )
    print({k: sum(r[k] for r in rows) for k in list(rows[0])[2:]})
    if (root / "repeated-families/memberships.tsv").exists():

        def groups(subdir):
            partition = {}
            for row in _read(root / subdir / "memberships.tsv"):
                name = row["protein_id"]
                cluster = row["orthogroup"] or name
                partition.setdefault(cluster, set()).add(name)
            return {name: members for members in partition.values() for name in members}

        orig, repeat = groups("families"), groups("repeated-families")
        if set(orig) != set(repeat):
            raise ValueError("Changed inventory")
        print(
            sum(orig[n] != repeat[n] for n in orig),
            "proteins with changed membership sets",
        )


def _main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    _compare(p.parse_args().project)


if __name__ == "__main__":
    _main()
