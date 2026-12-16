"""Separate gene tree uncertainty from rate estimation on identical histories."""

import json
import random
import sys
from pathlib import Path

import toytree

from benchmarks.transfer.stress import _coalescent

from .simulate import TREE


def _controls(path):
    rng = random.Random(313007)
    manifest = ["[FAMILIES]"]
    # One wrong internal edge per tree keeps every alias, species and history.
    rows = []
    for text in (path / "H0.jsonl").read_text().splitlines():
        row = json.loads(text)
        t = toytree.tree(row["tree"])
        alt = t.mod.move_nni_n(seed=rng.randrange(2**31))
        if t.distance.get_treedist_rf(alt) != 2:
            raise ValueError("Expected exactly one changed bipartition")
        row.update(
            control="one-NNI",
            original=row["family"],
            tree=alt.write(dist_formatter=None, internal_labels=None),
        )
        rows.append(row)
    for scale in [0.14, 0.4]:
        for _ in range(150):
            taxa = TREE.get_tip_labels()
            rng.shuffle(taxa)
            aliases = {(s, "A"): f"X{i:04d}" for i, s in enumerate(taxa)}
            tree = toytree.tree(_coalescent(rng, scale)._newick(aliases)).unroot()
            rows.append(
                dict(
                    control=f"ILS-{scale}",
                    events=[],
                    links={k: s for (s, _), k in aliases.items()},
                    tree=tree.write(dist_formatter=None, internal_labels=None),
                )
            )
    with (path / "Z0.jsonl").open("x") as f:
        for i, row in enumerate(rows, 1):
            g = f"Z0G{i:05d}"
            row["family"] = g
            f.write(json.dumps(row) + "\n")
            prefix = f"trees/{g}"
            (path / f"inputs/{prefix}.nwk").write_text(row["tree"] + "\n")
            (path / f"inputs/{prefix}.link").write_text(
                "".join(f"{k} {v}\n" for k, v in row["links"].items())
            )
            manifest.extend(
                [f"- {g}", f"gene_tree = {prefix}.nwk", f"mapping = {prefix}.link"]
            )
    (path / f"inputs/Z0-{len(rows)}.txt").write_text("\n".join(manifest) + "\n")


if __name__ == "__main__":
    _controls(Path(sys.argv[1]))
