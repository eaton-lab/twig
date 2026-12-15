"""Prepare blinded AleRax topology trials and score sampled recipient clades."""

import argparse
import json
from pathlib import Path

import toytree

from .score import _read
from .simulate import _digest, _tsv


def _prepare(project, fresh, out, stress=None):
    inputs = out / "inputs"
    inputs.mkdir(parents=True)
    species = toytree.tree(project / "data/truth/species.nwk")
    if (project / "data/truth/species.nwk").read_bytes() != (
        fresh / "data/truth/species.nwk"
    ).read_bytes():
        raise ValueError("Species trees differ")
    for node in species[species.ntips :]:
        names = sorted(node.get_leaf_names())
        node.name = (
            names[0][0] + "".join(n[1] for n in names)
            if len(names) == 2
            else f"Anc{node.idx}"
        )
    species.write(inputs / "species.nwk", internal_labels="name")
    panels = {"fit": [], "test": []}
    key = []
    omitted = []

    def add(panel, method, fid, newick, group=""):
        name = f"G{len(key):05}"
        tree = toytree.tree(newick)
        # A ghost donor leaves a unary edge. Its timing and the true root
        # cannot be leaked to an undated, uniformly rooted inference.
        tree = tree.mod.remove_unary_nodes()
        if tree.is_rooted():
            tree = tree.unroot()
        if not tree.is_bifurcating(include_root=False):
            if not group:
                raise ValueError(f"Nonbinary genealogy {fid}")
            omitted.append(
                dict(method=method, family=fid, group=group, reason="polytomy")
            )
            return
        ids = {}
        for node in tree:
            node._dist = 1.0
            if node.is_leaf():
                alias = f"L{node.idx:04}"
                ids[alias] = node.name
                node.name = alias
            else:
                node.name = ""
        if len(set(ids.values())) != tree.ntips:
            raise ValueError("Duplicate tree label")
        (inputs / (name + ".nwk")).write_text(tree.write(internal_labels=None) + "\n")
        (inputs / (name + ".link")).write_text(
            "".join(f"{a} {b.split('__')[0]}\n" for a, b in ids.items())
        )
        panels[panel].extend(
            [f"- {name}", f"gene_tree = {name}.nwk", f"mapping = {name}.link"]
        )
        key.append(
            dict(group=name, method=method, family=fid, og=group, ids=json.dumps(ids))
        )

    if stress:
        if (stress / "truth/species.nwk").read_text().strip() != (
            project / "data/truth/species.nwk"
        ).read_text().strip():
            raise ValueError("Stress species tree differs")
        for row in _read(stress / "truth/histories.tsv"):
            for keyname in ("tree1", "observed"):
                add("test", keyname, row["family"], row[keyname], row["family"])
    else:
        for p, subset in [(project, "original"), (fresh, "fresh")]:
            for row in _read(p / "data/truth/families.tsv"):
                if row["fold"] == "train" and subset == "fresh":
                    continue
                add(
                    "fit" if row["fold"] == "train" else "test",
                    subset,
                    row["family"],
                    row["gene_tree"],
                )
        parents = {r["group"]: r for r in _read(project / "scores/panel.tsv")}
        for row in _read(project / "scores/bionj.tsv"):
            method, group = row["name"].split("-", 1)
            if method in ("standard", "guided"):
                add("test", method, parents[group]["families"], row["tree"], group)
    for panel, rows in panels.items():
        (inputs / (panel + ".txt")).write_text("[FAMILIES]\n" + "\n".join(rows) + "\n")
    _tsv(out / "key.tsv", key)
    if omitted:
        _tsv(out / "omitted.tsv", omitted)
    files = sorted(inputs.iterdir())
    (inputs / "sha256").write_text("".join(f"{_digest(p)}  {p.name}\n" for p in files))
    print(len(key), "trees")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "fresh", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--stress", type=Path)
    a = p.parse_args()
    _prepare(a.project, a.fresh, a.out, a.stress)
