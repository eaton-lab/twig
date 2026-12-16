"""Known-history, topology-only benchmark for AleRax UndatedDTL."""

import argparse
import json
import random
from pathlib import Path

import toytree

SIZES = (100, 250, 500, 1000, 2500, 5000)
BASE = (0.025, 0.065, 0.015)
SHIFT = (0.075, 0.16, 0.015)
SPECIES = "((((R1,R2)R12,(R3,R4)R34)Anc18,((S1,S2)S12,(S3,S4)S34)Anc21)Anc22,(((D1,D2)D12,(D3,D4)D34)Anc25,((O1,O2)O12,(O3,O4)O34)Anc28)Anc29)Anc30;"
TREE = toytree.tree(SPECIES)
CHILDREN = {n.name: [c.name for c in n.children] for n in TREE}
SHIFTED = {n.name for n in TREE.get_nodes("Anc18")[0].traverse()}
DEST = {
    n.name: sorted(set(CHILDREN) - {a.name for a in n.get_ancestors()} - {n.name})
    for n in TREE
}


def _history(rng, heterogeneous, rare=False):
    """Grow an unobserved history, reducing unary nodes only after extinction."""
    events = []
    species = []

    def grow(s):
        d, loss, t = SHIFT if heterogeneous and s in SHIFTED else BASE
        if rare:
            t = 0.0015
        x = rng.random() * (1 + d + loss + t)
        if x < loss:
            events.append(["L", s, None, [], []])
            return None, []
        if x < loss + d + t:
            kind = "D" if x < loss + d else "T"
            a, b = s, s if kind == "D" else rng.choice(DEST[s])
        elif CHILDREN[s]:
            kind = "S"
            a, b = CHILDREN[s]
        else:
            species.append(s)
            return len(species) - 1, [len(species) - 1]
        left, first = grow(a)
        right, second = grow(b)
        if kind != "S":
            events.append([kind, s, b, first, second])
        if not first or not second:
            return (left, first) if first else (right, second)
        return (left, right), first + second

    tree, leaves = grow(TREE.treenode.name)
    if len(set(species)) < 3:
        return None
    # Aliases and planar order must not advertise the donor, recipient or root.
    rng.shuffle(leaves)
    ids = {i: f"X{k:04d}" for k, i in enumerate(leaves)}

    def render(node):
        if isinstance(node, int):
            return ids[node]
        left, right = node if rng.random() < 0.5 else node[::-1]
        return f"({render(left)},{render(right)})"

    rooted = render(tree) + ";"
    unrooted = (
        toytree.tree(rooted).unroot().write(dist_formatter=None, internal_labels=None)
    )
    return dict(
        rooted=rooted,
        tree=unrooted,
        links={ids[i]: species[i] for i in leaves},
        events=[
            [k, s, b, sorted(ids[i] for i in u), sorted(ids[i] for i in v)]
            for k, s, b, u, v in events
        ],
    )


def _batch(path, tag, n, seed, heterogeneous):
    rng = random.Random(seed)
    manifest = ["[FAMILIES]"]
    skipped = 0
    with (path / f"{tag}.jsonl").open("x") as truth:
        for i in range(1, n + 1):
            while (row := _history(rng, heterogeneous, tag.startswith("L"))) is None:
                skipped += 1
            name = f"{tag}G{i:05d}"
            truth.write(json.dumps(dict(family=name, **row)) + "\n")
            prefix = f"trees/{name}"
            (path / f"inputs/{prefix}.nwk").write_text(row["tree"] + "\n")
            (path / f"inputs/{prefix}.link").write_text(
                "".join(f"{k} {v}\n" for k, v in row["links"].items())
            )
            manifest.extend(
                [f"- {name}", f"gene_tree = {prefix}.nwk", f"mapping = {prefix}.link"]
            )
            if i in SIZES or i == n:
                (path / f"inputs/{tag}-{i}.txt").write_text("\n".join(manifest) + "\n")
    print(tag, seed, n, skipped, flush=True)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--replicates", type=int, default=3)
    parser.add_argument("--size", type=int, default=max(SIZES))
    parser.add_argument("--panel", type=int, default=400)
    parser.add_argument("--rare-only", action="store_true")
    args = parser.parse_args()
    p = args.output
    if args.rare_only:
        for rep in range(args.replicates + 1):
            _batch(p, f"L{rep}", args.size if rep else 800, 2026141300 + rep, True)
        return
    (p / "inputs/trees").mkdir(parents=True)
    (p / "inputs/species.nwk").write_text(TREE.write(internal_labels="name") + "\n")
    (p / "inputs/clades.txt").write_text("Anc18 DL\n")
    for j, mode in enumerate(["H", "U"]):
        for rep in range(args.replicates + 1):
            _batch(
                p,
                f"{mode}{rep}",
                args.size if rep else args.panel,
                2026121300 + 10000 * j + rep,
                mode == "H",
            )


if __name__ == "__main__":
    _main()
