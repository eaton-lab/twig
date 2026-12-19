"""Nested assembly sampling benchmark. Keep focal sequences fixed across four panels."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

from twig.cli.subcommands import get_parser_align_cds, get_parser_align_post
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import run_align_post
from twig.seqlab.adaptive_post import _adaptive_post
from twig.seqlab.homology_preview import _preview
from twig.seqlab.informativeness import _information

from .indel_results import _ancestry
from .placement import _column_map, _fasta
from .selection_comparison import _project
from .selection_panel import _draw, _write
from .simulate import _digest, _tsv

SIZES = (8, 16, 32, 64)
ARMS = ("oracle", "phylogeny", "realigned", "selection")
SEED = 59162417
DUP = {"A00": "R00", "A08": "R08"}


def _case(i):
    # Equal null and alternative blocks. Cycle the strengths, locations
    # and lengths independently within each hypothesis.
    rep = i // 4
    regime = ("null", "relaxed", "null", "positive")[i % 4]
    j = rep if regime != "null" else rep + 100 * (i % 4 == 2)
    length = (150, 350, 700)[j % 3]
    where = ("clade", "terminal", "multiple")[(j // 3) % 3]
    level = (j // 9 + j % 3 + j // 3) % 3
    k = (0.25, 0.5, 0.75)[level] if regime == "relaxed" else 1.0
    high = (2.0, 3.0, 5.0)[level] if regime == "positive" else 1.0
    return dict(
        group=f"N{i:04}",
        regime=regime,
        length=length,
        foreground=where,
        k=k,
        omega=high,
        rep=j,
    )


def _layout(where):
    def clade(prefix, indices):
        if len(indices) == 1:
            return f"{prefix}{indices[0]:02}"
        # F00 stays a terminal branch at every sampling depth, including
        # when it is the only branch under the simulated test regime.
        split = 1 if prefix == "F" and len(indices) == 16 else len(indices) // 2
        label = f"{prefix}N{indices[0]}X{indices[-1]}"
        return (label, (clade(prefix, indices[:split]), clade(prefix, indices[split:])))

    f, g, b, r = [clade(k, list(range(16))) for k in "FGBR"]
    tree = (("Left", (f, g)), b, ("Dup", (r, clade("A", [0, 8]))))
    design = dict(tree=tree, scale={}, test=set(), collision={g[0], b[0]}, insert=set())

    def visit(node, depth):
        name = node if isinstance(node, str) else node[0]
        design["scale"][name] = 0.55 if depth > 1 else 0.85
        if (
            name == "F00"
            if where == "terminal"
            else name.startswith("F") or (where == "multiple" and name.startswith("B"))
        ):
            design["test"].add(name)
        if isinstance(node, tuple):
            if depth <= 2 and name not in ("Left", "Dup"):
                design["insert"].add(name)
            for child in node[1]:
                visit(child, depth + 1)

    for node in tree:
        visit(node, 0)
    return design


def _tips(size):
    return {f"{k}{j:02}" for j in range(0, 16, 64 // size) for k in "FGBR"} | set(DUP)


def _prune(design, names):
    """Suppress unary nodes only when the projected regime is homogeneous."""
    labels = {}

    def visit(node):
        if isinstance(node, str):
            if node not in names:
                return None
            name = node
            children = []
        else:
            name, sub = node
            children = [v for c in sub if (v := visit(c))]
            if not children:
                return None
        label = "Test" if name in design["test"] else "Reference"
        if len(children) == 1:
            if not children[0].endswith("{" + label + "}"):
                raise ValueError("Mixed branch")
            return children[0]
        labels[name] = label
        return (
            ("(" + ",".join(children) + ")" if children else "")
            + name
            + "{"
            + label
            + "}"
        )

    tree = "(" + ",".join(visit(n) for n in design["tree"]) + ");"
    if len(labels) != 2 * len(names) - 3:
        raise ValueError("Unresolved tree")
    return tree, labels


def _metrics(rows, lookup, truth, names):
    """Count true pairs in linear time and retain a fixed focal denominator."""
    possible = Counter(s for n in names for s in truth["sites"][n])
    expected = sum(math.comb(c, 2) for c in possible.values())
    tp = placed = 0
    for j in range(1, len(next(iter(rows.values()))) // 3 + 1):
        counts = Counter(lookup[n, j] for n in names if (n, j) in lookup)
        placed += math.comb(sum(counts.values()), 2)
        tp += sum(math.comb(c, 2) for c in counts.values())
    return dict(
        f1=2 * tp / (expected + placed),
        precision=tp / placed if placed else 0,
        recall=tp / expected,
        correct=tp,
        incorrect=placed - tp,
        possible=expected,
    )


def _align(folder, source):
    raw = folder / "aligned.nt.fa"
    run_align_cds(
        get_parser_align_cds().parse_args(
            ["-i", str(source), "-o", str(raw), "--engine", "mafft-protein"]
        )
    )
    prefix = folder / "filtered"
    parser = get_parser_align_post
    opts = ["-i", raw, "-o", prefix]
    policy = dict(min_samples=6, assembly_map=DUP)
    receipt = _adaptive_post(run_align_post, parser, opts, prefix, raw, policy)
    if receipt["status"] != "completed":
        raise ValueError(receipt)
    report = json.loads((folder / "filtered.adaptive.json").read_bytes())
    for ext in ("nt", "aa"):
        (folder / f"phylogeny.{ext}.fa").symlink_to(f"filtered.{ext}.fa")
    for arm, mode in (("realigned", "local-realign"), ("selection", "selection-mask")):
        target = folder / arm
        audit, trial = _preview(
            folder / "filtered.candidates",
            report["candidates"],
            report["selected"],
            dict(policy, homology_preview=mode),
            parser().parse_args(list(map(str, opts))),
            target,
        )
        if audit["status"] not in ("advisory", "unchanged"):
            raise ValueError(audit.get("reason"))
        (folder / (arm + ".json")).write_text(json.dumps(audit))
        for ext in ("nt", "aa"):
            (folder / f"{arm}.{ext}.fa").symlink_to(
                (arm + "/" if trial else "") + f"filtered.{ext}.fa"
            )


def _panel(folder, case, size, design, observed, oracle, truth):
    folder.mkdir(parents=True)
    names = _tips(size)
    tree, labels = _prune(design, names)
    (folder / "tree.nwk").write_text(tree + "\n")
    _write(folder / "cds.fa", {n: observed[n] for n in names})
    # Only remove columns with zero surviving observations in this subset.
    keep = [
        i
        for i in range(len(truth["oracle_order"]))
        if any(oracle[n][i * 3] != "-" for n in names)
    ]
    _write(
        folder / "oracle.nt.fa",
        {n: "".join(oracle[n][i * 3 : i * 3 + 3] for i in keep) for n in names},
    )
    _align(folder, folder / "cds.fa")
    raw = _fasta(folder / "aligned.nt.fa")
    if {n: s.replace("-", "") for n, s in raw.items()} != _fasta(folder / "cds.fa"):
        raise ValueError("CDS round trip")
    primary = _fasta(folder / "phylogeny.nt.fa")
    if set(primary) != names:
        raise ValueError("Changed membership")
    ancestry = _ancestry(raw, truth["sites"])
    original = {j: i for i, j in _column_map(raw, primary).items()}
    records = []
    seen = {}
    for arm in ARMS:
        path = folder / f"{arm}.nt.fa"
        rows = _fasta(path)
        if set(rows) != names:
            raise ValueError("Changed tips")
        if arm == "oracle":
            lookup = _ancestry(rows, truth["sites"])
        elif rows == primary:
            lookup = {
                (n, j): ancestry[n, i]
                for j, i in original.items()
                for n in names
                if (n, i) in ancestry
            }
            if len(lookup) != sum(len(s.replace("-", "")) // 3 for s in rows.values()):
                raise ValueError("Ambiguous primary")
        else:
            audit = json.loads((folder / (arm + ".json")).read_bytes())
            lookup = _project(
                rows, primary, audit["primary_by_copy"], original, ancestry
            )
        whole = _metrics(rows, lookup, truth, names)
        fixed = _metrics(rows, lookup, truth, _tips(8))
        if arm == "oracle" and (whole["f1"] != 1 or fixed["f1"] != 1):
            raise ValueError("Site labels")
        fit = seen.setdefault(tuple(sorted(rows.items())), arm)
        records.append(
            dict(
                **case,
                samples=size,
                arm=arm,
                fit=fit,
                sha=_digest(path),
                tree_sha=_digest(folder / "tree.nwk"),
                **whole,
                **{"focal_" + k: v for k, v in fixed.items()},
                **_information(rows, names & design["test"]),
            )
        )
    _tsv(folder / "accuracy.tsv", records)
    (folder / "labels.json").write_text(json.dumps(labels))
    return records


def _generate(root, i):
    case = _case(i)
    design = _layout(case["foreground"])
    design["length"] = case["length"]
    k = case["k"]
    profiles = {case["regime"]: (k, 0.08**k, case["omega"])}
    observed, oracle, truth = _draw(
        SEED, case["group"], case["regime"], case["rep"], profiles, design=design
    )
    folder = root / case["group"]
    folder.mkdir(parents=True)
    (folder / "truth.json").write_text(json.dumps(truth))
    records = []
    for size in SIZES:
        records.extend(
            _panel(folder / str(size), case, size, design, observed, oracle, truth)
        )
    _tsv(folder / "accuracy.tsv", records)
    print("verified", case["group"], len(records), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("index", type=int)
    args = p.parse_args()
    _generate(args.root, args.index)
