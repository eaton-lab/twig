"""ToyTree comparisons against known sampled gene histories and a site oracle."""

import argparse
import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import toytree

from .placement import _fasta
from .score import _index, _read
from .simulate import _digest, _tsv


def _splits(tree, keep):
    """Induce unrooted splits on the exact scored tip set, suppressing duplicates."""
    splits = set()
    for left, right in tree.enum.iter_bipartitions(type=frozenset):
        a, b = left & keep, right & keep
        if min(len(a), len(b)) >= 2:
            splits.add(frozenset((a, b)))
    return splits


def _contrast(splits):
    """Flag R tips on a restricted R+D edge. This deliberately naive rule
    reads only tip labels, without looking at the known donors or paralogy."""
    flagged = set()
    for split in splits:
        for side in split:
            classes = {n[0] for n in side}
            if classes != {"R", "D"}:
                continue
            r = {n for n in side if n.startswith("R")}
            other = next(part for part in split if part != side)
            if len(r) <= 2 and {"S", "O", "R"} <= {n[0] for n in other}:
                flagged.update(r)
    return flagged


def _matrix(msa):
    # For large expansions, count all pairwise overlaps and matches with
    # matrix products. Only A/C/G/T observations contribute to p distance.
    x = np.frombuffer("".join(msa.values()).encode(), dtype=np.uint8).reshape(
        len(msa), -1
    )
    usable = np.isin(x, list(b"ACGT")).astype(float)
    size = usable @ usable.T
    if np.any(size == 0):
        raise ValueError("No comparable sites for some tips")
    matches = 0
    for base in b"ACGT":
        mask = (x == base).astype(float)
        matches += mask @ mask.T
    return pd.DataFrame((size - matches) / size, index=list(msa), columns=list(msa))


def _distances(msa):
    # Use the same simple, pairwise deletion model for every arm, including
    # highly divergent sequences where a corrected distance can be undefined.
    matrix = _matrix(msa)
    return toytree.infer.matrix_to_bionj(matrix)


def _oracle(tips, source, sites):
    """Key columns by ancestral site. Column order is irrelevant to p distance."""
    labels = sorted({i for n in tips for i in sites[n] if i >= 0})
    msa = {}
    for n in tips:
        nt = source[n]
        site = {k: nt[i * 3 : i * 3 + 3] for i, k in enumerate(sites[n]) if k >= 0}
        msa[n] = "".join(site.get(k, "---") for k in labels)
    return msa


def _score_one(msa, truth, aliases, trees, name):
    tree = _distances(msa)
    if set(tree.get_tip_labels()) != set(msa):
        raise ValueError("Tree labels changed")
    trees.append(dict(name=name, tree=tree.write()))
    tips = {aliases[n] for n in msa}
    if len(tips) != len(msa) or not tips <= set(truth.get_tip_labels()):
        raise ValueError("Expected one representative per simulated locus")
    actual = _splits(tree, set(msa))
    actual = {
        frozenset(frozenset(aliases[n] for n in side) for side in split)
        for split in actual
    }
    expected = _splits(truth, tips)
    return _contrast(actual), dict(
        expected=len(expected),
        observed=len(actual),
        correct=len(actual & expected),
        recall=len(actual & expected) / len(expected) if expected else None,
    )


def _trees(root, partial):
    histories, copies, _ = _index(root)
    with gzip.open(root / "data/truth/sites.jsonl.gz", "rt") as stream:
        sites = dict(map(json.loads, stream))
    source = {}
    for row in _read(root / "data/inputs/samples.tsv"):
        source.update(
            {
                row["assembly"] + "__" + k: v
                for k, v in _fasta(root / "data/inputs" / row["cds"]).items()
            }
        )
    aliases = {n: c["assembly"] + "__" + c["gene"] + ".1" for n, c in copies.items()}
    expected = {
        k: toytree.tree(r["gene_tree"])
        for k, r in histories.items()
        if r["fold"] == "test"
    }
    trees = []
    report = []
    predictions = defaultdict(set)
    observed = defaultdict(set)
    levels = ("genealogy", "oracle", "standard", "guided", "guided_workflow")
    for fid, truth in expected.items():
        tips = sorted(truth.get_tip_labels())
        observed["genealogy", fid].update(tips)
        predictions["genealogy", fid].update(_contrast(_splits(truth, set(tips))))
        found, score = _score_one(
            _oracle(tips, source, sites), truth, aliases, trees, "oracle-" + fid
        )
        observed["oracle", fid].update(tips)
        predictions["oracle", fid].update(found)
        report.append(dict(arm="oracle", group="", family=fid, tips=len(tips), **score))
    for row in _read(root / "scores/panel.tsv"):
        g = row["group"]
        fid = row["families"]
        for arm in ("standard", "guided"):
            if arm == "guided" and row["guide"] != "1":
                continue
            record = root / arm / "twig-post" / g / "family.json"
            if not record.is_file() and partial:
                continue
            f = json.loads(record.read_text())["family"]
            if f[1] != "completed" and not partial:
                raise ValueError(f"{g} unfinished")
            if f[2] != "eligible":
                continue
            path = root / arm / f[5]
            if _digest(path) != f[6]:
                raise ValueError(f"{g}: stale alignment")
            msa = {n: s.replace("!", "N") for n, s in sorted(_fasta(path).items())}
            # Contrast topology with a perfect positional alignment restricted
            # to the same retained copies to separate filtering and placement.
            for method, alignment in [
                (arm, msa),
                (arm + "_oracle", _oracle(msa, source, sites)),
            ]:
                found, score = _score_one(
                    alignment, expected[fid], aliases, trees, method + "-" + g
                )
                observed[method, fid].update(aliases[n] for n in alignment)
                predictions[method, fid].update(found)
                # Count the full workflow once per history. A proposal might
                # affect only one fragment of a history split by MCL.
                if method == arm and (arm == "guided" or row["guide"] != "1"):
                    observed["guided_workflow", fid].update(
                        aliases[n] for n in alignment
                    )
                    predictions["guided_workflow", fid].update(found)
                report.append(
                    dict(arm=method, group=g, family=fid, tips=len(msa), **score)
                )
    outcomes = []
    for fid, tree in expected.items():
        h = histories[fid]
        xs = {n for n in tree.get_tip_labels() if copies[n]["locus"] == "X"}
        for method in levels:
            flagged = predictions[method, fid]
            seen = observed[method, fid]
            if method == "guided" and not seen:
                continue
            outcomes.append(
                dict(
                    family=fid,
                    scenario=h["scenario"],
                    regime=h["regime"],
                    method=method,
                    transfer=int(bool(xs)),
                    assessed=int(bool(seen)),
                    surviving=len(xs),
                    retained=len(xs & seen),
                    correct_tip=int(bool(xs & flagged)),
                    all_tips=int(bool(xs) and xs <= flagged),
                    other_tips=len(flagged - xs),
                    false_alarm=int(not xs and bool(flagged)),
                )
            )
    out = root / "scores"
    suffix = "-partial" if partial else ""
    for name, rows in (
        ("tree-accuracy", report),
        ("tree-screen", outcomes),
        ("bionj", trees),
    ):
        _tsv(out / (name + suffix + ".tsv"), rows)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    _trees(args.project, args.partial)


if __name__ == "__main__":
    _main()
