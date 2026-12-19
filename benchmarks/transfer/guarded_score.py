"""Build an explicit synthetic post-only fixture and verify matched ML sensitivity."""

import argparse
import json
from pathlib import Path
from statistics import mean

import toytree

from .history import SAMPLES, _species
from .placement import _fasta
from .score import _read
from .simulate import _digest, _tsv
from .trees import _splits
from .whole_score import _counts


def _fixture(root):
    """Attach the post-filter outputs to a minimal test ledger for tree-infer."""
    project = root / "guarded"
    groups = []
    for folder in sorted((project / "twig-post").iterdir()):
        g = folder.name
        groups.append(g)
        report = json.loads((folder / "filtered.adaptive.json").read_bytes())
        source = folder / "filtered.nt.fa"
        original = root / "paired" / g
        prior = json.loads((original / "filtered.adaptive.json").read_bytes())
        if (
            _digest(folder / "input.fa") != _digest(original / "input.fa")
            or _digest(source)
            != prior["candidates"][prior["local_homology"]["initial"]]["nt_sha256"]
        ):
            raise ValueError(f"Changed primary {g}")
        retained = set(_fasta(source))
        copies = [
            [
                g,
                p,
                p.split("__")[0],
                "unassessed",
                "retained" if p in retained else "excluded",
            ]
            for p in _fasta(folder / "input.fa")
        ]
        files = {
            str(p.relative_to(project)): _digest(p)
            for p in [
                source,
                folder / "filtered.adaptive.json",
                *folder.glob("filtered.candidates/*/filtered.nt.fa"),
            ]
        }
        if not report["local_homology"]["advisory"]:
            raise ValueError("Missing advisory")
        receipt = dict(
            simulated_post_fixture=True,
            files=files,
            copies=copies,
            family=[
                g,
                "completed",
                "eligible",
                len(copies),
                len(retained),
                str(source.relative_to(project)),
                _digest(source),
            ],
        )
        (folder / "family.json").write_text(json.dumps(receipt, indent=2))
    if len(groups) != 72:
        raise ValueError("Incomplete panel")
    (project / "run.json").write_text(
        json.dumps(
            dict(
                simulated_post_fixture=True,
                signature=dict(
                    groups=groups,
                    coverage=dict(min_samples=6),
                    review_alignment_blocks=True,
                    adaptive_post=True,
                ),
            ),
            indent=2,
        )
    )


def _cuts(check):
    return {
        j
        for block in check["blocks"]
        if block["status"] == "weak"
        for j in range(block["start"], block["end"] + 1)
    }


def _verify_panel(root, folder, truth):
    """Compare the primary exports and proposed coordinates across the three runs."""
    prior = root / "paired" / folder.name
    broad = root / "scan" / folder.name
    checks = []
    for path in (prior, broad, folder):
        if (
            truth != json.loads((path / "truth.json").read_bytes())
            or _digest(path / "input.fa") != truth["sha256"]
        ):
            raise ValueError(f"Changed simulation in {path}")
        checks.append(
            json.loads((path / "filtered.adaptive.json").read_bytes())["local_homology"]
        )
    first, scan, review = checks
    if len({c["initial"] for c in checks}) != 1 or not _cuts(review) <= _cuts(scan):
        raise ValueError(f"Changed baseline or expanded cut in {folder}")
    for name in ("filtered.nt.fa", "filtered.aa.fa"):
        expected = prior / "filtered.candidates" / first["initial"] / name
        if _digest(folder / name) != _digest(expected):
            raise ValueError(f"Changed primary {folder / name}")


def _score(root):
    project = root / "guarded"
    result = root / "guarded-trees"
    assembly = {n + "__copy": n for n in SAMPLES}
    tree = toytree.tree(_species()._newick({(n, "A"): n for n in SAMPLES}))
    records = []
    rows = _read(result / "block-sensitivity.tsv")
    if len(rows) != 72 or len({r["orthogroup"] for r in rows}) != 72:
        raise ValueError("Incomplete comparison")
    for r in rows:
        g = r["orthogroup"]
        folder = project / "twig-post" / g
        raw = _fasta(folder / "input.fa")
        truth = json.loads((folder / "truth.json").read_bytes())
        _verify_panel(root, folder, truth)
        possible = _counts(raw, truth["labels"], raw)
        total = possible["fast"] + possible["flank"]
        fit = result / "families" / g
        for preview in [False, True]:
            if r["status"] not in {"changed", "unchanged", "no_preview"}:
                raise ValueError(r)
            alt = preview and bool(r["alternative_tree"])
            p = result / r["alternative_tree"] if alt else fit / "gene-tree.nwk"
            key = "alternative" if alt else "primary"
            if (
                _digest(p) != r[key + "_tree_sha256"]
                or _digest(p.parent / "reviewed.nt.fa") != r[key + "_sha256"]
            ):
                raise ValueError("Stale inference")
            msa = _fasta(p.parent / "reviewed.nt.fa")
            if set(msa) != set(raw):
                raise ValueError("Unmatched samples")
            counts = _counts(msa, truth["labels"], raw)
            tp = counts["fast"] + counts["flank"]
            tips = {assembly[n] for n in msa}
            expected = _splits(tree, tips)
            inferred = toytree.tree(p, internal_labels="name")
            if set(inferred.get_tip_labels()) != set(msa):
                raise ValueError("Different tree tips")
            observed = {
                frozenset(frozenset(assembly[n] for n in side) for side in split)
                for split in _splits(inferred, set(msa))
            }
            records.append(
                dict(
                    group=g,
                    arm="guarded_preview" if preview else "primary",
                    status=r["status"],
                    rate=truth["rate"],
                    contaminated=int(truth["foreign"]),
                    correct=tp,
                    fast=counts["fast"],
                    false=counts["foreign"],
                    precision=tp / counts["all"],
                    recall=tp / total,
                    f1=2 * tp / (total + counts["all"]),
                    divergent_recall=counts["fast"] / possible["fast"],
                    split_recall=len(expected & observed) / len(expected),
                    exact=int(expected == observed),
                )
            )
    _tsv(root / "guarded-pairs.tsv", records)
    baseline = _read(root / "paired.tsv")
    results = []
    for arm in (
        "default",
        "adaptive",
        "recovered",
        "whole",
        "primary",
        "guarded_preview",
    ):
        subset = [x for x in baseline + records if x["arm"] == arm]
        if len(subset) != len(rows) or {x["group"] for x in subset} != {
            r["orthogroup"] for r in rows
        }:
            raise ValueError(f"Incomplete arm {arm}")
        # Macro averages give each family equal weight. Pooled pair counts
        # separately measure losses in true divergent blocks and their flanks.
        results.append(
            dict(
                arm=arm,
                **{
                    k: mean(float(x[k]) for x in subset)
                    for k in (
                        "precision",
                        "recall",
                        "f1",
                        "divergent_recall",
                        "split_recall",
                    )
                },
                **{
                    k: sum(int(x[k]) for x in subset)
                    for k in ("exact", "correct", "fast", "false")
                },
            )
        )
    primary = next(x for x in results if x["arm"] == "primary")
    for item in results:
        item["flank_loss"] = (primary["correct"] - primary["fast"]) - (
            item["correct"] - item["fast"]
        )
    _tsv(root / "comparison.tsv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    (_score if args.score else _fixture)(args.root)
