"""Score inherited sites, independent codons and unrooted splits on matched samples."""

import argparse
import json
from collections import Counter
from math import comb
from pathlib import Path
from statistics import mean

import toytree

from .adaptive import _tree
from .history import SAMPLES, _species
from .ml_trial import _handoff
from .placement import _column_map, _fasta
from .score import _read
from .simulate import _digest, _tsv
from .trees import _splits


def _counts(rows, truth, source):
    # Map across every shared row. Never treat a repeated, ambiguously
    # projected codon as correct just because its residues match.
    mapping = (
        _column_map(source, rows)
        if source != rows
        else {i: i for i in range(1, len(truth) + 1)}
    )
    counts = Counter()
    for j in range(0, len(next(iter(rows.values()))), 3):
        pairs = comb(
            sum(set(row[j : j + 3]) <= set("ACGT") for row in rows.values()), 2
        )
        counts["all"] += pairs
    for original, export in mapping.items():
        k = 3 * (export - 1)
        counts[truth[original - 1]] += comb(
            sum(set(seq[k : k + 3]) <= set("ACGT") for seq in rows.values()), 2
        )
    if counts["all"] != counts["foreign"] + counts["fast"] + counts["flank"]:
        raise ValueError("Ambiguous pair ancestry")
    return counts


def _families(root):
    for folder in sorted((root / "paired").iterdir()):
        scan = root / "scan" / folder.name
        truth = json.loads((folder / "truth.json").read_bytes())
        reports = []
        for f in (folder, scan):
            if (
                truth["sha256"] != _digest(f / "input.fa")
                or json.loads((f / "truth.json").read_bytes()) != truth
            ):
                raise ValueError("Challenge inputs changed")
            report = json.loads((f / "filtered.adaptive.json").read_bytes())
            reports.append(report)
            for k, row in report["candidates"].items():
                if row["coverage"] != "eligible" or row["nt_sha256"] != _digest(
                    f / "filtered.candidates" / k / "filtered.nt.fa"
                ):
                    raise ValueError(f"Invalid candidate in {f}")
        first, second = reports
        for arm in ("configured", "skip-trimal"):
            if (
                first["candidates"][arm]["nt_sha256"]
                != second["candidates"][arm]["nt_sha256"]
            ):
                raise ValueError(f"Unmatched post passes {folder}")
        options = {
            "default": (folder, "configured"),
            "adaptive": (folder, first["local_homology"]["initial"]),
            "recovered": (folder, first["selected"]),
            "whole": (scan, second["selected"]),
        }
        if (root / "review").exists():
            review = root / "review" / folder.name
            r = json.loads((review / "filtered.adaptive.json").read_bytes())
            local = r["local_homology"]
            if (
                not local.get("advisory")
                or _digest(review / "input.fa") != truth["sha256"]
                or _digest(review / "filtered.nt.fa")
                != first["candidates"][first["local_homology"]["initial"]]["nt_sha256"]
            ):
                raise ValueError(f"Changed advisory primary for {folder}")
            preview = local.get("preview") or r["selected"]
            if (
                _digest(review / "filtered.candidates" / preview / "filtered.nt.fa")
                != r["candidates"][preview]["nt_sha256"]
            ):
                raise ValueError("Invalid preview")
            options["refined"] = (review, preview)
        yield folder.name, truth, options, second["local_homology"]


def _compare(root, score):
    samples = {n + "__copy": n for n in SAMPLES}
    tree = toytree.tree(_species()._newick({(n, "A"): n for n in SAMPLES}))
    if score:
        paths = {
            (r["group"], r["arm"]): root / "trees" / "families" / r["orthogroup"]
            for r in _read(root / "design.tsv")
        }
    inputs = {}
    records = []
    for g, truth, options, check in _families(root):
        source = _fasta(root / "paired" / g / "input.fa")
        possible = _counts(source, truth["labels"], source)
        variants = {
            k: p / "filtered.candidates" / choice / "filtered.nt.fa"
            for k, (p, choice) in options.items()
        }
        keep = set.intersection(*(set(_fasta(f)) for f in variants.values()))
        expected = _splits(tree, {samples[n] for n in keep})
        if len(expected) != len(keep) - 3:
            raise ValueError("Unresolved simulated topology")
        by_hash = {}
        for arm, path in variants.items():
            msa = _fasta(path)
            counts = _counts(msa, truth["labels"], source)
            tp = counts["fast"] + counts["flank"]
            total = possible["fast"] + possible["flank"]
            variant = by_hash.setdefault(_digest(path), arm)
            inputs[g, variant] = msa
            data = dict(
                group=g,
                arm=arm,
                variant=variant,
                rate=truth["rate"],
                regime=truth["regime"],
                contaminated=int(truth["foreign"]),
                check=check["status"],
                correct=tp,
                possible=total,
                fast=counts["fast"],
                fast_total=possible["fast"],
                false=counts["foreign"],
                planted=possible["foreign"],
                precision=tp / counts["all"],
                recall=tp / total,
                f1=2 * tp / (total + counts["all"]),
                divergent_recall=counts["fast"] / possible["fast"],
            )
            if score:
                observed = _tree(paths[g, variant], path, keep, samples)
                data.update(
                    tips=len(keep),
                    split_recall=len(expected & observed) / len(expected),
                    exact=int(expected == observed),
                )
            records.append(data)
    if len(records) != 72 * len(options):
        raise ValueError("Expected 72 paired challenges")
    if not score:
        _handoff(
            inputs,
            {k: {"assembly": v} for k, v in samples.items()},
            root / "inputs",
            root / "design.tsv",
        )
    _tsv(root / ("paired.tsv" if score else "alignments.tsv"), records)
    metrics = ["precision", "recall", "f1", "divergent_recall"] + (
        ["split_recall", "exact"] if score else []
    )
    summary = []
    for rate in (0, 6, 14, 28):
        for arm in options:
            selected = [
                r
                for r in records
                if r["arm"] == arm and (not rate or r["rate"] == rate)
            ]
            summary.append(
                dict(
                    rate=rate or "all",
                    arm=arm,
                    n=len(selected),
                    **{k: mean(r[k] for r in selected) for k in metrics},
                    **{
                        k: sum(r[k] for r in selected)
                        for k in ("correct", "fast", "false", "planted")
                    },
                )
            )
    _tsv(root / ("summary.tsv" if score else "alignment-summary.tsv"), summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    _compare(args.root, args.score)
