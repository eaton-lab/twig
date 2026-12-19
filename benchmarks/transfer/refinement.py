"""Score recipient screens after refinement, counting each known history once."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from .score import _coverage, _index, _read
from .simulate import _digest, _tsv


def _evaluate(root, result):
    histories, copies, members = _index(root)
    run = result / "refined"
    rec = json.loads((run / "results.json").read_text())
    if _digest(root / "families/memberships.tsv") != rec["members"]:
        raise ValueError("Changed baseline")
    for filename in ("study-cases.tsv", "alignment-members.tsv", "neighborhoods.tsv"):
        if _digest(run / filename) != rec["hashes"][filename]:
            raise ValueError(filename)
    primary = defaultdict(dict)
    for name, copy in copies.items():
        if copy["isoform"] == "1":
            primary[copy["family"]][name] = copy
    arms = {
        "terminal": {"terminal"},
        "pairs": {"pair12", "pair34"},
        "stem": {"stem"},
        "nested": {"terminal", "pair12", "pair34", "stem"},
    }
    flags = defaultdict(set)
    for r in _read(run / "study-cases.tsv"):
        q = copies[r["query"]]
        for arm, keys in arms.items():
            if r["contrast"] in keys:
                flags[arm, q["family"]].add((q["assembly"], q["locus"]))
    expected = {r["query"] for r in _read(root / "calibration/case-history.tsv")}
    observed = {
        r["query"]
        for r in _read(run / "study-cases.tsv")
        if r["contrast"] == "terminal"
    }
    if expected != observed:
        raise ValueError("Terminal screen differs from the legacy pilot")
    records = []
    for entry in rec["grid"]:
        v = entry["inflation"]
        path = run / f"{v}.npy"
        if _digest(path) != entry["sha256"]:
            raise ValueError(path)
        labels = dict(
            zip(
                (r["protein_id"] for r in members),
                np.load(path, allow_pickle=False).tolist(),
                strict=True,
            )
        )
        samples = defaultdict(set)
        for name, c in copies.items():
            samples[labels[name]].add(c["assembly"])
        eligible = {k for k, t in samples.items() if len(t) >= rec["min_samples"]}
        for fid, h in histories.items():
            positive = h["transfer"] == "1"
            # Archival recipient is a tip or a two-tip stem, even after loss.
            # An apparent single descendant must not redefine acquisition age.
            age = (
                "control"
                if not positive
                else "ancestral"
                if h["recipient"] in {"R12", "R34"}
                else "terminal"
            )
            pair, quartet = _coverage(h, primary[fid], labels, eligible)
            for arm in arms:
                hits = flags[arm, fid]
                correct = {t for t, locus in hits if locus == "X"}
                records.append(
                    dict(
                        family=fid,
                        fold=h["fold"],
                        age=age,
                        scenario=h["scenario"],
                        arm=arm,
                        inflation=v,
                        detected=int(bool(correct)),
                        flagged=int(bool(hits)),
                        wrong_locus=int(any(loc != "X" for tax, loc in hits)),
                        both_descendants=int(len(correct) == 2),
                        pair=pair,
                        quartet=quartet,
                    )
                )
    _tsv(result / "event-history.tsv", records)
    bins = defaultdict(list)
    for r in records:
        for label in set(
            (
                r["age"],
                r["scenario"] if r["scenario"] != "ancestral" else "ancestral_intact",
            )
        ):
            bins[r["fold"], r["inflation"], r["arm"], label].append(r)
    summary = []
    for (fold, v, arm, label), rows in sorted(bins.items()):
        summary.append(
            dict(
                fold=fold,
                inflation=v,
                arm=arm,
                category=label,
                n=len(rows),
                **{
                    key: sum(r[key] or 0 for r in rows)
                    for key in (
                        "detected",
                        "flagged",
                        "wrong_locus",
                        "both_descendants",
                        "pair",
                        "quartet",
                    )
                },
                quartet_possible=sum(r["quartet"] is not None for r in rows),
            )
        )
    _tsv(result / "event-summary.tsv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("result", type=Path)
    _evaluate(**vars(parser.parse_args()))
