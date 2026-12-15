"""Fit a benchmark-only speed policy on observed pre-alignment features."""

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from twig.locus.annotation import _translate

from .placement import _fasta
from .score import _read
from .simulate import _digest


def _sharing(records, mapping, k=4):
    """Fraction of per-child protein words also seen in a different child."""
    words = defaultdict(set)
    for gene, protein in records.items():
        for i in range(len(protein) - k + 1):
            word = protein[i : i + k]
            if "X" not in word:
                words[mapping[gene]].add(word)
    counts = Counter(w for group in words.values() for w in group)
    return sum(n for n in counts.values() if n > 1) / max(1, sum(counts.values()))


def _within(records, mapping, k=4):
    """Compute the average paired Dice overlap within proposed subgroups."""
    shared = possible = 0
    groups = defaultdict(list)
    for gene, protein in records.items():
        groups[mapping[gene]].append(
            {
                protein[i : i + k]
                for i in range(len(protein) - k + 1)
                if "X" not in protein[i : i + k]
            }
        )
    # Counting occurrences avoids forming the quadratic pairwise matrix.
    for members in groups.values():
        counts = Counter(w for words in members for w in words)
        shared += sum(n * (n - 1) for n in counts.values())
        possible += (len(members) - 1) * sum(counts.values())
    return shared / max(1, possible)


def _data(root, fold, feature="across"):
    folder = root / ("merges-" + fold)
    results = pd.read_table(folder / "scores.tsv")
    mapping = {
        r["protein_id"]: r["child"]
        for r in _read(root / "calibration/alignment-members.tsv")
    }
    rows = []
    for group in results.group.unique():
        start = perf_counter()
        source = _fasta(root / "prepared/orthogroups" / group / "input.cds.fa")
        # The simulated .1 suffix is a fixed input convention, independent of
        # the ancestry key. Measure sharing before constructing any child MSA.
        records = {n: _translate(s) for n, s in source.items() if n.endswith(".1")}
        share = (_sharing if feature == "across" else _within)(records, mapping)
        rows.append(dict(group=group, sharing=share, feature_s=perf_counter() - start))
    results = results.merge(pd.DataFrame(rows), on="group", validate="many_to_one")
    for g, part in results.groupby("group"):
        if len(part) != 5 or set(part["mode"]) != {
            "standard",
            "current",
            "global",
            "local",
            "consensus",
        }:
            raise ValueError(f"Incomplete comparison {g}")
    return results


def _fit(data):
    """Prefer speed only in reliably low-loss development bins."""
    base = data[data["mode"] == "standard"].set_index("group")
    fast = data[data["mode"] == "current"].set_index("group")
    delta = (base.f1 - fast.f1) * 100
    # Restrict search to a coarse, ordered grid. Never optimize cutoffs
    # against a second seed or treat split groups as independent histories.
    trials = []
    for cutoff in np.arange(0, 1.01, 0.05):
        chosen = base.sharing >= cutoff
        loss = delta[chosen].groupby(base.family).mean().values
        if len(loss) < 8:
            continue
        bound = np.quantile(
            np.random.default_rng(31415).choice(loss, (3000, len(loss))).mean(axis=1),
            0.95,
        )
        saved = (base.seconds - fast.seconds)[chosen].sum() - base.feature_s.sum()
        ok = bool(
            loss.mean() <= 0.25
            and bound <= 0.5
            and delta[chosen].max() <= 1.0
            and saved > 0
        )
        trials.append(
            dict(
                cutoff=round(float(cutoff), 2),
                groups=int(chosen.sum()),
                histories=len(loss),
                mean_loss_pp=float(loss.mean()),
                upper_pp=float(bound),
                worst_pp=float(delta[chosen].max()),
                saved_seconds=float(saved),
                accept=ok,
            )
        )
    best = max(
        (x for x in trials if x["accept"]),
        key=lambda x: x["saved_seconds"],
        default=None,
    )
    return dict(cutoff=best["cutoff"] if best else None, trials=trials)


def _summary(data, cutoff, out):
    fast = (
        data.sharing >= cutoff
        if cutoff is not None
        else pd.Series(False, index=data.index)
    )
    selected = data[
        (fast & data["mode"].eq("current")) | (~fast & data["mode"].eq("standard"))
    ].copy()
    selected["seconds"] += selected.feature_s
    selected["selected"] = selected["mode"]
    selected["mode"] = "adaptive"
    base = data[data["mode"].eq("standard")].set_index("group")
    combined = pd.concat([data, selected])
    rows = []
    for mode, part in combined.groupby("mode"):
        part = part.set_index("group")
        delta = (part.f1 - base.f1) * 100
        history = delta.groupby(base.family).mean().to_numpy()
        sample = (
            np.random.default_rng(4242)
            .choice(history, (5000, len(history)))
            .mean(axis=1)
        )
        rows.append(
            dict(
                mode=mode,
                groups=len(part),
                histories=len(history),
                F1=part.f1.mean(),
                within=part.within.mean(),
                between=part.between.mean(),
                seconds=part.seconds.sum(),
                ratio=base.seconds.sum() / part.seconds.sum(),
                delta_pp=history.mean(),
                lo=np.quantile(sample, 0.025),
                hi=np.quantile(sample, 0.975),
                worst=delta.min(),
                fast=int(part.selected.eq("current").sum()),
            )
        )
    combined.to_csv(out / "methods.tsv", sep="\t", index=False)
    report = pd.DataFrame(rows)
    report.to_csv(out / "summary.tsv", sep="\t", index=False)
    print(report.round(4).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("policy", type=Path)
    p.add_argument("--fit", action="store_true")
    p.add_argument("--feature", choices=["across", "within"], default="across")
    args = p.parse_args()
    fold = "train" if args.fit else "test"
    data = _data(args.project, fold, args.feature)
    meta = json.loads((args.project / "data/dataset.json").read_text())
    if args.fit:
        policy = _fit(data)
        policy.update(
            feature=args.feature,
            seed=meta["seed"],
            training=_digest(args.project / "merges-train/scores.tsv"),
        )
        with args.policy.open("x") as f:
            json.dump(policy, f, indent=2)
    else:
        policy = json.loads(args.policy.read_text())
        if policy.get("feature", "across") != args.feature:
            raise ValueError("Feature differs from frozen policy")
        if policy["seed"] == meta["seed"]:
            raise ValueError("Use a fresh simulation seed")
    print("Minimum shared word fraction", policy["cutoff"])
    out = args.project / ("merges-" + fold) / args.feature
    out.mkdir(exist_ok=True)
    _summary(data, policy["cutoff"], out)
