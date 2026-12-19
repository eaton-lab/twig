"""Evaluate global partitions by frozen baseline family size and evidence class."""

import argparse
import csv
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from family_context import _table
from twig.seqlab.family_context import _checked
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _bin(n):
    if n <= 20:
        return "6-20"
    if n <= 100:
        return "21-100"
    if n <= 500:
        return "101-500"
    return "501+"


def _fold(g):
    return (
        "test" if hashlib.sha256(("global:" + g).encode()).digest()[0] % 2 else "train"
    )


def _sizes(labels, present_samples):
    """Count samples per cluster regardless of the number of copies."""
    keys = np.unique(
        labels.astype(np.int64) * len(np.unique(present_samples)) + present_samples
    )
    return np.bincount(keys // len(np.unique(present_samples)), minlength=len(labels))


def _signal(block, assembly_counts, idx):
    """Keep the focal copy with its distant match, native alternative and related hit."""
    q, d, n, r = block[idx].T
    linked = q == d
    native = linked & (q == n)
    complete = native & (q == r)
    return dict(
        pair=linked,
        trio=native,
        complete=complete,
        eligible=complete & (assembly_counts[q] >= 6),
    )


def _best(rows, metric):
    training = [r for r in rows if r["fold"] == "train" and r[metric] != ""]
    if not training:
        return ""
    # Exact ties prefer the operational baseline, then the smaller inflation.
    return max(
        training, key=lambda r: (r[metric], -abs(r["inflation"] - 1.2), -r["inflation"])
    )["inflation"]


def _anchor_stats(by_family, indices):
    """Give each informative family equal influence within each class."""
    positives = by_family[0][indices]
    negatives = by_family[1][indices]
    n = int(np.isfinite(positives).sum())
    m = int(np.isfinite(negatives).sum())
    a = float(np.nanmean(positives)) if n else ""
    b = float(np.nanmean(negatives)) if m else ""
    return dict(
        families=len(indices),
        positive_n=n,
        negative_n=m,
        retained=a,
        separated=b,
        balanced=(a + b) / 2 if n and m else "",
    )


def _sweep(root, run, evidence, out):
    out.mkdir()
    info = json.loads((run / "results.json").read_text())
    controls = json.loads((evidence / "evidence.json").read_text())
    if info["members"] != controls["members"]:
        raise TwigError("Membership pin mismatch")
    members = _checked(root / "families/memberships.tsv", info["members"])
    names = []
    samples = []
    families = []
    with members.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            names.append(row["protein_id"])
            samples.append(row["assembly"])
            families.append(row["orthogroup"])
    present_samples = np.unique(samples, return_inverse=True)[1]

    def load(r):
        path = _checked(run / f"{r['inflation']}.npy", r["sha256"])
        block = np.load(path, allow_pickle=False)
        if (
            block.shape != (len(names),)
            or block.min() < 0
            or block.max() >= len(names)
            or not np.array_equal(block[block], block)
        ):
            raise TwigError("Invalid MCL membership")
        return block

    base = load(next(r for r in info["grid"] if r["inflation"] == 1.2))
    sizes = np.bincount(base, minlength=len(names))
    eligible = _sizes(base, present_samples) >= 6
    chosen = np.flatnonzero(eligible)
    if len(chosen) != 11016:
        raise TwigError("Baseline assembly coverage changed")
    by_size = defaultdict(list)
    for i in chosen:
        for tag in ("all", _bin(sizes[i])):
            for split in ("full", _fold(families[i])):
                by_size[tag, split].append(i)
    labelsets = defaultdict(list)
    with gzip.open(_checked(evidence / "labels.tsv.gz", controls["labels"]), "rt") as f:
        for g, kind, a, b in csv.reader(f, delimiter="\t"):
            a, b = int(a), int(b)
            if families[a] != g or families[b] != g:
                raise TwigError("Mismatched neighborhood label")
            labelsets[kind].append((a, b))
    data = {k: np.array(v, dtype=np.int32).T for k, v in labelsets.items()}
    with _checked(evidence / "challenges.tsv", controls["challenges"]).open() as f:
        cases = list(csv.DictReader(f, delimiter="\t"))
    idx = np.array(
        [[int(c[k]) for k in ("query", "distant", "native", "relative")] for c in cases]
    )
    folds = np.array([_fold(families[i]) for i in idx[:, 0]])
    baseline = _signal(base, _sizes(base, present_samples), idx)["eligible"]
    strata = defaultdict(list)
    for j, i in enumerate(idx[:, 0]):
        for tag in (
            "all",
            _bin(sizes[base[i]]) if eligible[base[i]] else "ineligible",
            samples[i],
        ):
            for split in ("full", folds[j]):
                strata[tag, split].append(j)
    global_stats = []
    scores = []
    signals = []
    raw = []
    for r in info["grid"]:
        value = r["inflation"]
        labels = load(r)
        nsamples = _sizes(labels, present_samples)
        ok = nsamples[labels] >= 6
        orig = eligible[base]
        merged = np.zeros(len(names), dtype=bool)
        split = np.zeros(len(names), dtype=bool)
        # Distinguish a gained neighbor from a baseline family losing members.
        merged[labels[base != base[labels]]] = True
        split[base[labels != labels[base]]] = True
        global_stats.append(
            dict(
                **r,
                eligible=int((nsamples >= 6).sum()),
                eligible_proteins=int(ok.sum()),
                lost=int((orig & ~ok).sum()),
                gained=int((ok & ~orig).sum()),
                split=int(split[chosen].sum()),
                mixed=int(merged[nsamples >= 6].sum()),
            )
        )
        ratios = []
        for kind in ("together", "apart"):
            a, b = data[kind]
            correct = (labels[a] == labels[b]) == (kind == "together")
            count = np.bincount(base[a], minlength=len(names))
            ok_count = np.bincount(base[a], weights=correct, minlength=len(names))
            ratios.append(
                np.divide(
                    ok_count, count, out=np.full(len(names), np.nan), where=count > 0
                )
            )
        retained = np.bincount(base[ok], minlength=len(names))
        mixed = np.bincount(base[merged[labels]], minlength=len(names))
        for (tag, fold), which in strata.items():
            measures = _signal(labels, nsamples, idx[which])
            kept = measures["eligible"]
            was = baseline[which]
            signals.append(
                dict(
                    inflation=value,
                    panel=tag,
                    fold=fold,
                    n=len(which),
                    **{k: int(v.sum()) for k, v in measures.items()},
                    gain=int((kept & ~was).sum()),
                    loss=int((~kept & was).sum()),
                    rate=float(kept.mean()),
                )
            )
        for (tag, fold), which in by_size.items():
            counts = _anchor_stats(ratios, which)
            scores.append(
                dict(
                    inflation=value,
                    panel=tag,
                    fold=fold,
                    **counts,
                    split=int(split[which].sum()),
                    copies=int(sizes[which].sum()),
                    under_six=int((sizes[which] - retained[which]).sum()),
                    in_mixed=int(mixed[which].sum()),
                )
            )
        for i in chosen:
            raw.append(
                dict(
                    family=families[i],
                    size=int(sizes[i]),
                    inflation=value,
                    fold=_fold(families[i]),
                    retained=ratios[0][i],
                    separated=ratios[1][i],
                    eligible=int(retained[i]),
                    mixed=int(mixed[i]),
                    split=int(split[i]),
                )
            )
        for j, v in enumerate(_signal(labels, nsamples, idx)["eligible"]):
            cases[j][str(value)] = int(v)
    for j, c in enumerate(cases):
        c["fold"] = folds[j]
        c["family"] = families[idx[j, 0]]
        for k in ("query", "distant", "native", "relative"):
            c[k] = names[int(c[k])]
    selected = {}
    for tag in ("all", "6-20", "21-100", "101-500", "501+"):
        selected[tag] = dict(
            balanced=_best([r for r in scores if r["panel"] == tag], "balanced"),
            signal=_best([r for r in signals if r["panel"] == tag], "rate"),
        )
    for name, table in [
        ("global", global_stats),
        ("neighborhoods", scores),
        ("signal", signals),
        ("case-history", cases),
        ("family-history", raw),
    ]:
        _table(out / (name + ".tsv"), table)
    _checked(members, info["members"])
    print(selected, flush=True)
    (out / "scored.json").write_text(
        json.dumps(
            dict(
                selected=selected,
                evidence=controls,
                graph=info["graph"],
                hashes={p.name: digest_file(p) for p in out.glob("*.tsv")},
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "run", "evidence"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("-o", type=Path, required=True)
    args = parser.parse_args()
    _sweep(args.root, args.run, args.evidence, args.o)
