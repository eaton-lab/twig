"""Score the observed graph and predictions against event truth at family level."""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from .simulate import _digest, _tsv


def _read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _index(root):
    data = root / "data"
    receipt = json.loads((data / "dataset.json").read_text())
    for name, sha in receipt["sha256"].items():
        if _digest(data / name) != sha:
            raise ValueError(f"Changed benchmark file {name}")
    histories = {r["family"]: r for r in _read(data / "truth/families.tsv")}
    copies = {r["protein"]: r for r in _read(data / "truth/copies.tsv")}
    members = _read(root / "families/memberships.tsv")
    ids = [r["protein_id"] for r in members]
    if (
        set(ids) != set(copies)
        or len(ids) != len(copies)
        or len(ids) != receipt["proteins"]
    ):
        raise ValueError("Simulated inventory changed")
    if ids != [r["protein_id"] for r in _read(root / "search/inventory.tsv")]:
        raise ValueError("Search order differs from membership table")
    return histories, copies, members


def _coverage(h, rows, labels, eligible):
    """Count the event once, including all sampled descendants of a stem gain."""
    acquired = {labels[n] for n, c in rows.items() if c["locus"] == "X"}
    if not acquired:
        return None, None
    donor = {
        labels[n]
        for n, c in rows.items()
        if c["assembly"] == h["donor"] and c["locus"] == "A"
    }
    native = {
        labels[n]
        for n, c in rows.items()
        if c["locus"] == "A" and c["assembly"] == h["focal"]
    }
    relative = {
        labels[n]
        for n, c in rows.items()
        if c["assembly"] == h["sister"] and c["locus"] == "A"
    }
    # Require the primary transcript at every surviving recipient locus.
    pair = len(acquired) == 1 and acquired <= donor and acquired <= eligible
    return int(pair), int(
        pair and acquired <= native and acquired <= relative
    ) if native else None


def _pairs(counts):
    return sum(n * (n - 1) // 2 for n in counts.values())


def _audit_search(search):
    """Validate every directed comparison and self-hit in this synthetic panel."""
    record = json.loads((search / "search.json").read_text())
    counts = [sample["count"] for sample in record["samples"]]
    expected = {(i, j) for i in range(len(counts)) for j in range(len(counts))}
    results = []
    for item in record["hits"]:
        path = search / item["path"]
        i, j = item["query"], item["target"]
        if (i, j) not in expected or _digest(path) != item["sha256"]:
            raise ValueError(f"Invalid search pair {path}")
        expected.remove((i, j))
        queries = set()
        exact = set()
        with gzip.open(path, "rt") as stream:
            for row in stream:
                a, b, score = row.split()
                a, b = int(a), int(b)
                if not (0 <= a < counts[i] and 0 <= b < counts[j] and float(score) > 0):
                    raise ValueError(f"Invalid hit in {path}")
                queries.add(a)
                if i == j and a == b:
                    exact.add(a)
        if i == j and len(exact) != counts[i]:
            raise ValueError(f"Missing self hits in {path}")
        results.append(
            dict(
                query=i,
                target=j,
                queries=len(queries),
                total=counts[i],
                self_hits=len(exact),
            )
        )
    if expected:
        raise ValueError("Incomplete search grid")
    return sorted(results, key=lambda x: (x["query"], x["target"]))


def _summarize(rows):
    out = []
    for fold in ("train", "test"):
        for level in ["all"] + sorted({r["scenario"] for r in rows}):
            subset = [
                r
                for r in rows
                if r["fold"] == fold and (level == "all" or r["scenario"] == level)
            ]
            if not subset:
                continue
            values = dict(fold=fold, scenario=level, n=len(subset))
            for k in (
                "transfer",
                "screen_hit",
                "false_alarm",
                "wrong_copy",
                "pair",
                "quartet",
                "intact",
                "eligible",
                "mixed",
            ):
                known = [int(r[k]) for r in subset if r[k] is not None]
                values[k] = sum(known)
                if k in ("pair", "quartet"):
                    values[k + "_n"] = len(known)
            out.append(values)
    return out


def _graph(root, output):
    histories, copies, members = _index(root)
    _tsv(output / "search-audit.tsv", _audit_search(root / "search"))
    cal = root / "calibration"
    rec = json.loads((cal / "results.json").read_text())
    if _digest(root / "families/memberships.tsv") != rec["members"]:
        raise ValueError("Calibration inventory changed")
    for table in ("case-history.tsv", "alignment-groups.tsv"):
        if _digest(cal / table) != rec["hashes"][table]:
            raise ValueError(table)
    ids = [r["protein_id"] for r in members]
    primary = defaultdict(dict)
    for name, c in copies.items():
        if c["isoform"] == "1":
            primary[c["family"]][name] = c
    # An empirical quartet is a screen prediction. Never define positives
    # from these rows. Count multiple hits to one family once.
    flagged = defaultdict(set)
    for r in _read(cal / "case-history.tsv"):
        c = copies[r["query"]]
        flagged[c["family"]].add(c["locus"])
    summary = []
    details = []
    for grid in rec["grid"]:
        v = grid["inflation"]
        path = cal / f"{v}.npy"
        if _digest(path) != grid["sha256"]:
            raise ValueError(path)
        arr = np.load(path, allow_pickle=False)
        labels = dict(zip(ids, arr.tolist(), strict=True))
        if v == rec["baseline"]:
            first = {}
            for i, r in enumerate(members):
                g = r["orthogroup"]
                expected = first.setdefault(g, i) if g else i
                if arr[i] != expected:
                    raise ValueError("Baseline order mismatch")
        samples = defaultdict(set)
        family = defaultdict(set)
        for name, c in copies.items():
            samples[labels[name]].add(c["assembly"])
            family[labels[name]].add(c["family"])
        eligible = {g for g, x in samples.items() if len(x) >= rec["min_samples"]}
        batch = []
        for fid, h in histories.items():
            rows = primary[fid]
            predicted = flagged[fid]
            positive = int(h["transfer"])
            clusters = Counter(labels[n] for n in rows)
            pair, quartet = _coverage(h, rows, labels, eligible)
            batch.append(
                dict(
                    inflation=v,
                    family=fid,
                    fold=h["fold"],
                    scenario=h["scenario"],
                    regime=h["regime"],
                    transfer=positive,
                    screen_hit=int("X" in predicted),
                    false_alarm=int(not positive and bool(predicted)),
                    wrong_copy=int(positive and bool(predicted - {"X"})),
                    pair=pair,
                    quartet=quartet,
                    intact=int(len(clusters) == 1),
                    eligible=int(len(clusters) == 1 and set(clusters) <= eligible),
                    mixed=int(any(len(family[g]) > 1 for g in clusters)),
                    parts=len(clusters),
                    pair_recall=_pairs(clusters) / (len(rows) * (len(rows) - 1) / 2),
                )
            )
        details.extend(batch)
        summary.extend(dict(inflation=v, **r) for r in _summarize(batch))
    _tsv(output / "by-history.tsv", details)
    _tsv(output / "by-inflation.tsv", summary)
    # Keep train and test separate even in the alignment pilot. A cluster
    # spanning both folds is reported and excluded from this comparison.
    parents = defaultdict(set)
    for r in members:
        parents[r["orthogroup"]].add(copies[r["protein_id"]]["family"])
    available = {
        r["orthogroup"]
        for r in _read(root / "prepared/orthogroups/selection/eligible.tsv")
    }
    proposals = {
        r["family"]
        for r in _read(cal / "alignment-groups.tsv")
        if r["status"] != "keep_parent"
    }
    selected = []
    for g in sorted(available):
        hs = [histories[f] for f in parents[g]]
        if all(h["fold"] == "test" for h in hs):
            selected.append(
                dict(
                    group=g,
                    guide=int(g in proposals),
                    families=",".join(sorted(parents[g])),
                )
            )
    _tsv(output / "panel.tsv", selected)
    print(
        f"{len(selected)} held-out groups, {sum(r['guide'] for r in selected)} suggested guides"
    )


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    out = args.root / "scores"
    out.mkdir(exist_ok=True)
    _graph(args.root, out)


if __name__ == "__main__":
    _main()
