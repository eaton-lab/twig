"""Score inferred homologies and topologies against simulated history."""

import argparse
from collections import Counter, defaultdict
from math import comb
from pathlib import Path
from statistics import mean

import toytree

from .adaptive import _tree
from .indel_score import _cases
from .placement import _column_map, _fasta
from .score import _pairs, _read
from .simulate import _rng, _tsv
from .trees import _splits


def _ancestry(raw, sites):
    """Project ancestral labels through each intact input row before masking."""
    lookup = {}
    for n, row in raw.items():
        labels = iter(sites[n])
        for pos in range(0, len(row), 3):
            if row[pos : pos + 3] != "---":
                lookup[n, pos // 3 + 1] = next(labels)
        if next(labels, None) is not None:
            raise ValueError("Unconsumed codons")
    return lookup


def _metrics(raw, rows, truth, lookup, *, source_columns=None):
    sites = truth["sites"]
    fast = set(truth["fast"])
    possible = Counter(k for keys in sites.values() for k in keys if k >= 0)
    matched = Counter()
    total = foreign = ambiguous = 0
    # Use all retained sequences to disambiguate repeated triplets. Columns
    # with fewer than two calls cannot create any scored pairs.
    inverse = (
        source_columns
        if source_columns is not None
        else (
            {j: j for j in range(1, len(next(iter(raw.values()))) // 3 + 1)}
            if raw == rows
            else {v: k for k, v in _column_map(raw, rows).items()}
        )
    )
    for j in range(0, len(next(iter(rows.values()))), 3):
        names = [n for n, row in rows.items() if set(row[j : j + 3]) <= set("ACGT")]
        if len(names) < 2:
            continue
        col = j // 3 + 1
        total += comb(len(names), 2)
        if col not in inverse:
            ambiguous += comb(len(names), 2)
            continue
        ids = [lookup[n, inverse[col]] for n in names]
        foreign += comb(len(ids), 2) - comb(sum(i >= 0 for i in ids), 2)
        matched.update((i, col) for i in ids if i >= 0)
    tp = _pairs(matched)
    all_pairs = _pairs(possible)

    def part(predicate):
        a = sum(comb(n, 2) for (i, _), n in matched.items() if predicate(i))
        b = sum(comb(n, 2) for i, n in possible.items() if predicate(i))
        return a, b

    rapid, rapids = part(fast.__contains__)
    inserted, insertions = part(lambda i: i >= truth["root_size"])
    return dict(
        precision=tp / total,
        recall=tp / all_pairs,
        f1=2 * tp / (total + all_pairs),
        fast_recall=rapid / rapids,
        inserted_recall=inserted / insertions if insertions else None,
        tp=tp,
        possible=all_pairs,
        fp=total - tp,
        foreign=foreign,
        ambiguous=ambiguous,
        fast=rapid,
        fast_possible=rapids,
        inserted=inserted,
        insertions=insertions,
    )


def _interval(deltas):
    # Resample paired families, not individual sites or overlapping splits.
    rng = _rng("family-ci", 112674)
    n = len(deltas)
    values = sorted(sum(rng.choices(deltas, k=n)) / n for _ in range(5000))
    return values[124], values[4874]


def _summarize(root, records, trees):
    all_rows = []
    by_case = defaultdict(dict)
    for r in records:
        by_case[r["group"]][r["arm"]] = r
    for key in [
        "all",
        "regime",
        "gaps",
        "pattern",
        "artifact",
        "preview",
        "refinement",
    ]:
        for level in sorted({r[key] for r in records}):
            for arm in ("raw", "default", "adaptive", "broad", "refined", "truth"):
                subset = [r for r in records if r[key] == level and r["arm"] == arm]
                if not subset:
                    continue
                metrics = ["precision", "recall", "f1", "fast_recall"] + (
                    ["split_recall", "exact"] if trees else []
                )
                all_rows.append(
                    dict(
                        stratum=key,
                        level=level,
                        arm=arm,
                        n=len(subset),
                        **{k: mean(r[k] for r in subset) for k in metrics},
                        **{
                            k: sum(r[k] for r in subset)
                            for k in [
                                "tp",
                                "fp",
                                "fast",
                                "foreign",
                                "ambiguous",
                                "inserted",
                                "insertions",
                            ]
                        },
                    )
                )
    prefix = "" if trees else "alignment-"
    _tsv(root / (prefix + "summary.tsv"), all_rows)
    deltas = []
    for arm in ("raw", "default", "adaptive", "broad"):
        if not any(r["arm"] == arm for r in records):
            continue
        for metric in ["f1", "fast_recall"] + (
            ["exact", "split_recall"] if trees else []
        ):
            d = [x["refined"][metric] - x[arm][metric] for x in by_case.values()]
            lo, hi = _interval(d)
            deltas.append(
                dict(
                    versus=arm,
                    metric=metric,
                    gains=sum(i > 0 for i in d),
                    losses=sum(i < 0 for i in d),
                    tied=d.count(0),
                    delta=mean(d),
                    lower=lo,
                    upper=hi,
                )
            )
    _tsv(root / (prefix + "paired-effects.tsv"), deltas)


def _evaluate(root, trees, with_raw=False):
    design = {
        (r["group"], r["arm"]): r["orthogroup"] for r in _read(root / "design.tsv")
    }
    fit = {(r["group"], r["arm"]): r["fit"] for r in _read(root / "arms.tsv")}
    if with_raw:
        reuse = {r["group"]: r["reuse"] for r in _read(root / "raw/reuse.tsv")}
        design.update(
            {
                (r["group"], "raw"): r["orthogroup"]
                for r in _read(root / "raw/design.tsv")
            }
        )
        for g, arm in reuse.items():
            fit[g, "raw"] = fit[g, arm] if arm else "raw"
    records = []
    untrimmed = []
    for g, truth, raw, arms, tips in _cases(root):
        lookup = _ancestry(raw, truth["sites"])
        if set(raw) != set(tips):
            raise ValueError(f"{g} needs a matched-tip oracle")
        untrimmed.append(
            dict(
                group=g,
                gaps=truth["gaps"],
                pattern=truth["pattern"],
                **_metrics(raw, raw, truth, lookup),
            )
        )
        expected = _splits(toytree.tree(truth["tree"]), set(tips))
        if len(expected) != len(tips) - 3:
            raise ValueError("Truth topology unresolved")
        topologies = {}
        fitted = {}
        stats = {}
        if with_raw:
            arms["raw"] = raw
        for arm, msa in arms.items():
            key = fit[g, arm]
            folder = root / "raw" if key == "raw" else root
            og = design[g, key]
            path = folder / "inputs" / f"{og}.fa"
            if _fasta(path) != {n: msa[n] for n in tips}:
                raise ValueError("Mismatched fit")
            if arm != "truth":
                stats[arm] = _metrics(raw, msa, truth, lookup)
            elif not trees:
                continue
            if trees:
                if path not in fitted:
                    fitted[path] = _tree(
                        folder / "trees/families" / og,
                        path,
                        set(tips),
                        {k: k for k in tips},
                    )
                topologies[arm] = fitted[path]
        for arm in topologies if trees else stats:
            row = dict(
                group=g,
                all="all",
                arm=arm,
                regime=truth["regime"],
                pattern=truth["pattern"],
                gaps=truth["gaps"],
                artifact=int(truth["artifact"]),
                preview=int(arms["refined"] != arms["adaptive"]),
                refinement=int(arms["refined"] != arms["broad"]),
                events=len(truth["events"]),
                tips=len(tips),
                fit=fit[g, arm],
            )
            if arm == "truth":
                # The oracle is an inference control, never a trimming proposal.
                base = stats["adaptive"]
                row.update(
                    dict(
                        precision=1.0,
                        recall=1.0,
                        f1=1.0,
                        fast_recall=1.0,
                        inserted_recall=1.0,
                        tp=base["possible"],
                        possible=base["possible"],
                        fp=0,
                        foreign=0,
                        ambiguous=0,
                        fast=base["fast_possible"],
                        fast_possible=base["fast_possible"],
                        inserted=base["insertions"],
                        insertions=base["insertions"],
                    )
                )
            else:
                row.update(stats[arm])
            if trees:
                tree = topologies[arm]
                row.update(
                    split_recall=len(expected & tree) / len(expected),
                    exact=int(tree == expected),
                    rf=len(expected ^ tree),
                    rf_to_adaptive=len(tree ^ topologies["adaptive"]),
                )
            records.append(row)
    _tsv(root / "untrimmed.tsv", untrimmed)
    _tsv(root / ("results.tsv" if trees else "alignment.tsv"), records)
    _summarize(root, records, trees)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--trees", action="store_true")
    parser.add_argument("--with-raw", action="store_true")
    args = parser.parse_args()
    _evaluate(args.root, args.trees, args.with_raw)
