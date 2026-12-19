"""Summarize only validated completed comparisons from a nested sampling experiment."""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import mean
from .scale_fits import _validate_panel
from .selection_calls import _wilson
from .simulate import _tsv
from .score import _read
from .assembly_scale import SIZES, ARMS


def _summarize(root, *, partial=False, align_only=False):
    aligned = []
    calls = []
    matched = defaultdict(dict)
    for i in range(400):
        for size in SIZES:
            folder = root / f"N{i:04}" / str(size)
            if partial and not (folder.parent / "accuracy.tsv").exists():
                continue
            _, _, _, rows = _validate_panel(root, i, size)
            aligned.extend(rows)
            for r in rows:
                matched[i, r["arm"]][size] = float(r["focal_f1"])
            if align_only or (partial and not (folder / "hyphy.tsv").exists()):
                continue
            data = _read(folder / "hyphy.tsv")
            exp = {
                (a, m)
                for a in ARMS
                for m in ("busted", "relax")
                if m == "busted" or rows[0]["regime"] != "positive"
            }
            if len(data) != len(exp) or {(r["arm"], r["method"]) for r in data} != exp:
                raise ValueError(folder)
            for r in data:
                if any(r[k] != v for k, v in rows[ARMS.index(r["arm"])].items()):
                    raise ValueError(folder)
            calls.extend(data)
    if not aligned:
        raise ValueError("No verified families")
    out = root.parent / ("partial" if partial else "final")
    out.mkdir(exist_ok=True)
    _tsv(out / "alignments.tsv", aligned)
    results = []
    for size in SIZES:
        for arm in ARMS:
            subset = [
                r for r in aligned if int(r["samples"]) == size and r["arm"] == arm
            ]
            diff = [
                d[size] - d[8]
                for (_, a), d in matched.items()
                if a == arm and size in d and 8 in d
            ]
            if not diff:
                continue
            results.append(
                dict(
                    samples=size,
                    arm=arm,
                    n=len(diff),
                    **{
                        k: mean(float(r[k]) for r in subset)
                        for k in (
                            "f1",
                            "focal_f1",
                            "precision",
                            "recall",
                            "shared_codons",
                            "informative_nt",
                        )
                    },
                    gain=mean(diff),
                    better=sum(v > 0 for v in diff),
                    worse=sum(v < 0 for v in diff),
                )
            )
    _tsv(out / "alignment-summary.tsv", results)
    if calls:
        _tsv(out / "calls.tsv", calls)
        bins = defaultdict(list)
        for r in calls:
            m = r["method"]
            expected = r["regime"] == ("relaxed" if m == "relax" else "positive")
            for dim in ("all", "foreground", "length", "regime"):
                bins[
                    r["samples"],
                    r["arm"],
                    m,
                    "power" if expected else "false_positive",
                    dim,
                    r.get(dim, "all"),
                ].append(r)
        summary = []
        for key, rr in sorted(bins.items()):
            n = len(rr)
            x = sum(int(r["call"]) for r in rr)
            low, high = _wilson(x, n)
            summary.append(
                dict(
                    zip(("samples", "arm", "method", "metric", "by", "level"), key),
                    n=n,
                    calls=x,
                    rate=x / n,
                    low=low,
                    high=high,
                    either_direction=sum(int(r["significant"]) for r in rr),
                )
            )
        _tsv(out / "hyphy-summary.tsv", summary)
    print(len(aligned), "alignment records", len(calls), "fit records")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--partial", action="store_true")
    p.add_argument("--align-only", action="store_true")
    args = p.parse_args()
    _summarize(args.root, partial=args.partial, align_only=args.align_only)
