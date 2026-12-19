"""Export paired diagnostics for nested simulations and confirm all assessment IDs."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

from .score import _read
from .simulate import _tsv


def _design_summary(final, peaks):
    """Pair each primary call with its oracle and identify which branches were tested."""
    calls = [r for r in _read(final / "calls.tsv") if r["method"] == "busted"]
    index = {(r["group"], r["samples"], r["arm"]): r for r in calls}
    mixed = {
        (r["group"], r["samples"]): int(r["mixed"])
        for r in peaks
        if r["arm"] == "phylogeny"
    }
    if len(index) != len(calls) or len(index) != 6400:
        raise ValueError("Expected four BUSTED arms for all 1,600 panels")
    bins = defaultdict(list)
    for (group, size, arm), primary in index.items():
        if arm != "phylogeny":
            continue
        key = group, size
        flags = {}
        for method in ("oracle", "phylogeny", "realigned", "selection"):
            row = index[group, size, method]
            if any(row[k] != primary[k] for k in ("regime", "foreground", "tree_sha")):
                raise ValueError(f"Non-comparable BUSTED arms at {key}")
            flags[method] = int(row["call"])
        if flags["phylogeny"] != int(key in mixed):
            raise ValueError(f"Missing or unexpected peak at {key}")
        flags["only_primary_vs_oracle"] = flags["phylogeny"] * (1 - flags["oracle"])
        flags["mixed_peak"] = mixed.get(key, 0)
        # The pooled rows are descriptive. Only size-specific rows have
        # a single observation from each simulation history.
        cohorts = ("all", "heldout") if int(group[1:]) // 4 % 5 else ("all",)
        for cohort in cohorts:
            for samples in ("all", size):
                for branch in ("all", primary["foreground"]):
                    bins[cohort, primary["regime"], samples, branch].append(flags)
    return [
        dict(
            cohort=c,
            regime=r,
            samples=s,
            foreground=b,
            n=len(rows),
            **{k: sum(row[k] for row in rows) for k in rows[0]},
        )
        for (c, r, s, b), rows in sorted(bins.items())
    ]


def _cell_summary(root, audit, peaks):
    """Distinguish a resolved peak from a partially masked alignment conflict."""
    cells = _read(root / "cells/scores.tsv")
    by_group = {r["group"]: r for r in cells}
    if (
        len(cells) != 400
        or len(by_group) != 400
        or any(int(r["agreement"]) != 1 for r in cells)
    ):
        raise ValueError("Local instability calls differ from the frozen Burg set")
    results = []
    for cohort in ("development", "heldout"):
        rows = [r for r in cells if (int(r["fold"]) == 0) == (cohort == "development")]
        scores = {
            k: mean(float(r[k]) for r in rows) for k in ("precision", "recall", "f1")
        }
        masked = mean(
            int(r["masked"]) / (int(r["masked"]) + int(r["retained"])) for r in rows
        )
        null = [
            r
            for r in peaks
            if r["group"] in by_group
            and r["arm"] == "phylogeny"
            and r["samples"] == "16"
            and r["regime"] == "null"
            and r["cohort"] == cohort
            and int(r["mixed"])
        ]
        resolved = 0
        for r in null:
            skip = set(by_group[r["group"]]["masked_cells"].split(","))
            origins = {
                v.split(":")[2]
                for v in r["origins"].split(",")
                if v.split(":")[0] + ":" + r["codon"] not in skip
            }
            resolved += int(len(origins) <= 1)
        results.append(
            dict(
                cohort=cohort,
                n=len(rows),
                masked_fraction=masked,
                **scores,
                mixed_peaks=len(null),
                removed_by_column=sum(r["removed"] for r in null),
                resolved_or_removed_by_cell=resolved,
            )
        )
    _tsv(audit / "cell-summary.tsv", results)


def _report(root, final):
    audit = root / "audit"
    tables = list((root / "panels").glob("*/*/assessed.tsv"))
    if len(tables) != 1600:
        raise ValueError("Missing family panels")
    index = {
        (r["group"], r["samples"], r["arm"]): r for r in _read(final / "alignments.tsv")
    }
    for path in tables:
        for r in _read(path):
            g, n, a = r["group"], r["samples"], r["arm"]
            if (
                index[g, n, "phylogeny"]["sha"] != r["baseline"]
                or (g, n, a) in index
                or g != path.parent.parent.name
                or n != path.parent.name
            ):
                raise ValueError(path)
            index[g, n, a] = r
    heldout = []
    for s in ("8", "16", "32", "64"):
        for a in ("phylogeny", "selection", "stable", "random"):
            if a == "random" and s != "16":
                continue
            rows = [
                r
                for (g, n, arm), r in index.items()
                if arm == a and s == n and int(g[1:]) // 4 % 5
            ]
            if len(rows) != 320:
                raise ValueError((s, a))
            heldout.append(
                dict(
                    samples=s,
                    arm=a,
                    n=len(rows),
                    **{
                        k: mean(float(r[k]) for r in rows)
                        for k in (
                            "precision",
                            "recall",
                            "f1",
                            "focal_precision",
                            "focal_recall",
                            "focal_f1",
                        )
                    },
                    width_ratio=mean(
                        int(r["codons"])
                        / int(index[r["group"], s, "phylogeny"]["codons"])
                        for r in rows
                    ),
                )
            )
    _tsv(audit / "heldout.tsv", heldout)
    stages = _read(audit / "stages.tsv")
    stage_summary = []
    for n in ("8", "16", "32", "64"):
        for choice in ["all", "skip-trimal", "configured"]:
            rows = [
                r
                for r in stages
                if r["samples"] == n and choice in ("all", r["chosen"])
            ]
            if not rows:
                continue
            stage_summary.append(
                dict(
                    samples=n,
                    route=choice,
                    n=len(rows),
                    **{
                        k: mean(float(r[k]) for r in rows)
                        for k in (
                            "raw_f1",
                            "post_f1",
                            "raw_precision",
                            "post_precision",
                            "raw_recall",
                            "post_recall",
                            "all_raw_recall",
                            "all_post_recall",
                        )
                    },
                )
            )
    _tsv(audit / "stage-summary.tsv", stage_summary)
    peaks = _read(audit / "drivers.tsv")
    for r in peaks:
        # The simulator numbers root codons first and appends a fresh ID
        # for every inserted codon, including independent insertions.
        ids = {int(v.split(":")[-1]) for v in r["origins"].split(",")}
        ins = sum(i >= int(r["length"]) for i in ids)
        r["class"] = (
            "homologous"
            if len(ids) == 1
            else "ancestral_shift"
            if not ins
            else "independent_insertions"
            if ins == len(ids)
            else "ancestral_and_inserted"
        )
        r["cohort"] = "heldout" if int(r["group"][1:]) // 4 % 5 else "development"
        # Selection's realignment can move codons. Only the primary arm
        # shares the coordinate system used by the stability experiment.
        r["removed"] = ""
        if r["arm"] == "phylogeny":
            r["removed"] = int(
                r["codon"]
                in index[r["group"], r["samples"], "stable"]["dropped"].split(",")
            )
    _tsv(audit / "peaks.tsv", peaks)
    if (root / "cells/scores.tsv").exists():
        _cell_summary(root, audit, peaks)
    summary = []
    for a in ["phylogeny", "selection"]:
        for regime in ["null", "positive", "relaxed"]:
            for cohort in ("all", "heldout"):
                rows = [
                    r
                    for r in peaks
                    if r["regime"] == regime
                    and r["arm"] == a
                    and cohort in ("all", r["cohort"])
                ]
                counts = Counter(r["class"] for r in rows)
                summary.append(
                    dict(
                        arm=a,
                        regime=regime,
                        cohort=cohort,
                        calls=len(rows),
                        **{
                            k: counts[k]
                            for k in [
                                "homologous",
                                "ancestral_shift",
                                "independent_insertions",
                                "ancestral_and_inserted",
                            ]
                        },
                        mixed=sum(int(r["mixed"]) for r in rows),
                        near_mixed=sum(
                            int(r["mixed"]) * int(int(r["distance"]) <= 1) for r in rows
                        ),
                        mixed_share=sum(int(r["mixed_sites"]) for r in rows)
                        / sum(int(r["total_sites"]) for r in rows),
                        mixed_support=sum(float(r["mixed_positive"]) for r in rows)
                        / sum(float(r["positive"]) for r in rows),
                        removed_mixed=sum(
                            int(r["removed"]) * int(r["mixed"]) for r in rows
                        )
                        if a == "phylogeny"
                        else "",
                    )
                )
    _tsv(audit / "peak-summary.tsv", summary)
    _tsv(audit / "design.tsv", _design_summary(final, peaks))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("final", type=Path)
    _report(**vars(p.parse_args()))
