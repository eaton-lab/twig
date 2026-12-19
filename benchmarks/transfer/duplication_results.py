"""Score matched trees and site pairs against an incomplete multicopy history."""

import argparse
import json
from collections import Counter
from pathlib import Path
from statistics import mean

import toytree

from .adaptive import _tree
from .duplication_panel import DESIGN, MODES, _arms
from .homology_results import _columns
from .indel_results import _ancestry, _interval, _metrics
from .placement import _column_map, _fasta
from .score import _pairs, _read
from .simulate import _digest, _tsv
from .trees import _splits


def _clades(tips, stem):
    """Require intact unrooted splits for both daughter clades when observable."""
    daughters = []
    for suffix in ("__copy", "__copyB"):
        group = frozenset(n for n in tips if n[0] in stem and n.endswith(suffix))
        if min(len(group), len(tips - group)) < 2:
            return set()
        daughters.append(frozenset((group, frozenset(tips - group))))
    return set(daughters) if len(set(daughters)) == 2 else set()


def _insertion_context(msa, truth, lookup, cols):
    """Partition inherited insertion pairs by multicopy and fragment involvement."""
    counts = Counter(n.partition("__")[0] for n in msa)
    multi = {n for n in msa if counts[n.partition("__")[0]] > 1}
    fragments = set(truth["fragments"])

    # Subtract pairs where neither partner is in the subset. The two
    # attributes can overlap, so never add them to obtain a grand total.
    def involving(counter):
        total = _pairs(counter[0])
        return total, total - _pairs(counter[1]), total - _pairs(counter[2])

    possible = [Counter() for _ in range(3)]
    matched = [Counter() for _ in range(3)]
    for n, row in msa.items():
        indices = [0]
        if n not in multi:
            indices.append(1)
        if n not in fragments:
            indices.append(2)
        for site in truth["sites"][n]:
            if site >= truth["root_size"]:
                for k in indices:
                    possible[k][site] += 1
        for j, original in cols.items():
            if set(row[3 * j - 3 : 3 * j]) <= set("ACGT"):
                site = lookup[n, original]
                if site >= truth["root_size"]:
                    for k in indices:
                        matched[k][site, j] += 1
    a, b, c = involving(possible)
    x, y, z = involving(matched)
    return dict(
        multi_insertions=b,
        multi_inserted=y,
        single_insertions=a - b,
        single_inserted=x - y,
        fragment_insertions=c,
        fragment_inserted=z,
    )


def _family(folder, modes=MODES):
    """Score only observed transcript intervals and exclude missing tips from tree truth."""
    truth = json.loads((folder / "truth.json").read_bytes())
    raw = _fasta(folder / "aligned.nt.fa")
    source = _fasta(folder / "cds.fa")
    for file, key in (("cds.fa", "cds_sha256"), ("aligned.nt.fa", "alignment_sha256")):
        if _digest(folder / file) != truth[key]:
            raise ValueError(f"Changed input in {folder}")
    if {n: s.replace("-", "") for n, s in raw.items()} != source:
        raise ValueError(f"Upstream alignment changed CDS in {folder}")
    lookup = _ancestry(raw, truth["sites"])
    primary = _fasta(folder / "filtered.nt.fa")
    tips = set(primary)
    fragments = set(truth["fragments"])
    event = truth["duplication"]
    expected = _splits(toytree.tree(truth["tree"]), tips)
    clades = _clades(tips, event["stem"])
    # Both daughters can be internally intact but misplaced relative to each
    # other. Score the third split joining them to the rest of the family.
    descendants = frozenset(n for n in tips if n[0] in event["stem"])
    stem_split = frozenset((descendants, frozenset(tips - descendants)))
    if stem_split not in expected:
        raise ValueError(f"Missing simulated stem {folder}")
    if len(expected) != len(tips) - 3 or not clades <= expected:
        raise ValueError(f"Invalid truth in {folder}")
    metadata = dict(
        group=folder.name,
        regime=truth["regime"],
        indels=truth["gaps"],
        depth=event["size"],
        missing=len(truth["missing"]),
        fragmented=int(bool(fragments)),
        artifact=int(truth["artifact"]),
        offered=len(source),
        retained=len(tips),
        fragments=len(fragments),
        retained_fragments=len(tips & fragments),
        supplied_samples=len({n.split("__")[0] for n in source}),
        samples=len({n.split("__")[0] for n in tips}),
        secondary=sum(n.endswith("__copyB") for n in source),
        kept_secondary=sum(n.endswith("__copyB") for n in tips),
        testable=int(bool(clades)),
    )
    report = json.loads((folder / "filtered.adaptive.json").read_bytes())
    selected = report["selected"]
    if (
        _digest(folder / "filtered.nt.fa")
        != report["candidates"][selected]["nt_sha256"]
    ):
        raise ValueError(f"Stale primary {folder}")
    retained_truth = dict(truth, sites={n: truth["sites"][n] for n in tips})
    # Quantify true insertion pairs available to recover without realigning.
    # This diagnostic uses truth only after the preview choices are frozen.
    path = folder / "filtered.candidates/skip-trimal/filtered.nt.fa"
    expanded = primary
    if selected == "configured":
        if _digest(path) != report["candidates"]["skip-trimal"]["nt_sha256"]:
            raise ValueError(f"Stale insertion source {folder}")
        expanded = _fasta(path)
        if expanded.keys() == primary.keys():
            source_cols = {j: i for i, j in _column_map(raw, expanded).items()}
            if _metrics(
                raw, expanded, retained_truth, lookup, source_columns=source_cols
            )["ambiguous"]:
                raise ValueError(f"Unresolved expanded coordinates in {folder}")
            offered = _insertion_context(expanded, retained_truth, lookup, source_cols)
            for kind in ("multi", "single", "fragment"):
                metadata[kind + "_expanded"] = offered[kind + "_inserted"]
    for kind in ("multi", "single", "fragment"):
        metadata.setdefault(kind + "_expanded", None)
    for mode, msa, audit in _arms(folder, modes):
        cols = None
        if audit.get("preview"):
            cols = _columns(raw, primary, expanded, msa, audit)
        # Include losses to overlap filtering in the secondary end-to-end
        # measure. Main F1 holds the set of observed, retained copies fixed.
        metrics = _metrics(raw, msa, retained_truth, lookup, source_columns=cols)
        if metrics["ambiguous"]:
            raise ValueError(f"Ambiguous source coordinates {folder} {mode}")
        if cols is None:
            cols = {j: i for i, j in _column_map(raw, msa).items()}
        context = _insertion_context(msa, retained_truth, lookup, cols)
        for k in ("inserted", "insertions"):
            if context["multi_" + k] + context["single_" + k] != metrics[k]:
                raise ValueError(f"Inconsistent insertion counts {folder}")
        full = (
            _metrics(raw, msa, truth, lookup, source_columns=cols)
            if len(source) != len(tips)
            else metrics
        )
        status = audit.get("insertion_status", audit.get("status", "primary"))
        if mode.endswith("insertions") and selected == "skip-trimal":
            status = "already_expanded"
        yield (
            dict(
                **metadata,
                arm=mode,
                selected=selected,
                changed=int(msa != primary),
                reason=status,
                codons=len(next(iter(msa.values()))) // 3,
                input_f1=full["f1"],
                **metrics,
                **context,
            ),
            msa,
            expected,
            clades,
            stem_split,
        )


def _score(root, trees, extra=()):
    fits = {}
    arms = {}
    for source in [root, root / "paralog"] if extra else [root]:
        if (source / "design.tsv").exists():
            fits.update(
                {
                    (r["group"], r["arm"]): (source, r)
                    for r in _read(source / "design.tsv")
                }
            )
        arms.update(
            {(r["group"], r["arm"]): r["fit"] for r in _read(source / "arms.tsv")}
        )
    rows = []
    for i in range(len(DESIGN)):
        g = f"D{i:03}"
        seen = {}
        for rec, msa, expected, clades, stem_split in _family(
            root / "families" / g, (*MODES, *extra)
        ):
            source, fit = fits[g, arms[g, rec["arm"]]]
            name = fit["orthogroup"]
            path = source / "inputs" / f"{name}.fa"
            if fit["sha256"] != _digest(path) or _fasta(path) != msa:
                raise ValueError(f"Mispaired tree in {g}")
            if trees:
                if path not in seen:
                    seen[path] = _tree(
                        source / "trees/families" / name,
                        path,
                        set(msa),
                        {n: n for n in msa},
                    )
                splits = seen[path]
                if rec["arm"] == "adaptive":
                    baseline = splits
                # Compare against the corresponding original preview as well
                # as the adaptive baseline, holding all other choices fixed.
                seen[rec["arm"]] = splits
                control = (
                    rec["arm"].removeprefix("paralog-")
                    if rec["arm"] in extra
                    else "adaptive"
                )
                rec.update(
                    rf_to_control=len(splits ^ seen[control]),
                    exact=int(splits == expected),
                    split_recall=len(splits & expected) / len(expected),
                    split_total=len(expected),
                    correct=len(expected & splits),
                    rf_to_truth=len(splits ^ expected),
                    rf_to_baseline=len(splits ^ baseline),
                    full_duplication=int(
                        bool(clades) and clades <= splits and stem_split in splits
                    ),
                    both_clades=int(bool(clades) and clades <= splits),
                )
            rows.append(rec)
    return rows


def _summarize(root, trees, extra=()):
    rows = _score(root, trees, extra)
    base = {r["group"]: r for r in rows if r["arm"] == "adaptive"}
    strata = {
        "all": lambda r: True,
        "complete": lambda r: not r["missing"] and not r["fragmented"],
        "missing_only": lambda r: r["missing"] and not r["fragmented"],
        "fragments_only": lambda r: not r["missing"] and r["fragmented"],
        "both": lambda r: r["missing"] and r["fragmented"],
        "artifact": lambda r: r["artifact"],
        "no_artifact": lambda r: not r["artifact"],
        "four": lambda r: r["depth"] == 4,
        "eight": lambda r: r["depth"] == 8,
    }
    summary = []
    for group, include in strata.items():
        for arm in ("adaptive", *MODES, *extra):
            sample = [r for r in rows if r["arm"] == arm and include(r)]
            item = dict(stratum=group, arm=arm, n=len(sample))
            means = ["f1", "input_f1", "precision", "recall", "fast_recall"]
            totals = [
                "changed",
                "tp",
                "fp",
                "foreign",
                "inserted",
                "insertions",
                "offered",
                "retained",
                "fragments",
                "retained_fragments",
                "secondary",
                "kept_secondary",
                "multi_insertions",
                "multi_inserted",
                "single_insertions",
                "single_inserted",
                "fragment_insertions",
                "fragment_inserted",
                "testable",
            ]
            comparisons = ["f1"]
            if trees:
                means += ["split_recall", "rf_to_truth"]
                totals += [
                    "full_duplication",
                    "both_clades",
                    "exact",
                    "correct",
                    "split_total",
                ]
                comparisons += ["split_recall", "exact"]
                item["different_trees"] = sum(r["rf_to_baseline"] > 0 for r in sample)
            item.update({k: mean(r[k] for r in sample) for k in means})
            item.update({k: sum(r[k] for r in sample) for k in totals})
            for k in comparisons:
                deltas = [r[k] - base[r["group"]][k] for r in sample]
                item[k + "_wins"] = sum(x > 0 for x in deltas)
                item[k + "_losses"] = sum(x < 0 for x in deltas)
                item[k + "_low"], item[k + "_high"] = (
                    _interval(deltas) if group == "all" else ("", "")
                )
            summary.append(item)
    if extra:
        root = root / "paralog"
    prefix = "final" if trees else "alignment"
    opportunities = []
    for r in rows:
        if not r["arm"].endswith("insertions") or r["multi_expanded"] is None:
            continue
        b = base[r["group"]]
        for kind in ("multi", "single", "fragment"):
            prev = b[kind + "_inserted"]
            opportunities.append(
                dict(
                    group=r["group"],
                    arm=r["arm"],
                    category=kind,
                    primary=prev,
                    expanded=r[kind + "_expanded"],
                    preview=r[kind + "_inserted"],
                    available=r[kind + "_expanded"] - prev,
                    recovered=r[kind + "_inserted"] - prev,
                )
            )
    if opportunities:
        _tsv(root / f"{prefix}-opportunities.tsv", opportunities)
    _tsv(root / f"{prefix}-families.tsv", rows)
    _tsv(root / f"{prefix}-summary.tsv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--trees", action="store_true")
    parser.add_argument("--paralogs", action="store_true")
    args = parser.parse_args()
    if args.paralogs:
        from .paralog_panel import EXTRA

        _summarize(args.root, args.trees, EXTRA)
    else:
        _summarize(args.root, args.trees)
