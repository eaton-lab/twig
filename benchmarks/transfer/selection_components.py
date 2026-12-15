"""Test a split-only product on two independent simulation panels, preserving the primary."""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np

from .placement import _fasta
from .score import _read
from .selection_grid import _check, _crossfit, _paired, _rank
from .selection_panel import _write
from .selection_partners import CLADES, _coordinates
from .simulate import _digest, _tsv


def _components(cells, lineage, partner):
    """Preserve every within-lineage and independently supported link transitively."""
    groups = []
    for cell in cells:
        connected = []
        separate = []
        for group in groups:
            if any(
                lineage[cell[0]] == lineage[other[0]] or partner[cell] == partner[other]
                for other in group
            ):
                connected.extend(group)
            else:
                separate.append(group)
        groups = [*separate, [cell, *connected]]
    return sorted(groups, key=lambda g: min(partner[x] for x in g))


def _split(primary, joint, source, lineage):
    """Expand only the disputed columns. Never inspect ancestral truth here."""
    cols, _ = _coordinates(primary, source)
    _, partners = _coordinates(joint, source)
    result = {name: [] for name in sorted(primary)}
    changes = []
    for col in range(len(next(iter(primary.values()))) // 3):
        cells = cols[col]
        groups = _components(cells, lineage, partners)
        # An empty column is preserved even if it has no observed partners.
        for group in groups or [[]]:
            keep = {n for n, _ in group}
            for n in result:
                result[n].append(
                    primary[n][3 * col : 3 * col + 3] if n in keep else "---"
                )
            if len(groups) > 1:
                changes.append(
                    dict(
                        original=col + 1,
                        output=len(result[next(iter(result))]),
                        copies=",".join(sorted(keep)),
                    )
                )
    seqs = {n: "".join(v) for n, v in result.items()}
    _, moved = _coordinates(seqs, source)
    for cells in cols.values():
        for left, right in combinations(cells, 2):
            if moved[left] != moved[right] and (
                lineage[left[0]] == lineage[right[0]]
                or partners[left] == partners[right]
            ):
                raise ValueError("Lost a protected pair")
    return seqs, changes


def _check_budget(summary):
    batches = {r["batch"] for r in summary}
    if len(batches) != 2:
        raise ValueError("Two panels are required")
    for batch in batches:
        by_method = {r["method"]: r for r in summary if r["batch"] == batch}
        candidate = by_method["macse"]
        base = by_method["indels"]
        if float(candidate["eligible_cost"]) > float(base["lost"]) or float(
            candidate["eligible_errors"]
        ) <= float(base["errors_found"]):
            raise ValueError(
                f"Pair evidence insufficient for the fixed action in {batch}"
            )


def _audit(source, truth, local, output):
    """Read ancestry only after constructing the candidate and prove no novel links."""
    original, old = _coordinates(local, source)
    new, _ = _coordinates(output, source)
    costs = Counter()
    for cells in new.values():
        if len({old[c] for c in cells}) > 1:
            raise ValueError("Mixed primary columns")
        for (a, i), (b, j) in combinations(cells, 2):
            x, y = truth["sites"][a][i], truth["sites"][b][j]
            costs["correct" if x == y else "wrong"] += 1
    possible = sum(
        n * (n - 1) // 2
        for n in Counter(v for row in truth["sites"].values() for v in row).values()
    )
    tp, fp = costs["correct"], costs["wrong"]
    return dict(
        columns_in=len(original),
        columns_out=len(new),
        correct=tp,
        wrong=fp,
        possible=possible,
        precision=tp / (tp + fp),
        recall=tp / possible,
        f1=2 * tp / (tp + fp + possible),
    )


def _build(root):
    _check_budget(_read(root / "budget.tsv"))
    dest = root / "separation"
    inputs = dest / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    (inputs / "tree.nwk").write_bytes((root / "inputs/tree.nwk").read_bytes())
    lineage = {tip: key for key, names in CLADES.items() for tip in names.split()}
    checks = {
        Path(path).parts[-3:-1]: digest
        for digest, path in (
            line.split() for line in (root / "codon.sha256").read_text().splitlines()
        )
    }
    records = []
    edits = []
    batches = sorted({r["batch"] for r in _read(root / "assignments.tsv")})
    for b, batch in enumerate(batches):
        base = root.parent / batch
        primary = {
            r["group"]: r for r in _read(base / "busted.tsv") if r["arm"] == "local"
        }
        for row in _read(base / "design.tsv"):
            g = row["group"]
            tag = f"P{b}{g}"
            src = base / "data" / g / "cds.fa"
            old = base / "compare/control" / (g + "-local.fa")
            joint = root / "independent" / batch / g / "codon.nt.fa"
            truth = base / "truth" / (g + ".json")
            if (
                _digest(src) != row["source"]
                or _digest(old) != primary[g]["sha"]
                or _digest(joint) != checks[batch, g]
                or _digest(truth) != row["truth"]
            ):
                raise ValueError(f"Changed input {tag}")
            seqs, local = _fasta(src), _fasta(old)
            result, changes = _split(local, _fasta(joint), seqs, lineage)
            out = inputs / (tag + ".fa")
            _write(out, result)
            metrics = _audit(seqs, json.loads(truth.read_bytes()), local, _fasta(out))
            edits.extend(dict(tag=tag, **e) for e in changes)
            records.append(
                dict(
                    tag=tag,
                    batch=batch,
                    group=g,
                    arm="separation",
                    sha=_digest(out),
                    **metrics,
                )
            )
    if len(records) != 384 or len({r["tag"] for r in records}) != len(records):
        raise ValueError("Incomplete set of cases")
    _tsv(dest / "cases.tsv", records)
    _tsv(dest / "changes.tsv", edits)
    (dest / "tasks.tsv").write_text(
        "".join(f"baseline\t{r['tag']}\t{r['sha']}\n" for r in records)
    )
    for b in batches:
        subset = [r for r in records if r["batch"] == b]
        print(
            b,
            len(subset),
            {k: mean(r[k] for r in subset) for k in ["precision", "recall", "f1"]},
        )


def _report(root):
    """Pair the new action against each prior alignment without filtering on significance."""
    dest = root / "separation"
    tree = (
        (dest / "inputs/tree.nwk")
        .read_text()
        .strip()
        .rstrip(";")
        .replace("{Test}", "")
        .replace("{Reference}", "")
    )
    cases = _read(dest / "cases.tsv")
    if len({(r["batch"], r["group"]) for r in cases}) != 384 or len(cases) != 384:
        raise ValueError("Missing results")
    source = {
        (b, r["group"], r["arm"]): r
        for b in {r["batch"] for r in cases}
        for r in _read(root.parent / b / "busted.tsv")
    }
    data = []
    for case in cases:
        batch, g = case["batch"], case["group"]
        if _digest(dest / "inputs" / (case["tag"] + ".fa")) != case["sha"]:
            raise ValueError(f"Candidate changed {case['tag']}")
        fit = _check(dest, case, "baseline", tree, int(case["columns_out"]))
        oracle = source[batch, g, "oracle"]
        data.append(
            dict(
                **case,
                **{k: oracle[k] for k in ("panel", "regime", "challenge")},
                stock_oracle=int(oracle["call"]),
                **{k: v for k, v in fit.items() if k != "tag"},
            )
        )
    _crossfit(data)
    _tsv(dest / "fits.tsv", data)
    transitions = []
    rng = np.random.default_rng(517117)
    for against in ("oracle", "local", "indels", "realign_mask"):
        paired = [source[r["batch"], r["group"], against] for r in data]
        for stat in (
            "precision",
            "recall",
            "f1",
            "false",
            "weak",
            "strong",
            "relaxed",
            "strict",
        ):
            delta = []
            for old, r in zip(paired, data):
                if stat in ("precision", "recall", "f1"):
                    delta.append(float(r[stat]) - float(old[stat]))
                    continue
                group = (
                    r["panel"]
                    if r["regime"] == "positive"
                    else "relaxed"
                    if r["regime"] == "relaxed"
                    else "strict"
                )
                if stat == group or (
                    stat == "false" and group in ("relaxed", "strict")
                ):
                    delta.append(int(r["call"]) - int(old["call"]))
            transitions.append(
                dict(
                    against=against,
                    stat=stat,
                    n=len(delta),
                    decreased=sum(x < 0 for x in delta),
                    increased=sum(x > 0 for x in delta),
                    **_paired(delta, rng),
                )
            )
    _tsv(dest / "transitions.tsv", transitions)
    summary = []
    for b in ["both", *sorted({r["batch"] for r in cases})]:
        rows = [r for r in data if b == "both" or b == r["batch"]]
        weak = [r for r in rows if r["regime"] == "positive" and r["panel"] == "weak"]
        null = [r for r in rows if r["regime"] != "positive"]
        summary.append(
            dict(
                batch=b,
                n=len(rows),
                precision=mean(float(r["precision"]) for r in rows),
                recall=mean(float(r["recall"]) for r in rows),
                f1=mean(float(r["f1"]) for r in rows),
                strict=sum(r["call"] for r in null if r["regime"] != "relaxed"),
                relaxed=sum(r["call"] for r in null if r["regime"] == "relaxed"),
                negative=sum(r["call"] for r in null),
                strong=sum(
                    r["call"]
                    for r in rows
                    if r["panel"] == "strong" and r["regime"] == "positive"
                ),
                weak=sum(r["call"] for r in weak),
                stock_weak_shared=sum(r["call"] * r["stock_oracle"] for r in weak),
                weak_auc=_rank(rows),
                cv_negative=sum(r["heldout_call"] for r in null),
                cv_weak=sum(r["heldout_call"] for r in weak),
                warnings=sum(r["numerical_warning"] for r in rows),
            )
        )
    _tsv(dest / "summary.tsv", summary)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    if args.report:
        _report(args.root)
    else:
        _build(args.root)


if __name__ == "__main__":
    _main()
