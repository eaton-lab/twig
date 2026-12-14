"""Score codon previews without using ancestral labels for any proposed change."""

import argparse
import json
from pathlib import Path
from statistics import mean

from twig.seqlab.codon_confidence import MODES

from .indel_results import _ancestry, _interval
from .placement import _column_map, _fasta
from .score import _read
from .selection_calls import _validate, _summarize, _read_fit
from .selection_results import _scores
from .simulate import _digest, _tsv

ARMS = ("oracle", "adaptive", *MODES)


def _project(rows, primary, mapping, original, ancestry):
    """Map each copy separately, treating NNN as missing in positional scores."""
    lookup = {}
    for n, seq in rows.items():
        if len(mapping[n]) * 3 != len(seq):
            raise ValueError(n)
        previous = 0
        for j, src in enumerate(mapping[n], 1):
            codon = seq[3 * j - 3 : 3 * j]
            if src is None:
                if codon != "---":
                    raise ValueError("Untracked residue")
                continue
            if src <= previous:
                raise ValueError("Reordered or duplicated residue")
            previous = src
            if codon == "NNN":
                continue
            if codon != primary[n][3 * src - 3 : 3 * src] or codon == "---":
                raise ValueError("Wrong residue")
            lookup[n, j] = ancestry[n, original[src]]
    return lookup


def _alignments(root, dest):
    table = {(r["group"], r["arm"]): r for r in _read(root / "alignment-families.tsv")}
    ledger = {(g, a): f for g, a, f in json.loads((dest / "ledger.json").read_bytes())}
    for src in _read(root / "sources.tsv"):
        g = src["group"]
        folder = root / g
        raw = _fasta(folder / "aligned.nt.fa")
        primary = _fasta(folder / "filtered.nt.fa")
        if _digest(folder / "truth.json") != src["truth"]:
            raise ValueError("Truth mismatch")
        truth = json.loads((folder / "truth.json").read_bytes())
        original = {j: i for i, j in _column_map(raw, primary).items()}
        ancestry = _ancestry(raw, truth["sites"])
        for arm in ARMS:
            base = table[g, arm if arm == "oracle" else "adaptive"]
            possible = int(base["possible"])
            if arm in MODES:
                fit = ledger[g, arm]
                path = dest / g / arm
                audit = json.loads((path / "audit.json").read_bytes())
                changed = audit["status"] == "advisory"
                rows = _fasta(path / "filtered.nt.fa") if changed else primary
                if changed:
                    lookup = _project(
                        rows, primary, audit["primary_by_copy"], original, ancestry
                    )
                    clean = {n: s.replace("NNN", "---") for n, s in rows.items()}
                    stats = _scores(
                        clean,
                        {
                            i: i
                            for i in range(1, len(next(iter(rows.values()))) // 3 + 1)
                        },
                        lookup,
                        truth["root_size"],
                    )
                else:
                    stats = base
            else:
                fit = arm
                rows = _fasta(folder / "oracle.fa") if arm == "oracle" else primary
                stats = base
            if fit in MODES and rows != _fasta(dest / "inputs" / f"{g}-{fit}.fa"):
                raise ValueError("Fit mismatch")
            if fit == "adaptive" and rows != primary:
                raise ValueError("Changed reuse")
            tp, fp = int(stats["true"]), int(stats["false"])
            yield dict(
                group=g,
                arm=arm,
                fit=fit,
                regime=base["regime"],
                codons=len(next(iter(rows.values()))) // 3,
                collision=int(base["collision"]),
                fragmented=int(base["fragmented"]),
                true=tp,
                false=fp,
                false_aa_difference=int(stats["false_aa_difference"]),
                true_aa_difference=int(stats["true_aa_difference"]),
                precision=tp / (tp + fp),
                recall=tp / possible,
                f1=2 * tp / (tp + fp + possible),
            )


def _summary(dest, rows):
    _tsv(dest / "alignment-families.tsv", rows)
    base = {r["group"]: r for r in rows if r["arm"] == "adaptive"}
    totals = []
    for arm in ARMS:
        rr = [r for r in rows if r["arm"] == arm]
        delta = [r["f1"] - base[r["group"]]["f1"] for r in rr]
        lo, hi = _interval(delta)
        totals.append(
            dict(
                arm=arm,
                n=len(rr),
                changed=sum(r["fit"] != "adaptive" for r in rr),
                improved=sum(v > 0 for v in delta),
                worse=sum(v < 0 for v in delta),
                **{k: mean(r[k] for r in rr) for k in ("precision", "recall", "f1")},
                delta=mean(delta),
                low=lo,
                high=hi,
                **{
                    k: sum(r[k] for r in rr)
                    for k in (
                        "true",
                        "false",
                        "true_aa_difference",
                        "false_aa_difference",
                    )
                },
            )
        )
    _tsv(dest / "alignment-summary.tsv", totals)


def _fit(batch, tag, method):
    work = batch / "results" / tag / method
    sha, path = (work / "done").read_text().split()
    if path not in ("result.json", "retry/result.json") or _digest(work / path) != sha:
        raise ValueError(work)
    return (
        json.loads((work / path).read_bytes()),
        "brain/" + batch.name + ("/retry" if "/" in path else ""),
        sha,
    )


def _hyphy(root, dest, controls, rows):
    tree = (
        (root / "tree.nwk")
        .read_text()
        .strip()
        .rstrip(";")
        .replace("{Reference}", "")
        .replace("{Test}", "")
    )
    panel = json.loads((root / "panel.json").read_bytes())
    batches = [dest, controls] if controls else [dest]
    for batch in batches:
        if _digest(batch / "tree.nwk") != _digest(root / "tree.nwk"):
            raise ValueError("Changed topology")
        for line in (batch / "tasks.tsv").read_text().splitlines():
            tag, method, sha = line.split()
            if _digest(batch / "inputs" / (tag + ".fa")) != sha:
                raise ValueError(tag)
    if not controls:
        old = {
            (g, m): sha
            for g, m, sha in (
                line.split()
                for line in (root / "burg/tasks.tsv").read_text().splitlines()
            )
        }
    calls = []
    for r in rows:
        g = r["group"]
        fit = r["fit"]
        tag = g + "-" + fit
        for method in ("busted", "relax"):
            if method == "relax" and r["regime"] == "positive":
                continue
            if fit in MODES:
                data, host, sha = _fit(dest, tag, method)
            elif controls:
                src = root / g / ("oracle.fa" if fit == "oracle" else "filtered.nt.fa")
                if _fasta(src) != _fasta(controls / "inputs" / (tag + ".fa")):
                    raise ValueError("Wrong baseline")
                data, host, sha = _fit(controls, tag, method)
            else:
                data, host, sha = _read_fit(
                    root, root / "brain", dict(r, arm=fit), method, old
                )
            values = _validate(data, method, r["codons"], tree)
            k, low, high = panel["profiles"][
                "control" if r["regime"] == "null" else r["regime"]
            ]
            calls.append(
                dict(
                    group=g,
                    arm=r["arm"],
                    fit=fit,
                    regime=r["regime"],
                    method=method,
                    host=host,
                    sha256=sha,
                    expected_k=k,
                    expected_omega=0.8 * low + 0.2 * high,
                    **values,
                )
            )
    _summarize(dest, calls, ARMS, ("oracle", "adaptive", "local-realign"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--controls", type=Path)
    parser.add_argument("--hyphy", action="store_true")
    args = parser.parse_args()
    rows = list(_alignments(args.source, args.dest))
    _summary(args.dest, rows)
    if args.hyphy:
        _hyphy(args.source, args.dest, args.controls, rows)
