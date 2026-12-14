"""Check positional truth and matched HyPhy results on an independent panel."""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import mean

from .homology_results import _columns
from .indel_results import _ancestry, _interval
from .paralog_codons import _pair_type
from .placement import _column_map, _fasta
from .score import _read
from .selection_panel import MODES
from .simulate import _digest, _tsv

ARMS = ("oracle", "adaptive", *MODES)
FOREGROUND = {"f1", "f2", "f12", "f3", "f4", "f34", "fore"}


def _scores(msa, coords, lookup, root_size):
    """Classify each callable pair using site IDs instead of codon similarity."""
    values = Counter()
    for j in range(1, 1 + len(next(iter(msa.values()))) // 3):
        called = {
            n: s[3 * j - 3 : 3 * j]
            for n, s in msa.items()
            if s[3 * j - 3 : 3 * j] != "---"
        }
        if len(called) < 2:
            continue
        if j not in coords:
            raise ValueError(f"Ambiguous codon {j}")
        sites = {n: lookup[n, coords[j]] for n in called}
        for a, b in combinations(called, 2):
            same = sites[a] == sites[b]
            key = "true" if same else "false"
            values[key] += 1
            values[key + "_" + _pair_type(called[a], called[b])] += 1
            if same and sites[a] >= root_size:
                values["inserted"] += 1
    return {
        k: values[k]
        for k in (
            "true",
            "false",
            "true_identical",
            "true_synonymous",
            "true_aa_difference",
            "false_identical",
            "false_synonymous",
            "false_aa_difference",
            "inserted",
        )
    }


def _families(root):
    for src in _read(root / "sources.tsv"):
        folder = root / src["group"]
        for key, name in [
            ("oracle", "oracle.fa"),
            ("source", "cds.fa"),
            ("truth", "truth.json"),
        ]:
            if _digest(folder / name) != src[key]:
                raise ValueError(f"Changed input {folder}/{name}")
        truth = json.loads((folder / "truth.json").read_bytes())
        raw = _fasta(folder / "aligned.nt.fa")
        source = _fasta(folder / "cds.fa")
        primary = _fasta(folder / "filtered.nt.fa")
        expanded = _fasta(folder / "filtered.candidates/skip-trimal/filtered.nt.fa")
        ancestry = _ancestry(raw, truth["sites"])
        ledger = json.loads((folder / "arms.json").read_bytes())
        if (
            list(ledger) != list(ARMS)
            or {n: s.replace("-", "") for n, s in raw.items()} != source
        ):
            raise ValueError(f"Changed panel {folder}")
        seen = {}
        for arm, info in ledger.items():
            path = folder / info["path"]
            msa = _fasta(path)
            if _digest(path) != info["sha"] or msa.keys() != source.keys():
                raise ValueError(f"Changed matrix {path}")
            fit = seen.setdefault(tuple(sorted(msa.items())), arm)
            if arm == "oracle":
                if {n: s.replace("-", "") for n, s in msa.items()} != source:
                    raise ValueError(f"Oracle does not recover input in {folder}")
                coords = {j: j for j in range(1, len(truth["oracle_order"]) + 1)}
                scores = _scores(
                    msa, coords, _ancestry(msa, truth["sites"]), truth["root_size"]
                )
                if scores["false"]:
                    raise ValueError("Nonhomologous oracle pairs")
                possible = scores["true"]
                insertions = scores["inserted"]
            else:
                if arm == "adaptive" or msa == primary:
                    coords = {j: i for i, j in _column_map(raw, msa).items()}
                else:
                    audit = json.loads((folder / arm / "audit.json").read_bytes())
                    coords = _columns(raw, primary, expanded, msa, audit)
                scores = _scores(msa, coords, ancestry, truth["root_size"])
            tp, fp = scores["true"], scores["false"]
            yield dict(
                group=folder.name,
                regime="null"
                if truth["regime"] in ("control", "purifying")
                else truth["regime"],
                collision=int(truth["collision"]),
                fragmented=int(bool(truth["ends"])),
                arm=arm,
                fit=fit,
                codons=len(next(iter(msa.values()))) // 3,
                possible=possible,
                insertions=insertions,
                precision=tp / (tp + fp),
                recall=tp / possible,
                f1=2 * tp / (tp + fp + possible),
                **scores,
            )


def _alignment_report(root):
    data = list(_families(root))
    _tsv(root / "alignment-families.tsv", data)
    summary = []
    for stratum in ("all", "null", "relaxed", "positive", "collision", "no_collision"):
        for arm in ARMS:
            subset = [
                r
                for r in data
                if r["arm"] == arm
                and stratum
                in (
                    "all",
                    r["regime"],
                    "collision" if r["collision"] else "no_collision",
                )
            ]
            summary.append(
                dict(
                    stratum=stratum,
                    arm=arm,
                    n=len(subset),
                    **{
                        k: mean(r[k] for r in subset)
                        for k in ("precision", "recall", "f1")
                    },
                    **{
                        k: sum(r[k] for r in subset)
                        for k in (
                            "true",
                            "false",
                            "inserted",
                            "insertions",
                            "false_aa_difference",
                            "true_aa_difference",
                            "true_synonymous",
                            "true_identical",
                        )
                    },
                )
            )
    _tsv(root / "alignment-summary.tsv", summary)
    paired = {(r["group"], r["arm"]): r for r in data}
    for arm, base in [(MODES[2], MODES[1]), (MODES[2], "adaptive")]:
        gains = [
            r["f1"] - paired[r["group"], base]["f1"] for r in data if r["arm"] == arm
        ]
        print(
            arm,
            base,
            mean(gains),
            _interval(gains),
            sum(x > 0 for x in gains),
            sum(x < 0 for x in gains),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    _alignment_report(args.root)
