"""Check residue disagreement and true paralog membership on newly added sites."""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import mean

from twig.locus.annotation import _TABLE

from .duplication_panel import DESIGN
from .homology_results import _columns
from .indel_results import _ancestry, _interval
from .placement import _fasta
from .simulate import _tsv
from .score import _read


def _connected(rows, interval):
    """Retrospective check for disjoint groups of internally similar carriers."""
    names = interval["copies"]
    first, last = interval["start"] - 1, interval["end"]
    size = last - first
    groups = {n: {n} for n in names}
    for a, b in combinations(names, 2):
        x, y = (rows[n][3 * first : 3 * last] for n in (a, b))
        same = sum(
            _TABLE[x[i : i + 3]] == _TABLE[y[i : i + 3]] for i in range(0, len(x), 3)
        )
        matches = sum(m == n for m, n in zip(x, y))
        # Apply the original sequence identity thresholds, then check that
        # support connects the entire group rather than isolated pairs.
        if same >= 0.65 * size and matches >= 3 * size * (1 if size == 1 else 0.72):
            joined = groups[a] | groups[b]
            for n in joined:
                groups[n] = joined
    return len(groups[names[0]]) == len(names)


def _pair_type(a, b):
    if a == b:
        return "identical"
    return "synonymous" if _TABLE[a] == _TABLE[b] else "aa_difference"


def _codons(folder):
    """Score only new positions with the candidate interval withheld from flank matching."""
    truth = json.loads((folder / "truth.json").read_bytes())
    raw = _fasta(folder / "aligned.nt.fa")
    primary = _fasta(folder / "filtered.nt.fa")
    lookup = _ancestry(raw, truth["sites"])
    original = set()
    for mode in ("insertions", "paralog-insertions"):
        record = json.loads((folder / mode / "audit.json").read_bytes())
        audit = record["audit"]
        if not record["trial"]:
            if original:
                raise ValueError("Lost previous insertions")
            continue
        expanded = _fasta(folder / "filtered.candidates/skip-trimal/filtered.nt.fa")
        output = _fasta(folder / mode / "filtered.nt.fa")
        coords = _columns(raw, primary, expanded, output, audit)
        support = {}
        for interval in audit["insertions"]:
            connected = _connected(expanded, interval)
            for k in range(interval["start"], interval["end"] + 1):
                support[k] = int(connected)
        # Work in raw coordinates. Earlier insertions shift output indices.
        added = {
            coords[j]: j
            for j, (source, k) in enumerate(audit["columns"], 1)
            if source == "skip-trimal"
        }
        if not original <= added.keys():
            raise ValueError("Old preview is not nested")
        for i, j in added.items():
            if i in original:
                continue
            codons = {
                n: s[3 * j - 3 : 3 * j]
                for n, s in output.items()
                if s[3 * j - 3 : 3 * j] != "---"
            }
            for a, b in combinations(sorted(codons), 2):
                x, y = lookup[a, i], lookup[b, i]
                same = x == y and x >= 0
                # Only post-duplication descendants have a labelled daughter.
                stem = truth["duplication"]["stem"]
                both = a[0] in stem and b[0] in stem
                cross = both and a.endswith("copyB") != b.endswith("copyB")
                yield dict(
                    group=folder.name,
                    mode=mode,
                    raw_codon=i,
                    connected=support[audit["columns"][j - 1][1]],
                    left=a,
                    right=b,
                    homologous=int(same),
                    inserted=int(same and x >= truth["root_size"]),
                    category=_pair_type(codons[a], codons[b]),
                    within_duplicate_clade=int(both),
                    opposite_daughters=int(cross),
                )
        original = set(added)


def _report(root, trees):
    path = root / "paralog"
    prefix = "final" if trees else "alignment"
    data = {(r["group"], r["arm"]): r for r in _read(path / f"{prefix}-families.tsv")}
    rows = []
    changes = []
    for index in range(len(DESIGN)):
        group = f"D{index:03}"
        results = list(_codons(root / "families" / group))
        rows.extend(results)
        for mode, control in (
            ("insertions", "adaptive"),
            ("paralog-insertions", "insertions"),
            ("blocks", "adaptive"),
            ("paralog-blocks", "blocks"),
        ):
            a, b = data[group, mode], data[group, control]
            delta = {
                key: int(a[key]) - int(b[key])
                for key in ("tp", "fp", "inserted", "multi_inserted", "codons")
            }
            delta["f1"] = float(a["f1"]) - float(b["f1"])
            if trees:
                for key in (
                    "exact",
                    "both_clades",
                    "full_duplication",
                    "correct",
                    "split_recall",
                ):
                    delta[key] = float(a[key]) - float(b[key])
                delta["topology_changed"] = int(int(a["rf_to_control"]) > 0)
            if mode.endswith("insertions"):
                edit = [r for r in results if r["mode"] == mode]
                if (
                    sum(r["homologous"] for r in edit) != delta["tp"]
                    or len(edit) != delta["tp"] + delta["fp"]
                ):
                    raise ValueError(f"Pair ledger disagreement {group}")
            changes.append(dict(group=group, mode=mode, control=control, **delta))
    _tsv(path / "added-pairs.tsv", rows)
    _tsv(path / f"{prefix}-changes.tsv", changes)
    for mode in ("insertions", "paralog-insertions"):
        pairs = [r for r in rows if r["mode"] == mode]
        print(mode, Counter((r["homologous"], r["category"]) for r in pairs))
        print(
            "within duplicated clade",
            sum(r["within_duplicate_clade"] for r in pairs),
            "opposite daughters",
            sum(r["opposite_daughters"] for r in pairs),
        )
        values = [r["f1"] for r in changes if r["mode"] == mode]
        print(
            "paired mean / interval",
            mean(values),
            _interval(values),
            "wins and losses",
            sum(x > 0 for x in values),
            sum(x < 0 for x in values),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--trees", action="store_true")
    args = parser.parse_args()
    _report(args.root, args.trees)
