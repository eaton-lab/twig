"""Compare adaptive and selection-mask BUSTED calls at true retained positions."""

import argparse
import json
from pathlib import Path

from .indel_results import _ancestry
from .placement import _column_map, _fasta
from .score import _read
from .selection_calls import _validate
from .selection_comparison import _project, _fit
from .selection_panel import _write
from .simulate import _digest, _tsv


def _inputs(root):
    panel = root / "weak"
    out = root / "rematch"
    (out / "inputs").mkdir(parents=True)
    (out / "tree.nwk").write_bytes((panel / "tree.nwk").read_bytes())
    tasks = []
    for r in _read(panel / "sources.tsv"):
        group = r["group"]
        f = panel / group
        path = root / "independent" / group / "selection-mask"
        audit = json.loads((path / "audit.json").read_bytes())
        if audit["status"] != "advisory":
            continue
        truth = json.loads((f / "truth.json").read_bytes())
        raw = _fasta(f / "aligned.nt.fa")
        primary = _fasta(f / "filtered.nt.fa")
        actual = _fasta(path / "filtered.nt.fa")
        sites = _project(
            actual,
            primary,
            audit["primary_by_copy"],
            {j: i for i, j in _column_map(raw, primary).items()},
            _ancestry(raw, truth["sites"]),
        )
        # Reinsert gaps but never recover a residue removed during masking.
        kept = set(sites.values())
        order = [s for s in truth["oracle_order"] if s in kept]
        outrows = {}
        for n, row in actual.items():
            codons = {
                sites[n, j + 1]: row[3 * j : 3 * j + 3]
                for j in range(len(row) // 3)
                if (n, j + 1) in sites
            }
            rebuilt = "".join(codons.get(i, "---") for i in order)
            if rebuilt.replace("-", "") != row.replace("-", ""):
                raise ValueError(group)
            outrows[n] = rebuilt
        if outrows == _fasta(root / "matched/inputs" / (group + ".fa")):
            continue
        target = out / "inputs" / (group + ".fa")
        _write(target, outrows)
        tasks.append(f"{group}\tbusted\t{_digest(target)}\n")
    (out / "tasks.tsv").write_text("".join(tasks))
    print(len(tasks), "additional selection controls")


def _report(root):
    tree = (root / "weak/tree.nwk").read_text()
    topology = tree.strip().rstrip(";").replace("{Test}", "").replace("{Reference}", "")
    known = {}
    for label in ("matched", "rematch"):
        batch = root / label
        if (batch / "tree.nwk").read_text() != tree:
            raise ValueError("Mismatched topology")
        for line in (batch / "tasks.tsv").read_text().splitlines():
            g, m, sha = line.split()
            path = batch / "inputs" / (g + ".fa")
            if sha != _digest(path):
                raise ValueError(g)
            cols = len(next(iter(_fasta(path).values()))) // 3
            data, host, checksum = _fit(batch, g, m)
            known[label, g] = dict(
                host=host, sha256=checksum, **_validate(data, m, cols, topology)
            )
    results = []
    for r in _read(root / "independent/hyphy-families.tsv"):
        if r["method"] != "busted" or r["arm"] not in ("adaptive", "selection-mask"):
            continue
        g = r["group"]
        arm = r["arm"]
        key = (
            ("rematch", g)
            if arm == "selection-mask" and ("rematch", g) in known
            else ("matched", g)
        )
        results.append(
            dict(
                group=g,
                arm=arm,
                regime=r["regime"],
                observed=int(r["call"]),
                **known[key],
            )
        )
    _tsv(root / "matched-comparison.tsv", results)
    for arm in ("adaptive", "selection-mask"):
        for pos in (True, False):
            subset = [
                r
                for r in results
                if r["arm"] == arm and (r["regime"] == "positive") == pos
            ]
            print(
                arm,
                pos,
                len(subset),
                sum(r["observed"] for r in subset),
                sum(r["call"] for r in subset),
                sum(r["observed"] * r["call"] for r in subset),
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--inputs", action="store_true")
    args = p.parse_args()
    (_inputs if args.inputs else _report)(args.root)
