"""Independent checks on the synthetic annotation, sampling and answer key."""

import argparse
import gzip
import json
from collections import defaultdict
from pathlib import Path

import toytree
from twig.locus.annotation import _translate

from .history import SCENARIOS, SAMPLES
from .placement import _fasta
from .score import _read
from .simulate import _digest


def _require(ok, what):
    if not ok:
        raise ValueError(what)


def _check(data):
    receipt = json.loads((data / "dataset.json").read_text())
    for file, sha in receipt["sha256"].items():
        _require(_digest(data / file) == sha, file)
    copies = _read(data / "truth/copies.tsv")
    lookup = {r["protein"]: r for r in copies}
    _require(len(lookup) == len(copies) == receipt["proteins"], "Repeated copy")
    with gzip.open(data / "truth/sites.jsonl.gz", "rt") as f:
        positions = dict(map(json.loads, f))
    _require(positions.keys() == lookup.keys(), "Site inventory differs")
    seen = set()
    samples = _read(data / "inputs/samples.tsv")
    _require(tuple(s["assembly"] for s in samples) == SAMPLES, "Assembly roster")
    for s in samples:
        assembly = s["assembly"]
        seq, cds, pep = (
            _fasta(data / "inputs" / s[k]) for k in ("genome", "cds", "pep")
        )
        genes = {}
        parents = {}
        records = {}
        with (data / "inputs" / s["gff"]).open() as f:
            for line in f:
                if line.startswith("#"):
                    continue
                chrom, _, kind, a, b, _, strand, phase, attrs = line.rstrip().split(
                    "\t"
                )
                attrs = dict(i.split("=", 1) for i in attrs.split(";"))
                a = int(a) - 1
                b = int(b)
                _require(
                    strand == "+" and 0 <= a < b <= len(seq[chrom]), "feature span"
                )
                if kind == "gene":
                    _require(attrs["ID"] not in genes, "Repeated gene")
                    genes[attrs["ID"]] = a, b
                elif kind == "mRNA":
                    lo, hi = genes[attrs["Parent"]]
                    _require(
                        lo <= a < b <= hi and attrs["ID"] not in parents, "Parent span"
                    )
                    parents[attrs["ID"]] = attrs["Parent"], a, b
                elif kind == "CDS":
                    name = attrs["Parent"]
                    _require(
                        phase == "0"
                        and name not in records
                        and parents[name][1:] == (a, b),
                        "CDS coordinates",
                    )
                    records[name] = seq[chrom][a:b]
        _require(
            records == cds and records.keys() == pep.keys() == parents.keys(),
            f"{assembly} GFF extraction",
        )
        for name, seq in cds.items():
            pid = assembly + "__" + name
            c = lookup[pid]
            _require(
                pid not in seen
                and c["gene"] == parents[name][0]
                and c["assembly"] == assembly,
                "Bad parent",
            )
            seen.add(pid)
            _require(
                pep[name] == _translate(seq) and "*" not in pep[name],
                "Translation mismatch",
            )
            ids = positions[pid]
            _require(
                len(ids) == len(pep[name]) == int(c["length"])
                and len({k for k in ids if k >= 0}) == sum(k >= 0 for k in ids),
                "Bad site map",
            )
            _require(min(ids) >= -1, "Invalid site ID")
            if c["isoform"] != "1":
                _require(
                    positions[assembly + "__" + c["gene"] + ".1"][-len(ids) :] == ids,
                    "Bad isoform",
                )
    _require(seen == set(lookup), "Missing sequence")
    by_family = defaultdict(set)
    for c in copies:
        if c["isoform"] == "1":
            by_family[c["family"]].add(c["protein"])
    histories = _read(data / "truth/families.tsv")
    _require(len(histories) == len(by_family) == receipt["families"], "Family count")
    strata = defaultdict(set)
    for h in histories:
        fid = h["family"]
        strata[h["scenario"], h["regime"]].add(int(h["replicate"]))
        tips = by_family.pop(fid)
        t = toytree.tree(h["gene_tree"])
        _require(
            t.ntips == len(tips) and set(t.get_tip_labels()) == tips,
            "Gene tree inventory",
        )
        _require(
            all(abs(n.height) < 1e-8 for n in t[: t.ntips]),
            "Gene tree is not ultrametric",
        )
        nodes = json.loads(h["nodes"])
        for i, node in enumerate(nodes):
            if i:
                _require(
                    node["parent"] < i and nodes[node["parent"]]["age"] > node["age"],
                    "Backwards event",
                )
        events = json.loads(h["events"])
        transfers = [e for e in events if e["event"] == "transfer"]
        _require(len(transfers) == int(h["transfer"]), "Incorrect gain count")
        leaves = {(lookup[n]["assembly"], lookup[n]["locus"]) for n in tips}
        _require(
            leaves == {(n["branch"], n["locus"]) for n in nodes if n["event"] == "tip"},
            "History tips",
        )
        _require(
            all(
                (e["branch"], e["locus"]) not in leaves
                for e in events
                if e["event"] == "loss"
            ),
            "Lost locus retained",
        )
        acquired = {assembly for assembly, locus in leaves if locus == "X"}
        if transfers:
            descendants = (
                {h["focal"], h["sister"]}
                if h["scenario"] == "ancestral"
                else {h["focal"]}
            )
            _require(
                acquired == descendants and (h["donor"], "A") in leaves,
                "Incorrect transfer descendants",
            )
            _require(
                ((h["focal"], "A") in leaves) == (h["scenario"] != "replacement"),
                "Replacement status",
            )
        else:
            _require(not acquired, "Transfer in a negative control")
    _require(
        all(
            strata[s, r] == set(range(receipt["repeats"]))
            for s in SCENARIOS
            for r in receipt["regimes"]
        ),
        "Unbalanced design",
    )
    return dict(
        samples=len(samples),
        proteins=len(copies),
        histories=len(histories),
        gains=sum(int(h["transfer"]) for h in histories),
    )


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    args = parser.parse_args()
    print(json.dumps(_check(args.data)))


if __name__ == "__main__":
    _main()
