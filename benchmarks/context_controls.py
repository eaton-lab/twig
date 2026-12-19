"""Audit family previews and calibrate their interpretation with labelled controls."""

import argparse
import csv
import gzip
import json
import random
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import family_context as bench
from twig.locus.annotation import _translate, _unique_fasta
from twig.utils import TwigError

_METHODS = ("whole", "low", "high", "context", "guide")


def _rows(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def _controls(dna, key, rate):
    """Plant a duplication followed by divergence, deletions and a displaced copy."""
    rng = random.Random(key)
    codons = [dna[i : i + 3] for i in range(0, len(dna), 3)]

    def mutate(source, fraction):
        copy = list(source)
        for i in rng.sample(range(len(copy)), round(fraction * len(copy))):
            while True:
                alt = "".join(rng.choices("ACGT", k=3))
                if _translate(alt) not in ("*", _translate(copy[i])):
                    copy[i] = alt
                    break
        return copy

    origins = [codons, mutate(codons, rate)]
    data = {}
    positions = {}
    loci = {}
    truth = {}
    donor = None
    for i in range(17):
        # The extra copy derives from lineage A of assembly 1. It has no
        # shared neighborhood and is absent from anchor-based truth labels.
        group = i % 2
        name = f"T{i//2 if i<16 else 7}__m{rng.randrange(100000000)}"
        tip = mutate(origins[group] if i < 16 else donor, 0.13 if i < 16 else 0.04)
        if i == 2:
            donor = list(tip)
        pos = list(range(len(tip)))
        if i % 4 == 0 and i < 16:
            start = rng.randrange(20, len(pos) - 20)
            del pos[start : start + 9]
        if i in (6, 7):
            pos = pos[15:-15]
        data[name] = "".join(tip[j] for j in pos)
        truth[name] = group
        positions[name] = pos
        # Only half the samples retain both flanks. The distal ring is never
        # used in the control because the generating lineage is known.
        anchors = {f"a{group}": -1, f"b{group}": 2} if i // 2 in (0, 1, 4, 5) else {}
        loci[name] = ((name.split("__")[0], "C", name), anchors, {})
    return data, loci, positions, truth


def _score(folder, positions, truth):
    ids = {r["idx"]: r["protein"] for r in _rows(folder / "members.tsv")}
    names = list(positions)
    for method in _METHODS:
        groups = {}
        index = {}
        with gzip.open(folder / f"{method}.nt.fa.gz", "rt") as stream:
            for line in stream:
                if line.startswith(">"):
                    block, k = line.strip()[1:].split("|")
                    name = ids[k]
                    groups[name] = block
                else:
                    s = line.strip()
                    # Measure true pairwise codon placements independently
                    # of DIAMOND. A severed pair contributes no correct sites.
                    columns = [
                        i for i in range(len(s) // 3) if s[3 * i : 3 * i + 3] != "---"
                    ]
                    index[name] = dict(zip(positions[name], columns, strict=True))
        counts = Counter(
            dict(
                same=0,
                preserved=0,
                distinct=0,
                separated=0,
                correct=0,
                placed=0,
                total=0,
            )
        )
        for a, b in combinations(names, 2):
            together = a in groups and b in groups and groups[a] == groups[b]
            if truth[a] != truth[b]:
                counts["distinct"] += 1
                counts["separated"] += int(a in groups and b in groups and not together)
                continue
            counts["same"] += 1
            counts["preserved"] += int(together)
            sites = set(positions[a]) & set(positions[b])
            counts["total"] += len(sites)
            if together:
                counts["placed"] += len(sites)
                counts["correct"] += sum(index[a][k] == index[b][k] for k in sites)
        yield dict(
            method=method,
            rows=len(index),
            displaced=int(
                names[2] in groups and groups[names[2]] == groups.get(names[-1])
            ),
            **counts,
        )


def _audit(root, out, simulate):
    summary = json.loads((root / "report.json").read_text())
    paths = {r["family"]: r for r in _rows(root / "inputs.tsv")}
    evidence = []
    controls = []
    for g in summary["families"]:
        folder = root / g
        members = list(_rows(folder / "members.tsv"))
        ids = {r["idx"]: r for r in members if r["idx"]}
        samples = {i: r["protein"].split("__")[0] for i, r in ids.items()}
        supported = {m: defaultdict(set) for m in _METHODS}
        for r in _rows(folder / "links.tsv"):
            if r["outer"] != "True":
                continue
            for m in _METHODS:
                if r[m] == "True":
                    supported[m][ids[r["i"]][m]].update(
                        (samples[r["i"]], samples[r["j"]])
                    )
        counts = Counter(r["state"] for r in members)
        for m in _METHODS:
            # Two separate blocks must each have distal bracket support
            # for at least three of the same samples to count as parallel groups.
            blocks = defaultdict(set)
            for i, row in ids.items():
                if row[m]:
                    blocks[row[m]].add(samples[i])
            parallel = sum(
                len(a & b) >= 3 for a, b in combinations(supported[m].values(), 2)
            )
            evidence.append(
                dict(
                    family=g,
                    method=m,
                    parallel_pairs=parallel if simulate else "NA",
                    under_three=sum(
                        0 < len(blocks[row[m]]) < 3 for row in ids.values() if row[m]
                    ),
                    unplaced=sum(not row[m] for row in ids.values()),
                    ineligible=counts["ineligible_cds"],
                    isoforms=counts["alternate_isoform"],
                    capped=counts["over_cap"],
                )
            )
        if not simulate:
            continue
        inp = paths[g]
        raw = bench._checked(Path(inp["path"]), inp["sha256"])
        # Freeze the template before looking at any predicted split.
        seqs = {name.split()[0]: s.upper() for name, s in _unique_fasta(raw)}
        valid = sorted(
            row["protein"] for row in ids.values() if len(seqs[row["protein"]]) >= 363
        )
        dna = seqs[valid[0]][:360]
        for rate in (0.10, 0.40):
            key = f"{g}-{int(rate*100)}"
            data, loci, pos, truth = _controls(dna, key, rate)
            path = out / f"{key}.fa"
            path.write_text("".join(f">{n}\n{s}\n" for n, s in data.items()))
            bench._LOCI = loci
            bench._one((key, path, bench.digest_file(path), out, True, None, True))
            for row in _score(out / key, pos, truth):
                controls.append(dict(family=g, rate=rate, template=valid[0], **row))
    bench._table(out / ("genomes.tsv" if simulate else "transcripts.tsv"), evidence)
    if simulate:
        bench._table(out / "controls.tsv", controls)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genomes", type=Path, required=True)
    parser.add_argument("--rna", type=Path, required=True)
    parser.add_argument("-o", type=Path, required=True)
    args = parser.parse_args()
    if any(
        args.o.resolve().is_relative_to(p.resolve()) for p in (args.genomes, args.rna)
    ):
        raise TwigError("Use a fresh sibling directory")
    args.o.mkdir()
    _audit(args.rna, args.o, False)
    _audit(args.genomes, args.o, True)


if __name__ == "__main__":
    _main()
