"""Seeded codon evolution and synthetic observations for the transfer pilot."""

import csv
import gzip
import hashlib
import json
import random
from collections import defaultdict
from itertools import count
from pathlib import Path

from twig.locus.annotation import _TABLE, _translate

from .history import SCENARIOS, SAMPLES, TRANSFER, _edges, _history, _species

# Time is relative to the species root. Rates count proposed single-base
# mutations per codon per unit of time, before purifying selection.
REGIMES = {"near": (0.50, 0.012), "medium": (1.15, 0.03), "deep": (2.15, 0.055)}
SENSE = tuple(sorted(c for c, a in _TABLE.items() if a != "*"))
STEP = {}
for codon in SENSE:
    alternatives = []
    for k, b in enumerate(codon):
        for x in "ACGT":
            if b != x:
                new = codon[:k] + x + codon[k + 1 :]
                alternatives.extend(
                    [new] * (2 if b + x in ("AG", "GA", "TC", "CT") else 1)
                )
    STEP[codon] = alternatives


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rng(*values):
    return random.Random(json.dumps(values))


def _tsv(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def _evolve(tree, rng, size, regime):
    """Evolve sites with inherited rates and uniquely numbered branch insertions."""
    rate, indel = REGIMES[regime]
    serial = count()
    leaves = {}

    def draw():
        return (
            next(serial),
            rng.choice(SENSE),
            rng.choice((0.2, 0.6, 1.0, 2.2)),
            rng.choice((0.08, 0.2, 0.4, 0.8)),
        )

    root = [draw() for _ in range(size)]

    def branch(node, ancestor, time):
        elapsed = time - node.age
        evolved = []
        for idx, triplet, speed, omega in ancestor:
            # Rejected mutations consume time. Waiting times implement
            # a continuous process and permit multiple hits at a site.
            remaining = elapsed * speed * rate * node.rate
            while remaining > 0:
                remaining -= rng.expovariate(1)
                if remaining < 0:
                    break
                new = rng.choice(STEP[triplet])
                if _TABLE[new] == _TABLE[triplet] or (
                    _TABLE[new] != "*" and rng.random() < omega
                ):
                    triplet = new
            evolved.append((idx, triplet, speed, omega))
        # Independent insertions in the same gap have different ancestry.
        remaining = elapsed * indel * len(ancestor)
        while remaining > 0:
            remaining -= rng.expovariate(1)
            if remaining < 0:
                break
            n = min(18, 1 + int(rng.expovariate(0.35)))
            i = rng.randrange(1, len(evolved) - 1)
            if rng.random() < 0.5 and len(evolved) - n > 30:
                del evolved[i : i + n]
            else:
                evolved[i:i] = [draw() for _ in range(n)]
        if node.children:
            for child in node.children:
                branch(child, evolved, node.age)
        else:
            leaves[node.branch, node.locus] = [(i, c) for i, c, _, _ in evolved]

    branch(tree, root, tree.age)
    return leaves


def _observe(seq, kind, rng):
    """Keep true codon IDs for observable sites and mark unrelated sequence -1."""
    seq = seq.copy()
    if kind == "fragment":
        seq = seq[len(seq) // 3 :]
    if kind == "ambiguous":
        i = len(seq) // 2
        seq[i] = (seq[i][0], "NNN")
    if kind == "extension":
        seq.extend((-1, rng.choice(SENSE)) for _ in range(24))
    if kind == "insertion":
        i = len(seq) // 3
        seq[i:i] = [(-1, rng.choice(SENSE)) for _ in range(12)]
    return seq


def _write_sample(root, assembly, items):
    # Randomized gene order is shared by homologous loci across samples,
    # independent of history labels. Isoforms share the same gene coordinates.
    genes = sorted(items, key=lambda row: row[0])
    names = {k: f"{assembly}.{k}" for k in ("pep", "cds", "gff", "genome")}
    with (root / names["pep"]).open("w") as pep, (root / names["cds"]).open(
        "w"
    ) as cds, (root / names["gff"]).open("w") as gff, (root / names["genome"]).open(
        "w"
    ) as genome:
        print("##gff-version 3", file=gff)
        print(">chr1", file=genome)
        start = 1

        def feature(kind, a, b, attributes):
            print(
                "chr1",
                "sim",
                kind,
                a,
                b,
                ".",
                "+",
                0 if kind == "CDS" else ".",
                attributes,
                sep="\t",
                file=gff,
            )

        for _, gene, isoforms in genes:
            full = isoforms[0][1]
            end = start + len(full) - 1
            print(full + "N" * 60, file=genome)
            feature("gene", start, end, "ID=" + gene)
            for name, nt in isoforms:
                if not full.endswith(nt):
                    raise ValueError("Isoform outside gene")
                a = end - len(nt) + 1
                print(f">{name}\n{nt}", file=cds)
                print(f">{name}\n{_translate(nt)}", file=pep)
                feature("mRNA", a, end, f"ID={name};Parent={gene}")
                feature("CDS", a, end, f"Parent={name}")
            start = end + 61
    return dict(assembly=assembly, **names)


def _simulate(out: Path, seed: int, repeats: int):
    if repeats < 2 or repeats % 2:
        raise ValueError("Choose an even replicate count >= 2")
    inputs = out / "inputs"
    truth = out / "truth"
    out.mkdir(parents=True, exist_ok=False)
    inputs.mkdir()
    truth.mkdir()
    genes = defaultdict(list)
    copies = []
    histories = []
    species = _species()
    (truth / "species.nwk").write_text(
        species._newick({(t, "A"): t for t in SAMPLES}) + "\n"
    )
    with (truth / "sites.jsonl.gz").open("wb") as f, gzip.GzipFile(
        fileobj=f, mode="wb", mtime=0
    ) as data:
        for rep in range(repeats):
            for regime in REGIMES:
                for scenario in SCENARIOS:
                    key = (seed, regime, scenario, rep)
                    fid = hashlib.sha256(repr(key).encode()).hexdigest()[:14]
                    tree, events, role = _history(scenario, _rng(*key, "history"))
                    size = _rng(*key, "length").choice((110, 165, 240, 315))
                    leaves = _evolve(tree, _rng(*key, "evolution"), size, regime)
                    labels = {}
                    for (sample, locus), seq in leaves.items():
                        rng = _rng(*key, sample, locus)
                        gene = f"g{rng.getrandbits(60):015x}"
                        # Apply defects to all classes independently of HGT status.
                        kind = rng.choices(
                            [
                                "clean",
                                "fragment",
                                "ambiguous",
                                "extension",
                                "insertion",
                            ],
                            [82, 6, 6, 3, 3],
                        )[0]
                        observed = _observe(seq, kind, rng)
                        variants = [observed]
                        if rng.random() < 0.09:
                            variants.append(observed[max(1, len(observed) // 5) :])
                        isoforms = []
                        labels[sample, locus] = f"{sample}__{gene}.1"
                        for i, variant in enumerate(variants, 1):
                            name = f"{gene}.{i}"
                            pid = f"{sample}__{name}"
                            nt = "".join(s for _, s in variant)
                            isoforms.append((name, nt))
                            copies.append(
                                dict(
                                    protein=pid,
                                    family=fid,
                                    assembly=sample,
                                    gene=gene,
                                    locus=locus,
                                    isoform=i,
                                    observation=kind,
                                    length=len(variant),
                                )
                            )
                            data.write(
                                (
                                    json.dumps(
                                        [pid, [k for k, _ in variant]],
                                        separators=(",", ":"),
                                    )
                                    + "\n"
                                ).encode()
                            )
                        genes[sample].append(
                            (_rng(*key, locus, "order").random(), gene, isoforms)
                        )
                    histories.append(
                        dict(
                            family=fid,
                            replicate=rep,
                            fold="test" if rep % 2 else "train",
                            scenario=scenario,
                            regime=regime,
                            root_codons=size,
                            transfer=int(scenario in TRANSFER),
                            **role,
                            events=json.dumps(events),
                            nodes=json.dumps(list(_edges(tree))),
                            gene_tree=tree._newick(labels),
                        )
                    )
    _tsv(inputs / "samples.tsv", [_write_sample(inputs, t, genes[t]) for t in SAMPLES])
    _tsv(truth / "copies.tsv", copies)
    _tsv(truth / "families.tsv", histories)
    result = dict(
        schema=1,
        seed=seed,
        repeats=repeats,
        families=len(histories),
        proteins=len(copies),
        regimes=REGIMES,
        sha256={
            p.relative_to(out).as_posix(): _digest(p) for p in sorted(out.glob("*/*"))
        },
    )
    (out / "dataset.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {len(histories)} histories and {len(copies)} proteins to {out}")
