"""Build a separate negative-control panel for lineage sorting and mosaic loci."""

import argparse
import json
from pathlib import Path

import toytree

from .history import SAMPLES, _Node, _species
from .placement import _fasta
from .simulate import _digest, _evolve, _rng, _translate, _tsv
from .trees import _distances, _oracle, _splits


def _coalescent(rng, scale):
    """Trace one lineage per tip backward within each ancestral population."""

    def pool(pop, limit):
        if not pop.children:
            return [_Node(0, pop.branch, "A", "tip")]
        lineages = [gene for child in pop.children for gene in pool(child, pop.age)]
        age = pop.age
        while len(lineages) > 1:
            n = len(lineages)
            age += rng.expovariate(n * (n - 1) / (2 * scale))
            if age >= limit:
                break
            a = lineages.pop(rng.randrange(n))
            b = lineages.pop(rng.randrange(n - 1))
            lineages.append(_Node(age, pop.branch, "A", "coalescence", [a, b]))
        return lineages

    (root,) = pool(_species(), float("inf"))
    return root


def _rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _annotation(out, assembly, seqs, seed):
    """Emit multi-exon plus and minus strand controls with recorded coding phases."""
    rng = _rng(seed, assembly, "annotation")
    order = list(seqs)
    # Preserve some neighborhoods but permute blocks and reverse local order.
    blocks = [order[i : i + 4] for i in range(0, len(order), 4)]
    rng.shuffle(blocks)
    order = [n for b in blocks for n in (b if rng.random() < 0.5 else b[::-1])]
    genome = ""
    gff = ["##gff-version 3"]
    with (out / f"{assembly}.cds").open("w") as cds, (out / f"{assembly}.pep").open(
        "w"
    ) as pep:
        for n in order:
            seq = seqs[n]
            print(f">{n}\n{seq}", file=cds)
            print(f">{n}\n{_translate(seq)}", file=pep)
            cut1 = len(seq) // 3 + rng.randrange(3)
            cut2 = 2 * len(seq) // 3 + rng.randrange(3)
            spans = []
            strand = rng.choice(["+", "-"])
            segment = ""
            for a, b in [(0, cut1), (cut1, cut2), (cut2, len(seq))]:
                if segment:
                    segment += (
                        "GT"
                        + "".join(rng.choices("ACGT", k=rng.randint(64, 160)))
                        + "AG"
                    )
                spans.append((len(segment), len(segment) + b - a, (-a) % 3))
                segment += seq[a:b]
            start = len(genome)
            genome += segment if strand == "+" else _rc(segment)

            def feature(kind, a, b, phase, attr):
                gff.append(
                    f"chr1\tsim\t{kind}\t{start+a+1}\t{start+b}\t.\t{strand}\t{phase}\t{attr}"
                )

            feature("gene", 0, len(segment), ".", f"ID={n[:-2]}")
            feature("mRNA", 0, len(segment), ".", f"ID={n};Parent={n[:-2]}")
            for a, b, phase in spans:
                if strand == "-":
                    a, b = len(segment) - b, len(segment) - a
                feature("exon", a, b, ".", f"Parent={n}")
                feature("CDS", a, b, phase, f"Parent={n}")
            genome += "N" * rng.randint(35, 250)
    (out / f"{assembly}.gff").write_text("\n".join(gff) + "\n")
    (out / f"{assembly}.genome").write_text(">chr1\n" + genome + "\n")
    return dict(
        assembly=assembly,
        **{k: f"{assembly}.{k}" for k in ("pep", "cds", "gff", "genome")},
    )


def _check(out, assembly):
    chrom = _fasta(out / f"{assembly}.genome")["chr1"]
    recovered = {}
    for line in (out / f"{assembly}.gff").read_text().splitlines()[1:]:
        _, _, kind, a, b, _, strand, phase, attrs = line.split("\t")
        if kind != "CDS":
            continue
        name = attrs.split("=")[1]
        seq = chrom[int(a) - 1 : int(b)]
        previous = recovered.get(name, "")
        if int(phase) != (-len(previous)) % 3:
            raise ValueError("Phase mismatch")
        recovered[name] = previous + (seq if strand == "+" else _rc(seq))
    if recovered != _fasta(out / f"{assembly}.cds") or {
        n: _translate(s) for n, s in recovered.items()
    } != _fasta(out / f"{assembly}.pep"):
        raise ValueError("Spliced annotation mismatch")


def _stress(root, seed=590731, replicates=16):
    inputs = root / "inputs"
    truth = root / "truth"
    inputs.mkdir(parents=True)
    truth.mkdir()
    seqs = {t: {} for t in SAMPLES}
    labels = {(t, "A"): t for t in SAMPLES}
    st = _species()._newick(labels)
    (truth / "species.nwk").write_text(st + "\n")
    species = _splits(toytree.tree(st), set(SAMPLES))
    histories = []
    defects = []
    site_map = {}
    for level, scale in [("low", 0.02), ("medium", 0.14), ("high", 0.4)]:
        for rep in range(replicates):
            rng = _rng(seed, level, rep)
            fid = f"g{rng.getrandbits(52):013x}"
            first = _coalescent(rng, scale)
            # A two-block mosaic approximates a switch in genealogy without
            # inserting a transfer. Keep the two true trees separate.
            second = _coalescent(rng, scale) if rep % 2 else first
            seq = {t: "" for t in SAMPLES}
            sites = {t: [] for t in SAMPLES}
            for j, block in enumerate((first, second)):
                for (assembly, _), codons in _evolve(block, rng, 110, "near").items():
                    seq[assembly] += "".join(c for _, c in codons)
                    sites[assembly].extend(j * 100000 + i for i, _ in codons)
            for t in SAMPLES:
                seqs[t][fid + ".1"] = seq[t]
                site_map[t + "__" + fid + ".1"] = sites[t]
            t = rng.choice(SAMPLES)
            pos = rng.randrange(30, len(seq[t]) - 30)
            defects.append(
                dict(
                    protein=t + "__" + fid + ".1",
                    position_1based=pos + 1,
                    deleted=seq[t][pos],
                )
            )
            tree1 = first._newick(labels)
            tree2 = second._newick(labels)
            observed = _distances(_oracle(SAMPLES, seq, sites))
            histories.append(
                dict(
                    family=fid,
                    level=level,
                    scale=scale,
                    mosaic=int(rep % 2),
                    transfer=0,
                    discordant=int(
                        _splits(toytree.tree(tree1), set(SAMPLES)) != species
                    ),
                    tree1=tree1,
                    tree2=tree2,
                    observed=observed.write(),
                )
            )
    _tsv(
        inputs / "samples.tsv", [_annotation(inputs, t, seqs[t], seed) for t in SAMPLES]
    )
    for t in SAMPLES:
        _check(inputs, t)
    _tsv(truth / "histories.tsv", histories)
    _tsv(truth / "deletions.tsv", defects)
    (truth / "sites.json").write_text(json.dumps(site_map))
    # Keep damaged CDS outside the coherent genome/GFF/PEP bundle.
    with (root / "frameshift-challenge.fa").open("w") as stream:
        for row in defects:
            assembly, gene = row["protein"].split("__")
            s = seqs[assembly][gene]
            i = row["position_1based"] - 1
            print(">" + row["protein"], s[:i] + s[i + 1 :], sep="\n", file=stream)
    (root / "dataset.json").write_text(
        json.dumps(
            dict(
                seed=seed,
                replicates=replicates,
                sha256={
                    str(p.relative_to(root)): _digest(p)
                    for p in sorted(root.rglob("*"))
                    if p.is_file()
                },
            ),
            indent=2,
        )
    )
    print(len(histories), "negative controls", len(site_map), "spliced CDS")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    _stress(p.parse_args().out)
