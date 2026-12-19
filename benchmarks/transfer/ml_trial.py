"""Isolate positional homology, trimming and ML estimation on matched copies."""

import argparse
import gzip
import json
from pathlib import Path

from .placement import _fasta
from .score import _index, _read
from .simulate import _digest, _tsv
from .trees import _oracle


def _alignment_inputs(root):
    histories, copies, _ = _index(root)
    with gzip.open(root / "data/truth/sites.jsonl.gz", "rt") as stream:
        sites = dict(map(json.loads, stream))
    source = {}
    for row in _read(root / "data/inputs/samples.tsv"):
        for name, seq in _fasta(root / "data/inputs" / row["cds"]).items():
            source[row["assembly"] + "__" + name] = seq
    return histories, copies, source, sites


def _stages(base, g):
    family = json.loads((base / "twig-post" / g / "family.json").read_bytes())["family"]
    path = base / family[5]
    if family[1:3] != ["completed", "eligible"] or _digest(path) != family[6]:
        raise ValueError(f"{g}: stale or ineligible post alignment")
    manifests = list(path.parent.glob("filtered.provenance/*/manifest.json"))
    (manifest,) = [
        p
        for p in manifests
        if any(
            a["sha256"] == family[6] for a in json.loads(p.read_bytes())["artifacts"]
        )
    ]
    outputs = {"post": _fasta(path)}
    for arm, role in [("raw", "input"), ("edge", "edge_trim")]:
        (record,) = [
            a
            for a in json.loads(manifest.read_bytes())["artifacts"]
            if a["role"] == role
        ]
        f = manifest.parent / record["path"]
        if _digest(f) != record["sha256"]:
            raise ValueError(f"{g}: {role} checksum mismatch")
        seqs = _fasta(f)
        # Identical labels and ordering across all arms, even when final
        # filtering removed an entire transcript. Coverage is scored separately.
        outputs[arm] = {k: seqs[k] for k in outputs["post"]}
    return outputs


def _callable(msa):
    return sum(sum(seq.count(b) for b in "ACGT") for seq in msa.values())


def _build(root, dest, extras=False, ranked=False):
    histories, copies, source, sites = _alignment_inputs(root)
    variants = {}
    severe = (
        {r["group"] for r in _read(dest / "design.tsv") if r["arm"] == "edge"}
        if extras or ranked
        else set()
    )
    ranked_groups = (
        {r["group"] for r in _read(dest / "ranks.tsv") if r["winner"] == "profile-02"}
        if ranked
        else set()
    )
    for row in _read(root / "scores/panel.tsv"):
        g = row["group"]
        if ranked:
            if g in ranked_groups - severe:
                variants[g, "ranked"] = _fasta(dest / "skip" / g / "filtered.nt.fa")
            continue
        if extras:
            if g not in severe:
                continue
            alt = dest / "skip" / g / "filtered.nt.fa"
            if alt.exists():
                full = _fasta(alt)
                matched = _stages(root / "standard", g)["edge"]
                if not matched.items() <= full.items():
                    raise ValueError("Mismatch at shared rows")
                if full.keys() != matched.keys():
                    variants[g, "extra"] = full
            continue
        msas = _stages(root / "standard", g)
        if (
            any(copies[n]["family"] != row["families"] for n in msas["post"])
            or histories[row["families"]]["fold"] != "test"
        ):
            raise ValueError("Unmatched history")
        msas["oracle"] = _oracle(msas["post"], source, sites)
        # Test the intermediate only where the last stage removes at least
        # half of callable bases. This rule uses no ancestral-site information.
        for arm in ["raw", "oracle", "edge"]:
            if arm == "edge" and 2 * _callable(msas["post"]) > _callable(msas["edge"]):
                continue
            variants[g, arm] = msas[arm]
    out = dest / ("selected" if ranked else "additional" if extras else "comparisons")
    filename = "ranked.tsv" if ranked else "extra.tsv" if extras else "design.tsv"
    _handoff(variants, copies, out, dest / filename)


def _handoff(variants, copies, out, design_path):
    """Publish isolated, checksum-bound tree inputs for simulated alternatives."""
    (out / "gene-trees").mkdir(parents=True)
    manifest, ledger, families, design = [], [], [], []

    # Assign synthetic group IDs by decreasing workload to limit stragglers.
    def cost(key):
        msa = variants[key]
        return -len(msa) * _callable(msa)

    for i, key in enumerate(sorted(variants, key=cost)):
        g, arm = key
        msa = variants[key]
        name = f"OG{i:06d}"
        path = out / f"{name}.fa"
        path.write_text("".join(f">{k}\n{s}\n" for k, s in msa.items()))
        sha = _digest(path)
        design.append(dict(orthogroup=name, group=g, arm=arm, sha256=sha))
        manifest.append(
            dict(
                orthogroup=name,
                alignment_from_project_root=path.name,
                sha256=sha,
                decision="alternative",
            )
        )
        families.append(
            dict(
                orthogroup=name,
                selected_alignment=path.name,
                sha256=sha,
                decision="alternative",
                reason="synthetic matched-copy experiment",
            )
        )
        ledger.extend(
            dict(
                orthogroup=name,
                protein_id=k,
                assembly=copies[k]["assembly"],
                decision="alternative",
                tree_included=True,
                alignment_sha256=sha,
                selection_eligibility="unassessed",
            )
            for k in msa
        )
    _tsv(out / "gene-trees/input-manifest.tsv", manifest)
    _tsv(out / "families.tsv", families)
    _tsv(out / "copies.tsv", ledger)
    _tsv(design_path, design)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--extras", action="store_true")
    parser.add_argument("--ranked", action="store_true")
    args = parser.parse_args()
    _build(args.root, args.out, args.extras, args.ranked)
