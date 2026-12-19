"""Use ancestral codon IDs and matched-tip ML trees for the indel holdout."""

import argparse
import json
from pathlib import Path

from .indel_panel import DESIGN
from .ml_trial import _handoff
from .placement import _fasta
from .simulate import _digest, _tsv
from .trees import _oracle


def _cases(root):
    cases = (
        [case for case in DESIGN if case[3]]
        if (root / "boundary.json").exists()
        else DESIGN
    )
    for i, case in enumerate(cases):
        g = f"SIM{i:03d}"
        folder = root / "families" / g
        truth = json.loads((folder / "truth.json").read_bytes())
        if (
            tuple(truth[k] for k in ["regime", "gaps", "pattern", "artifact", "rep"])
            != case
        ):
            raise ValueError(f"Unexpected case {g}")
        for name, key in [
            ("cds.fa", "cds_sha256"),
            ("aligned.nt.fa", "alignment_sha256"),
        ]:
            if _digest(folder / name) != truth[key]:
                raise ValueError(f"Changed input {g}")
        source = _fasta(folder / "cds.fa")
        raw = _fasta(folder / "aligned.nt.fa")
        if {n: s.replace("-", "") for n, s in raw.items()} != source:
            raise ValueError("Changed source")
        plan = json.loads((folder / "panel.json").read_bytes())
        arms = {}
        for arm, variant in plan["arms"].items():
            path = folder / "filtered.candidates" / variant / "filtered.nt.fa"
            if _digest(path) != plan["sha256"][variant]:
                raise ValueError(f"Changed variant {path}")
            arms[arm] = _fasta(path)
        tips = sorted(set.intersection(*(set(m) for m in arms.values())))
        if len(tips) < 6:
            raise ValueError("Insufficient matched coverage")
        # GTR with independent sites ignores site order. Sorting by latent ID
        # makes a control tree from exact homology even with branch insertions.
        arms["truth"] = _oracle(tips, source, truth["sites"])
        yield g, truth, raw, arms, tips


def _build(root):
    inputs = {}
    design = []
    copies = {}
    for g, _, _, arms, tips in _cases(root):
        seen = {}
        copies.update({n: {"assembly": n.split("__")[0]} for n in tips})
        for arm, msa in arms.items():
            seqs = {n: msa[n] for n in tips}
            ref = seen.setdefault(tuple(seqs.values()), arm)
            inputs[g, ref] = seqs
            design.append(dict(group=g, arm=arm, fit=ref, tips=len(tips)))
    _tsv(root / "arms.tsv", design)
    _handoff(inputs, copies, root / "inputs", root / "design.tsv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    args = p.parse_args()
    _build(args.root)
