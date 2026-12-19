"""Prepare paired comparisons with no refits for unchanged site matrices."""

import argparse
import json
from pathlib import Path

from .homology_panel import DESIGN
from .ml_trial import _handoff
from .placement import _fasta
from .simulate import _digest, _tsv


def _cases(root):
    for i, case in enumerate(DESIGN):
        name = f"H{i:03d}"
        folder = root / "families" / name
        truth = json.loads((folder / "truth.json").read_bytes())
        if (
            truth["regime"],
            truth["gaps"],
            truth["pattern"],
            truth["challenge"],
        ) != case[:4]:
            raise ValueError("Unexpected case")
        if (
            _digest(folder / "aligned.nt.fa") != truth["alignment_sha256"]
            or _digest(folder / "cds.fa") != truth["cds_sha256"]
        ):
            raise ValueError("Changed source")
        report = json.loads((folder / "filtered.adaptive.json").read_bytes())
        winner = report["selected"]
        variants = dict(
            default="configured",
            adaptive=winner,
            refined=report["local_homology"].get("preview") or winner,
        )
        rows = {}
        for arm, label in variants.items():
            file = folder / "filtered.candidates" / label / "filtered.nt.fa"
            if report["candidates"][label]["nt_sha256"] != _digest(file):
                raise ValueError("Stale post-filter")
            rows[arm] = _fasta(file)
        yield name, folder, truth, rows, report


def _build(root, stage):
    dest = root / stage
    inputs = {}
    copies = {}
    records = []
    for g, folder, truth, arms, report in _cases(root):
        if stage == "trial":
            from twig.seqlab.homology_preview import _preview
            from twig.cli.subcommands import get_parser_align_post

            limits = get_parser_align_post().parse_args(["-i", "input.fa", "-o", "out"])
            for mode in ("insertions", "blocks", "copies", "combined"):
                out = dest / "evidence" / g / mode
                out.mkdir(parents=True)
                result, trial = _preview(
                    folder / "filtered.candidates",
                    report["candidates"],
                    report["selected"],
                    dict(homology_preview=mode),
                    limits,
                    out,
                )
                (out / "evidence.json").write_text(json.dumps(result, indent=2))
                if trial:
                    arms[mode] = _fasta(out / "filtered.nt.fa")
                else:
                    arms[mode] = arms["adaptive"]
        seen = {}
        tips = sorted(truth["sites"])
        copies.update({n: {"assembly": n.split("__")[0]} for n in tips})
        for arm, msa in arms.items():
            if set(msa) != set(tips):
                raise ValueError(f"{g}: changed membership")
            seqs = {n: msa[n] for n in tips}
            bucket = (
                "baseline" if arm in {"default", "adaptive", "refined"} else "trial"
            )
            fit, ref = seen.setdefault(tuple(seqs.values()), (bucket, arm))
            if bucket == stage:
                if ref == arm:
                    inputs[g, arm] = seqs
                records.append(dict(group=g, arm=arm, source=fit, fit=ref))
    _handoff(inputs, copies, dest / "inputs", dest / "design.tsv")
    _tsv(dest / "arms.tsv", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("stage", choices=("baseline", "trial"))
    args = parser.parse_args()
    _build(args.root, args.stage)
