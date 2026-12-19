"""Replay original insertion and block choices, then fit only new paralog matrices."""

import argparse
import json
from pathlib import Path

from twig.cli.subcommands import get_parser_align_post
from twig.seqlab.homology_preview import _preview

from .duplication_panel import DESIGN, MODES, _arms
from .ml_trial import _handoff
from .simulate import _tsv

EXTRA = ("paralog-insertions", "paralog-blocks")


def _build(root):
    """Verify baselines and prepare incremental IQ-TREE inputs from frozen exports."""
    dest = root / "paralog"
    dest.mkdir()
    limits = get_parser_align_post().parse_args(["-i", "in.fa", "-o", "out"])
    inputs = {}
    copies = {}
    records = []
    for i in range(len(DESIGN)):
        g = f"D{i:03}"
        folder = root / "families" / g
        report = json.loads((folder / "filtered.adaptive.json").read_bytes())
        for mode in (*MODES, *EXTRA):
            out = (dest / "replay" / g if mode in MODES else folder) / mode
            out.mkdir(parents=True)
            audit, trial = _preview(
                folder / "filtered.candidates",
                report["candidates"],
                report["selected"],
                dict(homology_preview=mode),
                limits,
                out,
            )
            record = json.dumps(dict(audit=audit, trial=trial))
            (out / "audit.json").write_text(record)
            if mode in MODES:
                old = folder / mode
                if json.loads((old / "audit.json").read_bytes()) != json.loads(record):
                    raise ValueError(f"Changed frozen decision {g}/{mode}")
                if trial:
                    for ext in ("nt", "aa"):
                        name = f"filtered.{ext}.fa"
                        if (old / name).read_bytes() != (out / name).read_bytes():
                            raise ValueError(f"Changed frozen alignment {g}/{mode}")
        seen = {}
        for mode, msa, audit in _arms(folder, (*MODES, *EXTRA)):
            key = tuple(sorted(msa.items()))
            if mode not in EXTRA:
                seen.setdefault(key, mode)
                continue
            if key not in seen:
                seen[key] = mode
                inputs[g, mode] = dict(key)
                copies.update({n: dict(assembly=n.split("__")[0]) for n in msa})
            records.append(
                dict(group=g, arm=mode, fit=seen[key], status=audit["status"])
            )
    _tsv(dest / "arms.tsv", records)
    if inputs:
        _handoff(inputs, copies, dest / "inputs", dest / "design.tsv")
    print(
        f"Replayed {len(DESIGN)*len(MODES)} original previews. {len(inputs)} new tree inputs."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    _build(parser.parse_args().root)
