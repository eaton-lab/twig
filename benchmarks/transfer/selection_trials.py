"""Create and score paired codon-placement trials from a selection panel."""

import argparse
import json
from pathlib import Path
from twig.cli.subcommands import get_parser_align_post
from twig.seqlab.homology_preview import _preview
from twig.seqlab.codon_confidence import MODES
from .placement import _fasta
from .score import _read
from .simulate import _digest
from .selection_panel import _write, ASSEMBLY_MAP


def _compare(folder, out, primary):
    """Exercise the Twig preview path without access to the ancestral site labels."""
    report = json.loads((folder / "filtered.adaptive.json").read_bytes())
    limits = get_parser_align_post().parse_args(["-i", "in", "-o", "out"])
    matrices = {}
    for mode in MODES:
        target = out / mode
        target.mkdir(parents=True)
        audit, trial = _preview(
            folder / "filtered.candidates",
            report["candidates"],
            report["selected"],
            dict(assembly_map=ASSEMBLY_MAP, min_samples=6, homology_preview=mode),
            limits,
            target,
        )
        (target / "audit.json").write_text(json.dumps(audit))
        rows = _fasta(target / "filtered.nt.fa") if trial else primary
        if rows.keys() != primary.keys():
            raise ValueError("Changed membership")
        if mode == "local-realign" and any(
            rows[n].replace("-", "") != primary[n].replace("-", "") for n in rows
        ):
            raise ValueError("Changed sequence during local realignment")
        matrices[mode] = rows
    return matrices


def _batch(root, destination, controls=False):
    """Deduplicate labeled matrices within each family only."""
    inputs = destination / "inputs"
    inputs.mkdir(parents=True)
    (destination / "tree.nwk").write_bytes((root / "tree.nwk").read_bytes())
    tasks = []
    ledger = []
    for r in _read(root / "sources.tsv"):
        group = r["group"]
        folder = root / group
        known = json.loads((folder / "arms.json").read_bytes())
        primary = folder / known["adaptive"]["path"]
        oracle = folder / "oracle.fa"
        if (
            _digest(primary) != known["adaptive"]["sha"]
            or _digest(oracle) != r["oracle"]
        ):
            raise ValueError(group)
        matrices = {"oracle": _fasta(oracle), "adaptive": _fasta(primary)}
        if not controls:
            matrices.update(_compare(folder, destination / group, matrices["adaptive"]))
        seen = {}
        for mode, rows in matrices.items():
            fit = seen.setdefault(tuple(sorted(rows.items())), mode)
            if (mode in ("oracle", "adaptive")) != controls:
                continue
            tag = f"{group}-{fit}"
            ledger.append((group, mode, fit))
            if fit != mode:
                continue
            path = inputs / (tag + ".fa")
            _write(path, rows)
            for method in ("relax", "busted"):
                if method == "relax" and r["regime"] == "positive":
                    continue
                tasks.append(f"{tag}\t{method}\t{_digest(path)}\n")
    (destination / "tasks.tsv").write_text("".join(tasks))
    (destination / "ledger.json").write_text(json.dumps(ledger))
    print(len(tasks), "distinct fits")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--controls", action="store_true")
    args = p.parse_args()
    _batch(args.source, args.out, args.controls)
