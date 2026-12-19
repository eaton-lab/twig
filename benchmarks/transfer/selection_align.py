"""Run one paired alignment comparison per family with frozen default filters."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from twig.cli.subcommands import get_parser_align_cds, get_parser_align_post
from twig.seqlab.adaptive_post import _adaptive_post
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import run_align_post
from twig.seqlab.homology_preview import _preview

from .selection_panel import MODES, ASSEMBLY_MAP
from .placement import _fasta
from .score import _read
from .simulate import _digest


def _align(job):
    root, row = job
    folder = root / row["group"]
    source = folder / "cds.fa"
    if _digest(source) != row["source"]:
        raise ValueError("Changed CDS")
    raw = folder / "aligned.nt.fa"
    run_align_cds(
        get_parser_align_cds().parse_args(
            ["-i", str(source), "-o", str(raw), "--engine", "mafft-protein"]
        )
    )
    prefix = folder / "filtered"
    opts = ["-i", raw, "-o", prefix]
    policy = dict(min_samples=6, assembly_map=ASSEMBLY_MAP)
    result = _adaptive_post(
        run_align_post, get_parser_align_post, opts, prefix, raw, policy
    )
    if result["status"] != "completed":
        raise ValueError(result)
    report = json.loads((folder / "filtered.adaptive.json").read_bytes())
    label = report["selected"]
    primary = folder / "filtered.nt.fa"
    if _digest(primary) != report["candidates"][label]["nt_sha256"]:
        raise ValueError("Changed primary")
    files = {"oracle": folder / "oracle.fa", "adaptive": primary}
    for mode in MODES:
        out = folder / mode
        out.mkdir()
        audit, trial = _preview(
            folder / "filtered.candidates",
            report["candidates"],
            label,
            dict(policy, homology_preview=mode),
            get_parser_align_post().parse_args(["-i", "in", "-o", "out"]),
            out,
        )
        (out / "audit.json").write_text(json.dumps(audit))
        files[mode] = out / "filtered.nt.fa" if trial else primary
    if any(_fasta(path).keys() != _fasta(source).keys() for path in files.values()):
        raise ValueError(f"Unpaired membership {folder}")
    ledger = {
        arm: dict(path=str(path.relative_to(folder)), sha=_digest(path))
        for arm, path in files.items()
    }
    (folder / "arms.json").write_text(json.dumps(ledger))
    return row["group"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        for g in pool.map(
            _align, [(args.root, r) for r in _read(args.root / "sources.tsv")]
        ):
            print(g, flush=True)
