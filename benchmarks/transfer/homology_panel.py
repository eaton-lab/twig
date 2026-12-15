"""Holdout inputs for testing diagnostic post-filter previews."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

from twig.cli.subcommands import get_parser_align_cds
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import write_fasta_from_dict

from .indel_panel import _post, _simulate
from .simulate import REGIMES, SENSE, _rng

DESIGN = tuple(
    product(
        REGIMES,
        ("light", "heavy"),
        ("clade", "mosaic"),
        ("clean", "shared", "partial"),
        range(2),
    )
)


def _challenge(seed, case):
    """Replace a local interval in a minority of tips in the third stratum."""
    regime, gaps, pattern, kind, rep = case
    # Distinct family streams for all three strata, including clean controls.
    rows, truth = _simulate(
        seed,
        (
            regime,
            gaps,
            pattern,
            kind == "shared",
            rep + 10 * ("clean", "shared", "partial").index(kind),
        ),
    )
    truth["challenge"] = kind
    truth["replaced"] = {}
    if kind == "partial":
        rng = _rng("partial", seed, *case)
        for name in rng.sample(sorted(rows), 1 if rep == 0 else 3):
            sites = truth["sites"][name]
            i = next(
                j
                for j, x in enumerate(sites)
                if truth["root_size"] - 58 <= x < truth["root_size"]
            )
            width = min(rng.randint(21, 37), len(sites) - i - 6)
            if width < 12:
                raise ValueError("Short challenge")
            truth["replaced"][name] = [i + 1, i + width]
            sites[i : i + width] = [-1] * width
            rows[name] = (
                rows[name][: 3 * i]
                + "".join(rng.choices(SENSE, k=width))
                + rows[name][3 * (i + width) :]
            )
    return rows, truth


def _run(job):
    folder, seed, case = job
    folder.mkdir(parents=True)
    rows, truth = _challenge(seed, case)
    source = folder / "cds.fa"
    path = folder / "aligned.nt.fa"
    write_fasta_from_dict(source, rows)
    run_align_cds(
        get_parser_align_cds().parse_args(
            ["-i", str(source), "-o", str(path), "--engine", "mafft-protein"]
        )
    )
    return _post(folder, source, path, truth)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    with (args.root / "design.json").open("x") as handle:
        json.dump(dict(seed=args.seed, cases=DESIGN), handle)
    with ProcessPoolExecutor(args.workers) as pool:
        for family in pool.map(
            _run,
            [
                (args.root / "families" / f"H{i:03d}", args.seed, c)
                for i, c in enumerate(DESIGN)
            ],
        ):
            print(family, flush=True)
