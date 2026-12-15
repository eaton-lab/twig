"""Separate boundary stress panel with inherited indels and a known bad interval."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from graphlib import TopologicalSorter
from pathlib import Path

from twig.seqlab.align_post import write_fasta_from_dict

from .indel_panel import DESIGN, _post, _simulate
from .simulate import SENSE, _rng


def _boundary(seed, case):
    """Preserve branch indels, aligning only the planted unrelated tract by offset."""
    regime, gaps, pattern, _, rep = case
    source, truth = _simulate(seed, (regime, gaps, pattern, False, rep))
    rng = _rng("boundary", seed, *case)
    # Leaf-local precedence constraints retain all inherited site orders.
    # Break ties among independent insertions without implying shared ancestry.
    graph = TopologicalSorter()
    for sites in truth["sites"].values():
        for a, b in zip(sites, sites[1:]):
            graph.add(b, a)
    order = list(graph.static_order())
    cut = next(
        j
        for j, i in enumerate(order)
        if truth["root_size"] - 52 <= i < truth["root_size"]
    )
    width = (18, 25, 32, 39)[rep]
    active = rng.sample(sorted(source), 10 if rep % 2 else 16)
    new = {}
    aligned = {}
    for name, seq in source.items():
        bases = {k: seq[j * 3 : j * 3 + 3] for j, k in enumerate(truth["sites"][name])}
        row = [bases.get(i, "---") for i in order]
        tract = rng.choices(SENSE, k=width) if name in active else ["---"] * width
        row[cut:cut] = tract
        aligned[name] = "".join(row)
        new[name] = aligned[name].replace("-", "")
        if name in active:
            offset = sum(k in bases for k in order[:cut])
            truth["sites"][name][offset:offset] = [-1] * width
    truth.update(artifact=True, boundary=[cut + 1, cut + width])
    return new, truth, aligned


def _run(job):
    folder, seed, case = job
    folder.mkdir(parents=True)
    rows, truth, aligned = _boundary(seed, case)
    source = folder / "cds.fa"
    path = folder / "aligned.nt.fa"
    write_fasta_from_dict(source, rows)
    write_fasta_from_dict(path, aligned)
    return _post(folder, source, path, truth)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    args.root.mkdir(parents=True)
    cases = [case for case in DESIGN if case[3]]
    (args.root / "boundary.json").write_text(
        json.dumps(dict(seed=args.seed, cases=cases))
    )
    jobs = [
        (args.root / "families" / f"SIM{i:03d}", args.seed, case)
        for i, case in enumerate(cases)
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        for g in pool.map(_run, jobs):
            print(g, flush=True)
