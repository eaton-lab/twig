"""Paired post-filter validation on incomplete, multicopy synthetic gene families."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from itertools import product
from pathlib import Path

from twig.cli.subcommands import get_parser_align_cds, get_parser_align_post
from twig.seqlab.adaptive_post import _adaptive_post
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import run_align_post, write_fasta_from_dict
from twig.seqlab.homology_preview import _preview

from .history import SAMPLES, _Node
from .indel_panel import _simulate
from .ml_trial import _handoff
from .placement import _fasta
from .simulate import REGIMES, _digest, _rng, _tsv

DESIGN = tuple(
    product(REGIMES, ("light", "heavy"), (4, 8), (0, 4), (False, True), (False, True))
)
MODES = ("insertions", "blocks")


def _generate(seed, index):
    """Fork a clade before speciation and apply missingness after evolution."""
    regime, gaps, depth, missing, partial, artifact = DESIGN[index]
    rng = _rng("duplicate-panel", seed, index)
    branch = rng.choice(("RS", "DO") if depth == 8 else tuple("RSDO"))
    event = {"stem": branch, "size": depth}

    def relabel(node):
        node.locus = "B"
        for child in node.children:
            relabel(child)

    def duplicate(parent):
        for j, node in enumerate(parent.children):
            if node.branch == branch:
                other = deepcopy(node)
                relabel(other)
                age = node.age + (parent.age - node.age) * rng.uniform(0.25, 0.75)
                event.update(age=age, child_age=node.age, parent_age=parent.age)
                parent.children[j] = _Node(
                    age, "dup", "dup", "duplication", [node, other]
                )
                return
            duplicate(node)

    pattern = rng.choice(("clade", "mosaic"))
    rows, truth = _simulate(
        seed, (regime, gaps, pattern, artifact, index), modify_tree=duplicate
    )
    # Model a missing species by dropping both copies. Keep enough duplicated
    # vouchers to evaluate the split between the two descendent gene lineages.
    while True:
        absent = sorted(rng.sample(SAMPLES, missing))
        if sum(t[0] in branch for t in absent) <= depth - 2:
            break
    rows = {n: s for n, s in rows.items() if n.split("__")[0] not in absent}
    sites = {n: truth["sites"][n] for n in rows}
    fragments = {}
    if partial:
        for name in rng.sample(sorted(rows), len(rows) // 3):
            size = len(sites[name])
            k = round(size * rng.uniform(0.35, 0.70))
            start = rng.choice([0, size - k, rng.randint(0, size - k)])
            fragments[name] = [start, start + k, size]
            sites[name] = sites[name][start : start + k]
            rows[name] = rows[name][3 * start : 3 * (start + k)]
    truth.update(sites=sites, missing=absent, duplication=event, fragments=fragments)
    return rows, truth


def _run(job):
    folder, seed, index = job
    folder.mkdir(parents=True)
    rows, truth = _generate(seed, index)
    source = folder / "cds.fa"
    path = folder / "aligned.nt.fa"
    write_fasta_from_dict(source, rows)
    run_align_cds(
        get_parser_align_cds().parse_args(
            ["-i", str(source), "-o", str(path), "--engine", "mafft-protein"]
        )
    )
    truth.update(cds_sha256=_digest(source), alignment_sha256=_digest(path))
    (folder / "truth.json").write_text(json.dumps(truth))
    target = folder / "filtered"
    opts = ["-i", path, "-o", target]
    result = _adaptive_post(
        run_align_post, get_parser_align_post, opts, target, path, dict(min_samples=6)
    )
    if result["status"] != "completed":
        raise ValueError((folder, result))
    report = json.loads((folder / "filtered.adaptive.json").read_bytes())
    selected = report["selected"]
    trials = report["candidates"]
    if trials[selected]["coverage"] != "eligible" or trials[selected][
        "nt_sha256"
    ] != _digest(folder / "filtered.nt.fa"):
        raise ValueError(f"Ineligible primary {folder}")
    limits = get_parser_align_post().parse_args(["-i", "in.fa", "-o", "out"])
    for mode in MODES:
        out = folder / mode
        out.mkdir()
        audit, trial = _preview(
            folder / "filtered.candidates",
            trials,
            selected,
            dict(homology_preview=mode),
            limits,
            out,
        )
        (out / "audit.json").write_text(json.dumps(dict(audit=audit, trial=trial)))
    return folder.name


def _arms(folder, modes=MODES):
    primary = _fasta(folder / "filtered.nt.fa")
    yield "adaptive", primary, {}
    for mode in modes:
        out = folder / mode
        record = json.loads((out / "audit.json").read_bytes())
        trial = record["trial"]
        path = out / "filtered.nt.fa"
        if trial and trial["nt_sha256"] != _digest(path):
            raise ValueError(f"Changed preview {path}")
        msa = _fasta(path) if trial else primary
        if set(msa) != set(primary):
            raise ValueError(f"Different copies {folder}")
        yield mode, msa, record["audit"]


def _publish(root):
    inputs = {}
    copies = {}
    records = []
    for i in range(len(DESIGN)):
        g = f"D{i:03}"
        seen = {}
        for mode, msa, audit in _arms(root / "families" / g):
            # Reuse one ML fit only for byte-identical sequences and labels.
            key = tuple(sorted(msa.items()))
            if key not in seen:
                seen[key] = mode
                inputs[g, mode] = dict(key)
                copies.update({n: dict(assembly=n.split("__")[0]) for n in msa})
            records.append(
                dict(
                    group=g,
                    arm=mode,
                    fit=seen[key],
                    status=audit.get("status", "primary"),
                )
            )
    _handoff(inputs, copies, root / "inputs", root / "design.tsv")
    _tsv(root / "arms.tsv", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    with (args.root / "design.json").open("x") as f:
        json.dump(dict(seed=args.seed, cases=DESIGN), f)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [
            (args.root / "families" / f"D{i:03}", args.seed, i)
            for i in range(len(DESIGN))
        ]
        for name in pool.map(_run, jobs):
            print(name, flush=True)
    _publish(args.root)
