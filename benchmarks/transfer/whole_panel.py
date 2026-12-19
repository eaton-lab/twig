"""Generate seeded site-truth controls with rapid divergence and independent insertions."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from twig.cli.subcommands import get_parser_align_post
from twig.locus.annotation import _TABLE
from twig.seqlab.adaptive_post import _adaptive_post
from twig.seqlab.align_post import run_align_post, write_fasta_from_dict

from .history import SAMPLES, _species
from .simulate import REGIMES, SENSE, STEP, _digest, _evolve, _rng


def _fast_block(rng, rate, length):
    """Inherit the same sites down all branches with relaxed constraints and no indels."""
    result = {}

    def walk(node, parent, age):
        seq = []
        for triplet in parent:
            time = (age - node.age) * rate
            while time > 0:
                time -= rng.expovariate(1)
                if time >= 0:
                    alt = rng.choice(STEP[triplet])
                    if _TABLE[alt] != "*":
                        triplet = alt
            seq.append(triplet)
        if not node.children:
            result[node.branch] = seq
        for child in node.children:
            walk(child, seq, node.age)

    walk(_species(), rng.choices(SENSE, k=length), 1)
    return result


def _simulate(seed, regime, rate, rep):
    rng = _rng("whole", seed, regime, rate, rep)
    names = rng.sample(list(SAMPLES), 12)
    # Use only ancestral flank sites. Keep inherited deletions, so that
    # the original coordinates of every scored column remain known.
    size = 180
    flank = _evolve(_species(), rng, size, regime)
    width = rng.choice([18, 24, 30, 36])
    fast = _fast_block(rng, rate, width)
    foreign = rep % 3 != 0
    n = 8 if rep % 2 else 12
    locations = [rng.randint(34, 61), rng.randint(106, 131)]
    rng.shuffle(locations)
    rows = {}
    truth = []
    for i, name in enumerate(names):
        base = dict(flank[name, "A"])
        labels = []
        seq = []
        for j in range(size):
            if j == locations[0]:
                labels += ["fast"] * width
                seq += fast[name] if i < n else ["---"] * width
            if j == locations[1] and foreign:
                labels += ["foreign"] * width
                seq += rng.choices(SENSE, k=width) if i < n else ["---"] * width
            labels.append("flank")
            seq.append("---" if i < 2 and j < 25 else base.get(j, "---"))
        rows[name + "__copy"] = "".join(seq)
        truth = labels
    return rows, dict(
        seed=seed,
        regime=regime,
        rate=rate,
        rep=rep,
        foreign=foreign,
        n=n,
        width=width,
        labels=truth,
    )


def _run(case):
    root, seed, regime, rate, rep, whole, review = case
    folder = root / f"{regime}-{rate}-{rep}"
    rows, truth = _simulate(seed, regime, rate, rep)
    folder.mkdir(parents=True)
    path = folder / "input.fa"
    write_fasta_from_dict(path, rows)
    (folder / "truth.json").write_text(json.dumps(dict(**truth, sha256=_digest(path))))
    target = folder / "filtered"
    result = _adaptive_post(
        run_align_post,
        get_parser_align_post,
        ["-i", path, "-o", target],
        target,
        path,
        {
            "min_samples": 6,
            "check_recovered_blocks": not (whole or review),
            "review_alignment_blocks": review,
            "check_alignment_blocks": whole,
        },
    )
    if result["status"] != "completed":
        raise ValueError(result)
    return folder.name


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", required=True, type=int)
    parser.add_argument("--workers", type=int, default=4)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--whole", action="store_true")
    mode.add_argument("--review", action="store_true")
    args = parser.parse_args()
    jobs = [
        (args.output, args.seed, r, k, i, args.whole, args.review)
        for r in REGIMES
        for k in [6, 14, 28]
        for i in range(8)
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        for group in pool.map(_run, jobs):
            print(group, flush=True)
