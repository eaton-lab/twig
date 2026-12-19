"""Independent challenge of frozen whole-alignment checks on unaligned CDSs."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import count, product
from pathlib import Path

from twig.cli.subcommands import get_parser_align_cds, get_parser_align_post
from twig.locus.annotation import _TABLE
from twig.seqlab.adaptive_post import _adaptive_post, _local_trial
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import run_align_post, write_fasta_from_dict
from twig.seqlab.local_homology import _check_alignment

from .history import SAMPLES, _species
from .simulate import REGIMES, SENSE, STEP, _digest, _rng

DESIGN = tuple(
    product(REGIMES, ("light", "heavy"), ("clade", "mosaic"), (False, True), range(4))
)


def _simulate(seed, case, *, modify_tree=None):
    """Evolve unaligned sequences with inherited site labels and branch-specific rates."""
    regime, gaps, pattern, artifact, rep = case
    rng = _rng("indel-validation-v1", seed, *case)
    tree = _species()

    # Vary the relative lengths of internal and terminal branches independently
    # of which clades have a fast domain.
    def dates(node):
        if node.children:
            if node.branch != "root":
                node.age *= rng.uniform(0.72, 1.25)
            for child in node.children:
                dates(child)

    dates(tree)
    # Allow independent benchmarks to fork already-dated lineages. Reuse the
    # site history up to the duplication, then evolve each copy separately.
    if modify_tree is not None:
        modify_tree(tree)
    labels = {}
    size = rng.randint(175, 260)
    width = rng.randint(26, 48)
    start = rng.randint(30, 60)
    accelerated = rng.sample(list("RSDO"), 1 if pattern == "clade" else 3)
    fast = set()
    serial = count()
    events = []
    speeds = {}

    def site(active):
        i = next(serial)
        if active:
            fast.add(i)
        return (
            i,
            rng.choice(SENSE),
            rng.choice((0.22, 0.58, 1.0, 2.2)),
            rng.choice((0.08, 0.2, 0.4, 0.8)),
        )

    ancestor = [site(start <= j < start + width) for j in range(size)]
    seqs = {}
    indel = 0.012 if gaps == "light" else 0.048

    def walk(node, parent, age):
        elapsed = age - node.age
        focal = (
            node.branch[0] in accelerated
            and len(node.branch) <= 3
            and node.branch not in ("RS", "DO")
        )
        rate = REGIMES[regime][0] * rng.uniform(0.65, 1.45)
        boost = rng.uniform(10, 24) if focal else 1
        key = node.branch if node.locus == "A" else f"{node.branch}:{node.locus}"
        speeds[key] = [rate, boost]
        evolved = []
        for idx, codon, speed, omega in parent:
            active = focal and idx in fast
            # Allow multiple hits and reduced constraint in the focal domain only.
            remaining = elapsed * speed * (boost if active else rate)
            while remaining > 0:
                remaining -= rng.expovariate(1)
                if remaining < 0:
                    break
                next_codon = rng.choice(STEP[codon])
                if _TABLE[next_codon] == _TABLE[codon] or (
                    _TABLE[next_codon] != "*"
                    and rng.random() < (0.9 if active else omega)
                ):
                    codon = next_codon
            evolved.append((idx, codon, speed, omega))
        # New labels on every insertion make independent indels at the same
        # breakpoint distinguishable even if MAFFT superimposes them.
        time = elapsed
        while True:
            time -= rng.expovariate(indel * len(evolved))
            if time <= 0:
                break
            i = rng.randrange(1, len(evolved) - 1)
            k = min(22, 1 + int(rng.expovariate(0.45 if rng.random() < 0.9 else 0.12)))
            if rng.random() < 0.5:
                k = min(k, len(evolved) - 1 - i)
                del evolved[i : i + k]
                kind = "del"
            else:
                domain = evolved[i - 1][0] in fast and evolved[i][0] in fast
                evolved[i:i] = [site(domain) for _ in range(k)]
                kind = "ins"
            events.append((key, kind, i, k))
        for c in node.children:
            walk(c, evolved, node.age)
        if not node.children:
            name = node.branch + "__copy" + ("" if node.locus == "A" else node.locus)
            if name in seqs:
                raise ValueError(f"Duplicate tip {name}")
            labels[node.branch, node.locus] = name
            seqs[name] = [(i, c) for i, c, _, _ in evolved]

    walk(tree, ancestor, tree.age)
    # Independent unrelated tracts share an approximate breakpoint. Keep
    # their identity separate from real indels inherited by sister samples.
    if artifact:
        anchor = size - 52
        for name in rng.sample(sorted(seqs), rng.choice([10, 13, 16])):
            row = seqs[name]
            j = next(
                (j for j, (i, _) in enumerate(row) if anchor <= i < size), len(row)
            )
            row[j:j] = [
                (-1, rng.choice(SENSE)) for _ in range(width + rng.randint(-5, 5))
            ]
    order = rng.sample(sorted(seqs), len(seqs))
    rows = {n: "".join(c for _, c in seqs[n]) for n in order}
    truth = dict(
        seed=seed,
        regime=regime,
        gaps=gaps,
        pattern=pattern,
        artifact=artifact,
        rep=rep,
        accelerated=accelerated,
        sites={n: [i for i, _ in seqs[n]] for n in order},
        fast=sorted(fast),
        root_size=size,
        events=events,
        speeds=speeds,
        tree=tree._newick(labels),
    )
    return rows, truth


def _run(job):
    folder, seed, case = job
    folder.mkdir(parents=True)
    rows, truth = _simulate(seed, case)
    source = folder / "cds.fa"
    path = folder / "aligned.nt.fa"
    write_fasta_from_dict(source, rows)
    options = ["-i", str(source), "-o", str(path), "--engine", "mafft-protein"]
    run_align_cds(get_parser_align_cds().parse_args(options))
    return _post(folder, source, path, truth)


def _post(folder, source, path, truth):
    truth.update(cds_sha256=_digest(source), alignment_sha256=_digest(path))
    (folder / "truth.json").write_text(json.dumps(truth))
    target = folder / "filtered"
    opts = ["-i", path, "-o", target]
    policy = dict(min_samples=6, review_alignment_blocks=True)
    result = _adaptive_post(
        run_align_post, get_parser_align_post, opts, target, path, policy
    )
    if result["status"] != "completed":
        raise ValueError(result)
    # Compare the broad rule on the exact same two post-filter candidates,
    # fitting a third alignment only if its proposed coordinates differ.
    trial = json.loads((folder / "filtered.adaptive.json").read_bytes())
    candidates = trial["candidates"]
    winner = trial["selected"]
    if _digest(folder / "filtered.nt.fa") != candidates[winner]["nt_sha256"]:
        raise ValueError("Changed primary")
    base = folder / "filtered.candidates"
    broad_policy = dict(min_samples=6, check_alignment_blocks=True)
    _, broad = _check_alignment(base, broad_policy, candidates, winner)
    review = trial["local_homology"]

    def cuts(report):
        return {
            k
            for b in report["blocks"]
            if b["status"] == "weak"
            for k in range(b["start"], b["end"] + 1)
        }

    if not cuts(review) <= cuts(broad):
        raise ValueError("Expanded preview")
    preview = review.get("preview") or winner
    selected = winner
    if cuts(broad) == cuts(review):
        selected = preview
    elif broad["status"] == "veto":
        extra = _local_trial(
            run_align_post,
            get_parser_align_post,
            opts,
            base / "broad/filtered",
            set(SAMPLES),
            broad_policy,
            candidates[winner],
            broad,
        )
        if extra["status"] not in {"completed", "rejected"}:
            raise ValueError(extra)
        if extra["coverage"] == "eligible":
            selected = "broad"
            candidates[selected] = extra
    plan = dict(default="configured", adaptive=winner, broad=selected, refined=preview)
    (folder / "panel.json").write_text(
        json.dumps(
            dict(
                arms=plan,
                broad=broad,
                sha256={k: candidates[k]["nt_sha256"] for k in plan.values()},
            )
        )
    )
    return folder.name


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--seed", required=True, type=int)
    p.add_argument("--workers", type=int, default=6)
    args = p.parse_args()
    jobs = [
        (args.root / "families" / f"SIM{i:03d}", args.seed, case)
        for i, case in enumerate(DESIGN)
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        for g in pool.map(_run, jobs):
            print(g, flush=True)
