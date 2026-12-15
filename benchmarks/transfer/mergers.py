"""Isolate profile merging from trimming, transcript selection and post-filtering."""

import argparse
import gzip
import json
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

from twig.locus.annotation import _translate
from twig.seqlab.align_cds import _write_fasta_records
from twig.seqlab.protein_alignment import _protein_msa

from .placement import _counts, _fasta, _partition
from .score import _index, _read
from .simulate import _digest, _tsv


def _consensus(profile):
    """Represent every occupied column by one residue, resolving ties deterministically."""
    seq = []
    for col in zip(*profile.values(), strict=True):
        counts = Counter(col)
        counts.pop("-", None)
        if not counts:
            raise ValueError("All-gap input column")
        seq.append(min(counts, key=lambda x: (x == "X", -counts[x], x)))
    return "".join(seq)


def _restore(profiles, msa):
    """Project representative alignments back onto whole profile columns."""
    merged = {}
    for i, profile in enumerate(profiles):
        mask = msa[str(i)]
        if mask.replace("-", "") != _consensus(profile):
            raise ValueError("Consensus changed")
        for n, s in profile.items():
            residues = iter(s)
            merged[n] = "".join("-" if c == "-" else next(residues) for c in mask)
    return merged


def _validate(profiles, msa):
    if len({len(s) for s in msa.values()}) != 1 or set(msa) != {
        n for p in profiles for n in p
    }:
        raise ValueError("Bad merge dimensions")
    for p in profiles:
        cols = zip(*(msa[n] for n in p), strict=True)
        if [c for c in cols if any(x != "-" for x in c)] != list(
            zip(*p.values(), strict=True)
        ):
            raise ValueError("Child alignment changed")


def _merge(profiles, d, mode):
    d.mkdir()
    if mode == "consensus":
        # Compress the profile to a path without changing its internal alignment.
        reps = {str(i): _consensus(p) for i, p in enumerate(profiles)}
        return _restore(profiles, _protein_msa(reps, d))
    seq = {}
    path = d / "profiles.txt"
    with path.open("w") as f:
        for p in profiles:
            start = len(seq) + 1
            seq.update(p)
            if len(p) > 1:
                print(*range(start, len(seq) + 1), file=f)
    if mode == "current":
        return _protein_msa(seq, d, merge=path)
    options = {"global": ["--globalpair"], "local": ["--localpair"]}[mode]
    source = _write_fasta_records(
        [(str(i), s) for i, s in enumerate(seq.values())], d / "input.fa"
    )
    output = d / "merged.fa"
    with output.open("w") as f:
        subprocess.run(
            [
                "mafft",
                "--inputorder",
                "--quiet",
                "--thread",
                "1",
                "--amino",
                *options,
                "--merge",
                path,
                source,
            ],
            stdout=f,
            check=True,
        )
    rows = _fasta(output)
    if len(rows) != len(seq):
        raise ValueError("Alignment row count changed")
    return {n: rows[str(i)] for i, n in enumerate(seq)}


def _evaluate(msa, seq, positions, guide):
    """Count callable amino acid pairs by their original codon ancestry."""
    rows = {}
    for n, s in msa.items():
        if s.replace("-", "") != seq[n] or len(positions[n]) != len(seq[n]):
            raise ValueError("Changed input residues")
        ids = iter(positions[n])
        placed = []
        for col, c in enumerate(s):
            if c != "-":
                k = next(ids)
                if c != "X":
                    placed.append((col, k))
        rows[n] = ("f", [k for _, k in placed], placed, 0)
    scores = _counts(rows.values())
    for label, r in _partition(rows, guide).items():
        total = r["proposed"] + r["possible"]
        scores[label] = 2 * r["correct"] / total if total else None
    return scores


def _trial(job):
    root, g, fid, guide, positions = job
    d = root / g
    d.mkdir()
    seq = {
        n: _translate(s)
        for n, s in _fasta(
            d.parent.parent / "prepared/orthogroups" / g / "input.cds.fa"
        ).items()
        if n in positions
    }
    if seq.keys() != positions.keys():
        raise ValueError("Missing primary input")
    groups = defaultdict(dict)
    for n, s in seq.items():
        groups[guide["child"][n]][n] = s
    start = perf_counter()
    profiles = []
    for i, c in enumerate(guide["eligible"]):
        sub = d / f"child{i}"
        sub.mkdir()
        profiles.append(_protein_msa(groups[c], sub))
    covered = {n for p in profiles for n in p}
    profiles.extend({n: s} for n, s in seq.items() if n not in covered)
    shared = perf_counter() - start
    # Candidate router sees only observed pre-merge child alignments.
    gap = sum(s.count("-") for p in profiles for s in p.values()) / sum(
        len(s) for p in profiles for s in p.values()
    )
    mismatch = total = 0
    for p in profiles:
        for col in zip(*p.values(), strict=True):
            counts = Counter(c for c in col if c not in "-X")
            total += sum(counts.values())
            mismatch += sum(counts.values()) - max(counts.values(), default=0)
    rows = []
    for mode in ["standard", "current", "consensus", "global", "local"]:
        start = perf_counter()
        if mode == "standard":
            msa = _protein_msa(seq, d)
        else:
            msa = _merge(profiles, d / mode, mode)
            _validate(profiles, msa)
        elapsed = perf_counter() - start
        path = _write_fasta_records(list(msa.items()), d / (mode + ".fa"))
        scores = _evaluate(msa, seq, positions, guide)
        rows.append(
            dict(
                group=g,
                family=fid,
                mode=mode,
                n=len(seq),
                gap=gap,
                mismatch=mismatch / total,
                children=len(profiles),
                seconds=elapsed + (shared if mode != "standard" else 0),
                profile_s=shared,
                sha256=_digest(path),
                **scores,
            )
        )
    _tsv(d / "scores.tsv", rows)
    print(g, flush=True)
    return rows


def _run(project, fold, workers):
    histories, copies, members = _index(project)
    root = project / ("merges-" + fold)
    root.mkdir(exist_ok=True)
    keys = defaultdict(set)
    for m in members:
        n = m["protein_id"]
        if copies[n]["isoform"] == "1":
            keys[m["orthogroup"]].add(n)
    with gzip.open(project / "data/truth/sites.jsonl.gz", "rt") as f:
        sites = dict(map(json.loads, f))
    children = defaultdict(dict)
    eligible = defaultdict(set)
    for r in _read(project / "calibration/alignment-members.tsv"):
        g = r["family"]
        children[g][r["protein_id"]] = r["child"]
        if r["eligible"] == "1":
            eligible[g].add(r["child"])
    jobs = []
    for g in sorted(children):
        fids = {copies[n]["family"] for n in keys[g]}
        if len(fids) != 1:
            raise ValueError("Mixed histories")
        fid = fids.pop()
        if histories[fid]["fold"] != fold:
            continue
        guide = dict(eligible=sorted(eligible[g]), child=children[g])
        jobs.append((root, g, fid, guide, {n: sites[n] for n in keys[g]}))
    print(len(jobs), "groups", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        scores = [r for rows in pool.map(_trial, jobs) for r in rows]
    _tsv(root / "scores.tsv", scores)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("fold", choices=("train", "test"))
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    _run(a.project.resolve(), a.fold, a.workers)
