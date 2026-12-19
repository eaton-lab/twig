"""Run post-filter alternatives and apply Twig's existing profile score."""

import argparse
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from twig.seqlab.align_calibrate import _codon_support, _recommend
from twig.seqlab.align_settings import _grid

from .ml_trial import _callable
from .placement import _fasta
from .score import _read
from .simulate import _digest, _tsv


def _run(root, out, g):
    # Locate the immutable attempt selected by the completed family receipt.
    doc = json.loads((root / "twig-post" / g / "family.json").read_bytes())
    p = root / doc["family"][5]
    raw = p.parents[2] / "twig-align" / g / "aligned.nt.fa"
    folder = out / "skip" / g
    folder.mkdir(parents=True, exist_ok=False)
    with (folder / "log").open("x") as f:
        subprocess.run(
            [
                "twig",
                "align-post",
                "-i",
                str(raw),
                "-o",
                str(folder / "filtered"),
                "--skip-trimal",
            ],
            check=True,
            stdout=f,
            stderr=f,
            env={
                **os.environ,
                "JAVA_TOOL_OPTIONS": "-XX:ActiveProcessorCount=1 -Xmx1g",
            },
        )


def _rank(root, out):
    profiles = _grid(["align-post.skip-trimal=false,true"])
    trials = []
    ranks = []
    for r in _read(root / "families.tsv"):
        g = r["orthogroup"]
        doc = json.loads((root / "twig-post" / g / "family.json").read_bytes())
        samples = {x[2] for x in doc["copies"]}
        paths = [root / r["selected_alignment"], out / "skip" / g / "filtered.nt.fa"]
        if _digest(paths[0]) != r["sha256"]:
            raise ValueError("Stale baseline")
        post, alt = map(_fasta, paths)
        if not post.keys() <= alt.keys():
            raise ValueError("Missing previously retained copies")
        for name, msa in zip(profiles, [post, alt], strict=True):
            passed = len({n.split("__")[0] for n in msa}) >= 6
            shared, occ = _codon_support(msa, samples)
            trials.append(
                dict(
                    orthogroup=g,
                    setting=name,
                    coverage="eligible" if passed else "held",
                    stage_status="completed",
                    shared_codons=shared,
                    assembly_codon_occupancy=occ,
                )
            )
        ranking = _recommend(trials[-2:], profiles, 0.5, preset="hybrid")
        scores = {x["setting"]: x["mean_utility"] for x in ranking["ranking"]}
        retained = _callable(post) / _callable({n: alt[n] for n in post})
        ranks.append(
            dict(
                group=g,
                post_score=scores["profile-01"],
                skip_score=scores["profile-02"],
                winner=ranking["ranking"][0]["setting"],
                fraction=retained,
                extra=len(alt) - len(post),
            )
        )
    (out / "ranking.json").write_text(
        json.dumps(_recommend(trials, profiles, 0.5, preset="hybrid"), indent=2)
    )
    _tsv(out / "ranks.tsv", ranks)
    _tsv(out / "coverage.tsv", trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--subset", choices=["severe", "remaining", "all", "rank"], default="all"
    )
    parser.add_argument("--workers", type=int, default=4)
    a = parser.parse_args()
    project = a.root / "standard"
    severe = {r["group"] for r in _read(a.out / "design.tsv") if r["arm"] == "edge"}
    if a.subset != "rank":
        groups = [
            r["orthogroup"]
            for r in _read(project / "families.tsv")
            if a.subset == "all"
            or (r["orthogroup"] in severe) == (a.subset == "severe")
        ]
        with ThreadPoolExecutor(a.workers) as pool:
            list(pool.map(lambda g: _run(project, a.out, g), groups))
    if a.subset != "severe":
        _rank(project, a.out)
