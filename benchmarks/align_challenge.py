"""Deterministic alignment regression benchmark using unmodified plant CDS as templates."""

import argparse
import csv
import json
import random
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from twig.cli.subcommands import (
    get_parser_align_cds,
    get_parser_align_post,
    get_parser_align_pre,
)
from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import run_align_post
from twig.seqlab.align_pre import run_align_pre
from twig.seqlab.frame_table import _codons, _projection, _write_frames
from twig.seqlab.protein_alignment import _align_experimental
from twig.utils.provenance import provenance_workflow
from twig.utils.stages import _run_stage

_CASES = (
    "intact",
    "divergent",
    "paralog",
    "fragment",
    "intron",
    "extension",
    "exon_loss",
    "compensating",
    "two_shifts",
    "terminal",
)
_MODES = ("macse", "guarded", "independent-local", "consensus")


@provenance_workflow
def _consensus(args):
    _align_experimental(args, multi_anchor=True)


def _controls(dna, case, seed):
    """Make coordinate-labelled copies, with no exact ancestral sequence in the panel."""
    rng = random.Random(str(seed))

    def variant(s, rate):
        codons = [s[i : i + 3] for i in range(0, len(s), 3)]
        for i in rng.sample(range(1, len(codons) - 1), int(rate * len(codons))):
            while True:
                alt = "".join(rng.choices("ACGT", k=3))
                if _translate(alt) not in {"*", _translate(codons[i])}:
                    codons[i] = alt
                    break
        return "".join(codons)

    data = {
        f"T{i}__peer": variant(dna, (0.29 if case == "divergent" else 0.09) + 0.02 * i)
        for i in range(6)
    }
    if case == "paralog":
        # Closely related competitors share a deletion and a duplicated domain.
        other = dna[:120] + dna[150:240] + dna[210:]
        for i in range(3):
            data[f"T{i}__other"] = variant(other, 0.04)
    idx = list(range(len(dna)))
    extra = ""
    if case == "fragment":
        idx = idx[90:234]
    if case == "exon_loss":
        idx = idx[:120] + idx[195:]
    if case == "terminal":
        idx = idx[:-1]
    if case in {"compensating", "two_shifts"}:
        idx = idx[:90] + idx[91:150] + [None] + idx[150:]
        extra = "A"
        if case == "two_shifts":
            idx = idx[:210] + idx[211:270] + [None] + idx[270:]
            extra += "C"
    if case in {"extension", "intron"}:
        start = 0 if case == "extension" else 150
        extra = "".join(rng.choices("ACGT", k=96))
        idx = idx[:start] + [None] * len(extra) + idx[start:]
    added = iter(extra)
    data["Q__query"] = "".join(dna[i] if i is not None else next(added) for i in idx)
    assert dna not in list(data.values())[:-1]
    return data, idx


def _positions(row, idx, filtered=None):
    """Translate retained original bases into 1-based raw or uniquely mapped codons."""
    raw = _codons(row)
    projection = _projection(raw, _codons(filtered)) if filtered is not None else None
    cols = [i for i, triplet in raw for c in triplet if c not in "-!"]
    return {
        base: col if projection is None else projection[col][0]
        for base, col in zip(idx, cols, strict=True)
        if base is not None and (projection is None or col in projection)
    }


def _score(raw, post, ev, truth):
    query, peer = "Q__query", "T0__peer"

    def kept(name):
        return [i for a, b in ev[name]["retained_intervals"] for i in range(a, b)]

    selected = [truth[i] for i in kept(query)]
    result = dict(
        insert_retained=selected.count(None),
        source_retained=len(selected) - selected.count(None),
    )
    # Use the unedited-coordinate homolog, never a copy of the query.
    for stage in ("raw", "filtered"):

        def positions(name, indices):
            if name not in raw or (stage == "filtered" and name not in post):
                return {}
            return _positions(
                raw[name], indices, post.get(name) if stage == "filtered" else None
            )

        q = positions(query, selected)
        p = positions(peer, kept(peer))
        common = q.keys() & p.keys()
        valid = [
            i for i in common if i % 3 == 0 and i + 1 in common and i + 2 in common
        ]
        result[stage + "_comparable"] = len(valid)
        result[stage + "_correct"] = sum(
            len({q[j] for j in range(i, i + 3)} | {p[j] for j in range(i, i + 3)}) == 1
            for i in valid
        )
    return result


def _stage(operation, parser, args, expected, prefix):
    result = _run_stage(operation, parser, args, expected, prefix)
    if result["status"] != "completed":
        raise RuntimeError(result)
    return result["seconds"]


def _run(item):
    source, case, out, seed, placement, policy, modes = item
    out.mkdir(parents=True)
    name, dna = next(
        (n, s.upper()[:360])
        for n, s in _unique_fasta(source)
        if len(s) >= 360
        and set(s.upper()) <= set("ACGT")
        and "*" not in _translate(s.upper()[:360])
    )
    data, truth = _controls(dna, case, seed)
    fasta = out / "original.fa"
    fasta.write_text("".join(f">{key}\n{seq}\n" for key, seq in data.items()))
    (out / "truth.json").write_text(
        json.dumps(dict(template=name, source=str(source), source_offsets=truth))
    )
    pre = out / "pre.nt.fa"
    pre_time = _stage(
        run_align_pre,
        get_parser_align_pre,
        [
            "-i",
            fasta,
            "-o",
            pre,
            "--trim-method",
            "homolog-blocks",
            "--fragment-policy",
            policy,
        ],
        pre,
        pre,
    )
    ev = out / "pre.nt.fa.homolog-blocks.json"
    evidence = json.loads(ev.read_text())["sequences"]
    inputs = dict(_unique_fasta(pre))
    rows = []
    for mode in modes:
        d = out / mode
        d.mkdir()
        raw = d / "aligned.nt.fa"
        post = d / "filtered"
        final = d / "filtered.nt.fa"
        multi = mode == "consensus"
        args = [
            "-i",
            pre,
            "-o",
            raw,
            "--engine",
            "hybrid",
            "--pre-evidence",
            ev,
            "--audit-frames",
            "--enrichment-method",
            "independent-local" if multi else mode,
        ]
        if placement:
            # Isolate the placement experiment from peer flag propagation.
            # Keep the true pretrim, and specify only the test copy as uncertain.
            args = args[:6] + [
                "--enrichment-method",
                "independent-local" if multi else mode,
                "--seq-lr",
                "^Q__",
            ]
        seconds = _stage(
            _consensus if multi else run_align_cds, get_parser_align_cds, args, raw, raw
        )
        post_time = _stage(
            run_align_post, get_parser_align_post, ["-i", raw, "-o", post], final, post
        )
        if not placement:
            _write_frames(pre, raw, post)
        msa = dict(_unique_fasta(raw))
        retained = dict(_unique_fasta(final))
        assert {
            k: s.replace("-", "").replace("!", "") for k, s in msa.items()
        } == inputs
        receipt = json.loads((d / "aligned.nt.fa.engine.json").read_text())
        q = "Q__query"
        entry = receipt["placements"].get(q, {})
        from twig.seqlab.frame_audit import _markers

        expected = {
            "compensating": [(90, 1), (149, 2)],
            "two_shifts": [(90, 1), (149, 2), (210, 1), (269, 2)],
            "terminal": [(357, 1)],
        }.get(case, [])
        kept = [j for a, b in evidence[q]["retained_intervals"] for j in range(a, b)]
        observed = [
            (kept[offset], missing) for offset, missing in _markers(msa.get(q, ""))
        ]
        recovered = sum(
            any(abs(i - j) <= 3 and n == m for j, m in observed) for i, n in expected
        )
        rows.append(
            dict(
                template=name,
                fragment_policy=policy,
                placement_control=placement,
                expected=len(expected),
                recovered=recovered,
                partial_codons=len(observed),
                case=case,
                mode=mode,
                pre_s=pre_time,
                cds_s=seconds,
                post_s=post_time,
                pre=q in inputs,
                post=q in retained,
                route=entry.get("placed_by", "excluded"),
                reason=entry.get("local_reason", ""),
                markers=entry.get("frameshift_markers", 0),
                **_score(msa, retained, evidence, truth),
            )
        )
    return rows


def _main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("templates", type=Path, nargs="+")
    parser.add_argument(
        "--fragment-policy", choices=["reviewed", "reviewed-short"], default="reviewed"
    )
    parser.add_argument("--modes", choices=_MODES, nargs="+", default=_MODES)
    parser.add_argument("--placement-control", action="store_true")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    items = [
        (
            p,
            case,
            args.output / f"template{i}" / case,
            i,
            args.placement_control,
            args.fragment_policy,
            args.modes,
        )
        for i, p in enumerate(args.templates)
        for case in _CASES
    ]
    with ProcessPoolExecutor(args.workers) as pool, (args.output / "results.tsv").open(
        "x"
    ) as dest:
        writer = None
        for rows in pool.map(_run, items):
            if writer is None:
                writer = csv.DictWriter(dest, delimiter="\t", fieldnames=rows[0].keys())
                writer.writeheader()
            writer.writerows(rows)
            dest.flush()


if __name__ == "__main__":
    _main()
