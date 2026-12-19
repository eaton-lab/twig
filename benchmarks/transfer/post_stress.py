"""Challenge the post-filter scorer with synthetic disruptions at known columns."""

import argparse
import json
from math import comb
from pathlib import Path

from twig.cli.subcommands import get_parser_align_post
from twig.seqlab.adaptive_post import _adaptive_post
from twig.seqlab.align_post import run_align_post, write_fasta_from_dict

from .history import SAMPLES, _species
from .placement import _column_map, _fasta
from .simulate import REGIMES, SENSE, _evolve, _rng, _tsv


def _challenge(regime, rep, seed=5092382):
    rng = _rng(f"post-{seed}", regime, rep)
    evolved = _evolve(_species(), rng, 210, regime)
    names = rng.sample(list(SAMPLES), 12)
    observed = {}
    for i, n in enumerate(names):
        row = evolved[n, "A"]
        if i < 3:
            row = row[len(row) // 3 :]
        observed[n] = dict(row)
    # Reserve a block in the middle of the ancestral sites. Independently
    # generated residues share alignment columns but never share ancestry.
    labels = sorted({k for row in observed.values() for k in row})
    boundary = sum(k < 105 for k in labels)
    unrelated = range(boundary + 1, boundary + 19)
    rows = {}
    for i, n in enumerate(names):
        seq = [observed[n].get(k, "---") for k in labels]
        if i == 3:
            marker = min(
                (j for j, c in enumerate(seq) if c != "---"), key=lambda j: abs(j - 80)
            )
            seq[marker] = seq[marker][:2] + "!"
        seq[boundary:boundary] = (
            rng.choices(SENSE, k=18) if i < (3, 6, 9)[rep % 3] else ["---"] * 18
        )
        rows[n + "__copy"] = "".join(seq)
    return rows, unrelated


def _pairs(rows, unrelated, raw):
    # The shared placement utility maps input columns to export columns.
    # Invert that map before looking up ancestry in the original alignment.
    projection = (
        {out: source for source, out in _column_map(raw, rows).items()}
        if rows != raw
        else None
    )
    good = bad = uncertain = 0
    # Keep all-gap cells in place when counting within-column pairs.
    for offset in range(0, len(next(iter(rows.values()))), 3):
        col = offset // 3 + 1
        pairs = comb(
            sum(set(seq[offset : offset + 3]) <= set("ACGT") for seq in rows.values()),
            2,
        )
        origin = projection.get(col) if projection is not None else col
        if origin is None:
            uncertain += pairs
        elif origin in unrelated:
            bad += pairs
        else:
            good += pairs
    return good, bad, uncertain


def _run(root, seed, repeats):
    records = []
    for regime in REGIMES:
        for rep in range(repeats):
            folder = root / f"{regime}-{rep}"
            folder.mkdir(parents=True, exist_ok=True)
            rows, unrelated = _challenge(regime, rep, seed)
            path = folder / "challenge.fa"
            if path.exists():
                if _fasta(path) != rows:
                    raise ValueError("Mismatched stress case")
            else:
                write_fasta_from_dict(path, rows)
                prefix = folder / "filtered"
                result = _adaptive_post(
                    run_align_post,
                    get_parser_align_post,
                    ["-i", path, "-o", prefix],
                    prefix,
                    path,
                    {"min_samples": 6, "check_recovered_blocks": True},
                )
                if result["status"] != "completed":
                    raise ValueError(result)
            report = json.loads((folder / "filtered.adaptive.json").read_bytes())
            guarded = report["selected"]
            evidence = report["local_homology"]
            (folder / "blocks.json").write_text(json.dumps(evidence, indent=2))
            for name, trial in report["candidates"].items():
                out = folder / "filtered.candidates" / name / "filtered.nt.fa"
                msa = _fasta(out)
                if any("!" in seq for seq in msa.values()):
                    raise ValueError("Unmasked disruption")
                good, bad, uncertain = _pairs(msa, unrelated, rows)
                total, _, _ = _pairs(rows, unrelated, rows)
                if bad > 18 * comb((3, 6, 9)[rep % 3], 2) or good > total:
                    raise ValueError("Projection exceeds available evidence")
                records.append(
                    dict(
                        regime=regime,
                        rep=rep,
                        foreign_rows=(3, 6, 9)[rep % 3],
                        arm=name,
                        selected=int(name == evidence["initial"]),
                        guarded=int(name == guarded),
                        local_status=evidence["status"],
                        score=trial["score"],
                        marker_row_retained=int(list(rows)[3] in msa),
                        correct=good,
                        possible=total,
                        false=bad,
                        unmapped=uncertain,
                    )
                )
            _tsv(root / "stress.tsv", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=5092382)
    parser.add_argument("--repeats", type=int, default=6)
    args = parser.parse_args()
    _run(args.output, args.seed, args.repeats)
