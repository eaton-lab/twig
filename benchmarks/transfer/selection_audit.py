"""Audit the codon support for simulated BUSTED calls with archived site likelihoods."""

import argparse
import csv
import gzip
import json
import math
from collections import Counter
from pathlib import Path

from twig.seqlab.selection_guard import _gap_distance

from .indel_results import _ancestry
from .placement import _column_map, _fasta
from .score import _read
from .selection_comparison import _project
from .simulate import _digest, _tsv
from .assembly_scale import _metrics, _tips


def _support(root, row):
    """Decompose a fitted LRT without treating components as individual tests."""
    folder = root / row["group"] / row["samples"] / "fits" / row["fit"] / "busted"
    receipt = json.loads((folder / "receipt.json").read_bytes())
    path = folder / receipt["path"]
    if (receipt["sha"], receipt["tree_sha"], receipt["digest"]) != (
        row["sha"],
        row["tree_sha"],
        row["result_sha"],
    ) or _digest(path) != row["result_sha"]:
        raise ValueError("Unmatched BUSTED fit")
    data = json.loads(path.read_bytes())
    site = data["Site Log Likelihood"]
    # Only the reoptimized null gives the likelihood ratio tested by HyPhy.
    delta = [
        2 * (x - y)
        for x, y in zip(
            site["unconstrained"][0], site["optimized null"][0], strict=True
        )
    ]
    if len(delta) != int(row["codons"]) or not math.isclose(
        sum(delta), float(row["lrt"]), abs_tol=1e-6
    ):
        raise ValueError("Site likelihoods do not recover the test statistic")
    return delta


def _source(folder, truth):
    raw = _fasta(folder / "aligned.nt.fa")
    primary = _fasta(folder / "phylogeny.nt.fa")
    origin = {j: i for i, j in _column_map(raw, primary).items()}
    lookup = _ancestry(raw, truth["sites"])
    distance = _gap_distance(raw)
    return raw, primary, origin, lookup, distance


def _contributions(rows, lookup, source, distance, support):
    """Record aligned positions and ancestral identities for each contributing copy."""
    for j, value in enumerate(support, 1):
        ids = {n: lookup[n, j] for n in rows if (n, j) in lookup}
        counts = Counter(ids.values())
        cols = {n: source[n, j] for n in ids}
        yield dict(
            codon=j,
            delta=value,
            depth=len(ids),
            mixed=int(len(counts) > 1),
            distance=min((distance[c] for c in cols.values()), default=-1),
            wrong_pairs=math.comb(len(ids), 2)
            - sum(math.comb(v, 2) for v in counts.values()),
            origins=",".join(f"{n}:{cols[n]}:{v}" for n, v in sorted(ids.items())),
        )


def _audit(data, fits, final, out):
    out.mkdir(parents=True, exist_ok=True)
    stages = []
    next_oracle = {
        (r["group"], r["samples"]): r["sha"]
        for r in _read(final / "alignments.tsv")
        if r["arm"] == "oracle"
    }
    drivers = []
    calls = [
        r
        for r in _read(final / "calls.tsv")
        if r["method"] == "busted" and r["arm"] in ("phylogeny", "selection")
    ]
    index = {(r["group"], r["samples"], r["arm"]): r for r in calls}
    if len(calls) != len(index) or len(index) != 3200:
        raise ValueError("Incomplete fit table")
    with gzip.open(out / "sites.tsv.gz", "wt") as stream:
        writer = None
        for (group, size, arm), r in index.items():
            if arm != "phylogeny":
                continue
            folder = data / group / size
            truth = json.loads((folder.parent / "truth.json").read_bytes())
            raw, primary, original, ancestry, distance = _source(folder, truth)
            oracle = _fasta(folder / "oracle.nt.fa")
            if set(oracle) != set(raw) or any(
                oracle[n].replace("---", "") != s.replace("---", "")
                for n, s in raw.items()
            ):
                raise ValueError("Altered raw CDS")
            key = dict(
                group=group,
                samples=size,
                regime=r["regime"],
                foreground=r["foreground"],
                length=r["length"],
            )
            base = _metrics(raw, ancestry, truth, _tips(8))
            full = _metrics(raw, ancestry, truth, set(raw))
            stages.append(
                dict(
                    **key,
                    chosen=json.loads((folder / "filtered.adaptive.json").read_bytes())[
                        "selected"
                    ],
                    raw_recall=base["recall"],
                    post_recall=r["focal_recall"],
                    raw_precision=base["precision"],
                    post_precision=r["focal_precision"],
                    raw_f1=base["f1"],
                    post_f1=r["focal_f1"],
                    all_raw_recall=full["recall"],
                    all_post_recall=r["recall"],
                    lost_true=full["correct"] - int(r["correct"]),
                    removed_false=full["incorrect"] - int(r["incorrect"]),
                    near=sum(distance[i] <= 1 for i in original.values())
                    / len(original),
                )
            )
            for a in ["phylogeny", "selection"]:
                row = index[group, size, a]
                if (
                    _digest(folder / (a + ".nt.fa")) != row["sha"]
                    or _digest(folder / "oracle.nt.fa") != next_oracle[group, size]
                ):
                    raise ValueError("Alignment changed")
                if row["call"] != "1":
                    continue
                rows = _fasta(folder / (a + ".nt.fa"))
                if rows == primary:
                    lookup = {
                        (n, j): ancestry[n, i]
                        for j, i in original.items()
                        for n in raw
                        if (n, i) in ancestry
                    }
                    src = {(n, j): original[j] for n, j in lookup}
                else:
                    trace = json.loads((folder / "selection.json").read_bytes())[
                        "primary_by_copy"
                    ]
                    lookup = _project(rows, primary, trace, original, ancestry)
                    src = {(n, j): original[trace[n][j - 1]] for n, j in lookup}
                scored = _metrics(rows, lookup, truth, set(rows))
                if any(
                    scored[k] != int(row[k])
                    for k in ("correct", "incorrect", "possible")
                ):
                    raise ValueError("Ancestry projection mismatch")
                parts = list(
                    _contributions(rows, lookup, src, distance, _support(fits, row))
                )
                best = max(parts, key=lambda x: x["delta"])
                info = dict(**key, arm=a)
                for part in parts:
                    record = dict(**info, **part)
                    if writer is None:
                        writer = csv.DictWriter(
                            stream, delimiter="\t", fieldnames=list(record)
                        )
                        writer.writeheader()
                    writer.writerow(record)
                drivers.append(
                    dict(
                        **info,
                        p=row["p"],
                        lrt=row["lrt"],
                        **best,
                        total_sites=len(parts),
                        mixed_sites=sum(x["mixed"] for x in parts),
                        mixed_positive=sum(
                            max(x["delta"], 0) * x["mixed"] for x in parts
                        ),
                        positive=sum(max(x["delta"], 0) for x in parts),
                    )
                )
    _tsv(out / "stages.tsv", stages)
    _tsv(out / "drivers.tsv", drivers)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("data", "fits", "final", "out"):
        p.add_argument(field, type=Path)
    _audit(**vars(p.parse_args()))
