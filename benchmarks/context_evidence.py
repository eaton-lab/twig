"""Freeze synteny and cross-clade challenges before inspecting global assignments."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from context_inflation import _pairs
from twig.seqlab.diamond_pw import _hit_index
from twig.seqlab.families import _load_search
from twig.seqlab.family_context import _checked, _markers
from twig.seqlab.family_graph import _read_block
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _best(matrix):
    """Return unique best hits only. A tie must not be resolved by inventory order."""
    n = matrix.shape[0]
    score = np.zeros(n)
    target = np.full(n, -1, dtype=np.int64)
    if not matrix.nnz:
        return score, target
    start = matrix.indptr[:-1]
    present = np.flatnonzero(np.diff(matrix.indptr) > 0)
    score[present] = np.maximum.reduceat(matrix.data, start[present])
    hit = np.flatnonzero(matrix.data == np.repeat(score, np.diff(matrix.indptr)))
    rows = np.searchsorted(matrix.indptr, hit, side="right") - 1
    unique = np.bincount(rows, minlength=n)[rows] == 1
    target[rows[unique]] = matrix.indices[hit[unique]]
    return score, target


def _challenge(search, source, ids, lengths, locus):
    samples = [s["assembly"].split("_")[0] for s in source["samples"]]
    oro = {"Orobanche", "Melampyrum", "Pedicularis", "Striga"}
    near = oro | {"Lindenbergia"}
    offset = np.cumsum([0] + [len(x) for x in lengths])
    hits = _hit_index(source)

    def best(i, j):
        h = hits[i, j]
        mat = _read_block(
            search / h["path"], h["sha256"], (len(lengths[i]), len(lengths[j])), False
        )
        score, k = _best(mat)
        return score, np.where(k < 0, -1, k + offset[j])

    cases = []
    for i, name in enumerate(samples):
        if name not in oro | {"Cuscuta"}:
            continue
        related = near if name in oro else {"Ipomoea", "Solanum"}
        n = len(lengths[i])
        top = np.zeros((2, n))
        match = np.full((2, n), -1, dtype=np.int64)
        reverse = np.full(len(ids), -1, dtype=np.int64)
        rev_score = np.zeros(len(ids))
        for j, other in enumerate(samples):
            if i == j:
                continue
            side = int(other not in related)
            s, k = best(i, j)
            match[side, s == top[side]] = -1
            mask = s > top[side]
            match[side, mask] = k[mask]
            top[side, mask] = s[mask]
            sl = slice(offset[j], offset[j + 1])
            rev_score[sl], reverse[sl] = best(j, i)
        # The distant hit reciprocates to the focal protein. Its weaker
        # ingroup hit returns preferentially to another locus of that parasite.
        candidates = {}
        for k in np.flatnonzero(
            (match >= 0).all(axis=0)
            & (top[1] >= 1.1 * top[0])
            & (top[0] >= 0.5 * top[1])
        ):
            q = k + offset[i]
            r, d = match[:, k]
            a = reverse[r]
            if a < 0 or reverse[d] != q or rev_score[r] < 1.05 * top[0, k]:
                continue
            if q not in locus or a not in locus or locus[q] == locus[a]:
                continue
            if match[0, a - offset[i]] != r:
                continue
            # Within a native gene use its strongest distant match just once.
            row = (
                float(top[1, k]),
                int(q),
                int(d),
                int(a),
                int(r),
                float(top[0, k]),
                float(rev_score[r]),
            )
            candidates[locus[q]] = max(row, candidates.get(locus[q], row))
        print(name, len(candidates), flush=True)
        cases.extend(candidates.values())
    return cases


def _run(root, archive, out):
    out.mkdir()
    search = root / "search"
    receipt = json.loads((root / "families/twig-families.json").read_text())
    _checked(search / "search.json", receipt["search_sha256"])
    members = _checked(root / "families/memberships.tsv", receipt["memberships_sha256"])
    pins = json.loads((archive / "report.json").read_text())
    if pins["memberships_sha256"] != receipt["memberships_sha256"]:
        raise TwigError("Unexpected neighborhood source")
    source, ids, lengths = _load_search(search)
    index = {p: i for i, (_, p) in enumerate(ids)}
    lens = np.concatenate(lengths)
    base = []
    with members.open() as f:
        for i, r in enumerate(csv.DictReader(f, delimiter="\t")):
            if index[r["protein_id"]] != i:
                raise TwigError("Index mismatch")
            base.append(r["orthogroup"])
    if len(base) != len(ids):
        raise TwigError("Incomplete index")
    manifest = root / "prepared/orthogroups/manifest.tsv"
    _checked(
        manifest,
        json.loads((root / "prepared/prepare.json").read_text())["orthogroups"][
            "manifest_sha256"
        ],
    )
    with manifest.open() as f:
        eligible = {
            r["orthogroup"]
            for r in csv.DictReader(f, delimiter="\t")
            if int(r["samples"]) >= 6 and r["path"]
        }
    if len(eligible) != 11016:
        raise TwigError("Unexpected prepared panel")
    groups = defaultdict(list)
    locus = {}
    with gzip.open(archive / "loci.tsv.gz", "rt") as f:
        for serial, row in enumerate(csv.DictReader(f, delimiter="\t")):
            reps = defaultdict(list)
            for p in row["proteins"].split(","):
                i = index[p]
                if i in locus or base[i] not in row["family"].split(","):
                    raise TwigError("Duplicate or unmatched native parent")
                locus[i] = serial
                if base[i] in eligible:
                    reps[base[i]].append(i)
            for g, choices in reps.items():
                groups[g].append(
                    (max(choices, key=lambda i: lens[i]), row["neighbors"])
                )
    print("Indexed", len(groups), len(locus), flush=True)
    if len(locus) != 700010:
        raise TwigError("Unexpected locus coverage")
    with gzip.open(out / "labels.tsv.gz", "xt") as f:
        for g, rows in groups.items():
            markers = []
            for i, blob in rows:
                flanks = {int(k): v for k, v in json.loads(blob).items()}
                markers.append({**_markers(flanks, g), **_markers(flanks, g, True)})
            pos, neg = _pairs([ids[i][0] for i, _ in rows], markers)
            for label, pairs in (("together", pos), ("apart", neg)):
                for a, b in sorted(pairs):
                    print(g, label, rows[a][0], rows[b][0], sep="\t", file=f)
    del groups
    events = _challenge(search, source, ids, lengths, locus)
    with (out / "challenges.tsv").open("w") as f:
        print(
            "distant_score",
            "query",
            "distant",
            "native",
            "relative",
            "near_score",
            "native_score",
            sep="\t",
            file=f,
        )
        for row in events:
            print(*row, sep="\t", file=f)
    if not events:
        raise TwigError("No testable cross-clade cases")
    _checked(members, receipt["memberships_sha256"])
    (out / "evidence.json").write_text(
        json.dumps(
            dict(
                members=receipt["memberships_sha256"],
                cases=len(events),
                labels=digest_file(out / "labels.tsv.gz"),
                challenges=digest_file(out / "challenges.tsv"),
                archive=digest_file(archive / "loci.tsv.gz"),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("-o", type=Path, required=True)
    args = p.parse_args()
    _run(args.root, args.archive, args.o)
