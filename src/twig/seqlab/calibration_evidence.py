"""Select independent native-locus and cross-clade controls for calibration."""

import csv
import gzip
import json
from collections import defaultdict
from itertools import combinations

import numpy as np
from loguru import logger

from twig.seqlab.diamond_pw import _hit_index
from twig.seqlab.family_context import _index, _markers, _match
from twig.seqlab.family_graph import _read_block
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _pairs(taxa, anchors):
    """Find reciprocal unique brackets and crossed pairs of two such tracks."""
    # Compare only genes sharing a possible marker, never across identical taxa.
    by_marker = defaultdict(list)
    scores = defaultdict(dict)
    for i, flanks in enumerate(anchors):
        possible = {j for marker in flanks for j in by_marker[marker]}
        for j in possible:
            if taxa[i] != taxa[j] and (s := _match(flanks, anchors[j])):
                scores[i, taxa[j]][j] = scores[j, taxa[i]][i] = s
        for marker in flanks:
            by_marker[marker].append(i)
    best = {}
    for key, targets in scores.items():
        high = max(targets.values())
        if list(targets.values()).count(high) == 1:
            best[key] = max(targets, key=targets.get)
    tracks = defaultdict(list)
    for (i, sample), j in best.items():
        if taxa[i] < sample and best.get((j, taxa[i])) == i:
            tracks[taxa[i], sample].append((i, j))
    positives = set()
    negatives = set()
    for pair, matches in tracks.items():
        for i, j in matches:
            positives.add(tuple(sorted((i, j))))
        for (i, j), (k, h) in combinations(matches, 2):
            # An alternative supported by any bilateral bracket is ambiguous.
            if h not in scores[i, pair[1]] and j not in scores[k, pair[1]]:
                negatives.update([tuple(sorted((i, h))), tuple(sorted((k, j)))])
    if positives & negatives:
        raise TwigError("Conflicting evaluation pairs")
    return positives, negatives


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


def _challenge(search, source, ids, lengths, locus, taxa, clades):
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
    for i, name in enumerate(taxa):
        if name not in clades:
            continue
        related = clades[name]
        n = len(lengths[i])
        top = np.zeros((2, n))
        match = np.full((2, n), -1, dtype=np.int64)
        reverse = np.full(len(ids), -1, dtype=np.int64)
        rev_score = np.zeros(len(ids))
        for j, other in enumerate(taxa):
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
        logger.info("{} provided {} cross-clade controls", name, len(candidates))
        cases.extend(candidates.values())
    return cases


def _clades(args, taxa, pooled):
    """Require an explicit species comparison rather than guessing from names."""
    clades = {}
    for spec in args.hgt_group or []:
        if not args.prepared or pooled:
            raise TwigError(
                "Automatic --hgt-group requires --prepared with one assembly per taxon. For pooled haplotypes use --hgt-cases."
            )
        focal, sep, others = spec.partition("=")
        targets = focal.split(",")
        near = set(targets + others.split(","))
        if (
            not sep
            or not near < taxa
            or len(near) < 2
            or len(near) != len(targets) + len(others.split(","))
        ):
            raise TwigError(
                f"Invalid --hgt-group {spec}. Use unique sample IDs, leaving at least one distant taxon."
            )
        for t in targets:
            if t in clades:
                raise TwigError(f"Repeated focal taxon {t}")
            clades[t] = near
    return clades


_COLS = ("query", "distant", "native", "relative")


def _read_cases(path, index, samples):
    cases = []
    seen = set()
    with path.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        if not set(_COLS).issubset(rows.fieldnames or ()):
            raise TwigError(f"{path} requires columns {', '.join(_COLS)}")
        for row in rows:
            try:
                q, d, a, r = (index[row[k]] for k in _COLS)
            except KeyError as exc:
                raise TwigError(
                    f"{path}:{rows.line_num} unknown protein {exc}"
                ) from exc
            if (
                samples[q] != samples[a]
                or len({samples[q], samples[d], samples[r]}) != 3
                or q == a
                or q in seen
            ):
                raise TwigError(
                    f"{path}:{rows.line_num} expected a unique query, another native copy and two other taxa"
                )
            seen.add(q)
            cases.append((q, d, a, r))
    if not cases:
        raise TwigError("Empty --hgt-cases table")
    return cases


def _native(args, out, members, pin, ids, lengths, samples, groups, base, index):
    from twig.seqlab.calibration_score import _sizes

    prepared = args.prepared
    meta = json.loads((prepared / "prepare.json").read_text())
    if meta.get("family_inference_sha256") != pin or meta["orthogroups"][
        "orthogroups_sha256"
    ] != digest_file(members):
        raise TwigError("Prepared annotations do not match the baseline families")
    available = {
        s
        for s, v in meta["samples"].items()
        if v.get("gff") and s in meta.get("effective_parent_maps", {})
    }
    if not available:
        raise TwigError("No native GFF-linked maps in --prepared")

    def report(sample, counts, **kwargs):
        logger.info(
            "{} linked {:,} assigned proteins to native loci",
            sample,
            counts.get("linked", 0),
        )

    _index(prepared, members, set(), out, available=available, report=report)
    eligible = _sizes(base, np.unique(samples, return_inverse=True)[1]) >= args.min_taxa
    lens = np.concatenate(lengths)
    locus = {}
    rows = defaultdict(list)
    # Isoforms share one vote at a native locus. Use all assigned genes as
    # potential flanks, including ones that failed the taxon threshold.
    with gzip.open(out / "loci.tsv.gz", "rt") as f:
        for serial, row in enumerate(csv.DictReader(f, delimiter="\t")):
            reps = defaultdict(list)
            for name in row["proteins"].split(","):
                i = index[name]
                if (
                    i in locus
                    or ids[i][0] != row["taxon"]
                    or groups[i] not in row["family"].split(",")
                ):
                    raise TwigError(f"Ambiguous native parent for {name}")
                locus[i] = serial
                if eligible[base[i]]:
                    reps[groups[i]].append(i)
            for g, choices in reps.items():
                rows[g].append((max(choices, key=lambda i: lens[i]), row["neighbors"]))
    pairs = {"together": [], "apart": []}
    with gzip.open(out / "labels.tsv.gz", "xt") as f:
        for g, group in rows.items():
            anchors = []
            for i, blob in group:
                flanks = {int(k): v for k, v in json.loads(blob).items()}
                anchors.append({**_markers(flanks, g), **_markers(flanks, g, True)})
            links = _pairs([samples[i] for i, _ in group], anchors)
            for kind, edges in zip(pairs, links, strict=True):
                for a, b in sorted(edges):
                    x, y = group[a][0], group[b][0]
                    print(g, kind, x, y, sep="\t", file=f)
                    pairs[kind].append((x, y))
    logger.info(
        "Neighborhood evidence covers {:,} loci with {:,} conserved and {:,} crossed pairs",
        len(set(locus.values())),
        len(pairs["together"]),
        len(pairs["apart"]),
    )
    return locus, pairs


def _evidence(
    args, out, members, pin, source, ids, lengths, samples, groups, base, clades
):
    pins = {"baseline": pin, "clades": {k: sorted(v) for k, v in clades.items()}}
    index = {p: i for i, (_, p) in enumerate(ids)}
    pairs = {}
    cases = []
    if args.prepared:
        pins["prepared"] = digest_file(args.prepared / "prepare.json")
        locus, pairs = _native(
            args, out, members, pin, ids, lengths, samples, groups, base, index
        )
        if clades:
            taxa = [samples[i] for i in np.cumsum([0, *map(len, lengths[:-1])])]
            events = _challenge(args.search, source, ids, lengths, locus, taxa, clades)
            cases = [row[1:5] for row in events]
            with (out / "challenges.tsv").open("w") as f:
                print(
                    "distant_score",
                    *_COLS,
                    "near_score",
                    "native_score",
                    sep="\t",
                    file=f,
                )
                for row in events:
                    print(*row, sep="\t", file=f)
    if args.hgt_cases:
        pins["hgt_cases"] = digest_file(args.hgt_cases)
        cases = _read_cases(args.hgt_cases, index, samples)
    if not cases:
        logger.warning(
            "No cross-clade comparisons available. Cross-clade comparison retention is unassessed."
        )
    return pins, pairs, cases
