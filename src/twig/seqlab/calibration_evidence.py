"""Select independent native-locus and cross-clade controls for calibration."""

import gzip
import json
from collections import defaultdict
from array import array

import numpy as np
from loguru import logger

from twig.seqlab.diamond_pw import _hit_index
from twig.seqlab.native_neighborhoods import _verified_native
from twig.seqlab.family_graph import _read_block
from twig.seqlab.study_design import _study, _Contrast
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader, upgrade_receipt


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


def _challenge(search, source, ids, lengths, locus, owners, clades):
    offset = np.cumsum([0] + [len(x) for x in lengths])
    hits = _hit_index(source)

    def best(i, j):
        h = hits[i, j]
        mat = _read_block(
            search / h["path"], h["sha256"], (len(lengths[i]), len(lengths[j])), False
        )
        score, k = _best(mat)
        return score, np.where(k < 0, -1, k + offset[j])

    cases = defaultdict(list)
    all_samples = set(owners)
    for i, name in enumerate(owners):
        pools = {
            key: c._pools(name, all_samples)
            for key, c in clades.items()
            if name in c.focal
        }
        if not pools:
            continue
        # Read each directed comparison once, even for overlapping contrasts.
        n = len(lengths[i])
        tracks = {
            key: (np.zeros((2, n)), np.full((2, n), -1, dtype=np.int64))
            for key in pools
        }
        reverse = np.full(len(ids), -1, dtype=np.int64)
        rev_score = np.zeros(len(ids))
        for j, other in enumerate(owners):
            if i == j or not any(
                other in near or other in outside for near, outside in pools.values()
            ):
                continue
            s, k = best(i, j)
            sl = slice(offset[j], offset[j + 1])
            rev_score[sl], reverse[sl] = best(j, i)
            for key, (near, outside) in pools.items():
                if other not in near and other not in outside:
                    continue
                top, match = tracks[key]
                side = int(other in outside)
                match[side, s == top[side]] = -1
                mask = s > top[side]
                match[side, mask] = k[mask]
                top[side, mask] = s[mask]
        for key, (top, match) in tracks.items():
            candidates = _candidates(top, match, offset[i], reverse, rev_score, locus)
            logger.info(
                "{} / {} provided {} cross-clade controls", key, name, len(candidates)
            )
            cases[key].extend(candidates.values())
    return cases


def _candidates(top, match, start, reverse, rev_score, locus):
    # The distant hit reciprocates to the focal protein. Its weaker
    # ingroup hit returns preferentially to another locus of that parasite.
    candidates = {}
    for k in np.flatnonzero(
        (match >= 0).all(axis=0) & (top[1] >= 1.1 * top[0]) & (top[0] >= 0.5 * top[1])
    ):
        q = k + start
        r, d = match[:, k]
        a = reverse[r]
        if a < 0 or reverse[d] != q or rev_score[r] < 1.05 * top[0, k]:
            continue
        if q not in locus or a not in locus or locus[q] == locus[a]:
            continue
        if match[0, a - start] != r:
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
    return candidates


def _clades(args, owners, pooled):
    """Require an explicit species comparison rather than guessing from names."""
    if getattr(args, "study_design", None):
        if not args.prepared or pooled:
            raise TwigError(
                "--study-design requires prepared data with one assembly per assembly."
            )
        return _study(args.study_design, owners)
    clades = {}
    seen = set()
    for i, spec in enumerate(args.hgt_group or [], 1):
        if not args.prepared or pooled:
            raise TwigError(
                "Automatic --hgt-group requires --prepared with one assembly per assembly. For pooled haplotypes use --hgt-cases."
            )
        focal, sep, others = spec.partition("=")
        targets = focal.split(",")
        near = set(targets + others.split(","))
        if (
            not sep
            or not near < owners
            or len(near) < 2
            or len(near) != len(targets) + len(others.split(","))
        ):
            raise TwigError(
                f"Invalid --hgt-group {spec}. Use unique sample IDs, leaving at least one distant assembly."
            )
        if seen.intersection(targets):
            raise TwigError(
                "Repeated focal assembly. Use --study-design for overlapping contrasts."
            )
        seen.update(targets)
        clades[f"group{i}"] = _Contrast(
            "terminal", frozenset(targets), frozenset(others.split(","))
        )
    return clades


_COLS = ("query", "distant", "native", "relative")


def _read_cases(path, index, samples):
    cases = []
    seen = set()
    with path.open() as f:
        rows = DictReader(f, delimiter="\t")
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
                    f"{path}:{rows.line_num} expected a unique query, another native copy and two other samples"
                )
            seen.add(q)
            cases.append((q, d, a, r))
    if not cases:
        raise TwigError("Empty --hgt-cases table")
    return cases


def _native(args, out, members, pin, ids, lengths, samples, groups, base, index):
    from twig.seqlab.calibration_score import _sizes

    prepared = args.prepared
    meta = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))
    if meta.get("family_inference_sha256") != pin or meta["orthogroups"][
        "orthogroups_sha256"
    ] != digest_file(members):
        raise TwigError("Prepared annotations do not match the baseline families")
    from shutil import copyfile

    folder = _verified_native(prepared, members, meta, out)
    copyfile(folder / "index.json", out / "index.json")
    eligible = (
        _sizes(base, np.unique(samples, return_inverse=True)[1]) >= args.min_samples
    )
    lens = np.concatenate(lengths)
    locus = {}
    representatives = {}
    # Isoforms share one vote at a native locus. Use all assigned genes as
    # potential flanks, including ones that failed the assembly threshold.
    with gzip.open(folder / "loci.tsv.gz", "rt") as f:
        for serial, row in enumerate(DictReader(f, delimiter="\t"), 1):
            reps = defaultdict(list)
            for name in row["proteins"].split(","):
                i = index[name]
                if (
                    i in locus
                    or ids[i][0] != row["assembly"]
                    or groups[i] not in row["family"].split(",")
                ):
                    raise TwigError(f"Ambiguous native parent for {name}")
                locus[i] = serial
                reps[groups[i]].append(i)
            for g, choices in reps.items():
                representatives[serial, g] = max(choices, key=lambda i: lens[i])
    pairs = {}
    with gzip.open(out / "labels.tsv.gz", "xt") as f:
        for kind, fn in (
            ("together", "conserved-pairs.tsv.gz"),
            ("apart", "candidate-paralogs.tsv.gz"),
        ):
            # Compact integer buffers avoid millions of Python tuple allocations.
            buf = array("q")
            with gzip.open(folder / fn, "rt") as stream:
                next(stream)
                for line in stream:
                    g, first, second = line.rstrip().split("\t")
                    x, y = (
                        representatives[int(first), g],
                        representatives[int(second), g],
                    )
                    if eligible[base[x]]:
                        print(g, kind, x, y, sep="\t", file=f)
                        buf.extend((x, y))
            pairs[kind] = np.frombuffer(buf, dtype=np.int64).reshape(-1, 2)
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
    pins = dict(
        baseline=pin,
        clades={
            key: dict(mode=c.mode, focal=sorted(c.focal), relatives=sorted(c.relatives))
            for key, c in clades.items()
        },
    )
    if getattr(args, "study_design", None):
        pins["study_design"] = digest_file(args.study_design)
        if _study(args.study_design, set(samples)) != clades:
            raise TwigError("Study design changed during refinement")
    contrasts = {}
    index = {p: i for i, (_, p) in enumerate(ids)}
    pairs = {}
    cases = []
    if args.prepared:
        pins["prepared"] = digest_file(args.prepared / "prepare.json")
        if getattr(args, "reference_map", None):
            from twig.seqlab.native_neighborhoods import _available

            meta = upgrade_receipt(
                json.loads((args.prepared / "prepare.json").read_text())
            )
            if not _available(meta) and not clades:
                if meta.get("family_inference_sha256") != pin or meta["orthogroups"][
                    "orthogroups_sha256"
                ] != digest_file(members):
                    raise TwigError(
                        "Prepared projections do not match baseline families"
                    )
                # Transcript-coordinate GFFs cannot supply genomic controls.
                if args.hgt_cases:
                    pins["hgt_cases"] = digest_file(args.hgt_cases)
                    cases = _read_cases(args.hgt_cases, index, samples)
                return pins, pairs, cases, contrasts
        locus, pairs = _native(
            args, out, members, pin, ids, lengths, samples, groups, base, index
        )
        if clades:
            owners = [samples[i] for i in np.cumsum([0, *map(len, lengths[:-1])])]
            events = _challenge(
                args.search, source, ids, lengths, locus, owners, clades
            )
            # Count each quartet once globally. Keep individual contrast memberships.
            unique = {}
            with (out / "challenges.tsv").open("w") as f:
                print(
                    "distant_score",
                    *_COLS,
                    "near_score",
                    "native_score",
                    "contrast",
                    "mode",
                    sep="\t",
                    file=f,
                )
                for key, c in clades.items():
                    indices = []
                    for row in events[key]:
                        indices.append(unique.setdefault(row[1:5], len(unique)))
                        print(*row, key, c.mode, sep="\t", file=f)
                    contrasts[key] = (c.mode, indices)
            cases = list(unique)
    if args.hgt_cases:
        pins["hgt_cases"] = digest_file(args.hgt_cases)
        cases = _read_cases(args.hgt_cases, index, samples)
    if not cases:
        logger.warning(
            "No cross-clade comparisons available. Cross-clade comparison retention is unassessed."
        )
    return pins, pairs, cases, contrasts
