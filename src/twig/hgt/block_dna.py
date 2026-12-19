"""Compare bounded DNA windows, retaining repetitive hits and breakpoint uncertainty."""

import re
from itertools import combinations, groupby
from operator import itemgetter

from twig.hgt.hgt_evidence import _run, _table
from twig.utils import TwigError


def _pieces(start, subject, sign, btop):
    """Split a BLAST traceback at long indels so gaps never masquerade as homology."""
    tokens = re.findall(r"\d+|[^\d]{2}", btop)
    events = []
    for tok in tokens:
        if tok.isdigit():
            n = int(tok)
            if n:
                events.append(("match", n))
        else:
            events.append(
                (
                    "target_gap"
                    if tok[1] == "-"
                    else "query_gap"
                    if tok[0] == "-"
                    else "mismatch",
                    1,
                )
            )
    q, s = start, subject
    q0, s0 = q, s
    aligned = matches = 0
    for kind, run in groupby(events, itemgetter(0)):
        size = sum(n for _, n in run)
        split = kind.endswith("gap") and size >= 40
        if split and aligned:
            yield q0, q - 1, s0, s - sign, aligned, matches
        q += size * (kind != "query_gap")
        s += sign * size * (kind != "target_gap")
        if split:
            aligned = matches = 0
            q0, s0 = q, s
        else:
            aligned += size
            matches += size * (kind == "match")
    if aligned:
        yield q0, q - 1, s0, s - sign, aligned, matches


def _overlap(a, b, i):
    return max(0, min(a[i + 1], b[i + 1]) - max(a[i], b[i]) + 1)


def _chain(blocks):
    """Find a maximum matched-base chain after masking near-equivalent local placements."""
    status = []
    for i, a in enumerate(blocks):
        if a[2] > a[3]:
            status.append("inverted")
            continue
        ambiguous = False
        for j, b in enumerate(blocks):
            if i == j or b[5] < 0.9 * a[5]:
                continue
            other = (b[0], b[1], min(b[2:4]), max(b[2:4]))
            q = _overlap(a, other, 0) / (a[1] - a[0] + 1)
            s = _overlap(a, other, 2) / (a[3] - a[2] + 1)
            if max(q, s) >= 0.8 and (min(q, s) < 0.5 or b[2] > b[3]):
                ambiguous = True
                break
        status.append("competing" if ambiguous else "off_chain")
    order = sorted(
        (i for i, v in enumerate(status) if v == "off_chain"),
        key=lambda i: blocks[i][:4],
    )
    score, prev = {}, {}
    for j, i in enumerate(order):
        a = blocks[i]
        preds = (k for k in order[:j] if blocks[k][1] < a[0] and blocks[k][3] < a[2])
        k = max(preds, key=score.get, default=None)
        score[i] = a[5] + score.get(k, 0)
        prev[i] = k
    end = max(order, key=score.get, default=None)
    indices = []
    while end is not None:
        indices.append(end)
        status[end] = "chain"
        end = prev[end]
    return status, indices[::-1]


def _coord(w, x):
    return w["lo"] + x - 1 if w["orientation"] == "+" else w["hi"] - x + 1


def _local(w, x):
    return x - w["lo"] + 1 if w["orientation"] == "+" else w["hi"] - x + 1


def _bounds(chain, source, target, start, end):
    """Bracket an individual or combined model span on a collinear DNA chain."""
    lo, hi = sorted((_local(source, start), _local(source, end)))
    inside = sum(max(0, min(hi, a[1]) - max(lo, a[0]) + 1) for a in chain)
    left = next((a for a in reversed(chain) if a[1] < lo), None)
    right = next((a for a in chain if a[0] > hi), None)
    through = any(a[0] <= lo and a[1] >= hi for a in chain)
    state = (
        "continuous_match"
        if through
        else "internal_matches"
        if inside
        else "bracketed_gap"
        if left and right
        else "open_boundary"
    )
    row = dict(
        finding=state,
        span_bp=hi - lo + 1,
        chain_span_bp=inside,
        source_left="",
        source_right="",
        target_left="",
        target_right="",
        source_gap_bp="",
        target_gap_bp="",
    )
    if left:
        row.update(
            source_left=_coord(source, left[1]), target_left=_coord(target, left[3])
        )
    if right:
        row.update(
            source_right=_coord(source, right[0]), target_right=_coord(target, right[2])
        )
    if left and right and not inside:
        row.update(
            source_gap_bp=right[0] - left[1] - 1, target_gap_bp=right[2] - left[3] - 1
        )
    return row


def _dna(root, windows, genes):
    """Trace DNA similarities on oriented windows and project results to both assemblies."""
    segments, bounds, gaps = [], [], []
    for a, b in combinations(sorted(windows), 2):
        wa, wb = windows[a], windows[b]
        wd = root / "dna" / (a + "--" + b)
        wd.mkdir(parents=True)
        raw = wd / "blastn.tsv"
        _run(
            [
                "blastn",
                "-query",
                wa["fasta"],
                "-subject",
                wb["fasta"],
                "-task",
                "blastn",
                "-word_size",
                "11",
                "-evalue",
                "1e-10",
                "-dust",
                "yes",
                "-outfmt",
                "6 qstart qend sstart send length pident bitscore btop",
                "-out",
                raw,
            ],
            wd,
        )
        blocks = []
        for line in raw.read_text().splitlines():
            qs, qe, ss, se, n, ident, score, btop = line.split()
            sign = 1 if int(ss) < int(se) else -1
            if int(qs) > int(qe):
                raise TwigError("Unexpected reverse query in BLAST traceback")
            for p in _pieces(int(qs), int(ss), sign, btop):
                if p[4] >= 100 and p[5] >= 0.70 * p[4]:
                    blocks.append(p)
        status, indices = _chain(blocks)
        for p, st in zip(blocks, status):
            segments.append(
                dict(
                    query=a,
                    target=b,
                    qstart1=_coord(wa, p[0]),
                    qend1=_coord(wa, p[1]),
                    tstart1=_coord(wb, p[2]),
                    tend1=_coord(wb, p[3]),
                    aligned=p[4],
                    identical=p[5],
                    status=st,
                )
            )
        base = [blocks[i] for i in indices]
        for x, y in zip(base, base[1:]):
            gaps.append(
                dict(
                    query=a,
                    target=b,
                    qleft1=_coord(wa, x[1]),
                    qright1=_coord(wa, y[0]),
                    tleft1=_coord(wb, x[3]),
                    tright1=_coord(wb, y[2]),
                    query_gap_bp=y[0] - x[1] - 1,
                    target_gap_bp=y[2] - x[3] - 1,
                )
            )
        for q, t, chain in [
            (a, b, base),
            (b, a, [(p[2], p[3], p[0], p[1], p[4], p[5]) for p in base]),
        ]:
            models = [
                g
                for g in genes
                if g["assembly"] == q and g["role"] in ("focal", "neighbor")
            ]
            if not models:
                continue
            spans = [
                (g["gene"], g["role"], int(g["start1"]), int(g["end1"])) for g in models
            ]
            spans.append(
                (
                    "all_models",
                    "block",
                    min(v[2] for v in spans),
                    max(v[3] for v in spans),
                )
            )
            for gene, role, lo, hi in spans:
                bounds.append(
                    dict(
                        query=q,
                        target=t,
                        gene=gene,
                        role=role,
                        start1=lo,
                        end1=hi,
                        **_bounds(chain, windows[q], windows[t], lo, hi),
                    )
                )
    _table(
        root / "dna-segments.tsv",
        "query target qstart1 qend1 tstart1 tend1 aligned identical status",
        segments,
    )
    _table(
        root / "chain-gaps.tsv",
        "query target qleft1 qright1 tleft1 tright1 query_gap_bp target_gap_bp",
        gaps,
    )
    _table(
        root / "boundaries.tsv",
        "query target gene role start1 end1 finding span_bp chain_span_bp source_left source_right target_left target_right source_gap_bp target_gap_bp",
        bounds,
    )
    return bounds, segments
