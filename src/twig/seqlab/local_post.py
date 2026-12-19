"""Screen edge-trimmed codons for local homology without running trimAl."""

from collections import defaultdict
from itertools import combinations, groupby

from twig.locus.annotation import _TABLE
from twig.seqlab.local_homology import _AA, _block, _paired_excess
from twig.utils import TwigError

_WIDTH = 12
_STEP = 3
_MAX_COPIES = 256
_MAX_CELLS = 4_000_000


def _flank_pairs(rows, samples, start, end):
    """Match copies only from callable flanks outside the proposed cut."""
    scores = defaultdict(list)
    flank = {
        n: s[max(0, start - 64) : start] + s[end : end + 64] for n, s in rows.items()
    }
    # Evaluate all competing copies, including those with a gap in the
    # proposed block. A paralog cannot win merely by filling that gap.
    for a, b in combinations(sorted(rows), 2):
        if samples[a] == samples[b]:
            continue
        comparable = [
            (x, y)
            for x, y in zip(flank[a], flank[b], strict=True)
            if x in _AA and y in _AA
        ]
        identical = sum(x == y for x, y in comparable)
        if len(comparable) >= 16 and identical >= 0.4 * len(comparable):
            scores[a, samples[b]].append((identical, b))
            scores[b, samples[a]].append((identical, a))
    best = {}
    for k, options in scores.items():
        ranked = sorted(options, reverse=True)
        if len(ranked) == 1 or ranked[0][0] - ranked[1][0] >= 2:
            best[k] = ranked[0]
    pairs = []
    for (a, _), (score, b) in best.items():
        if a < b and best.get((b, samples[a])) == (score, a):
            pairs.append((-score, a, b))
    return sorted(pairs)


def _assess(rows, samples, start, end):
    """Protect lineage-specific signal and abstain if comparisons are scarce."""
    used = set()
    tests = 0
    for _, a, b in _flank_pairs(rows, samples, start, end):
        pairs = [
            (x, y)
            for x, y in zip(rows[a][start:end], rows[b][start:end], strict=True)
            if x in _AA and y in _AA
        ]
        if len(pairs) < 8:
            continue
        tests += 1
        # Compare to chance given this pair's own residue composition.
        # Let a supported subgroup veto a cut even if other copies disagree.
        excess = _paired_excess(pairs)
        if excess >= 0.22 and sum(x == y for x, y in pairs) >= 4:
            return dict(
                status="protected",
                reason="lineage_signal",
                pair=[a, b],
                pair_excess=excess,
            )
        if not {samples[a], samples[b]} & used:
            used.update((samples[a], samples[b]))
    if len(used) < 4:
        return dict(
            status="unassessed", reason="insufficient_flanks", comparisons=tests
        )
    return dict(status="remove", reason="weak_local_homology", comparisons=tests)


def _runs(sites):
    """Return one-based inclusive runs of zero-based positions."""
    runs = []
    for _, chunk in groupby(enumerate(sorted(sites)), lambda item: item[1] - item[0]):
        indices = [i for _, i in chunk]
        runs.append([indices[0] + 1, indices[-1] + 1])
    return runs


def _screen(nt, roster):
    """Propose cuts on the edge alignment, preserving all unassessed codons."""
    nt = dict(sorted(nt.items()))
    widths = {len(s) for s in nt.values()}
    if len(widths) != 1 or 0 in widths or next(iter(widths)) % 3:
        raise TwigError("Local post-filter requires equal, complete codon columns")
    size = widths.pop() // 3
    samples = {
        n: roster.get(n.split()[0].partition("__")[0], n.split()[0].partition("__")[0])
        for n in nt
    }
    report = dict(
        schema=1,
        coordinates="1-based inclusive codons after edge trimming",
        width=size * 3,
        samples=samples,
        blocks=[],
        intervals=[],
        status="unassessed",
    )
    if len(nt) > _MAX_COPIES or size * len(nt) > _MAX_CELLS:
        return dict(report, reason="size_limit")
    if len(set(samples.values())) < 4:
        return dict(report, reason="insufficient_samples")
    aa = {
        n: "".join(_TABLE.get(s[i : i + 3].upper(), "X") for i in range(0, len(s), 3))
        for n, s in nt.items()
    }
    # Scan the columns with at least three samples, then translate
    # decisions back onto the original columns. Sparse insertions and sites
    # with disruption markers are never implicitly deleted between windows.
    spine = [
        i
        for i in range(size)
        if len({samples[n] for n, s in aa.items() if s[i] in _AA}) >= 3
    ]
    if len(spine) < _WIDTH:
        return dict(report, reason="short_alignment")
    compact = {n: "".join(s[i] for i in spine) for n, s in aa.items()}
    spans = []
    last = len(spine) - _WIDTH
    for start in sorted(set(range(0, last + 1, _STEP)) | {last}):
        end = start + _WIDTH
        record = _block(compact, samples, start + 1, end)
        if record["status"] != "weak":
            continue
        if spans and spans[-1][1] >= start:
            spans[-1][1] = end
        else:
            spans.append([start, end])
    # Bound pair work on fragmented families rather than applying an
    # order-dependent subset of candidate edits when a budget is reached.
    if len(spans) * len(nt) ** 2 > 500_000:
        return dict(report, reason="pair_limit")
    cuts = set()
    for start, end in spans:
        # An overlapping weak window can include a conserved boundary
        # residue. Never absorb unanimous anchor sites into a cut.
        def conserved(i):
            return len({s[i] for s in compact.values() if s[i] in _AA}) == 1

        while start < end and conserved(start):
            start += 1
        while start < end and conserved(end - 1):
            end -= 1
        if start == end:
            continue
        block = _block(compact, samples, start + 1, end)
        first, last = spine[start], spine[end - 1]
        block.update(start=first + 1, end=last + 1)
        report["blocks"].append(block)
        if block["status"] != "weak":
            continue
        block.update(_assess(aa, samples, first, last + 1))
        if block["status"] == "remove":
            for i in spine[start:end]:
                # Retain disruptive codons and preserve their original rows.
                if not any(
                    "!" in s[i * 3 : i * 3 + 3] or aa[n][i] == "*"
                    for n, s in nt.items()
                ):
                    cuts.add(i)
    if len(cuts) * 4 > len(spine):
        for block in report["blocks"]:
            if block["status"] == "remove":
                block.update(status="unassessed", reason="extensive_divergence")
        return dict(report, reason="extensive_divergence")
    report.update(status="trimmed" if cuts else "unchanged", intervals=_runs(cuts))
    return report
