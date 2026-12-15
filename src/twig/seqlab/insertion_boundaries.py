"""Bound exploratory insertion splits by presence and independent codon evidence."""

from itertools import combinations, product
from statistics import mean

from twig.seqlab.local_post import _runs


def _overlaps(rows, lo, hi, sense):
    """Find disjoint common runs with a fixed set of carriers across the outer gap."""
    spans = []
    for row in rows.values():
        block = row[lo:hi]
        if any(c != "---" and c not in sense for c in block):
            return [], "disrupted_block"
        if any(c != "---" for c in block):
            spans.append(block)
    if len(spans) < 4:
        return [], "carrier_count"
    runs = _runs(
        i for i, column in enumerate(zip(*spans, strict=True)) if "---" not in column
    )
    # _runs uses one-based inclusive indices. Convert each piece separately
    # so a missing codon never becomes an artificial neighbor of its flank.
    return [(lo + start - 1, lo + end) for start, end in runs], None


def _core(rows, groups, lo, hi, table):
    """Pick the shortest strongest contiguous block before testing its minimum length."""
    values = []
    for j in range(lo, hi):
        aa = {n: table[rows[n][j]] for group in groups for n in group}
        within = min(
            mean(aa[a] == aa[b] for a, b in combinations(group, 2)) for group in groups
        )
        across = mean(aa[a] == aa[b] for a, b in product(*groups))
        dna = mean(
            x == y
            for a, b in product(*groups)
            for x, y in zip(rows[a][j], rows[b][j], strict=True)
        )
        # Treat conserved or internally discordant edge codons as evidence
        # against a split. A neutral column can connect two supported regions.
        if within < 0.5 or across >= 0.5 or dna >= 0.6:
            values.append(-1)
        elif across <= 0.25 and dna <= 0.42:
            values.append(1)
        else:
            values.append(0)
    # The outer gap is at most 24 codons. Enumerate to detect ties explicitly
    # and avoid choosing a left- or right-hand boundary by traversal order.
    scores = {
        (a, b): (sum(values[a:b]), a - b)
        for a, b in combinations(range(len(values) + 1), 2)
    }
    best = max(scores.values())
    winners = [k for k, v in scores.items() if v == best]
    if best[0] < 3 or len(winners) != 1:
        return None, values
    a, b = winners[0]
    return (lo + a, lo + b), values


def _resolve(intervals, *, action="split"):
    """Abstain on overlapping proposals, including chained overlaps."""
    intervals.sort(key=lambda i: (i["start"], i["end"]))
    # Do not let the traversal order determine which copy group wins.
    previous = None
    for item in intervals:
        if not item.get(action):
            continue
        if previous is not None and previous["end"] >= item["start"]:
            for block in (item, previous):
                block.pop(action, None)
                block["reason"] = "overlapping_proposals"
        if previous is None or previous["end"] < item["end"]:
            previous = item
