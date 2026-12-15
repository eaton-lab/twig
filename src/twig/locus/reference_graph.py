"""Separate candidate relationships from one-to-one reference correspondences."""

from collections import defaultdict

from twig.seqlab.family_context import _match


class _Links(dict):
    """Hold symmetric resolved links and unresolved reciprocal alternatives separately."""

    def __init__(self):
        super().__init__()
        self.alternatives = defaultdict(set)
        self.gaps = set()


class _Flanks:
    """Project nearby unique markers without using the focal gene itself."""

    def __init__(self, source, destination, seeds):
        self.source = source
        self.markers = {tuple(source[g]): destination[h] for g, h in seeds.items()}

    def _neighbors(self, gene):
        chrom, i = self.source[gene]
        return {
            d: self.markers[chrom, i + d]
            for d in range(-10, 11)
            if d and (chrom, i + d) in self.markers
        }


def _bracket_score(neighbors, position):
    """Count two-sided support within ten genes, allowing inversions."""
    chrom, j = position
    offsets = {
        d: k - j
        for d, (c, k) in neighbors.items()
        if c == chrom and 0 < abs(k - j) <= 10
    }
    return _match({d: d for d in offsets}, offsets)


def _interval(neighbors):
    """Infer the interval between the nearest conserved flanks, if coherent."""
    left = max((d for d in neighbors if d < 0), default=None)
    right = min((d for d in neighbors if d > 0), default=None)
    if left is None or right is None:
        return None
    c, i = neighbors[left]
    chrom, j = neighbors[right]
    if c != chrom or not 0 < abs(i - j) <= 20:
        return None
    return c, min(i, j), max(i, j)


def _outside(neighbors, position):
    # Be conservative around rearrangements. Require two markers on each
    # side in consistent order before vetoing a unique reciprocal match.
    gap = _interval(neighbors)
    if not gap:
        return False
    chrom, a, b = gap
    if position[0] == chrom and a - 10 <= position[1] <= b + 10:
        return False
    for sign in (-1, 1):
        left = [
            k
            for d, (c, k) in neighbors.items()
            if c == chrom and d * sign < 0 and a - 10 <= k <= a
        ]
        right = [
            k
            for d, (c, k) in neighbors.items()
            if c == chrom and d * sign > 0 and b <= k <= b + 10
        ]
        if min(len(left), len(right)) >= 2:
            return True
    return False


def _unique_edges(forward, reverse):
    for gene, hits in forward.items():
        if len(hits) == 1:
            other = next(iter(hits))
            if other and reverse.get(other) == {gene}:
                yield gene, other


def _geometry(genes, order):
    if len(genes) < 2:
        return ""
    positions = sorted(order[g] for g in genes)
    if all(c == d and j - i == 1 for (c, i), (d, j) in zip(positions, positions[1:])):
        return "tandem"
    return "dispersed"


def _relationships(forward, reverse, left, right):
    """Yield every candidate with its positional evidence and admission decision."""
    unique = dict(_unique_edges(forward, reverse))
    a = _Flanks(left, right, unique)
    b = _Flanks(right, left, {h: g for g, h in unique.items()})
    # A false reciprocal match after differential loss must not act as a
    # marker for resolving neighboring protein ties in the second pass.
    veto = {
        g
        for g, h in unique.items()
        if _outside(a._neighbors(g), right[h]) or _outside(b._neighbors(h), left[g])
    }
    seeds = {g: h for g, h in unique.items() if g not in veto}
    a = _Flanks(left, right, seeds)
    b = _Flanks(right, left, {h: g for g, h in seeds.items()})

    pairs = {(g, h) for g, hits in forward.items() for h in hits if h}
    pairs.update((g, h) for h, hits in reverse.items() for g in hits if g)
    # Distinguish a many-to-one near tie from an ordinary directional hit.
    # All candidates remain visible even if only one passes the flank test.
    by_left, by_right = defaultdict(set), defaultdict(set)
    scores = {}
    blocked = set()
    supported_left, supported_right = defaultdict(set), defaultdict(set)
    for g, h in pairs:
        by_left[g].add(h)
        by_right[h].add(g)
        if h not in forward.get(g, ()) or g not in reverse.get(h, ()):
            continue
        x, y = a._neighbors(g), b._neighbors(h)
        n = _bracket_score(x, right[h])
        scores[g, h] = n
        if (
            (g in veto and unique[g] == h)
            or _outside(x, right[h])
            or _outside(y, left[g])
        ):
            blocked.add((g, h))
        elif n:
            supported_left[g].add(h)
            supported_right[h].add(g)

    # Cache layout once per endpoint in families with many recent copies.
    left_layout = {h: _geometry(genes, left) for h, genes in by_right.items()}
    right_layout = {g: _geometry(genes, right) for g, genes in by_left.items()}
    for g, h in sorted(pairs):
        targets, sources = by_left[g], by_right[h]
        shape = (
            ("many" if len(sources) > 1 else "one")
            + "_to_"
            + ("many" if len(targets) > 1 else "one")
        )
        n = scores.get((g, h), 0)
        if (g, h) not in scores:
            status = "directional"
        elif (g, h) in blocked:
            status = "neighborhood_conflict"
        elif seeds.get(g) == h:
            status = "reciprocal"
        elif None in forward[g] or None in reverse[h]:
            status = "unverified_competitor"
        elif n and supported_left[g] == {h} and supported_right[h] == {g}:
            status = "synteny_resolved"
        else:
            status = "competing"
        yield (
            g,
            h,
            n,
            status,
            shape,
            left_layout[h],
            right_layout[g],
        )

    # An empty annotated interval is compatible with loss or incomplete
    # annotation. Report it without inventing an edge or casting a vote.
    for order, present, flanks, swap in (
        (left, by_left, a, False),
        (right, by_right, b, True),
    ):
        for gene in sorted(order.keys() - present.keys()):
            bounds = _interval(flanks._neighbors(gene))
            if bounds and bounds[2] == bounds[1] + 1:
                g, h = ("", gene) if swap else (gene, "")
                yield g, h, 0, "empty_interval", "", "", ""
