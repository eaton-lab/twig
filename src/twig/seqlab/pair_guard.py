"""Audit local homology disagreements without using the selection results."""

from collections import defaultdict
from itertools import combinations

from twig.locus.annotation import _TABLE
from twig.seqlab.codon_confidence import _propose


def _disagreements(active, samples, paths):
    """Flag a residue only when both scoring rules reject its current partners."""
    conflicts = []
    names = sorted(active)
    for col in zip(*(active[n] for n in names), strict=True):
        present = [n for n, j in zip(names, col, strict=True) if j is not None]
        if not present:
            continue
        j = next(i for i in col if i is not None)
        votes = defaultdict(dict)
        for a, b in combinations(present, 2):
            if samples[a] == samples[b]:
                continue
            conflict = all((j, j) not in pairs[a, b] for pairs in paths)
            # A assembly with a mixture of agreeing and disagreeing paralogs
            # cannot vote that the original placement is wrong.
            for focal, peer in ((a, b), (b, a)):
                v = votes[focal]
                v[samples[peer]] = v.get(samples[peer], True) and conflict
        for n, v in sorted(votes.items()):
            count = sum(v.values())
            if count >= 3 and 3 * count >= 2 * len(v):
                conflicts.append(
                    dict(copy=n, column=j + 1, disagree=count, compared=len(v))
                )
    return conflicts


def _broken_edges(active, proposed, rows, samples, paths):
    """Find edge pairs the profile breaks despite independent support."""
    # Never force a gapped boundary to be complete. Only protect matches
    # with independent assembly replication and agreement under both gap costs.
    edges = {}
    names = sorted(active)
    for edge in (0, -1):
        j = active[names[0]][edge]
        if j is None or any(active[n][edge] is None for n in names):
            continue
        groups = defaultdict(list)
        for n in names:
            groups[_TABLE[rows[n][j]]].append(n)
        broken = []
        for group in groups.values():
            if len({samples[n] for n in group}) < 3:
                continue
            for a, b in combinations(group, 2):
                if samples[a] != samples[b] and all((j, j) in p[a, b] for p in paths):
                    if proposed[a].index(j) != proposed[b].index(j):
                        broken.append([a, b])
        if broken:
            edges[edge] = dict(column=j + 1, pairs=broken)
    return edges


def _protect_edges(active, proposed, rows, samples, guide, paths):
    """Retry once with conserved edge matches pinned, retaining the original guide."""
    edges = _broken_edges(active, proposed, rows, samples, paths)
    if not edges:
        return proposed, []
    # Restore the entire input column so every copy keeps its own residue.
    # The interior must still pass the same independent pairwise tests
    # against the *original*, unrestricted paths.
    middle = slice(int(0 in edges), -1 if -1 in edges else None)
    pieces = {n: [j for j in v[middle] if j is not None] for n, v in active.items()}
    if not any(pieces.values()):
        return active, list(edges.values())
    revised = _propose(pieces, rows, guide, adjacent=True)
    for n, row in revised.items():
        if 0 in edges:
            row.insert(0, active[n][0])
        if -1 in edges:
            row.append(active[n][-1])
    return revised, list(edges.values())
