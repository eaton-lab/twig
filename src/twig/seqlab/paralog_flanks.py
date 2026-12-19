"""Experimental copy matching from sequence outside a proposed edit."""

from collections import defaultdict
from itertools import combinations

from twig.seqlab.local_homology import _AA, _DNA, _paired_excess


def _by_assembly(samples):
    groups = defaultdict(list)
    for n, t in sorted(samples.items()):
        groups[t].append(n)
    return groups


def _flank_pair(aa, nt, samples, groups, a, b, left, right):
    """Require reciprocal winners on both flanks, on the same callable sites.

    The interval [left, right) and all other columns in the same dropped run
    are withheld. No fallback to a best hit chosen inside the interval.
    """
    if samples[a] == samples[b]:
        return None
    rivals = [(other, b) for other in groups[samples[a]] if other != a] + [
        (a, other) for other in groups[samples[b]] if other != b
    ]
    if not rivals:
        return None
    names = groups[samples[a]] + groups[samples[b]]
    evidence = []
    for region in (
        range(max(0, left - 48), left),
        range(right, min(len(aa[a]), right + 48)),
    ):
        # Compare on a shared denominator so a short competing fragment cannot
        # lose just because it covers a different portion of the flank.
        sites = [
            j
            for j in region
            if all(
                aa[n][j] in _AA and set(nt[n][3 * j : 3 * j + 3]) <= _DNA for n in names
            )
        ]
        if len(sites) < 12:
            return None

        def score(x, y):
            residues = sum(aa[x][j] == aa[y][j] for j in sites)
            bases = sum(
                nt[x][3 * j + k] == nt[y][3 * j + k] for j in sites for k in range(3)
            )
            return residues / len(sites), (3 * residues + bases) / (6 * len(sites))

        identity, best = score(a, b)
        if identity < 0.5:
            return None
        next_best = max(score(x, y)[1] for x, y in rivals)
        if best - next_best < 0.04:
            return None
        evidence.append(
            dict(codons=len(sites), identity=identity, score=best, competitor=next_best)
        )
    return dict(ids=[a, b], left=evidence[0], right=evidence[1])


def _links(aa, nt, samples, groups, carriers, left, right):
    """Require a connected set of mutually supported carriers from distinct samples."""
    if len({samples[n] for n in carriers}) != len(carriers):
        return []
    # A single-copy bridge between two different paralogs can create an
    # apparent match. Connect multicopy carriers directly before admitting
    # singletons. Each singleton must match a multicopy carrier.
    multi = [n for n in carriers if len(groups[samples[n]]) > 1]
    if len(multi) < 2:
        return []
    edges = []
    # Demand agreement across the multicopy carriers, independent of IDs or
    # iteration order. A tie or contradictory placement vetoes the edit.
    for a, b in combinations(multi, 2):
        pair = _flank_pair(aa, nt, samples, groups, a, b, left, right)
        if not pair:
            return []
        edges.append(pair)
    for n in carriers:
        if n not in multi:
            matches = [
                m
                for other in multi
                if (m := _flank_pair(aa, nt, samples, groups, n, other, left, right))
            ]
            if not matches:
                return []
            edges.extend(matches)
    return edges


def _protect(aa, nt, samples, blocks):
    """Veto cuts when flank-matched copies retain strong local similarity."""
    groups = _by_assembly(samples)
    for block in blocks:
        if block["status"] != "weak":
            continue
        left, right = block["start"] - 1, block["end"]
        for a, b in combinations(sorted(aa), 2):
            pair = _flank_pair(aa, nt, samples, groups, a, b, left, right)
            if not pair:
                continue
            sites = [
                j
                for j in range(left, right)
                if all(
                    aa[n][j] in _AA and set(nt[n][3 * j : 3 * j + 3]) <= _DNA
                    for n in (a, b)
                )
            ]
            if len(sites) < 12:
                continue
            protein = _paired_excess([(aa[a][j], aa[b][j]) for j in sites])
            dna = (
                sum(
                    _paired_excess(
                        [(nt[a][3 * j + k], nt[b][3 * j + k]) for j in sites]
                    )
                    for k in range(3)
                )
                / 3
            )
            if protein >= 0.20 or dna >= 0.15:
                pair.update(aa_excess=protein, nt_excess=dna, columns=len(sites))
                block.update(
                    status="protected",
                    reason="paralog_flank_support",
                    paralog_pair=pair,
                )
                break
