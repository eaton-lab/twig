"""Read-only evidence for local codon disagreement and divergent copy groups."""

from functools import lru_cache

import numpy as np
from scipy.sparse.csgraph import connected_components

from twig.locus.annotation import _TABLE


def _alignment_advisory(seqs, copies):
    """Inspect the displayed alignment, keeping eligibility and membership independent."""
    widths = {len(seq) for seq in seqs.values()}
    if len(widths) != 1 or (width := widths.pop()) % 3 or width < 90:
        return {
            "status": "unassessed",
            "reason": "Requires an intact codon grid of at least 30 codons.",
        }
    # Bound the pair comparison work performed inside an interactive HTTP request.
    if len(seqs) ** 2 * (width // 3) > 40_000_000:
        return {
            "status": "unassessed",
            "reason": "Alignment exceeds the interactive pair-comparison budget.",
        }
    return _screen(tuple((p, copies[p]["assembly"], seqs[p]) for p in sorted(seqs)))


def _local_windows(aa, counts, matches, different, samples, names):
    """Compare each interval with two other samples chosen using only its flanks."""
    width = aa.shape[1]
    windows = []
    assessed = 0
    for start in sorted(set(range(0, width - 29, 5)) | {width - 30}):
        block = aa[:, start : start + 30]
        shared, identical = _pairs(block)
        outside = counts - shared
        outer_id = (matches - identical) / np.maximum(outside, 1)
        inner_id = identical / np.maximum(shared, 1)
        eligible = different & (outside >= 30) & (outer_id >= 0.5)
        discordant = []
        coherent = evaluated = 0
        for i in range(len(names)):
            peers = np.flatnonzero(eligible[i])
            # Stable identifier order breaks ties after identity and overlap.
            peers = peers[np.lexsort((-outside[i, peers], -outer_id[i, peers]))]
            if not len(peers):
                continue
            second = peers[samples[peers] != samples[peers[0]]]
            if not len(second):
                continue
            pair = [peers[0], second[0]]
            if min(shared[i, pair]) < 20:
                continue
            evaluated += 1
            local = inner_id[i, pair]
            coherent += int(min(local) >= 0.5)
            if max(local) < 0.3 and min(outer_id[i, pair] - local) >= 0.3:
                discordant.append(names[i])
        assessed += int(evaluated >= 5)
        if len(discordant) >= 2 and coherent >= max(3, (evaluated + 1) // 2):
            windows.append(
                dict(
                    start=start + 1,
                    end=start + 30,
                    copies=discordant,
                    coherent=coherent,
                    evaluated=evaluated,
                )
            )
    return windows, assessed


def _pairs(aa):
    """Count shared and identical callable codons with bounded temporary memory."""
    shared = np.empty((len(aa), len(aa)), dtype=np.int32)
    matches = np.empty_like(shared)
    valid = aa != 0
    for i, row in enumerate(aa):
        joint = valid[i] & valid[i:]
        n = joint.sum(1)
        ident = ((row == aa[i:]) & joint).sum(1)
        shared[i, i:] = shared[i:, i] = n
        matches[i, i:] = matches[i:, i] = ident
    return shared, matches


def _separated(valid, different, counts, identity, lengths, samples, names):
    """Describe internally similar components with measured cross-component identity."""
    edges = (
        valid
        & (counts >= 0.5 * np.maximum(lengths[:, None], lengths[None, :]))
        & (identity >= 0.5)
    )
    _, labels = connected_components(edges, directed=False)
    components = []
    for label in np.unique(labels):
        indices = np.flatnonzero(labels == label)
        if len(indices) < 3 or len(set(samples[indices])) < 2:
            continue
        mesh = np.ix_(indices, indices)
        within = identity[mesh][valid[mesh]]
        if within.size and (median := float(np.median(within))) >= 0.5:
            components.append((indices, median))
    groups = {}
    splits = []
    for a, (first, within_a) in enumerate(components):
        for b in range(a + 1, len(components)):
            second, within_b = components[b]
            mesh = np.ix_(first, second)
            cross = identity[mesh][valid[mesh]]
            if (
                cross.size < max(3, 0.5 * different[mesh].sum())
                or (median := float(np.median(cross))) >= 0.30
            ):
                continue
            for number, idx, within in [(a, first, within_a), (b, second, within_b)]:
                if number not in groups:
                    groups[number] = dict(
                        id=number + 1,
                        copies=[names[j] for j in idx],
                        samples=len(set(samples[idx])),
                        within=within,
                    )
            splits.append(dict(first=a + 1, second=b + 1, identity=median))
    return list(groups.values()), splits


@lru_cache(maxsize=4)
def _screen(rows):
    """Cache evidence by actual sequences, IDs and samples across repeated family reads."""
    names, samples, nt = zip(*rows, strict=True)
    samples = np.array(samples)
    # Unknowns, stops, gaps and MACSE markers contribute no callable AA.
    aa = np.array(
        [
            [
                ord(a) if (a := _TABLE.get(s[k : k + 3])) and a != "*" else 0
                for k in range(0, len(s), 3)
            ]
            for s in nt
        ],
        dtype=np.uint8,
    )
    counts, matches = _pairs(aa)
    diff = samples[:, None] != samples[None, :]
    valid = (counts >= 30) & diff
    if not valid.any():
        return {
            "status": "unassessed",
            "reason": "No cross-assembly pair shares 30 callable codons.",
        }
    identity = matches / np.maximum(1, counts)
    median = float(np.median(identity[np.triu(valid, 1)]))
    groups, splits = _separated(
        valid, diff, counts, identity, (aa != 0).sum(1), samples, names
    )
    windows, assessed = _local_windows(aa, counts, matches, diff, samples, names)
    return dict(
        status="assessed",
        coordinates="1-based inclusive filtered alignment codons",
        genetic_code=1,
        median_identity=median,
        extreme=median < 0.30,
        windows=windows,
        evaluable_windows=assessed,
        groups=groups,
        splits=splits,
    )
