"""Advisory codon placement checks between conserved alignment anchors."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, pairwise
from statistics import mean

from twig.locus.annotation import _TABLE

_SWITCH_COST = 2.0
MODES = ("codon-confidence", "local-realign", "selection-mask")


@lru_cache(maxsize=4096)
def _score(a, b):
    # Retain synonymous evidence, and give partial credit for single-base
    # replacements. No substitution, on its own, triggers masking.
    return (3 if _TABLE[a] == _TABLE[b] else -2) + sum(x == y for x, y in zip(a, b)) - 1


def _path(
    left,
    right,
    *,
    adjacent=False,
    score=_score,
    opening=5,
    extension=0.8,
    switch=_SWITCH_COST,
):
    """Trace an affine-gap alignment of two lists of nonempty codon profiles."""
    n, m = len(left), len(right)
    # Three states correspond to pairing, gap on right and gap on left.
    # Fixed anchors on both sides make end gaps cost the same as internal gaps.
    values = [[[float("-inf")] * 3 for _ in range(m + 1)] for _ in range(n + 1)]
    trace = [[[0] * 3 for _ in range(m + 1)] for _ in range(n + 1)]
    values[0][0][0] = 0
    for i in range(n + 1):
        for j in range(m + 1):
            if i and j:
                a, b = left[i - 1], right[j - 1]
                sim = sum(score(x, y) for x in a for y in b) / (len(a) * len(b))
                prev = values[i - 1][j - 1]
                best = max(prev)
                values[i][j][0] = best + sim
                trace[i][j][0] = prev.index(best)
            for state, length in ((1, i), (2, j)):
                if not length:
                    continue
                prev = values[i - (state == 1)][j - (state == 2)]
                start = prev[0] - opening
                extend = prev[state] - extension
                values[i][j][state] = max(start, extend)
                trace[i][j][state] = state if extend > start else 0
                # Allow one compound indel to switch gap direction without
                # forcing a match. A switch costs more than an extension
                # but less than a new opening. Conventional paths win ties.
                if adjacent and prev[3 - state] - switch > values[i][j][state]:
                    values[i][j][state] = prev[3 - state] - switch
                    trace[i][j][state] = 3 - state
    i, j = n, m
    state = values[i][j].index(max(values[i][j]))
    path = []
    while i or j:
        path.append((None if state == 2 else i - 1, None if state == 1 else j - 1))
        old = state
        state = trace[i][j][state]
        i -= old != 2
        j -= old != 1
    return path[::-1]


def _profiles(block, codons):
    return [
        tuple(codons[n][i] for n, i in zip(block, col) if i is not None)
        for col in zip(*block.values())
    ]


def _merge(x, y, codons, **options):
    """Merge two profiles while carrying each copy's primary positions."""
    path = _path(_profiles(x, codons), _profiles(y, codons), **options)
    return {
        n: [None if step[k] is None else row[step[k]] for step in path]
        for k, block in enumerate((x, y))
        for n, row in block.items()
    }


def _comparisons(pieces, codons, **options):
    paired = {}
    for a, b in combinations(sorted(pieces), 2):
        left, right = pieces[a], pieces[b]
        path = _path(
            _profiles({a: left}, codons),
            _profiles({b: right}, codons),
            **options,
        )
        paired[a, b] = {
            (left[i], right[j]) for i, j in path if i is not None and j is not None
        }
    return paired


def _cost(block, paired):
    """Count both gained and lost pairwise homologies against local alignments."""
    return sum(
        len(
            expected.symmetric_difference(
                (i, j)
                for i, j in zip(block[a], block[b])
                if i is not None and j is not None
            )
        )
        for (a, b), expected in paired.items()
    )


def _propose(pieces, codons, identity, **options):
    # Average-link the most similar copies first. Callers compute guide
    # identities outside this function to avoid using just the disputed sites.
    blocks = [{n: pieces[n]} for n in sorted(pieces) if pieces[n]]
    while len(blocks) > 1:
        i, j = max(
            combinations(range(len(blocks)), 2),
            key=lambda pair: mean(
                identity[a, b] for a in blocks[pair[0]] for b in blocks[pair[1]]
            ),
        )
        blocks[i] = _merge(blocks[i], blocks.pop(j), codons, **options)
    result = blocks[0]
    size = len(next(iter(result.values())))
    return {n: result.get(n, [None] * size) for n in pieces}


def _votes(block, paired, peers):
    """Count conflicts using one close homolog per other assembly at each site."""
    for j in range(len(next(iter(block.values())))):
        votes = {}
        for a in block:
            i = block[a][j]
            if i is None:
                continue
            seen = set()
            matches = 0
            for b, assembly in peers[a]:
                k = block[b][j]
                if k is None or assembly in seen:
                    continue
                seen.add(assembly)
                matches += (i, k) in paired[a, b] if a < b else (k, i) in paired[b, a]
                if len(seen) == 5:
                    break
            if len(seen) >= 3:
                votes[a] = (matches, len(seen))
        yield j, votes


def _placements(nt, aa, samples, mode, audit):
    """Assess only bounded, callable intervals. Return primary indices and masks."""
    names = sorted(aa)
    width = len(aa[names[0]])
    codons = {n: [nt[n][i : i + 3] for i in range(0, len(nt[n]), 3)] for n in names}
    # Protect ends, existing masks, stop and frameshift evidence from edits.
    anchors = []
    protected = set()
    for j in range(width):
        counts = Counter()
        for n in names:
            c = codons[n][j]
            if c == "---" and aa[n][j] == "-":
                continue
            if _TABLE.get(c) != aa[n][j] or aa[n][j] not in "ACDEFGHIKLMNPQRSTVWY":
                protected.add(j)
            counts[aa[n][j]] += 1
        if j not in protected and max(counts.values(), default=0) >= 0.7 * len(names):
            anchors.append(j)
    identity = {}
    for a, b in combinations(names, 2):
        calls = [
            x == y for x, y in zip(aa[a], aa[b]) if x not in "-X!*" and y not in "-X!*"
        ]
        identity[a, b] = identity[b, a] = sum(calls) / max(1, len(calls))
    peers = {
        a: sorted(
            ((b, samples[b]) for b in names if samples[a] != samples[b]),
            key=lambda t: (-identity[a, t[0]], t[0]),
        )
        for a in names
    }
    mapping = {n: [] for n in names}
    masks = defaultdict(set)
    windows = []
    cursor = 0
    for start, end in pairwise(anchors):
        lo = start + 1
        if not 2 <= end - lo <= 36 or protected.intersection(range(lo, end)):
            continue
        # With missing endpoints a shift can create an artificial fragment.
        # Leave that entire interval unchanged if any participating tip lacks an anchor.
        pieces = {
            n: [i for i in range(lo, end) if codons[n][i] != "---"] for n in names
        }
        if any(
            seq and (aa[n][start] == "-" or aa[n][end] == "-")
            for n, seq in pieces.items()
        ):
            continue
        if len({samples[n] for n, row in pieces.items() if row}) < 4:
            continue
        block = {
            n: [i if codons[n][i] != "---" else None for i in range(lo, end)]
            for n in names
        }
        paired = _comparisons(pieces, codons)
        before = _cost(block, paired)
        if not before:
            continue
        info = dict(start=lo + 1, end=end, disagreement=before, realigned=False)
        if mode != "codon-confidence":
            trial = _propose(pieces, codons, identity)
            after = _cost(trial, paired)
            info["proposed_disagreement"] = after
            # A one-pair swing or tie is inadequate evidence for moving a gap.
            if before - after >= max(3, 0.1 * before):
                block = trial
                info["realigned"] = True
        for n in names:
            mapping[n].extend(range(cursor, lo))
        retained = []
        risks = []
        for j, votes in _votes(block, paired, peers):
            weak = [n for n, (k, total) in votes.items() if 2 * k < total]
            if not weak:
                retained.append(j)
                continue
            omit = mode == "selection-mask"
            risks.append(dict(offset=j + 1, weak=weak, votes=votes, omit=omit))
            if omit:
                continue
            if mode == "codon-confidence" and len(weak) < sum(
                block[n][j] is not None for n in names
            ):
                for n in weak:
                    masks[n].add(block[n][j])
            retained.append(j)
        info["risks"] = risks
        info["output_start"] = len(mapping[names[0]]) + 1
        for n in names:
            mapping[n].extend(block[n][j] for j in retained)
        info["output_end"] = len(mapping[names[0]])
        windows.append(info)
        cursor = end
    for n in names:
        mapping[n].extend(range(cursor, width))
    audit.update(
        windows=windows,
        anchors=len(anchors),
        primary_by_copy={
            n: [None if j is None or codons[n][j] == "---" else j + 1 for j in row]
            for n, row in mapping.items()
        },
    )
    return mapping, masks
