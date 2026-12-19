"""Compare local codon gap placements for the optional selection alignment."""

from collections import Counter
from math import fsum
from statistics import fmean

from twig.locus.annotation import _TABLE
from twig.utils import TwigError

_MAX_STEP = 3
_MAX_GAP = 7
_FLANK = 10
_SENSE = frozenset(c for c, aa in _TABLE.items() if aa != "*")


def _weights(names, samples):
    """Give each assembly one vote regardless of its number of copies."""
    counts = Counter(samples[n] for n in names)
    return {n: 1 / (len(counts) * counts[samples[n]]) for n in names}


def _profile(rows, weights, col):
    """Marginals suffice for mean identity, avoiding quadratic copy comparisons."""
    freq = Counter()
    for name, weight in weights.items():
        codon = rows[name][col]
        freq[_TABLE[codon]] += weight
        for j, base in enumerate(codon):
            freq[j, base] += weight
    return freq


def _match(codon, profile):
    # Split the score equally between amino acid and nucleotide identity.
    return (
        profile[_TABLE[codon]] + fsum(profile[i, b] for i, b in enumerate(codon)) / 3
    ) / 2


def _candidate(rows, left, right, lo, hi, step):
    """Compare the same displaced residues with each spanning copy in both placements."""
    # Sliding the gap right moves the following residues left by the gap width.
    # Compare total gains so adding a neutral position cannot resolve a tie.
    old = range(hi, hi + step) if step > 0 else range(lo + step, lo)
    delta = lo - hi if step > 0 else hi - lo
    gains = Counter()
    after = []
    for j in old:
        new = j + delta
        before_right = _profile(rows, right, j)
        after_right = _profile(rows, right, new)
        base_left = _profile(rows, left, j)
        for name in left:
            c = rows[name][j]
            value = _match(c, after_right)
            gains[name] += value - _match(c, before_right)
            after.append(left[name] * value)
        for name in right:
            gains[name] += _match(rows[name][new], base_left) - _match(
                rows[name][j], base_left
            )
    votes = [
        fsum(w for n, w in side.items() if gains[n] > 1e-8) for side in (left, right)
    ]
    return dict(
        offset=step,
        gain=round(fsum(left[n] * gains[n] for n in left), 6),
        identity=round(fsum(after) / len(old), 6),
        support=round(min(votes), 6),
        worst=round(min(gains.values()), 6),
    )


def _placement(rows, samples, lo, hi):
    """Require a single supported gap shift with conserved, untouched outer flanks."""
    info = dict(start=lo + 1, end=hi, gap_start=lo + 1, gap_end=hi)
    missing, spanning = [], []
    for n, seq in rows.items():
        block = seq[lo:hi]
        if all(c == "---" for c in block):
            missing.append(n)
        elif all(c in _SENSE for c in block):
            spanning.append(n)
        else:
            return dict(info, reason="partial_or_disrupted")
    gaps = {samples[n] for n in missing}
    across = {samples[n] for n in spanning}
    if min(len(gaps), len(across)) < 2 or gaps & across:
        return dict(info, reason="ambiguous_assembly_support")
    left, right = _weights(missing, samples), _weights(spanning, samples)
    width = len(next(iter(rows.values())))

    def clear(j):
        return 0 <= j < width and all(seq[j] in _SENSE for seq in rows.values())

    # Require callable residues immediately outside the resulting gap too.
    if not clear(lo - 1) or not clear(hi):
        return dict(info, reason="uncertain_edge")
    options = []
    for direction in (-1, 1):
        for k in range(1, _MAX_STEP + 1):
            step = direction * k
            if not clear((hi if direction > 0 else lo - 1) + step):
                break
            options.append(_candidate(rows, left, right, lo, hi, step))
    if not options:
        return dict(info, reason="no_callable_alternative")
    options.sort(key=lambda item: -item["gain"])
    info.update(candidates=options)
    best = options[0]
    step = best["offset"]
    # A genuine ancestral residue can have no amino-acid match. Use relative
    # gain with independent flank support instead of demanding an exact match.
    if best["gain"] < 0.24:
        return dict(info, reason="weak_improvement")
    if len(options) > 1 and best["gain"] - options[1]["gain"] < 0.12:
        return dict(info, reason="ambiguous_placement")
    if best["support"] < 0.75 or best["worst"] < -0.10:
        return dict(info, reason="copy_conflict")
    start, end = min(lo, lo + step), max(hi, hi + step)
    info["flanks"] = []
    for flank in (range(start - _FLANK, start), range(end, end + _FLANK)):
        scores = []
        for j in flank:
            if clear(j):
                profile = _profile(rows, right, j)
                scores.append(
                    fsum(w * _match(rows[n][j], profile) for n, w in left.items())
                )
        value = round(fmean(scores), 6) if scores else 0
        info["flanks"].append(dict(columns=len(scores), identity=value))
        if len(scores) < 4 or value < 0.52:
            return dict(info, reason="weak_flanks")
    return dict(
        info,
        start=start + 1,
        end=end,
        copies=missing,
        shift=step,
        reason="conserved_flanks",
    )


def _shift(sequence, name, audit, unit):
    """Move complete codons and their masks together using the original coordinates."""
    pieces = []
    offset = 0
    for block in audit["intervals"]:
        if not block.get("shift") or name not in block["copies"]:
            continue
        start, end = (block["start"] - 1) * unit, block["end"] * unit
        lo, hi = (block["gap_start"] - 1) * unit, block["gap_end"] * unit
        gap = sequence[lo:hi]
        if start < offset or gap != "-" * (hi - lo):
            raise TwigError("Gap placement disagrees with the source alignment")
        pieces.extend(
            [sequence[offset:start], sequence[hi:end], gap, sequence[start:lo]]
        )
        offset = end
    pieces.append(sequence[offset:])
    result = "".join(pieces)
    if len(result) != len(sequence) or result.replace("-", "") != sequence.replace(
        "-", ""
    ):
        raise TwigError("Gap placement changed the sequence or alignment width")
    return result
