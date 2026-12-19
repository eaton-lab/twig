"""Assess terminal codons against independent samples without changing either source."""

from collections import Counter, defaultdict
from math import ceil

from twig.locus.annotation import _TABLE
from twig.seqlab.frame_table import _projection
from twig.seqlab.local_homology import _AA, _columns

_MIN_WINDOW = 8
_ANCHOR = 12


def _profile(rows, samples, active):
    """Give each assembly at most one unambiguous vote per residue position."""
    profile = []
    for i in range(len(next(iter(rows.values())))):
        votes = defaultdict(set)
        for name in active:
            if rows[name][i] in _AA:
                votes[samples[name]].add(rows[name][i])
        # Paralogs can disagree. Neither copy can then establish a consensus
        # for another assembly, and no copy can contribute to its own evidence.
        unique = {
            assembly: next(iter(s)) for assembly, s in votes.items() if len(s) == 1
        }
        profile.append((Counter(unique.values()), unique))
    return profile


def _support(rows, samples, active):
    """Compare each copy with other samples, controlling for local composition."""
    profile = _profile(rows, samples, active)
    kept = set()
    evidence = {}
    for name in sorted(active):
        query = rows[name]
        observed, expected = [], []
        matches = []
        for i, (counts, votes) in enumerate(profile):
            if query[i] not in _AA:
                continue
            others = counts.copy()
            own = votes.get(samples[name])
            if own:
                others[own] -= 1
            top = others.most_common(2)
            # A tie or one other assembly is insufficient independent support.
            if not top or top[0][1] < 2 or (len(top) == 2 and top[0][1] == top[1][1]):
                continue
            residue = top[0][0]
            observed.append(query[i])
            expected.append(residue)
            if query[i] == residue:
                matches.append(i)

        # Under random order, the expected identity is the dot product of
        # the two local amino-acid distributions. Repeated P (for example)
        # can give arbitrarily many raw matches with almost no excess.
        length = len(observed)
        frequencies = Counter(expected)
        chance = sum(frequencies[a] for a in observed) / max(1, length**2)
        identity = len(matches) / max(1, length)
        if length < ceil(0.6 * len(query)):
            reason = "insufficient_overlap"
        elif len({query[i] for i in matches}) < 3 or chance >= 0.4:
            reason = "low_match_diversity"
        elif identity < 0.4 or identity - chance < 0.23:
            reason = "weak_local_identity"
        elif matches[0] >= 4 or matches[-1] < len(query) - 4:
            reason = "weak_boundary"
        else:
            kept.add(name)
            reason = "supported"
        evidence[name] = dict(
            status=reason,
            compared=length,
            matches=len(matches),
            background=round(chance, 5),
        )
    return kept, evidence


def _window(nt, aa, cols, active):
    """Treat gaps, partial codons and inconsistent translations as missing."""
    return {
        n: "".join(
            aa[n][i]
            if aa[n][i] in _AA and _TABLE.get(nt[n][3 * i : 3 * i + 3]) == aa[n][i]
            else "-"
            for i in cols
        )
        for n in active
    }


def _weak_run(rows, samples, active):
    """Find a short interruption even when it straddles two extension windows."""
    # Long, strong segments can hide a short nonhomologous strip. Scan only
    # the proposed extension, counting pairs of distinct unambiguous samples.
    scores = []
    for i, (counts, _) in enumerate(_profile(rows, samples, active)):
        n = sum(counts.values())
        identical = sum(c * (c - 1) for c in counts.values())
        scores.append(identical / (n * (n - 1)) if n >= 3 else 0.0)
        if i >= 3 and sum(scores[-4:]) < 4 * 0.15:
            return i - 3
    return None


def _walk(core, expanded, samples, side, positions, record, *, min_samples=3):
    """Walk outward in windows without bridging a rejected stretch or copy."""
    if len(positions) < _MIN_WINDOW:
        record["reason"] = "too_short" if positions else "no_loss"
        return {}
    names = set(samples)
    quorum = max(min_samples, ceil(0.6 * len(set(samples.values()))))
    width = len(next(iter(core[1].values())))
    if width < _MIN_WINDOW:
        record["reason"] = "short_anchor"
        return {}
    anchor = range(width)[:_ANCHOR] if side == "left" else range(width)[-_ANCHOR:]
    active, record["anchor"] = _support(_window(*core, anchor, names), samples, names)
    if len({samples[n] for n in active}) < quorum:
        record["reason"] = "weak_anchor"
        return {}

    weak = _weak_run(_window(*expanded, positions, active), samples, active)
    if weak is not None:
        record["weak_run"] = sorted([positions[weak] + 1, positions[weak + 3] + 1])
        positions = positions[:weak]
        if len(positions) < _MIN_WINDOW:
            record["reason"] = "weak_run"
            return {}

    # Balance windows to avoid extending a 1-2 codon stub on the strength
    # of the core. Only omitted codons contribute to each extension test.
    count = max(1, len(positions) // _ANCHOR)
    accepted = {}
    for k in range(count):
        cols = positions[
            k * len(positions) // count : (k + 1) * len(positions) // count
        ]
        rows = _window(*expanded, cols, active)
        active, evidence = _support(rows, samples, active)
        supported = [{n for n in active if rows[n][i] in _AA} for i in range(len(cols))]
        low = min(len({samples[n] for n in carriers}) for carriers in supported)
        record["windows"].append(
            dict(
                start=min(cols) + 1,
                end=max(cols) + 1,
                min_samples=low,
                quorum=quorum,
                copies=evidence,
                accepted=low >= quorum,
            )
        )
        if low < quorum:
            record["reason"] = "insufficient_support"
            break
        accepted.update(zip(cols, supported, strict=True))
    else:
        record["reason"] = "supported" if weak is None else "weak_run"
    return accepted


def _terminals(core, expanded, samples, audit):
    """Project the configured alignment and extend only its two outer boundaries."""
    nt, aa = core
    raw, proteins = expanded
    if set(nt) != set(raw):
        audit["reason"] = "different_tips"
        return None
    names = sorted(nt)
    original = _columns(nt, names)
    mapping = _projection(_columns(raw, names), original)
    if not original or len(mapping) != len(original):
        audit["reason"] = "ambiguous_projection"
        return None
    width = len(proteins[names[0]])
    extensions = {}
    ends = audit["terminals"] = {}
    audit["coordinates"] = (
        "1-based codons in configured and skip-trimal. Window and mask positions use skip-trimal."
    )
    for side, positions in (
        ("left", range(min(mapping) - 2, -1, -1)),
        ("right", range(max(mapping), width)),
    ):
        record = ends[side] = dict(omitted=len(positions), windows=[])
        accepted = _walk(core, expanded, samples, side, positions, record)
        record["restored"] = len(accepted)
        extensions.update(accepted)
    if not extensions:
        return None
    # Preserve the selected interior exactly. If skip-trimal has already won,
    # only unsupported cells in the assessed extensions can differ. Rebuilding
    # from the configured interior would silently undo internal insertions.
    if audit.get("initial") == "skip-trimal":
        order = [("skip-trimal", j) for j in range(width)]
    else:
        order = (
            [("skip-trimal", j) for j in sorted(extensions) if j < min(mapping) - 1]
            + [("configured", j) for j in range(len(original))]
            + [("skip-trimal", j) for j in sorted(extensions) if j >= max(mapping)]
        )
    return _assemble(core, expanded, extensions, order, audit)


def _assemble(core, expanded, extensions, order, audit):
    """Preserve the core roster and mark unsupported non-gap cells as unknown."""
    audit["columns"] = [[source, j + 1] for source, j in order]
    masked = defaultdict(list)
    result, peptides = {}, {}
    for n in core[0]:
        bases, residues = [], []
        for source, j in order:
            seq, pep = core if source == "configured" else expanded
            # A copy absent from the comparison has no observed gap state.
            codon, residue = (
                (seq[n][3 * j : 3 * j + 3], pep[n][j]) if n in seq else ("NNN", "X")
            )
            if (
                source == "skip-trimal"
                and j in extensions
                and n not in extensions[j]
                and (codon, residue) != ("---", "-")
            ):
                masked[n].append(j + 1)
                codon, residue = "NNN", "X"
            bases.append(codon)
            residues.append(residue)
        result[n], peptides[n] = "".join(bases), "".join(residues)
    audit["terminal_masks"] = dict(masked)
    return result, peptides
