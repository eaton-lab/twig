"""Bounded profile comparisons for adjacent insertions and deletions."""

from collections import Counter, defaultdict
from itertools import combinations, pairwise
from math import comb
from statistics import fmean

from twig.locus.annotation import _TABLE
from twig.seqlab.codon_confidence import _comparisons, _propose
from twig.seqlab.pair_guard import _broken_edges, _disagreements, _protect_edges
from twig.utils import TwigError

_SENSE = frozenset(c for c, aa in _TABLE.items() if aa != "*")
_MAX_WIDTH = 28
_MAX_TIPS = 32
_MAX_WORK = 2_000_000


def _anchors(rows, samples):
    """Find shared codons, allowing a missing end but never an internal gap."""
    bounds = {}
    for n, row in rows.items():
        present = [i for i, c in enumerate(row) if c != "---"]
        if present:
            bounds[n] = present[0], present[-1]
    for j in range(len(next(iter(rows.values())))):
        counts = defaultdict(Counter)
        for n, (a, b) in bounds.items():
            if a <= j <= b:
                codon = rows[n][j]
                if codon not in _SENSE:
                    break
                counts[samples[n]][_TABLE[codon]] += 1
        else:
            if len(counts) < 4:
                continue
            # Equal contributions from samples prevent a large paralog group
            # from anchoring both sides of its own displacement.
            votes = Counter()
            for copy in counts.values():
                for aa, k in copy.items():
                    votes[aa] += k / sum(copy.values())
            if max(votes.values()) >= 0.85 * len(counts):
                yield j


def _guide(rows, names, lo, hi):
    """Score the local guide outside the disputed interval, on both sides."""
    identity = {}
    for a, b in combinations(names, 2):
        scores = []
        for flank in (slice(max(0, lo - 18), lo), slice(hi, hi + 18)):
            aa = [
                _TABLE[x] == _TABLE[y]
                for x, y in zip(rows[a][flank], rows[b][flank], strict=True)
                if x in _SENSE and y in _SENSE
            ]
            if len(aa) < 4:
                return None
            scores.append(fmean(aa))
        identity[a, b] = identity[b, a] = fmean(scores)
    return identity


def _agreement(original, proposal, paired, samples):
    """Measure whether independent pairwise paths support the proposed columns."""
    scores = defaultdict(list)
    for (a, b), reference in paired.items():
        if samples[a] == samples[b]:
            continue

        def distance(block):
            return len(
                reference.symmetric_difference(
                    (i, j)
                    for i, j in zip(block[a], block[b], strict=True)
                    if i is not None and j is not None
                )
            )

        # Average before counting votes so duplicated samples get a single vote.
        scores[tuple(sorted([samples[a], samples[b]]))].append(
            distance(original) - distance(proposal)
        )
    gains = [fmean(v) for v in scores.values()]
    return dict(
        gain=round(sum(gains), 6),
        favor=sum(g > 0 for g in gains),
        oppose=sum(g < 0 for g in gains),
    )


def _evaluate(rows, samples, lo, hi, *, protect=False, scan=False):
    active = {}
    for n, s in rows.items():
        if all(c == "---" for c in s[lo - 1 : hi + 1]):
            continue
        if s[lo - 1] not in _SENSE or s[hi] not in _SENSE:
            return dict(reason="partial_edge")
        if any(c != "---" and c not in _SENSE for c in s[lo:hi]):
            return dict(reason="disrupted")
        active[n] = [j if s[j] != "---" else None for j in range(lo, hi)]
    # Replication is required in the original gap-seeded mode.
    replicated = any(
        min(
            len({samples[n] for n, r in active.items() if (r[i] is None) == absent})
            for absent in [True, False]
        )
        >= 2
        for i in range(hi - lo)
    )
    if not replicated and not scan:
        return dict(reason="unreplicated_gap")
    audit = {}
    if scan:
        gaps = any(None in v for v in active.values())
        audit["context"] = (
            "replicated_gap" if replicated else "sparse_gap" if gaps else "ungapped"
        )
        if not any(j is not None for v in active.values() for j in v):
            return dict(audit, reason="empty_window")

    guide = _guide(rows, sorted(active), lo, hi)
    if not guide:
        return dict(audit, reason="short_flanks")
    pieces = {n: [x for x in row if x is not None] for n, row in active.items()}
    proposed = _propose(pieces, rows, guide, adjacent=True)
    paths = _paths(pieces, rows) if scan or protect else None
    if scan:
        # Independent paths are informative even if no alignment can grow.
        audit["suspects"] = _disagreements(active, samples, paths)
    check = _assess(active, proposed, pieces, rows, samples, paths)
    if check["reason"] != "supported_expansion":
        return dict(audit, **check)
    if protect or scan:
        proposed, protected = _protect_edges(
            active, proposed, rows, samples, guide, paths
        )
        if protected:
            audit.update(protected=protected, unconstrained=check)
            # Re-anchoring one edge can move an initially intact pair at
            # the other. Reject that retry instead of chasing new fixes.
            broken = _broken_edges(active, proposed, rows, samples, paths)
            if broken:
                return dict(
                    audit, reason="edge_conflict", conflicts=list(broken.values())
                )
            check = _assess(active, proposed, pieces, rows, samples, paths)
            if check["reason"] != "supported_expansion":
                return dict(audit, **check)
    size = len(next(iter(proposed.values())))
    # Empty rows have no observations in this entire anchored block. They
    # receive padding only and never contribute votes to the guide.
    mapping = {
        n: [None if j is None else j + 1 for j in proposed.get(n, [None] * size)]
        for n in rows
    }
    return dict(audit, **check, realigned=True, source_columns=mapping)


def _paths(pieces, rows):
    return _comparisons(pieces, rows, adjacent=True), _comparisons(pieces, rows)


def _assess(active, proposed, pieces, rows, samples, paths):
    """Use the same acceptance criteria for initial and constrained proposals."""
    size = len(next(iter(proposed.values())))
    width = len(next(iter(active.values())))
    if size <= width:
        return dict(reason="no_expansion")
    if size > width + 12:
        return dict(reason="excess_expansion")
    # Hold singleton columns for review. A new isolated residue in one copy
    # is weak evidence of an insertion and can conceal divergence.
    if any(
        len({samples[n] for n, r in proposed.items() if r[i] is not None}) < 2
        for i in range(size)
    ):
        return dict(reason="unsupported_column")
    a, b = paths or _paths(pieces, rows)
    votes = _agreement(active, proposed, a, samples)
    conventional = _agreement(active, proposed, b, samples)
    info = dict(added=size - width, votes=votes, conventional=conventional)
    # The cheaper gap transition cannot by itself justify breaking a match.
    if any(
        v["gain"] < 8 or v["favor"] < max(3, 3 * v["oppose"])
        for v in (votes, conventional)
    ):
        return dict(info, reason="weak_support")
    return dict(info, reason="supported_expansion")


def _realign(rows, samples, audit, *, protect=False, scan=False):
    """Select disjoint windows from immutable input and report output coordinates."""
    if len(rows) > _MAX_TIPS:
        return dict(audit, status="unassessed", reason="profile_limit")
    work = 0
    extra = 0
    anchors = _anchors(rows, samples)
    if scan:
        anchors = list(anchors)
        audit["anchors"] = len(anchors)
        # Report terminal regions separately. Without two anchors the
        # fixed-boundary test cannot assess them.
        audit["unbounded"] = (
            [[1, audit["columns"]]]
            if not anchors
            else [
                [a, b]
                for a, b in [(1, anchors[0]), (anchors[-1] + 2, audit["columns"])]
                if a <= b
            ]
        )
    for left, right in pairwise(anchors):
        lo, hi = left + 1, right
        if lo >= hi or (not scan and not any("---" in s[lo:hi] for s in rows.values())):
            continue
        item = dict(start=lo + 1, end=hi)
        audit["intervals"].append(item)
        if hi - lo > _MAX_WIDTH:
            item.update(reason="wide_window")
            continue
        work += comb(len(rows), 2) * (hi - lo + 1) ** 2
        if work > _MAX_WORK:
            # Don't silently return a realignment of only the first windows.
            return dict(audit, status="unassessed", reason="work_limit", intervals=[])
        item.update(_evaluate(rows, samples, lo, hi, protect=protect, scan=scan))
        if item.get("realigned"):
            item["output_start"] = lo + 1 + extra
            extra += item["added"]
            item["output_end"] = hi + extra
    if extra:
        audit.update(status="realigned", output_columns=audit["columns"] + extra)
    return audit


def _project(sequence, name, audit, unit):
    """Apply one recorded column map to either the original or masked NT/AA row."""
    output = []
    cursor = 0
    for block in audit["intervals"]:
        if not block.get("realigned"):
            continue
        a, b = block["start"] - 1, block["end"]
        indices = block["source_columns"][name]
        expected = [
            j + 1
            for j in range(a, b)
            if sequence[j * unit : (j + 1) * unit] != "-" * unit
        ]
        if a < cursor or [j for j in indices if j is not None] != expected:
            raise TwigError("Realignment does not preserve source codon order")
        output.append(sequence[cursor * unit : a * unit])
        output.extend(
            "-" * unit if j is None else sequence[(j - 1) * unit : j * unit]
            for j in indices
        )
        cursor = b
    output.append(sequence[cursor * unit :])
    result = "".join(output)
    if len(result) != unit * audit["output_columns"] or result.replace(
        "-", ""
    ) != sequence.replace("-", ""):
        raise TwigError("Realignment changed sequence content or alignment dimensions")
    return result
