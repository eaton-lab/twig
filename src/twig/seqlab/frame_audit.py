"""Recheck alternate-frame pretrim hits against independent family members."""

from collections import Counter, defaultdict

from twig.locus.annotation import _translate
from twig.seqlab.alignment_identity import _assembly
from twig.seqlab.local_frame import _pair
from twig.utils import TwigError


def _windows(row, size):
    """Project original HSP spans into retained CDS coordinates, avoiding trim junctions."""
    offset = 0
    windows = set()
    last = 0
    for a, b in row.get("retained_intervals", [[0, size]]):
        if not last <= a < b or ((b - a) % 3 and offset + b - a != size):
            raise TwigError("Invalid retained CDS intervals for frame audit")
        last = b
        for lo, hi in row.get("alternate_frame", []):
            left, right = max(lo, a), min(hi, b)
            if left >= right:
                continue
            # Keep flanking codons to distinguish a transition from an end effect.
            start = max(0, (left - a) // 3 * 3 - 90)
            end = min(b - a, ((right - a + 2) // 3) * 3 + 90)
            while start < end:
                stop = min(end, start + 480)
                windows.add((offset + start, offset + stop))
                if stop == end:
                    break
                start += 300
        offset += b - a
    if offset != size:
        raise TwigError("Retained intervals do not match the submitted CDS length")
    return sorted(
        (a, b)
        for a, b in windows
        if not any(x <= a and b <= y and (x, y) != (a, b) for x, y in windows)
    )


def _seeds(aa):
    """Ignore repeated or low-complexity words that suggest competing positions."""
    positions = {}
    for i in range(len(aa) - 3):
        word = aa[i : i + 4]
        if len(set(word)) >= 3 and "*" not in word and "X" not in word:
            positions[word] = i if word not in positions else None
    return {w: i for w, i in positions.items() if i is not None}


def _events(path, protein, start, stop, size):
    """Require shifted residues to be supported near each proposed partial codon."""
    at = start
    hits = []
    changes = []
    for i, c in path:
        length = len(c.rstrip("!"))
        if length < 3:
            if (not start or at >= start + 18) and (
                stop == size or at + length <= stop - 18
            ):
                changes.append((at, 3 - length))
        elif (
            i is not None
            and at % 3
            and protein[i] not in "X*"
            and _translate(c) == protein[i]
        ):
            hits.append(at)
        at += length
    for position, missing in changes:
        # An event opens or closes a shifted segment. Never call an event
        # merely because traceback padded an incomplete query end.
        after = (position + 3 - missing) % 3
        support = max(
            sum(0 < position - i <= 60 and i % 3 == position % 3 for i in hits),
            sum(0 < i - position <= 60 and i % 3 == after for i in hits),
        )
        if support >= 8:
            yield position, missing, support


def _markers(row):
    offset = 0
    for i in range(0, len(row), 3):
        codon = row[i : i + 3]
        if "!" in codon:
            yield offset, codon.count("!")
        offset += 3 - codon.count("!") - codon.count("-")


def _consensus(events, observed):
    """Merge nearby placements without chaining through ambiguous offsets."""
    result = []
    remaining = set(events)
    while remaining:
        # Modal offset first, then prefer the earliest equally supported one.
        pos, missing = min(remaining, key=lambda e: (-len(events[e]), e))
        nearby = {k for k in remaining if k[1] == missing and abs(k[0] - pos) <= 3}
        remaining -= nearby
        peers = {}
        for key in sorted(nearby):
            for assembly, hit in events[key].items():
                if (
                    assembly not in peers
                    or hit["matching_codons"] > peers[assembly]["matching_codons"]
                ):
                    peers[assembly] = hit
        if len(peers) >= 2:
            result.append(
                dict(
                    offset=pos,
                    missing=missing,
                    peers=peers,
                    marked=any(n == missing and abs(i - pos) <= 3 for i, n in observed),
                )
            )
    return sorted(result, key=lambda e: e["offset"])


def _paired_intervals(events):
    """Prioritize coherent transitions in and out of the same shifted frame."""
    intervals = []
    for left, right in zip(events, events[1:]):
        # Two nearby partials need not belong to a single shifted segment.
        # Require a return to frame zero and the same peer copy on both ends.
        if (
            left["offset"] % 3
            or left["missing"] + right["missing"] != 3
            or right["offset"] % 3 != right["missing"]
            or right["offset"] - left["offset"] < 36
        ):
            continue
        support = []
        for assembly, hit in left["peers"].items():
            other = right["peers"].get(assembly)
            if (
                other
                and other["copy"] == hit["copy"]
                and min(hit["matching_codons"], other["matching_codons"]) >= 12
            ):
                support.append(assembly)
        if len(support) >= 3:
            intervals.append(
                dict(
                    start=left["offset"] + 3 - left["missing"],
                    end=right["offset"],
                    samples=sorted(support),
                    both_marked=left["marked"] and right["marked"],
                )
            )
    return intervals


def _audit_frames(records, evidence, aligned):
    """Return advisory evidence only. Never move codons or synthesize alignment markers."""
    samples = {k: _assembly(k, evidence) for k in records}
    subjects = {}
    audits = {}
    for name, seq in records.items():
        row = evidence[name]
        if "alternative_frame_hit" not in row.get("flags", []):
            continue
        # Select across the family, including uncertain peers whose intact
        # local intervals can extend far beyond the primary backbone anchor.
        candidates = set()
        for _, peer, frame, _ in row.get("peers", []):
            if (
                frame in (1, 2)
                and peer in records
                and samples[peer]
                and samples[name]
                and samples[peer] != samples[name]
            ):
                candidates.add((peer, frame))
        events = defaultdict(dict)
        checked = set()
        for start, stop in _windows(row, len(seq)):
            dna = seq[start:stop]
            frames = [_translate(dna[k:]) for k in range(3)]
            seeds = {i: _seeds(frames[i]) for i in (1, 2)}
            ranked = []
            for peer, frame in sorted(candidates):
                if peer not in subjects:
                    protein = _translate(records[peer])
                    subjects[peer] = (protein, _seeds(protein))
                _, words = subjects[peer]
                diagonals = Counter(
                    words[w] - i for w, i in seeds[frame].items() if w in words
                )
                if not diagonals:
                    continue
                delta, votes = diagonals.most_common(1)[0]
                if votes >= 3:
                    ranked.append((-votes, peer, delta))
            seen = set()
            for _, peer, delta in sorted(ranked):
                assembly = samples[peer]
                if assembly in seen:
                    continue
                seen.add(assembly)
                checked.add(assembly)
                protein = subjects[peer][0][
                    max(0, delta - 30) : delta + len(frames[0]) + 31
                ]
                path = _pair(protein, dna, frames)
                for pos, missing, hits in _events(path, protein, start, stop, len(seq)):
                    votes = events[pos, missing]
                    if (
                        assembly not in votes
                        or votes[assembly]["matching_codons"] < hits
                    ):
                        votes[assembly] = dict(
                            copy=peer, offset=pos, matching_codons=hits
                        )
                if len(seen) >= 3:
                    break
        observed = list(_markers(aligned[name]))
        supported = _consensus(events, observed)
        audits[name] = dict(
            peer_samples_checked=len(checked),
            status="supported"
            if supported
            else "insufficient_peers"
            if len(checked) < 2
            else "unresolved",
            aligned_markers=[dict(offset=i, missing=n) for i, n in observed],
            supported_events=supported,
            paired_intervals=_paired_intervals(supported),
        )
    return audits
