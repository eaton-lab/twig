"""Research-only comparison of codon placement against independent anchors."""

from collections import Counter


def _vote(msa, comparisons, report):
    """Vote at query base offsets, never average nearby or incompatible columns."""
    # An anchor can lack a residue at a shared column. Lift into the original
    # protein MSA before comparing placements or choosing a different peer.
    votes = {}
    for name, path in comparisons.items():
        cols = [i for i, c in enumerate(msa[name]) if c != "-"]
        offset = 0
        for index, triplet in path:
            # A terminal stop projects just past the translated backbone.
            column = (
                None
                if index is None
                else cols[index]
                if index < len(cols)
                else len(msa[name])
            )
            votes.setdefault(offset, Counter())[column, triplet] += 1
            offset += len(triplet.replace("!", ""))
    result = []
    previous = -1
    changes = 0
    offset = 0
    conflicts = []
    while offset in votes:
        choices = votes[offset]
        (column, triplet), count = choices.most_common(1)[0]
        if len(choices) > 1 or count != len(comparisons):
            conflicts.append(offset)
        if count < 2 or (column is not None and column <= previous):
            report.update(disputed_offsets=conflicts, decision="conflict")
            return None
        if column is not None:
            previous = column
        changes += next(iter(choices)) != (column, triplet)
        result.append((column, triplet))
        offset += len(triplet.replace("!", ""))
    report.update(
        disputed_offsets=conflicts, changed_codons=changes, decision="consensus"
    )
    return result


def _compare(msa, anchors, votes, dna, frames, samples, query, limit, pair, report):
    """Take up to three different non-query samples and require two agreeing votes."""
    used = {samples.get(query), "", None}
    candidates = {}
    report["anchors"] = []
    if not samples.get(query):
        report["decision"] = "unknown_query_assembly"
        return None
    from twig.seqlab.local_frame import _support

    by_assembly = {}
    for key in sorted(votes, key=lambda k: (-votes[k], k)):
        assembly = samples.get(key)
        if assembly in used or votes[key] < 3:
            continue
        anchor = anchors[key]
        if (len(anchor) + 1) * (len(dna) + 3) > limit:
            continue
        by_assembly.setdefault(assembly, []).append(key)
    report["comparisons"] = []
    for assembly, keys in by_assembly.items():
        # Bound work to the two strongest competitors per assembly. A high word
        # count can come from a duplicated domain flanking a large deletion.
        scores = []
        for key in keys[:2]:
            anchor = anchors[key]
            path = pair(anchor, dna, frames)
            pairs = sum(i is not None for i, _ in path)
            if pairs < max(1, min(12, len(dna) // 3)):
                continue
            support = _support(path, anchor)
            coverage = pairs / len(path)
            # Penalize discontinuities without favoring long terminal overhangs.
            score = (
                support["identity"]
                + 0.5 * coverage
                + 0.25 * support["minimum_window_identity"]
            )
            entry = dict(
                copy=key,
                assembly=assembly,
                words=votes[key],
                coverage=coverage,
                score=score,
                **support,
            )
            report["comparisons"].append(entry)
            scores.append((score, entry, path))
        if not scores:
            continue
        scores.sort(key=lambda row: -row[0])
        score, entry, path = scores[0]
        if len(scores) > 1 and score - scores[1][0] < 0.02:
            # A tie is harmless only if the competing paths place the same
            # query bases in the same backbone columns.
            tied = {e["copy"]: p for _, e, p in scores}
            if _vote(msa, tied, {}) is None:
                report.setdefault("ambiguous_samples", []).append(assembly)
                continue
        candidates[entry["copy"]] = path
        report["anchors"].append(entry)
        if len(candidates) == 3:
            break
    if len(candidates) < 2:
        report["decision"] = "insufficient_anchors"
        return None
    return _vote(msa, candidates, report)
