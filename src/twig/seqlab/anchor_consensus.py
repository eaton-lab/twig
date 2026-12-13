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


def _compare(msa, anchors, votes, dna, frames, taxa, query, limit, pair, report):
    """Take up to three different non-query taxa and require two agreeing votes."""
    used = {taxa.get(query), "", None}
    candidates = {}
    report["anchors"] = []
    if not taxa.get(query):
        report["decision"] = "unknown_query_taxon"
        return None
    for key in sorted(votes, key=lambda k: (-votes[k], k)):
        taxon = taxa.get(key)
        if taxon in used or votes[key] < 3:
            continue
        anchor = anchors[key]
        if (len(anchor) + 1) * (len(dna) + 3) > limit:
            continue
        path = pair(anchor, dna, frames)
        if sum(i is not None for i, _ in path) < min(12, len(dna) // 3):
            continue
        used.add(taxon)
        candidates[key] = path
        report["anchors"].append(dict(copy=key, taxon=taxon, words=votes[key]))
        if len(candidates) == 3:
            break
    if len(candidates) < 2:
        report["decision"] = "insufficient_anchors"
        return None
    return _vote(msa, candidates, report)
