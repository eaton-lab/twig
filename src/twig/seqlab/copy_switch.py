"""Screen assembled CDS for changes in copy affinity before splitting a family."""

import re
from collections import defaultdict
from itertools import groupby

_K = 21
_VALID = re.compile("[ACGT]+")


def _words(sequence):
    """Skip ambiguous and low-complexity words that give unreliable copy labels."""
    for start in range(len(sequence) - _K + 1):
        word = sequence[start : start + _K]
        if _VALID.fullmatch(word) and len(set(word)) >= 3:
            yield start, word


def _runs(hits):
    """Summarize local support without treating overlapping words as independent."""
    blocks = []
    for label, group in groupby(hits, key=lambda x: x[1]):
        positions = [x[0] for x in group]
        if len(positions) < 4:
            continue
        if blocks and blocks[-1][0] == label:
            blocks[-1][1].extend(positions)
        else:
            blocks.append((label, positions))
    for label, positions in blocks:
        # Long uninformative stretches do not constitute continuous support.
        start = 0
        for i in range(1, len(positions) + 1):
            if i < len(positions) and positions[i] - positions[i - 1] <= 100:
                continue
            chunk = positions[start:i]
            start = i
            count = 0
            end = -1
            for p in chunk:
                if p >= end:
                    count += 1
                    end = p + _K
            if count >= 2:
                yield dict(
                    copy=label,
                    start=chunk[0] + 1,
                    end=chunk[-1] + _K,
                    words=len(chunk),
                    separated=count,
                )


def _detect(seq, own, sample, bank, same):
    """Require support from other samples on both sides of a switch."""
    hits = []
    shared = defaultdict(list)
    for i, word in _words(seq):
        votes = bank.get(word)
        if not votes:
            continue
        scores = {label: (mask & ~sample).bit_count() for label, mask in votes.items()}
        label = max(scores, key=scores.get)
        # A minority of misassembled peers can share the same error. Only
        # count a word if there is a dominant assignment after removing self.
        if scores[label] < 3 or scores[label] < 5 * (
            sum(scores.values()) - scores[label]
        ):
            continue
        hits.append((i, label))
        if label != own and votes[label] & sample:
            shared[label].append(i)
    blocks = list(_runs(hits))
    if len(blocks) < 2 or own not in {b["copy"] for b in blocks}:
        return None
    pairs = [
        (left, right)
        for left, right in zip(blocks, blocks[1:])
        if left["copy"] != right["copy"]
        and own in {left["copy"], right["copy"]}
        and right["start"] - left["end"] <= 180
    ]
    if not pairs:
        return None
    left, right = max(pairs, key=lambda lr: min(b["separated"] for b in lr))
    foreign = left if left["copy"] != own else right
    # An additional exact tract in a different copy of the same sample
    # distinguishes removal candidates from weaker comparative warnings.
    match = 0
    for pos in shared[foreign["copy"]]:
        if pos + 1 < foreign["start"] or pos + 90 > foreign["end"]:
            continue
        part = seq[pos : pos + 90]
        if len(part) == 90 and any(part in s for s in same.get(foreign["copy"], ())):
            match = pos + 1
            break
    strong = (
        match
        and len(blocks) == 2
        and min(b["words"] for b in (left, right)) >= 20
        and min(b["separated"] for b in (left, right)) >= 3
        and min(b["end"] - b["start"] + 1 for b in (left, right)) >= 90
    )
    return dict(
        action="hold" if strong else "review",
        left=left,
        right=right,
        shared_start=match or None,
        blocks=len(blocks),
    )


def _screen(seqs, records, meta, policy):
    """Compare all eligible transcript isoforms against a common parent panel."""
    kinds = meta.get("source_kind", {})

    def transcript(r):
        assembly = r["assembly"]
        kind = kinds.get(assembly)
        return kind == "transcriptome" or (
            kind in (None, "unspecified")
            and r["parent_type"] == "assembler"
            and "genome" not in meta.get("assemblies", {}).get(assembly, {})
        )

    selected = {
        p: r
        for p, r in records.items()
        if r["copy"]
        and r["support"] != "review"
        and (r["rank"] >= 2 or r.get("native_group"))
    }
    if not any(transcript(r) for r in selected.values()):
        return {}
    mapping = policy.get("assembly_map") or {}
    samples = {}
    labels = defaultdict(set)
    for p, r in selected.items():
        bio = mapping.get(r["assembly"], r["assembly"])
        samples[p] = bio
        labels[r["copy"]].add(bio)
    eligible = {k for k, s in labels.items() if len(s) >= 3}
    if len(eligible) < 2:
        return {}
    # Assembly bitsets prevent voting twice with multiple isoforms or assemblies.
    bits = {s: 1 << i for i, s in enumerate(sorted(set(samples.values())))}
    bank = defaultdict(dict)
    same = defaultdict(lambda: defaultdict(set))
    for p, r in selected.items():
        label = r["copy"]
        if label not in eligible:
            continue
        seq = seqs[p].upper()
        same[r["assembly"]][label].add(seq)
        for _, word in _words(seq):
            votes = bank[word]
            votes[label] = votes.get(label, 0) | bits[samples[p]]
    results = {}
    for p, r in selected.items():
        if r["copy"] not in eligible or not transcript(r):
            continue
        report = _detect(
            seqs[p].upper(), r["copy"], bits[samples[p]], bank, same[r["assembly"]]
        )
        if report:
            results[p] = report
    return results
