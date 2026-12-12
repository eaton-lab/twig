"""Native coding-locus evidence for a projected exon chain."""

from collections import Counter, defaultdict


_BIN = 16384


def _cds_bins(models, unlinked):
    """Index native coding intervals once across all candidate projections."""
    index = defaultdict(list)

    def add(f, mid, gene):
        a, b = f["start"], f["end"]
        for bin_id in range(a // _BIN, (b - 1) // _BIN + 1):
            index[f["contig"], f["strand"], bin_id].append((a, b, mid, gene))

    for mid, model in models.items():
        for f in model["features"]:
            add(f, mid, model.get("native_gene"))
    for f in unlinked:
        add(f, None, f.get("native_gene"))
    return index


def _fusion_check(contig, strand, exons, index):
    """Measure projected coding bases unique to each same-strand native gene."""
    events = defaultdict(Counter)
    transcripts = defaultdict(set)
    for start, end in exons:
        # A long feature can occupy multiple bins. Count its clipped span once.
        nearby = {
            feature
            for k in range(start // _BIN, (end - 1) // _BIN + 1)
            for feature in index.get((contig, strand, k), ())
        }
        for a, b, mid, gene in nearby:
            left, right = max(start, a), min(end, b)
            if left < right:
                transcripts[gene].add(mid)
                events[left][gene] += 1
                events[right][gene] -= 1

    # Count each span once across isoforms. An unresolved parent or another
    # gene covering the same bases prevents assigning those bases uniquely.
    active = Counter()
    unique = Counter()
    previous = 0
    for point, changes in sorted(events.items()):
        if len(active) == 1 and None not in active:
            unique[next(iter(active))] += point - previous
        active.update(changes)
        for gene in changes:
            if not active[gene]:
                del active[gene]
        previous = point
    loci = [
        dict(
            gene=g,
            unique_bp=unique[g],
            transcripts=sorted(m for m in transcripts[g] if m is not None),
        )
        for g in sorted(g for g in transcripts if g is not None)
    ]
    threshold = 90
    if sum(row["unique_bp"] >= threshold for row in loci) >= 2:
        status = "possible_fusion"
        reason = "two_or_more_native_loci"
    elif not transcripts:
        status, reason = "unassessed", "no_overlapping_native_cds"
    elif None in transcripts:
        status, reason = "unassessed", "unresolved_native_parent"
    else:
        status, reason = "no_warning", "fewer_than_two_loci_meet_threshold"
    overlaps = sorted(
        {mid for group in transcripts.values() for mid in group if mid is not None}
    )
    return overlaps, dict(
        status=status, reason=reason, loci=loci, min_unique_bp=threshold
    )
