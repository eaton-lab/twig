"""Advisory pairing across separately annotated haplotypes of the same specimen."""

from collections import defaultdict
from itertools import combinations, product

from twig.review.native_windows import _collect


def _words(seq, k, alphabet):
    return {
        seq[i : i + k]
        for i in range(len(seq) - k + 1)
        if set(seq[i : i + k]) <= alphabet
    }


def _similarity(a, b):
    if min(len(a), len(b)) < 20:
        return None
    return len(a & b) / len(a | b)


def _compare_phase(a, b):
    """Find reciprocal, ordered neighbor anchors independently of the focal gene."""
    if not a or not b:
        return dict(status="insufficient_evidence", anchors=[], up=None, down=None)
    proteins = [
        {
            i: _words(g["aa"], 5, set("ACDEFGHIKLMNPQRSTVWY"))
            for i, g in side.items()
            if i
        }
        for side in (a, b)
    ]

    def best(first, second):
        result = {}
        for i, x in first.items():
            ranks = sorted(
                [(_similarity(x, y) or 0, j) for j, y in second.items()], reverse=True
            )
            if (
                ranks
                and ranks[0][0] >= 0.5
                and (len(ranks) == 1 or ranks[0][0] - ranks[1][0] >= 0.1)
            ):
                result[i] = ranks[0][1]
        return result

    forward = best(*proteins)
    reverse = best(*reversed(proteins))
    anchors = sorted(
        (i, j)
        for i, j in forward.items()
        if reverse.get(j) == i
        and i * j > 0
        and (a[i]["strand"] == a[0]["strand"]) == (b[j]["strand"] == b[0]["strand"])
    )
    dna = {}
    for side in ("up", "down"):
        dna[side] = _similarity(*[_words(q[0][side], 15, set("ACGT")) for q in (a, b)])
    both = bool(anchors and anchors[0][0] < 0 < anchors[-1][0])
    ordered = all(left[1] < r[1] for left, r in zip(anchors, anchors[1:]))
    if not ordered:
        state = "order_conflict"
    elif not both or None in dna.values():
        state = "insufficient_evidence"
    elif min(dna.values()) >= 0.5:
        state = "paired_neighborhood"
    else:
        state = "flank_disagreement"
    return dict(status=state, anchors=anchors, **dna)


def _phase_candidates(identities, parents):
    """Match loci across haplotypes only, grouping isoforms per native locus."""
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for pid, row in parents.items():
        sample = pid.split("__", 1)[0]
        meta = identities.get(sample, {})
        if (
            not meta.get("haplotype")
            or row.get("kind") != "gff"
            or not row.get("gene")
            or not row.get("contig")
        ):
            continue
        key = (meta["biological_taxon"], meta["individual"])
        groups[key][sample][row["contig"], row["gene"]].append(pid)
    for (taxon, individual), samples in groups.items():
        for a, b in combinations(sorted(samples), 2):
            for x, y in product(samples[a], samples[b]):
                yield dict(
                    taxon=taxon,
                    individual=individual,
                    samples=[a, b],
                    haplotypes=[identities[s]["haplotype"] for s in (a, b)],
                    loci=[x, y],
                    copies=[sorted(samples[a][x]), sorted(samples[b][y])],
                )


def _phase_evidence(bundle, by_family):
    """Collect native windows once per assembly. Multiple matches stay ambiguous."""
    requests = defaultdict(set)
    for pairs in by_family.values():
        for pair in pairs:
            for s, locus in zip(pair["samples"], pair["loci"]):
                requests[s].add(locus)
    windows = {}
    for s, loci in requests.items():
        pins = bundle["samples"][s]
        if {"genome", "gff"} <= pins.keys():
            rows = [dict(contig_a=c, contig_b=c, gene_a=g, gene_b=g) for c, g in loci]
            windows[s] = _collect(pins, rows)
    for pairs in by_family.values():
        supported = defaultdict(list)
        for pair in pairs:
            keys = list(zip(pair["samples"], pair["loci"]))
            pair.update(
                _compare_phase(*(windows.get(s, {}).get(key) for s, key in keys))
            )
            if pair["status"] == "paired_neighborhood":
                for k in keys:
                    supported[k].append(pair)
        for matches in supported.values():
            if len(matches) > 1:
                for pair in matches:
                    pair["status"] = "ambiguous_partners"
