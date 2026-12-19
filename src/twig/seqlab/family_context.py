"""Experimental locus context for reversible, within-family previews."""

import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

from twig.hgt.neighborhood import _genes
from twig.locus.annotation import _open
from twig.seqlab.isoform_map import _attributes
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader, upgrade_receipt


def _checked(path, digest):
    if digest_file(path) != digest:
        raise TwigError(f"Input checksum mismatch: {path}")
    return path


def _layout(gff):
    """Include transcript-only annotations when an entire contig lacks gene rows."""
    genes = _genes(gff)
    fallback = defaultdict(dict)
    transcripts = defaultdict(set)
    with _open(gff) as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            row = line.rstrip().split("\t")
            if len(row) != 9 or row[2].lower() not in {"mrna", "transcript"}:
                continue
            attr = _attributes(row[8])
            tid = attr.get("ID") or attr.get("transcript_id")
            parent = attr.get("Parent") or attr.get("gene_id")
            if not tid or not parent or "," in parent:
                continue
            contig = row[0]
            transcripts[tid].add((contig, parent))
            if contig not in genes:
                a, b = int(row[3]), int(row[4])
                x, y = fallback[contig].get(parent, (a, b))
                fallback[contig][parent] = min(x, a), max(y, b)
    result = {
        c: sorted((g.start, g.end, g.id) for g in group) for c, group in genes.items()
    }
    for c, models in fallback.items():
        result[c] = sorted((a, b, g) for g, (a, b) in models.items())
    return result, {k: next(iter(v)) for k, v in transcripts.items() if len(v) == 1}


def _windows(layout, labels):
    """Count annotated genes, retaining unknown positions and excluding ambiguous loci."""
    for contig, genes in layout.items():
        counts = Counter(g for _, _, g in genes)
        # A multi-family parent is unsuitable as a single neighborhood anchor.
        chain = []
        for _, _, gene in genes:
            groups = labels.get((contig, gene), ())
            chain.append(
                next(iter(groups))
                if len(groups) == 1 and counts[gene] == 1 and gene
                else ""
            )
        for i, (start, end, gene) in enumerate(genes):
            if not gene or counts[gene] != 1:
                continue
            flanks = {
                j - i: chain[j]
                for j in range(max(i - 10, 0), min(i + 11, len(chain)))
                if j != i and chain[j]
            }
            yield (contig, gene), start, end, flanks


def _markers(flanks, focal, outer=False):
    """Keep unique, nonfocal family anchors, never count tandem arrays twice."""
    counts = Counter(flanks.values())
    return {
        g: pos
        for pos, g in flanks.items()
        if g and g != focal and counts[g] == 1 and (abs(pos) > 5) == outer
    }


def _match(left, right):
    """Require bracketing on both sides, allowing a whole interval inversion."""
    shared = left.keys() & right.keys()
    if len(shared) < 2:
        return 0
    best = 0
    for sign in (1, -1):
        # A duplicated anchor on one flank is insufficient even in a dense block.
        both = [k for k in shared if left[k] * right[k] * sign > 0]
        if any(left[k] < 0 for k in both) and any(left[k] > 0 for k in both):
            best = max(best, len(both))
    return best


def _index(
    prepared, members, selected, out, *, report=print, available=None, receipt=None
):
    """Construct the full neighborhood index before restricting the focal panel."""
    receipt = receipt or upgrade_receipt(
        json.loads((prepared / "prepare.json").read_text())
    )
    maps = upgrade_receipt(
        json.loads((prepared / "isoform-parents/receipt.json").read_text())
    )["assemblies"]
    by_assembly = defaultdict(dict)
    with members.open() as stream:
        for r in DictReader(stream, delimiter="\t"):
            if r["orthogroup"]:
                by_assembly[r["assembly"]][r["protein_id"]] = r["orthogroup"]
    loci = {}
    summary = []
    with gzip.open(out / "loci.tsv.gz", "xt", compresslevel=2) as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(
            "assembly contig gene start end family proteins neighbors".split()
        )
        for sample, table in sorted(by_assembly.items()):
            if available is not None and sample not in available:
                continue
            meta = maps[sample]
            gff = _checked(
                Path(receipt["assemblies"][sample]["gff"]["path"]), meta["gff_sha256"]
            )
            path = _checked(
                prepared / receipt["effective_parent_maps"][sample], meta["map_sha256"]
            )
            layout, _ = _layout(gff)
            labels = defaultdict(set)
            names = defaultdict(list)
            with _open(path) as stream:
                for r in DictReader(stream, delimiter="\t"):
                    pid = r["protein_id"]
                    key = r["contig"], r["source_gene_id"]
                    if pid in table and all(key):
                        labels[key].add(table[pid])
                        names[key].append(pid)
            count = Counter(
                assigned=len(table), annotated=sum(map(len, layout.values()))
            )
            for key, a, b, flanks in _windows(layout, labels):
                if key not in names:
                    continue
                count["linked"] += len(names[key])
                count["parents"] += 1
                writer.writerow(
                    [
                        sample,
                        *key,
                        a,
                        b,
                        ",".join(sorted(labels[key])),
                        ",".join(names[key]),
                        json.dumps(flanks),
                    ]
                )
                for pid in names[key]:
                    g = table[pid]
                    inner, outer = (_markers(flanks, g, x) for x in (False, True))
                    if _match(inner, inner):
                        count["bracketable"] += 1
                    if g in selected:
                        loci[pid] = ((sample, *key), inner, outer)
            summary.append(dict(assembly=sample, **count))
            report(sample, dict(count), flush=True)
    (out / "index.json").write_text(json.dumps(summary, indent=2))
    return loci


def _reference_loci(prepared, receipt):
    """Resolve reference isoforms to native positions using the prepared ID links."""
    ref = receipt["external_reference"]
    files = ref["files"]
    gff = _checked(Path(files["gff"]["path"]), files["gff"]["sha256"])
    pep = _checked(Path(files["pep"]["path"]), files["pep"]["sha256"])
    ids = ref["id_links"]
    layout, transcripts = _layout(gff)
    unique = {key for key, *_ in _windows(layout, {})}
    genes = {}
    with _checked(prepared / ids["path"], ids["sha256"]).open() as stream:
        for r in DictReader(stream, delimiter="\t"):
            key = transcripts.get(r["transcript_id"])
            if key in unique and r["status"].startswith("linked_"):
                genes[r["protein_id"]] = key
    return pep, genes


def _reference_vote(scores):
    """Treat similar-scoring hits to different genes as ambiguous."""
    ranks = sorted(scores.items(), key=lambda item: (-item[1], item[0]))
    if not ranks or len(ranks) > 1 and ranks[1][1] >= 0.9 * ranks[0][1]:
        return None
    return ranks[0][0]


def _blind(rows):
    """Hold out the distal ring, excluding family IDs reused by any training flank."""
    excluded = set().union(*(r[1].keys() for r in rows))
    tests = [{k: v for k, v in r[2].items() if k not in excluded} for r in rows]
    return [_match(tests[0], p) for p in tests[1:]]


def _assess(a, candidates, loci):
    """Rank distinct target parents. Outer markers never contribute to the prediction."""
    if a not in loci:
        return
    query = loci[a]
    rank = []
    seen = set()
    for b, bits in sorted(candidates, key=lambda r: (-r[1], r[0])):
        if b in loci and loci[b][0] not in seen:
            rank.append((b, bits))
            seen.add(loci[b][0])
    if len(rank) < 2:
        return
    targets = [loci[b] for b, _ in rank]
    holdout = _blind([query, *targets])
    near = [_match(query[1], t[1]) for t in targets]

    # A tie for the best bracket is uninformative. An absent neighborhood
    # cannot distinguish a distant paralog from a fragmented assembly.
    def winner(values):
        best = max(values)
        return rank[values.index(best)][0] if best and values.count(best) == 1 else ""

    label = winner(holdout)
    seq = winner([s for _, s in rank])
    flank = winner(near)
    top = rank[0][1]
    allowed = {b for b, s in rank if s >= 0.8 * top}
    combined = flank if flank in allowed else seq
    return dict(
        query=a,
        competitors=len(rank),
        sequence=seq,
        local=flank,
        combined=combined,
        outer=label,
        status="discordant"
        if flank and seq and flank != seq
        else "compatible"
        if flank
        else "insufficient",
    )
