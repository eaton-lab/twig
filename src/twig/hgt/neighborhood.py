"""Locate conservatively bracketed intervals and extract their genomic sequence."""

import gzip
import re
from collections import defaultdict
from typing import NamedTuple

from twig.locus.annotation import _open
from twig.locus.gene_parts import _OrderedGenes
from twig.seqlab.isoform_map import _attributes
from twig.utils import TwigError
from twig.utils.legacy import DictReader


class Gene(NamedTuple):
    """One annotated genomic gene in one-based inclusive coordinates."""

    contig: str
    start: int
    end: int
    strand: str
    id: str
    kind: str
    name: str
    parts: tuple[tuple[int, int], ...] = ()


def _maps(root, assembly):
    choices = [
        p
        for suffix in (".tsv", ".tsv.gz")
        if (p := root / (assembly + suffix)).is_file()
    ]
    if len(choices) > 1:
        raise TwigError(f"{assembly}: two alternative parent maps in {root}")
    return choices[0] if choices else None


def _genes(path, *, reference=False):
    """Give each ordered feature a single position while retaining its actual segments."""
    genes = defaultdict(list)
    ordered = _OrderedGenes(path)
    deferred = {}
    seen = {}
    with _open(path) as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith(("#", "track ", "browser ")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                raise TwigError(f"Malformed GFF record in {path}")
            if not f[2].lower().endswith("gene"):
                continue
            a = _attributes(f[8])
            ident = a.get("ID") or a.get("gene_id", "")
            # AUGUSTUS gene rows can contain just the parent ID; its CDS rows use full GTF attributes.
            if not ident and f[8] != "." and re.fullmatch(r"[\w.:-]+", f[8]):
                ident = f[8]
            part = ordered._add(f, a, number)
            if reference and ident:
                first = seen.setdefault(ident, number)
                if first != number and not (part and ident in deferred):
                    raise TwigError(
                        f"{path}:{number}: repeated reference gene {ident!r} "
                        f"(first declared at line {first}). Check for conflicting locus IDs "
                        "or incomplete multipart annotations."
                    )
            try:
                start, end = int(f[3]), int(f[4])
            except ValueError as exc:
                raise TwigError(f"{path}:{number}: invalid gene coordinates") from exc
            if not 1 <= start <= end:
                raise TwigError(f"{path}:{number}: invalid gene interval")
            gene = Gene(
                f[0],
                start,
                end,
                f[6],
                ident,
                f[2],
                a.get("Name") or a.get("description", ""),
            )
            if part:
                deferred.setdefault(ident, gene)
            else:
                genes[gene.contig].append(gene)
    # Only the outer bounds enter the order index. Neither intervening genes
    # nor bases between the segments become part of the coding model.
    for contig, gid, _, intervals in ordered._intervals():
        gene = deferred[gid]
        genes[contig].append(
            gene._replace(start=intervals[0][0], end=intervals[-1][1], parts=intervals)
        )
    return genes


def _links(path, genes, proteins):
    # Both contig and gene must match. Some releases reuse gene IDs on different contigs.
    links = defaultdict(set)
    with _open(path) as stream:
        reader = DictReader(stream, delimiter="\t")
        if not {"protein_id", "source_gene_id", "contig"} <= set(
            reader.fieldnames or []
        ):
            raise TwigError(f"{path}: expected protein_id, source_gene_id and contig")
        for r in reader:
            for pid in {r["protein_id"], r.get("source_protein_id")} & proteins:
                if r["contig"] and r["source_gene_id"]:
                    links[pid].add((r["contig"], r["source_gene_id"]))
    needed = {key for v in links.values() for key in v}
    index = defaultdict(list)
    for contig in genes.values():
        for g in contig:
            if (g.contig, g.id) in needed:
                index[g.contig, g.id].append(g)
    return {
        pid: index[key][0]
        for pid, keys in links.items()
        if len(keys) == 1
        for key in keys
        if len(index[key]) == 1
    }


def _bracket(left, right, source, max_span):
    """Resolve a unique compatible pair of near-best loci, retaining alternative explanations."""
    if not left or not right:
        return (
            "missing_both_anchors" if not left and not right else "missing_one_anchor",
            None,
        )
    if None in left or None in right:
        return "unlinked_anchor_hit", None
    colocated = False
    pairs = []
    for left_gene in left:
        for right_gene in right:
            if left_gene.contig != right_gene.contig:
                continue
            colocated = True
            a, b = sorted((left_gene, right_gene), key=lambda g: g.start)
            if a.end >= b.start or b.start - a.end - 1 > max_span:
                continue
            reverse = left_gene != a
            # Whole-block inversions retain both relative strand relationships.
            if all(
                g.strand in {"+", "-"} and (g.strand != s.strand) == reverse
                for g, s in zip((left_gene, right_gene), source)
            ):
                pairs.append((left_gene, right_gene))
    if len(pairs) == 1:
        return "resolved", pairs[0]
    if pairs:
        return "competing_intervals", None
    return (
        "incompatible_order_strand_or_span" if colocated else "different_contigs",
        None,
    )


def _windows(genome, requested):
    """Stream the assembly once while buffering only the requested intervals (1-based)."""
    pieces = {key: [] for key in requested}
    wanted = defaultdict(list)
    for key, (contig, start, end) in requested.items():
        if end >= start:
            wanted[contig].append((key, start, end))
    if wanted:
        active = []
        # Some release paths point to gzip members with plain FASTA filenames.
        with genome.open("rb") as raw:
            compressed = raw.read(2) == b"\x1f\x8b"
        with gzip.open(genome, "rt") if compressed else genome.open() as stream:
            for line in stream:
                if line.startswith(">"):
                    active = wanted.pop(line[1:].split()[0], [])
                    pos = 0
                    if not active and not wanted:
                        break
                elif active:
                    seq = line.strip()
                    for key, start, end in active:
                        if pos < end and pos + len(seq) >= start:
                            pieces[key].append(seq[max(0, start - pos - 1) : end - pos])
                    pos += len(seq)
                    if pos >= max(v[2] for v in active):
                        active = []
                        if not wanted:
                            break
    results = {key: "".join(parts).upper() for key, parts in pieces.items()}
    for key, seq in results.items():
        _, start, end = requested[key]
        if len(seq) != end - start + 1:
            raise TwigError(f"{genome}: missing or truncated interval {requested[key]}")
    return results


def _walk_pairs(specs, annotation, map_path, genes, sequences, distance):
    """Find increasingly distant source anchors, retaining every explicit input pair."""
    wanted = set()
    neighborhoods = []
    for spec in specs:
        focal = genes[spec["focal"]]
        contig = sorted(annotation[focal.contig])
        center = contig.index(focal)
        neighbors = {}
        for off in range(-distance, distance + 1):
            if off and 0 <= center + off < len(contig):
                g = contig[center + off]
                neighbors[off] = g
                wanted.add((g.contig, g.id))
        neighborhoods.append((spec, focal, neighbors))

    candidates = defaultdict(set)
    with _open(map_path) as stream:
        for row in DictReader(stream, delimiter="\t"):
            key = row["contig"], row["source_gene_id"]
            if key in wanted:
                candidates[key].update(
                    {row["protein_id"], row.get("source_protein_id", "")}
                    & sequences.keys()
                )
    # Repeated parent IDs within a chromosome cannot identify a unique genomic flank.
    counts = defaultdict(int)
    for contig in annotation.values():
        for gene in contig:
            if (gene.contig, gene.id) in wanted:
                counts[gene.contig, gene.id] += 1
    additional, trace = [], []
    for spec, focal, neighbors in neighborhoods:
        choices = {}
        for off in sorted(set(range(-distance, distance + 1)) - {0}):
            gene = neighbors.get(off)
            options = candidates.get((gene.contig, gene.id), set()) if gene else set()
            if not gene:
                status = "contig_edge"
            elif counts[gene.contig, gene.id] != 1:
                status = "ambiguous_gene"
            elif gene.strand not in {"+", "-"} or not (
                gene.end < focal.start or gene.start > focal.end
            ):
                status = "overlap_or_unknown_strand"
            elif not options:
                status = "no_mapped_protein"
            else:
                status = "available"
                # Pick a representative only for this search anchor; every original isoform remains intact.
                choices[off] = min(options, key=lambda p: (-len(sequences[p]), p))
            trace.append(
                dict(
                    neighborhood=spec["neighborhood"],
                    assembly=spec["assembly"],
                    offset=off,
                    gene=gene.id if gene else "",
                    protein=choices.get(off, ""),
                    status=status,
                )
            )
        seen = {(spec["left"], spec["right"])}
        for off in range(1, distance + 1):
            for left in sorted({1, off}):
                pair = (choices.get(-left), choices.get(off))
                if None in pair or pair in seen:
                    continue
                seen.add(pair)
                additional.append(
                    dict(
                        spec,
                        neighborhood=f"{spec['neighborhood']}.L{left:02d}_R{off:02d}",
                        left=pair[0],
                        right=pair[1],
                    )
                )
    return additional, trace
