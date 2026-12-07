"""Advisory nominations for retained copies in a review worksheet."""

import re
from collections import Counter, defaultdict
from math import ceil

from twig.locus.annotation import _TABLE
from twig.seqlab.isoform_naming import _read_parent_map
from twig.seqlab.protein_identity import _source_id
from twig.utils import TwigError


def _corset_nominations(records, roster, parent_file):
    """Find retained Trinity isoforms assigned to different explicit Corset parents."""
    by_gene = defaultdict(list)
    parents = _read_parent_map(parent_file)
    for pid in records:
        entry = parents.get(pid)
        if not entry:
            continue
        sample, _, cluster, kind = entry
        if roster[pid] != sample:
            raise TwigError(f"{pid}: parent-map taxon differs from alignment roster")
        if kind != "assembler" or not re.fullmatch(r"Cluster-\d+(?:\.\d+)?", cluster):
            continue
        tip = re.fullmatch(
            r"(TRINITY_DN\d+_c\d+_g\d+)_(i\d+)(?:\.p\d+)?",
            _source_id(sample, pid),
        )
        if tip:
            by_gene[sample, tip[1]].append((pid, tip[2], cluster))
    flags = {}
    for (_, gene), tips in by_gene.items():
        for pid, isoform, cluster in tips:
            # ORFs predicted from the very same transcript are not alternative isoforms.
            peers = sorted(
                {(i, c) for _, i, c in tips if i != isoform and c != cluster}
            )
            if peers:
                alternatives = ", ".join(f"{i} ({c})" for i, c in peers)
                flags[pid] = (
                    f"{gene}: {isoform} ({cluster}); retained alternative(s): {alternatives}."
                )
    return flags


def _column_profile(column, taxa):
    """Count observed residues and unanimous votes once per taxon."""
    observed = defaultdict(set)
    for taxon, residue in zip(taxa, column):
        if residue not in "-*":
            observed[taxon].add(residue)
    presence = Counter(residue for states in observed.values() for residue in states)
    votes = Counter(
        next(iter(states)) for states in observed.values() if len(states) == 1
    )
    return observed, presence, votes


def _alignment_nominations(records, roster):
    """Screen an aligned CDS family using the other represented taxa as peers."""
    if not records:
        return {}
    if records.keys() - roster.keys():
        raise TwigError(
            "Alignment screen found a retained transcript without a taxon mapping"
        )
    taxa = [roster[p] for p in records]
    # Only complete ACGT triplets are callable. In particular, masking must
    # never turn an ambiguous codon into a private amino-acid difference.
    peptides = {
        p: "".join(_TABLE.get(s[i : i + 3], "-") for i in range(0, len(s), 3))
        for p, s in records.items()
    }
    min_peers = max(4, ceil((len(set(taxa)) - 1) / 2))
    core = Counter()
    covered = Counter()
    comparable = {p: bytearray() for p in records}
    private = {p: bytearray() for p in records}
    # Summarize a column once and release its per-taxon sets before the next.
    for column in zip(*peptides.values(), strict=True):
        observed, presence, votes = _column_profile(column, taxa)
        for p, residue in zip(records, column):
            # Subtract the focal taxon's entire contribution, including its
            # paralogs. Disagreeing copies in a peer taxon abstain from voting.
            own = observed.get(roster[p], ())
            peers = len(observed) - bool(own)
            is_core = peers >= min_peers
            core[p] += is_core
            covered[p] += is_core and residue != "-"
            conserved = (
                is_core
                and residue not in "-*"
                and any(
                    5 * (count - (len(own) == 1 and aa in own)) >= 4 * peers
                    for aa, count in votes.items()
                )
            )
            comparable[p].append(conserved)
            other_taxa_with_residue = presence[residue] - (residue in own)
            private[p].append(conserved and other_taxa_with_residue == 0)
    flags = {}
    for p, sequence in peptides.items():
        best = (0, 0, 0)
        for i in range(len(sequence) - 19):
            count = sum(comparable[p][i : i + 20])
            if count >= 16:
                best = max(best, (sum(private[p][i : i + 20]), count, -i))
        differences, denominator, neg_start = best
        start = 1 - neg_start
        reasons = []
        stops = [
            str(i + 1) for i, aa in enumerate(sequence.rstrip("-")[:-1]) if aa == "*"
        ]
        if stops:
            reasons.append("Internal stop codon(s) at " + ", ".join(stops))
        if differences >= 6:
            reasons.append(
                f"Codons {start}–{start+19}: {differences}/{denominator} conserved callable positions have an amino acid absent from other taxa"
            )
        if core[p] >= 50 and 2 * covered[p] < core[p]:
            reasons.append(
                f"Only {covered[p]}/{core[p]} peer-covered codons are callable"
            )
        if reasons:
            flags[p] = ". ".join(reasons)
    return flags
