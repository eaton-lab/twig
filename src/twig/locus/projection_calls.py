"""Interpret projected loci without turning a shared hit into gene identity."""

from collections import defaultdict
from itertools import combinations


def _placement(row, hits, coding, transcripts, exceptions, exons, orders):
    from twig.locus.reference_projection import _evaluate
    from twig.seqlab.homolog_blocks import _blocks

    pid = row["pid"]
    r = _evaluate(pid, hits, coding, transcripts, exons, exceptions)
    gene = r["gene"]
    primary = [
        p
        for p in coding.get(pid, [])
        if p["type"] == "P" and 20 <= p["mapq"] < 255 and p["identity"] >= 0.80
    ]
    overlaps = {
        g
        for p in primary
        for g, n in p["overlap"].items()
        if n >= max(30, 0.1 * p["aligned"]) and g != gene
    }
    # A single spliced alignment can span the adjoining gene even when the
    # full-transcript search did not produce two separate segments.
    r["other_genes"] = sorted(overlaps)
    if gene in orders:
        chrom, i = orders[gene]
        r["adjacent_genes"] = sorted(
            g
            for g in overlaps
            if g in orders and orders[g][0] == chrom and abs(orders[g][1] - i) == 1
        )
    r["intervals"] = [
        [
            p["chrom"],
            p["start"],
            p["end"],
            p["qstart"],
            p["qend"],
            p["mapq"],
            sorted(p["overlap"]),
        ]
        for p in coding.get(pid, [])
    ]
    if row["source_pair"] not in {"consistent", "consistent_under_convention"} or row[
        "source_extraction"
    ] not in {"consistent", "consistent_under_convention", "unassessed"}:
        r["disposition"] = "source_model_qc_issue"
    elif r["split_flag"] or (
        gene and overlaps and r["disposition"] == "concordant_unique"
    ):
        r["disposition"] = "multi_gene_span"
    elif (
        r["transcript_genes"] and gene and gene not in r["transcript_genes"].split(",")
    ):
        r["disposition"] = "genome_protein_disagree"
    if r["disposition"] == "concordant_unique":
        h = hits[pid][0]
        # Query insertions inside a protein hit have no support from that hit.
        r["query_blocks"] = [
            span[:2]
            for span in _blocks(h["query_start"] + 1, h["start"] + 1, h["cigar"], 1)
        ]
    return r


def _compatible(hit, gene):
    """Weak protein evidence can corroborate a locus only without a genomic veto."""
    if hit["disposition"] == "native_target":
        return hit["gene"] == gene
    if hit["disposition"] not in {
        "concordant_unique",
        "competing_protein_loci",
        "protein_only_or_ambiguous_genome",
    }:
        return False
    if hit.get("split_flag") or gene not in hit.get("near_loci", hit["gene"]).split(
        ","
    ):
        return False
    if hit.get("transcript_genes") and hit["transcript_genes"] != gene:
        return False
    return not (
        hit.get("genomic_genes")
        and float(hit.get("coding_query_coverage") or 0) >= 0.75
        and float(hit.get("coding_identity") or 0) >= 0.80
        and 20 <= int(hit.get("mapq") or 0) < 255
        and hit["genomic_genes"] != gene
    )


def _call(row, targets, links):
    """Require direct reciprocal agreement. A bridge through a third reference is insufficient."""
    places = row["placements"]
    anchors = sorted(t for t, ref in targets.items() if ref["role"] == "anchor")
    first = anchors[0]

    # Phased assemblies retain their coordinates, but two haplotypes of the
    # same specimen cannot independently corroborate a projection.
    def specimen(t):
        metadata = targets[t].get("metadata", {})
        identity = metadata.get("assembly_identity", {})
        individual = identity.get("individual") or metadata.get("specimen_id")
        return (identity.get("biological_taxon", ""), individual) if individual else t

    votes = {
        t: places[t]["gene"]
        for t in anchors
        if places[t]["disposition"] == "concordant_unique"
    }
    native = {
        t: places[t]["gene"]
        for t in anchors
        if places[t]["disposition"] == "native_target"
    }
    issues = {
        places[t]["disposition"]
        for t in anchors
        if places[t]["disposition"]
        in {
            "multi_gene_span",
            "genome_protein_disagree",
            "source_model_qc_issue",
            "reference_extraction_exception",
        }
    }
    if any(places[t].get("split_flag") for t in anchors):
        issues.add("multi_gene_span")
    row.update(
        votes=votes,
        copy="",
        support="unresolved",
        flags=sorted(issues),
        brackets={},
        rank=0,
    )
    if issues:
        row["support"] = "review"
        row["rank"] = -1 if issues & {"multi_gene_span", "source_model_qc_issue"} else 0
        return

    # Only a unique gene in the first anchor can label a candidate. This keeps
    # partial panels from assigning multiple IDs to one reciprocal pair.
    strong = {**native, **votes}
    distinct_sources = {specimen(t) for t in strong}
    candidates = dict(strong)
    if len(distinct_sources) < 2:
        for t in anchors:
            if places[t]["disposition"] == "protein_only_or_ambiguous_genome":
                candidates[t] = places[t]["gene"]
    if not candidates:
        if any(places[t]["disposition"] == "competing_protein_loci" for t in anchors):
            row.update(support="review", flags=["competing_protein_loci"])
        return
    labels = {
        g if a == first else links.get((a, g, first), ("", 0))[0]
        for a, g in candidates.items()
    }
    if len(labels) != 1 or "" in labels:
        row.update(
            support="review",
            flags=["anchor_conflict" if len(labels) > 1 else "unlinked_anchor"],
        )
        return
    label = labels.pop()
    # For a supplemental rescue all anchors must be compatible, including
    # otherwise ambiguous near-best hits. Missing evidence is never a vote.
    expected = {
        a: label if a == first else links.get((first, label, a), ("", 0))[0]
        for a in anchors
    }
    for a, b in combinations(candidates, 2):
        match = links.get((a, candidates[a], b))
        if not match or match[0] != candidates[b]:
            row.update(support="review", flags=["anchor_conflict"])
            return
        row["brackets"][f"{a}/{b}"] = match[1]

    compatible = all(g and _compatible(places[a], g) for a, g in expected.items())
    supplements = []
    for t, p in places.items():
        if t in anchors or p["disposition"] != "concordant_unique":
            continue
        pairs = [links.get((a, g, t)) for a, g in expected.items()]
        if all(link and link[0] == p["gene"] for link in pairs) and _compatible(
            p, p["gene"]
        ):
            if specimen(t) not in {specimen(a) for a in anchors}:
                supplements.append(t)
            for a, link in zip(expected, pairs):
                row["brackets"][f"{a}/{t}"] = link[1]
        else:
            row["flags"].append(f"unlinked_supplement:{t}")
    ambiguous = any(
        places[t]["disposition"] == "competing_protein_loci" for t in anchors
    )
    # A third anchor with a contradictory unique protein-only assignment
    # deserves review even when the first two agree. Absence carries no veto.
    if any(
        places[t]["disposition"] == "protein_only_or_ambiguous_genome"
        and expected[t]
        and not _compatible(places[t], expected[t])
        for t in anchors
    ):
        row["flags"].append("anchor_conflict")
        row["support"] = "review"
        return
    if len(distinct_sources) >= 2 and not ambiguous:
        row.update(support="anchors" if not native else "native", rank=2)
    elif (
        supplements
        and compatible
        and (
            strong
            or (
                len(candidates) == len(anchors)
                and len({specimen(a) for a in anchors}) >= 2
            )
        )
    ):
        row.update(support="supplemented", rank=1)
    elif ambiguous:
        row["flags"].append("competing_protein_loci")
        row.update(support="review")
        return
    elif native:
        row.update(support="native", rank=1)
    else:
        if votes:
            row.update(support="single_anchor", rank=1)
        return
    row["copy"] = f"{first}:{label}"


def _protect(rows):
    """Only subdivide existing assembly parents. Never pool separate parents."""
    parents = defaultdict(list)
    by_gene = defaultdict(set)
    for pid, r in rows.items():
        r["protect"] = ""
        if r["parent"] and r["parent_type"] in {"assembler", "transcript_gff"}:
            parents[r["taxon"], r["parent_type"], r["contig"], r["parent"]].append(pid)
            for target, gene in r["votes"].items():
                by_gene[r["taxon"], target, gene].add((r["contig"], r["parent"]))
    for r in rows.values():
        if any(len(by_gene[r["taxon"], t, g]) > 1 for t, g in r["votes"].items()):
            r["flags"].append("shared_target_across_parents")
    for members in parents.values():
        if len(members) < 2:
            continue
        genes = defaultdict(set)
        for pid in members:
            for target, gene in rows[pid]["votes"].items():
                genes[target].add(gene)
        separating = sorted(k for k, v in genes.items() if len(v) > 1)
        copies = {rows[p]["copy"] for p in members if rows[p]["copy"]}
        for pid in members:
            r = rows[pid]
            # Missing or conflicting votes cannot attach a sequence to a
            # particular protected paralog. Leave it available for inspection.
            if (
                r["support"] == "review"
                and "multi_gene_span" not in r["flags"]
                and "source_model_qc_issue" not in r["flags"]
            ):
                r["protect"] = ["review", pid]
            elif separating:
                r["protect"] = (
                    [r["votes"][t] for t in separating]
                    if all(t in r["votes"] for t in separating)
                    else ["unplaced", pid]
                )
            elif len(copies) > 1:
                r["protect"] = [r["copy"] or pid]
