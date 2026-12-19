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
        r["transcript_genes"]
        and gene
        and not (set(r["near_loci"].split(",")) & set(r["transcript_genes"].split(",")))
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


def _specimen(ref, target):
    metadata = ref.get("metadata", {})
    identity = metadata.get("assembly_identity", {})
    # Haplotypes of one sample share a specimen; other assemblies stand alone.
    return identity["sample"] if identity.get("sample") else target


def _direct(nodes, links):
    """Require a direct edge for every pair, even when a bridging gene exists."""
    for a, b in combinations(sorted(nodes), 2):
        if links.get((a, nodes[a], b), (None,))[0] != nodes[b]:
            return False
        if links.get((b, nodes[b], a), (None,))[0] != nodes[a]:
            return False
    return True


def _panel(candidates, anchors, links):
    """Extend a directly supported set only through mutually consistent edges."""
    if not _direct(candidates, links):
        return {}
    panel = dict(candidates)
    for target in anchors:
        if target in candidates:
            continue
        # A third genome can be absent. An incomplete triangle cannot establish
        # a shared copy through just one of the two projected loci.
        neighbors = {
            links.get((a, g, target), (None,))[0] for a, g in candidates.items()
        }
        # Differential loss can make a reciprocal pair point to two
        # different genes in an intact third reference, even if the query
        # itself has no placement there. That is a real contradiction.
        if len(neighbors - {None}) > 1:
            return {}
        if len(neighbors) == 1 and None not in neighbors:
            panel[target] = neighbors.pop()
    if not _direct(panel, links):
        return {}
    return dict(sorted(panel.items()))


def _copy_label(panel, anchors):
    """Keep legacy display labels for complete panels and disambiguate partial panels."""
    first = min(panel)
    label = f"{first}:{panel[first]}"
    if len(panel) == len(anchors):
        return label
    # Two overlapping, incomplete triangles may share the same first gene.
    # Never merge the sets simply because that gene sorts first.
    import hashlib
    import json

    key = json.dumps(sorted(panel.items())).encode()
    return f"{label}@{hashlib.sha256(key).hexdigest()[:16]}"


def _call(row, targets, links):
    """Assign candidate copies using independent specimens and direct edges."""
    places = row["placements"]
    anchors = sorted(t for t, ref in targets.items() if ref["role"] == "anchor")
    specimens = {t: _specimen(ref, t) for t, ref in targets.items()}
    votes, native, weak = {}, {}, {}
    issues = set()
    ambiguous, missing = [], []
    for t in anchors:
        p = places[t]
        status = p["disposition"]
        if status == "concordant_unique":
            votes[t] = p["gene"]
        elif status == "native_target":
            native[t] = p["gene"]
        elif status == "protein_only_or_ambiguous_genome":
            weak[t] = p["gene"]
        elif status == "competing_protein_loci":
            ambiguous.append(t)
        elif status in {"no_eligible_protein", "unresolved_native"}:
            missing.append(t)
        else:
            issues.add(status)
        if p.get("split_flag"):
            issues.add("multi_gene_span")
    row.update(
        votes=votes,
        copy="",
        support="unresolved",
        flags=sorted(issues),
        brackets={},
        rank=0,
        copy_loci={},
        missing_anchors=missing,
        ambiguous_anchors=ambiguous,
        supplemental_support=[],
    )
    if issues:
        row["support"] = "review"
        row["rank"] = -1 if issues & {"multi_gene_span", "source_model_qc_issue"} else 0
        return
    strong = {**native, **votes}
    sources = {specimens[t] for t in strong}
    # Weak hits can suggest a rescue, but cannot define an alternate label
    # once two independent, directly corresponding loci are available.
    candidates = strong if len(sources) >= 2 else {**strong, **weak}
    if not candidates:
        if ambiguous:
            row.update(support="review", flags=["competing_protein_loci"])
        return
    panel = _panel(candidates, anchors, links)
    if not panel:
        row.update(support="review", flags=["anchor_conflict"])
        return
    row["copy_loci"] = panel
    for a, b in combinations(sorted(candidates), 2):
        row["brackets"][f"{a}/{b}"] = links[a, candidates[a], b][1]

    # An observed incompatible gene is different from no placement. A weak
    # or tied hit cannot contradict the CDS evidence at the proposed gene.
    for t in [*weak, *ambiguous]:
        possible = {panel[t]} if t in panel else set()
        if not possible and t in ambiguous and len(sources) >= 2:
            # A duplicated target might have no one-to-one edge. The query
            # still needs a compatible near hit shared by all strong anchors.
            alternatives = getattr(links, "alternatives", {})
            possible = set.intersection(
                *(set(alternatives.get((a, g, t), ())) for a, g in strong.items())
            )
        if not any(_compatible(places[t], g) for g in possible):
            row.update(support="review", flags=["anchor_conflict", f"incompatible:{t}"])
            return
    gaps = getattr(links, "gaps", set())
    for t in missing:
        row["flags"].append(f"missing_anchor:{t}")
        if t not in panel and any((a, g, t) in gaps for a, g in strong.items()):
            row["flags"].append(f"empty_interval:{t}")
    row["flags"].extend(f"compatible_ambiguity:{t}" for t in ambiguous)
    supplements = row["supplemental_support"]
    for t in sorted(places.keys() - set(anchors)):
        p = places[t]
        if p["disposition"] != "concordant_unique":
            continue
        if _direct({**panel, t: p["gene"]}, links) and _compatible(p, p["gene"]):
            if specimens[t] not in {specimens[a] for a in anchors}:
                supplements.append(t)
            for a, g in panel.items():
                row["brackets"][f"{a}/{t}"] = links[a, g, t][1]
        else:
            row["flags"].append(f"unlinked_supplement:{t}")
    if len(sources) >= 2:
        row.update(support="native" if native else "anchors", rank=2)
    elif (
        supplements
        and not missing
        and all(_compatible(places[t], panel[t]) for t in anchors)
        and (
            strong
            or (
                len(candidates) == len(anchors)
                and len({specimens[t] for t in candidates}) >= 2
            )
        )
    ):
        row.update(support="supplemented", rank=1)
    elif ambiguous:
        row["flags"].append("competing_protein_loci")
        row["support"] = "review"
        return
    elif native:
        row.update(support="native", rank=1)
    else:
        if votes:
            row.update(support="single_anchor", rank=1)
        return
    row["copy"] = _copy_label(panel, anchors)


def _protect(rows):
    """Only subdivide existing assembly parents. Never pool separate parents."""
    parents = defaultdict(list)
    by_gene = defaultdict(set)
    for pid, r in rows.items():
        r["protect"] = ""
        if r["parent"] and r["parent_type"] in {"assembler", "transcript_gff"}:
            parents[r["assembly"], r["parent_type"], r["contig"], r["parent"]].append(
                pid
            )
            for target, gene in r["votes"].items():
                by_gene[r["assembly"], target, gene].add((r["contig"], r["parent"]))
    for r in rows.values():
        if any(len(by_gene[r["assembly"], t, g]) > 1 for t, g in r["votes"].items()):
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
