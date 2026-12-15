"""Compare transcript and protein placements with annotated external genomic loci."""

import csv
import itertools
import re
from collections import defaultdict
from urllib.parse import unquote

from twig.locus.annotation import _annotation, _extract, _records
from twig.locus.locus_validate import _assess_literal
from twig.locus.reference_ids import _reference_links
from twig.utils import TwigError


def _catalog(files):
    """Bind reference proteins to actual genome extractions and preserve ambiguous models."""
    annotations = _annotation(files["gff"])
    _extract(files["genome"], annotations)
    cds, pep = _records(files["cds"]), _records(files["pep"])
    if any(len(r) != 1 for r in pep.values()):
        raise TwigError("Reference PEP has duplicate identifiers")
    links = _reference_links(annotations, cds, pep, files.get("id_map"))
    catalog = {}
    bins, exons = defaultdict(set), {}
    for pid in pep:
        row = dict(
            protein=pid,
            transcript="",
            gene="",
            status="unresolved_id",
            cds="",
            extraction="",
            translation="",
        )
        catalog[pid] = row
        tx, cid, _ = links[pid]
        if not cid:
            continue
        model = annotations[tx]
        features = model["features"]
        genes = {
            unquote(x) for x in model["attributes"].get("Parent", "").split(",") if x
        }
        genes.update(
            unquote(f["attributes"]["gene_id"])
            for f in features
            if f["attributes"].get("gene_id")
        )
        if len(genes) != 1:
            continue
        gene = genes.pop()
        qc = _assess_literal(tx, cid, pid, model, cds, pep, 1)
        valid = all(
            qc[field] in {"consistent", "consistent_under_convention"}
            for field in ("pair_consistency", "extraction_consistency")
        ) and qc["model_integrity"] in {"no_disruption_detected", "partial"}
        row.update(
            transcript=tx,
            gene=gene,
            contig=features[0]["contig"],
            strand=features[0]["strand"],
            cds=cid,
            status="verified" if valid else "reference_qc_issue",
            extraction=qc["extraction_consistency"],
            translation=qc["pair_consistency"],
        )
        exons[pid] = sorted((f["start"], f["end"]) for f in features)
        for f in features:
            a, b = f["start"], f["end"]
            for k in range(a // 8192, (b - 1) // 8192 + 1):
                bins[f["contig"], k].add((gene, a, b, f["strand"]))
    if not any(r["status"] == "verified" for r in catalog.values()):
        raise TwigError(
            "No verified reference protein-to-genome links. Check the release and optional id_map."
        )
    return catalog, bins, exons


def _proteins(path, models):
    best = defaultdict(dict)
    with path.open() as f:
        for q, s, ident, qa, qb, ql, sa, sb, sl, bits, e, *cigar in csv.reader(
            f, delimiter="\t"
        ):
            qa, qb, ql, sa, sb, sl = map(int, (qa, qb, ql, sa, sb, sl))
            qcov = (qb - qa + 1) / ql
            if float(ident) < 40 or qcov < 0.7:
                continue
            gene = models[s]["gene"] or ("unresolved:" + s)
            h = dict(
                gene=gene,
                subject=s,
                identity=float(ident),
                query_start=qa - 1,
                cigar=cigar[0] if cigar else None,
                qcov=qcov,
                scov=(sb - sa + 1) / sl,
                start=sa - 1,
                end=sb,
                slen=sl,
                bits=float(bits),
            )
            # Multiple annotated isoforms of one locus contribute one competing gene.
            old = best[q].get(gene)
            if old is None or (h["bits"], h["scov"], s) > (
                old["bits"],
                old["scov"],
                old["subject"],
            ):
                best[q][gene] = h
    found = {}
    for q, all_hits in best.items():
        ranked = sorted(
            all_hits.values(),
            key=lambda x: (x["bits"], x["scov"], x["subject"]),
            reverse=True,
        )
        near = [h for h in ranked if h["bits"] >= 0.95 * ranked[0]["bits"]]
        found[q] = ranked[0], near
    return found


def _merged(xs):
    ans = []
    for s, e in sorted(xs):
        if ans and ans[-1][1] >= s:
            ans[-1] = (ans[-1][0], max(e, ans[-1][1]))
        else:
            ans.append((s, e))
    return ans


def _blocks(cigar, start):
    """Separate aligned target bases from deletions and spliced introns."""
    pos = start
    ex = []
    introns = []
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            ex.append((pos, pos + n))
        elif op == "N":
            introns.append((pos, pos + n))
        if op in "MDN=X":
            pos += n
    return _merged(ex), introns, pos


def _genome(path, bins, coding=True):
    records = defaultdict(list)
    with path.open() as f:
        for line in f:
            a = line.split()
            q = a[0]
            size, qs, qe = map(int, a[1:4])
            strand, chrom = a[4:6]
            ts, te, nmatch, alen, mq = map(int, a[7:12])
            tags = dict(x.split(":", 2)[::2] for x in a[12:])
            blocks, introns, end = _blocks(tags["cg"], ts)
            if end != te or not blocks:
                raise TwigError("Invalid target span in spliced alignment")
            overlaps = defaultdict(list)
            for s, t in blocks:
                for g, x, y, gs in set().union(
                    *(bins[chrom, b] for b in range(s // 8192, (t - 1) // 8192 + 1))
                ):
                    if (not coding or gs == strand) and min(t, y) > max(s, x):
                        overlaps[g].append((max(x, s), min(y, t)))
            counts = {
                g: sum(e - s for s, e in _merged(xs)) for g, xs in overlaps.items()
            }
            amount = sum(e - s for s, e in blocks)
            records[q].append(
                dict(
                    chrom=chrom,
                    strand=strand,
                    start=ts,
                    end=te,
                    mapq=mq,
                    qstart=qs,
                    qend=qe,
                    qcov=(qe - qs) / size,
                    identity=nmatch / max(1, alen),
                    type=tags["tp"],
                    score=int(tags["AS"]),
                    blocks=blocks,
                    introns=introns,
                    overlap=counts,
                    aligned=amount,
                )
            )
    return records


def _evaluate(q, hits, genome, full, exons, exceptions):
    h, near = hits.get(q, ({}, []))
    prot = h.get("subject", "")
    gene = h.get("gene", "")
    placements = sorted(
        genome.get(q, []), key=lambda x: (x["score"], x["qcov"]), reverse=True
    )
    good = [p for p in placements if p["qcov"] >= 0.75 and p["identity"] >= 0.8]
    p = (good or placements or [{}])[0]
    over = p.get("overlap", {})
    # Require the protein and genomic CDS evidence to identify the same single locus.
    supported = (
        sorted(g for g, n in over.items() if n / max(1, p["aligned"]) >= 0.65)
        if p
        else []
    )
    overlap = over.get(gene, 0) / max(1, p.get("aligned", 0))
    strong = bool(
        good
        and 20 <= p["mapq"] < 255
        and len(near) == 1
        and supported == [gene]
        and prot not in exceptions
    )
    ex = exons.get(prot, [])
    expected = {(x[1], y[0]) for x, y in zip(ex, ex[1:])}
    jct = sum(
        any(abs(x - s) <= 3 and abs(y - e) <= 3 for x, y in expected)
        for s, e in p.get("introns", [])
    )
    covered = (
        [
            sum(max(0, min(t, y) - max(s, x)) for s, t in p.get("blocks", []))
            for x, y in ex
        ]
        if gene in supported
        else []
    )
    # Disjoint high-quality segments provide a review flag. Ignore secondary
    # alignments and require a dominant GFF gene on each segment.
    seg = []
    for m in full.get(q, []):
        if (
            m["type"] != "P"
            or m["mapq"] < 20
            or m["identity"] < 0.80
            or m["qend"] - m["qstart"] < 120
        ):
            continue
        genes = [g for g, n in m["overlap"].items() if n / m["aligned"] >= 0.60]
        if len(genes) == 1:
            seg.append((genes[0], m["qstart"], m["qend"]))
    split = sorted(
        {
            tuple(sorted((g, k)))
            for (g, a, b), (k, c, d) in itertools.combinations(seg, 2)
            if g != k and max(0, min(b, d) - max(a, c)) <= 0.10 * min(b - a, d - c)
        }
    )
    if not h:
        disposition = "no_eligible_protein"
    elif len(near) > 1:
        disposition = "competing_protein_loci"
    elif prot in exceptions:
        disposition = "reference_extraction_exception"
    elif strong:
        disposition = "concordant_unique"
    elif good and supported and gene not in supported:
        disposition = "genome_protein_disagree"
    else:
        disposition = "protein_only_or_ambiguous_genome"
    return dict(
        disposition=disposition,
        protein=prot,
        gene=gene,
        near_loci=",".join(n["gene"] for n in near),
        protein_qcov=h.get("qcov", ""),
        protein_scov=h.get("scov", ""),
        protein_identity=h.get("identity", ""),
        aa_start=h.get("start", ""),
        aa_end=h.get("end", ""),
        aa_target_len=h.get("slen", ""),
        chrom=p.get("chrom", ""),
        gstart=p.get("start", ""),
        gend=p.get("end", ""),
        strand=p.get("strand", ""),
        mapq=p.get("mapq", ""),
        coding_query_coverage=p.get("qcov", ""),
        coding_identity=p.get("identity", ""),
        same_gene_cds_overlap=round(overlap, 4),
        genomic_genes=",".join(supported),
        introns=len(p.get("introns", [])),
        matching_introns=jct,
        reference_cds_exons=len(ex),
        overlapping_cds_exons=sum(x > 0 for x in covered),
        reference_exception=int(prot in exceptions),
        # Full-transcript evidence can corroborate a coding placement or expose a conflict.
        transcript_genes=",".join(
            sorted(
                {
                    gene_id
                    for m in full.get(q, [])
                    if m["type"] == "P"
                    and 20 <= m["mapq"] < 255
                    and m["qcov"] >= 0.75
                    and m["identity"] >= 0.80
                    for gene_id, n in m["overlap"].items()
                    if n >= 0.65 * m["aligned"]
                }
            )
        ),
        split_flag=";".join(",".join(x) for x in split),
    )
