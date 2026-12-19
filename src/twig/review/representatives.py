"""Evidence-bound representative proposals for the full-family tree input."""

import re
from collections import defaultdict
from itertools import combinations

from twig.review.pins import _digest, _json, _pin
from twig.seqlab.protein_identity import _source_id
from twig.utils import TwigError


def _transcript_spans(report):
    """Index primary transcript alignments attested by the placement receipt."""
    if not report:
        return {}
    root = report if report.is_dir() else report.parent
    receipt = root / "review.json"
    paf = root / "transcripts.paf"
    if not receipt.is_file() or not paf.is_file():
        return {}
    checksum = _json(receipt).get("files", {}).get(paf.name)
    if not checksum:
        return {}
    spans = {}
    with _pin(paf, {}, checksum).open() as stream:
        for line in stream:
            cols = line.rstrip().split("\t")
            if (
                len(cols) < 12
                or "tp:A:P" not in cols[12:]
                or not 20 <= int(cols[11]) < 255
            ):
                continue
            key = (cols[0], cols[5], cols[4])
            spans[key] = max(spans.get(key, 0), int(cols[3]) - int(cols[2]))
    return spans


def _other_warning(family, ids):
    """Keep independent copy warnings available for individual review."""
    return (
        any(
            family["overview"]["reference_loci"].get("flags", {}).get(p)
            or p in ((family.get("tree") or {}).get("screen") or {}).get("flags", [])
            or any(
                t["decision"] != "keep"
                for t in (family.get("terminal_intervals") or {}).get(p, [])
            )
            for p in ids
        )
        or any(
            r["protein_id"] in ids and r["trigger"] != "trinity_corset_disagreement"
            for r in family["exceptions"]
        )
        or any(
            r["protein_id"] in ids
            and r["warning"] in {"priority_review", "isolated_copy"}
            for r in family.get("rescue_screen", [])
        )
    )


def _reference_choice(a, b):
    """Prefer a nested, substantially more complete hit corroborated by the genome."""
    for r in (a, b):
        if (
            r.get("source_pair") not in {"consistent", "consistent_under_convention"}
            or r.get("source_extraction")
            not in {"consistent", "consistent_under_convention", "unassessed"}
            or r.get("disposition")
            not in {"concordant_unique", "protein_only_or_ambiguous_genome"}
            or str(r.get("reference_exception")) != "0"
            or r.get("split_flag") != ""
            or not r.get("gene")
            or r.get("near_loci") != r["gene"]
            or r.get("transcript_genes") not in {"", r["gene"]}
        ):
            return None
    if (
        a["gene"] != b["gene"]
        or not a.get("protein")
        or a["protein"] != b.get("protein")
    ):
        return None
    try:
        intervals = [
            (int(r["aa_start"]), int(r["aa_end"]), int(r["aa_target_len"]))
            for r in (a, b)
        ]
    except (KeyError, TypeError, ValueError):
        return None
    if (
        any(not 0 <= start < end <= size for start, end, size in intervals)
        or intervals[0][2] != intervals[1][2]
    ):
        return None
    # Use integer span lengths on the same reference isoform, including at threshold boundaries.
    (s, t, size), (x, y, _) = intervals
    if t - s < y - x:
        a, b = b, a
        s, t, x, y = x, y, s, t
    if (
        a["disposition"] != "concordant_unique"
        or (
            b["disposition"] != "concordant_unique"
            and b["transcript_genes"] != b["gene"]
        )
        or 100 * (t - s) < 70 * size
        or 100 * ((t - s) - (y - x)) < 10 * size
        or 100 * (min(t, y) - max(s, x)) < 95 * (y - x)
    ):
        return None
    return (
        a,
        b,
        f"Coverage of {a['protein']}: {(t-s)/size:.1%} versus {(y-x)/size:.1%}. Both copies have genomic support at {a['gene']}.",
    )


def _representatives(family, state, spans):
    """Identify tree-input representatives among identical voucher–gene alignment rows."""
    bins = defaultdict(list)
    row_bins = defaultdict(list)
    places = family["placements"]
    for pid in family["overview"]["flagged_ids"]:
        assembly = family["copies"][pid]["assembly"]
        raw = family["markers"].get(pid, {}).get("Original CDS", {})
        parent = family.get("source_parents", {}).get(pid, {})
        if (
            pid not in family["seqs"]
            or not raw.get("unambiguous_sha256")
            or not parent.get("gene")
        ):
            continue
        nt = family["seqs"][pid]
        cds = raw["unambiguous_sha256"]
        if parent["kind"] == "gff":
            # A genomic model can have a Trinity-like name or hit the same foreign
            # gene as a paralog. Only its own resolved contig and parent group it.
            identity = ("gff", parent["contig"], parent["gene"])
        else:
            name = places.get(pid, {}).get("source_protein") or _source_id(
                assembly, pid
            )
            gene = re.fullmatch(
                r"(?:TRINITY_)?(DN\d+_c\d+_g\d+)_(i\d+)(?:\.p\d+)?", name
            )
            if not gene:
                continue
            identity = (parent["kind"], gene[1])
            if parent["kind"] == "assembler":
                row_bins[assembly, gene[1], nt].append((pid, cds, gene[2]))
        bins[assembly, identity, cds, nt].append(pid)
    proposals = []
    for (assembly, gene, cds_sha, nt), ids in bins.items():
        if (
            len(ids) < 2
            or state.get("sample", {}).get(assembly, {}).get("value") == "exclude"
        ):
            continue
        if any(p in state.get("full", {}) for p in ids):
            continue
        # A sequence tie can coexist with paralogy. Block conflicting annotated
        # genes, disjoint genomic intervals, opposite strands and split mappings.
        mappings = [places.get(p, {}) for p in ids]
        genes = {
            r["gene"]
            for r in mappings
            if r.get("disposition") == "concordant_unique" and r.get("gene")
        }
        intervals = [
            r
            for r in mappings
            if all(r.get(k) for k in ("chrom", "strand", "gstart", "gend"))
        ]
        if len(genes) > 1 or any(r.get("split_flag") for r in mappings):
            continue
        if intervals and (
            len({(r["chrom"], r["strand"]) for r in intervals}) > 1
            or max(int(r["gstart"]) for r in intervals)
            > min(int(r["gend"]) for r in intervals)
        ):
            continue
        if _other_warning(family, ids):
            continue
        support = {
            p: spans.get(
                (p, places.get(p, {}).get("chrom"), places.get(p, {}).get("strand")), 0
            )
            for p in ids
        }
        members = sorted(ids, key=lambda p: (-support[p], p))
        reason = (
            "Longest reference-aligned transcript span"
            if support[members[0]] > support[members[1]]
            else "Stable ID order among tied representatives"
        )
        proposals.append(
            dict(
                key=_digest([assembly, gene, cds_sha, nt, members, support]),
                members=members,
                reason=reason,
                spans=support,
            )
        )
    for (assembly, gene, nt), copies in row_bins.items():
        if (
            len(copies) < 2
            or state.get("sample", {}).get(assembly, {}).get("value") == "exclude"
        ):
            continue
        for (a, a_cds, iso_a), (b, b_cds, iso_b) in combinations(copies, 2):
            if (
                iso_a == iso_b
                or a_cds == b_cds
                or any(p in state.get("full", {}) for p in (a, b))
            ):
                continue
            x, y = places.get(a, {}), places.get(b, {})
            if (
                not x.get("parent")
                or not y.get("parent")
                or x["parent"] == y["parent"]
                or any(r.get("parent_type") != "assembler" for r in (x, y))
            ):
                continue
            choice = _reference_choice(x, y)
            if not choice or _other_warning(family, (a, b)):
                continue
            winner, other, reason = choice
            members = [a, b] if winner is x else [b, a]
            proposals.append(
                dict(
                    key=_digest(
                        [
                            "reference_coverage",
                            assembly,
                            gene,
                            nt,
                            a_cds,
                            b_cds,
                            members,
                            winner,
                            other,
                        ]
                    ),
                    kind="reference_coverage",
                    members=members,
                    reason=reason,
                )
            )
    return proposals


def _representative_events(family, event, proposals):
    """Resolve a displayed proposal to individual, auditable membership decisions."""
    proposal = next(
        (row for row in proposals if row["key"] == event.get("proposal")), None
    )
    if not proposal or event.get("target") not in proposal["members"]:
        raise TwigError(
            "Representative proposal changed or is unavailable. Reload the family."
        )
    keep = event["target"]
    reference = proposal.get("kind") == "reference_coverage"
    if reference and keep != proposal["members"][0]:
        raise TwigError(
            "Choose the reference-supported representative to approve this proposal."
        )
    basis = (
        "Identical in this tree alignment. Full CDSs differ. " + proposal["reason"]
        if reference
        else "Identical full CDS and filtered NT rows."
    )
    return [
        dict(
            family=family,
            scope="full",
            target=p,
            value="include" if p == keep else "exclude",
            reason=f"Approved tree representative {keep}. {basis} Proposal {proposal['key']}.",
        )
        for p in proposal["members"]
    ]
