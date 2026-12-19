"""Read-only inventory and sequence inspection for a frozen review session."""

import json
import re
from collections import defaultdict
from pathlib import Path

from twig.locus.annotation import _unique_fasta
from twig.review.evidence import _json
from twig.review.pins import _stage_product
from twig.seqlab.align_review import _checked
from twig.seqlab.protein_identity import _source_id
from twig.utils import TwigError


def _reference_locus_screen(family):
    """Compare retained copies using independent sample support per reference locus."""
    vouchers = defaultdict(set)
    placed = {}
    for pid in family.get("seqs", {}):
        row = family.get("placements", {}).get(pid, {})
        if row.get("disposition") != "concordant_unique" or row.get("split_flag"):
            continue
        # The projection already tested protein uniqueness and genomic CDS overlap.
        # The roster's assembly field is the sample key, including its voucher if supplied.
        locus = (row.get("chrom"), row.get("gene"))
        sample = family["copies"][pid]["assembly"]
        if not all(locus) or not sample:
            continue
        placed[pid] = (locus, sample)
        vouchers[locus].add(sample)
    n = len({sample for _, sample in placed.values()})
    recurrent = sorted(
        (
            locus
            for locus, samples in vouchers.items()
            if len(samples) >= 4 and 3 * len(samples) >= 2 * n
        ),
        key=lambda locus: (-len(vouchers[locus]), locus),
    )
    flags = {}
    if recurrent:
        for pid, (locus, sample) in placed.items():
            if len(vouchers[locus]) == 1:
                flags[pid] = dict(
                    chrom=locus[0],
                    gene=locus[1],
                    vouchers=1,
                    sample_at=[
                        dict(chrom=c, gene=g)
                        for c, g in recurrent
                        if sample in vouchers[c, g]
                    ],
                )
    return dict(
        placed_copies=len(placed),
        placed_vouchers=n,
        recurrent=[
            dict(chrom=c, gene=g, vouchers=len(vouchers[c, g])) for c, g in recurrent
        ],
        flags=flags,
    )


def _corset_placements(family):
    """Compare placements only between retained alternatives named by the Corset screen."""
    groups = defaultdict(list)
    support = defaultdict(set)
    places = family.get("placements", {})
    nominated = {
        row["protein_id"]
        for row in family["exceptions"]
        if "trinity_corset_disagreement" in row["trigger"].split(";")
    }
    if not nominated or not places:
        return {}
    comparisons = defaultdict(list)
    for pid in family.get("seqs", {}):
        row = places.get(pid, {})
        assembly = family["copies"][pid]["assembly"]
        locus = (row.get("chrom"), row.get("gene"))
        confident = (
            row.get("disposition") == "concordant_unique"
            and not row.get("split_flag")
            and all(locus)
        )
        if confident:
            support[locus].add(assembly)
        if pid not in nominated:
            continue
        match = re.fullmatch(
            r"(TRINITY_DN\d+_c\d+_g\d+)_(i\d+)(?:\.p\d+)?", _source_id(assembly, pid)
        )
        if match:
            groups[assembly, match[1]].append(
                (pid, match[2], row.get("parent"), locus if confident else None)
            )
    for (assembly, _), members in groups.items():
        for pid, iso, parent, locus in members:
            for other, other_iso, other_parent, second in members:
                if (
                    iso == other_iso
                    or not parent
                    or not other_parent
                    or parent == other_parent
                ):
                    continue
                status = "unresolved"
                if locus and second:
                    status = "shared" if locus == second else "distinct"
                comparisons[pid].append(
                    dict(
                        peer=other,
                        status=status,
                        gene=locus[1] if locus else None,
                        peer_gene=second[1] if second else None,
                        other_samples=len(support[locus] - {assembly}) if locus else 0,
                        peer_other_samples=len(support[second] - {assembly})
                        if second
                        else 0,
                    )
                )
    return comparisons


def _overview(family, species_available):
    tree = family["tree"]
    screen = (tree or {}).get("screen", {})
    flags = screen.get("flags", [])
    worksheet = family["exceptions"]
    issues = sorted(
        {reason for row in worksheet for reason in row["trigger"].split(";") if reason}
    )
    flagged = sorted(
        {row["protein_id"] for row in worksheet if row["protein_id"]} | set(flags)
    )
    rescue_flags = [
        r
        for r in family.get("rescue_screen", ())
        if r["warning"] in {"priority_review", "isolated_copy"}
    ]
    flagged = sorted(set(flagged) | {r["protein_id"] for r in rescue_flags})
    if family.get("locus_flags"):
        flagged = sorted(set(flagged) | set(family["locus_flags"]))
        issues = sorted(set(issues) | {"locus_conflict"})
    if ends := family.get("terminal_intervals"):
        flagged = sorted(set(flagged) | ends.keys())
        issues = sorted(set(issues) | {"disputed_terminal_interval"})
    issues = sorted(set(issues) | {"rescue_" + r["warning"] for r in rescue_flags})
    reference = _reference_locus_screen(family)
    if pairs := _corset_placements(family):
        reference["corset_pairs"] = pairs
    if reference["flags"]:
        issues = sorted(set(issues) | {"rare_reference_locus"})
        flagged = sorted(set(flagged) | reference["flags"].keys())
    if not tree:
        status = (
            "No gene tree supplied"
            if family["family"]["selected_source"]
            else "No reviewed alignment selected"
        )
    elif screen.get("status") != "assessed":
        missing = screen.get("missing") or (
            ["species tree"]
            if not species_available
            else ["usable bootstrap replicates and tip map"]
        )
        status = "Gene tree supplied · screen needs " + ", ".join(missing)
    elif any(lineage["incomplete"] for lineage in screen["lineages"]):
        status = "Gene tree screened · representative comparisons incomplete"
    elif not any(lineage["trials"] for lineage in screen["lineages"]):
        status = "Gene tree screened · no comparable alternative representatives"
    else:
        status = "Gene tree screened"
    return dict(
        issues=issues, flagged_ids=flagged, tree_status=status, reference_loci=reference
    )


def _exclusion_events(receipt, pins):
    """Read the successful attempt's checksum-bound reasons, including on old sessions."""
    if receipt is None:
        return {}
    root = receipt.parents[2]
    files = _json(_checked(receipt, pins[str(receipt)]))["files"]
    events = defaultdict(list)
    for rel, checksum in files.items():
        path = root / rel
        if path.name != "events.jsonl":
            continue
        # The receipt may select a retried attempt below attempts/<id>. Never
        # search sibling runs: only the files named in this receipt are evidence.
        if not path.resolve().is_relative_to(root):
            raise TwigError(f"Event log outside the alignment project: {path}")
        with _checked(path, checksum).open() as stream:
            for number, line in enumerate(stream, 1):
                event = json.loads(line)
                if event.get("action") == "exclude" and event.get("sequence_id"):
                    events[event["sequence_id"]].append(
                        dict(event, source=rel, line=number)
                    )
    return events


def _archived_record(data, group, pid, receipts):
    """Look up one copy only in artifacts bound to this session's evidence digest."""
    family = data["families"][group]
    if pid not in family["copies"]:
        raise KeyError("Unknown transcript in this family")
    sources = []
    if pid in family["seqs"]:
        baseline = family["family"]
        sources.append(
            (
                "Reviewed alignment",
                Path(baseline["selected_source"]),
                baseline["sha256"],
            )
        )
    for screen in family.get("rescue_screen", ()):
        if screen["protein_id"] == pid and screen["alignment_role"] == "candidate only":
            sources.append(
                (
                    "Nominated rescue alignment",
                    Path(screen["fit"]).with_name("reviewed.nt.fa"),
                    screen["alignment_sha256"],
                )
            )
    if group in receipts:
        receipt = receipts[group]
        files = _json(_checked(receipt, data["pins"][str(receipt)]))["files"]
        root = receipt.parents[2]
        # The receipt binds each stage's output, including outputs for held families.
        for stage, name, label in (
            ("twig-post", "filtered.nt.fa", "Post-filter alignment"),
            ("twig-align", "aligned.nt.fa", "CDS alignment"),
            ("twig-pre", "pre.nt.fa", "Pre-alignment CDS"),
        ):
            if product := _stage_product(root, files, group, stage, name):
                sources.append((label, *product))
    raw = family["markers"].get(pid, {}).get("Original CDS", {}).get("path")
    if raw and raw in data["pins"]:
        sources.append(("Original CDS", Path(raw), data["pins"][raw]))
    for stage, path, sha in sources:
        for header, sequence in _unique_fasta(_checked(path, sha)):
            if header.split()[0] == pid:
                return dict(
                    stage=stage,
                    path=str(path),
                    sha256=sha,
                    header=header,
                    sequence=sequence,
                )
    return dict(stage="No archived sequence available")
