"""Opt-in fixed-core alignment of confidently assigned copies and screened additions."""

from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from loguru import logger

from twig.locus.annotation import _translate
from twig.seqlab.adaptive_enrichment import _extend
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.core_frames import _enrich_frames, _review_frame
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, record_event, record_stage
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.legacy import upgrade_receipt


def _options(args):
    """Capture the complete policy in the frozen inputs for retries and array tasks."""
    hold = sorted(set(getattr(args, "add_after_core", None) or []))
    overlap = getattr(args, "core_min_overlap", None)
    identity = getattr(args, "core_min_identity", None)
    if not getattr(args, "core_first", False):
        if hold or overlap is not None or identity is not None:
            raise TwigError("Core addition options require --core-first")
        return None
    if not getattr(args, "split_copies", False):
        raise TwigError("--core-first requires --split-copies")
    if any(x is not None and not 0 < x <= 1 for x in (overlap, identity)):
        raise TwigError("Core overlap and identity must be fractions in (0, 1]")
    return dict(
        method="core-first", hold=hold, overlap=overlap or 0.5, identity=identity or 0.4
    )


def _validate(options, settings, prepared):
    import json

    profile = settings["align-cds"]
    if (
        profile.get("engine") != "hybrid"
        or profile.get("backbone-strategy", "auto") != "auto"
        or profile.get("enrichment-method", "macse") != "macse"
        or profile.get("audit-frames")
        or profile.get("fallback-on-enrichment-error")
        or profile.get("enrichment-heap-gb")
    ):
        raise TwigError(
            "--core-first needs the hybrid backbone without alternate enrichment, frame audits or joint fallback overrides"
        )
    samples = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))[
        "assemblies"
    ]
    unknown = set(options["hold"]) - samples.keys()
    if unknown:
        raise TwigError(f"Unknown --add-after-core sample IDs: {sorted(unknown)}")


def _guide(options, members, policy):
    """Identify reliable loci before pretrim and restrict to surviving representatives later."""
    core = []
    for pid, row in members.items():
        if row["assembly"] in options["hold"] or row["support"] == "review":
            continue
        if row.get("native_group") or row["rank"] >= 2:
            core.append(pid)
    return dict(options, core=sorted(core), assembly_map=policy.get("assembly_map", {}))


def _profile(msa, samples, minimum):
    """Build a consensus with at most one observation per sample per column."""
    names = list(msa)
    quorum = max(minimum, (len({samples[n] for n in names}) + 1) // 2)
    profile = []
    for col in zip(*msa.values(), strict=True):
        residues = defaultdict(set)
        for name, aa in zip(names, col):
            if aa != "-":
                residues[samples[name]].add(aa)
        # Different copies of one assembly can disagree. In that case that
        # assembly abstains instead of choosing the most frequent isoform.
        counts = Counter(next(iter(r)) for r in residues.values() if len(r) == 1)
        total = sum(counts.values())
        winner = None
        if total >= quorum:
            aa, n = counts.most_common(1)[0]
            if 2 * n > total:
                winner = aa
        profile.append(winner)
    return profile


def _assess(sequence, profile, minimum, options, method="addfragments"):
    """Require enough of the core and enough of the query to overlap."""
    shared = sum(
        aa not in "-X" and ref is not None
        for aa, ref in zip(sequence, profile, strict=True)
    )
    agree = sum(aa not in "-X" and aa == ref for aa, ref in zip(sequence, profile))
    sites = sum(x is not None for x in profile)
    query = len(sequence.replace("-", ""))
    overlap = shared / max(1, sites, query)
    identity = agree / max(1, shared)
    reason = None
    if shared < minimum:
        reason = "too_few_shared_sites"
    elif overlap < options["overlap"]:
        reason = "low_overlap"
    elif identity < options["identity"]:
        reason = "low_identity"
    return dict(
        shared=shared,
        query_sites=query,
        core_sites=sites,
        matches=agree,
        overlap=overlap,
        identity=identity,
        reason=reason,
        placed_by="excluded" if reason else method,
    )


def _scoring_protein(row):
    """Translate aligned codons without closing any gaps or frame markers."""
    residues = []
    for pos in range(0, len(row), 3):
        codon = row[pos : pos + 3]
        residues.append("-" if codon == "---" else _translate(codon))
    # As for MAFFT, omit a terminal stop from query length. Other stops
    # and partial codons count against coverage but cannot contribute support.
    end = len(residues)
    while end and residues[end - 1] == "-":
        end -= 1
    if end and residues[end - 1] == "*":
        residues[end - 1] = "-"
    return "".join(residues).replace("*", "X")


def _screen_additions(expanded, samples, guide, settings, method, decisions):
    """Score each backend on the core alone, without votes from the query assembly."""
    profiles = {}
    keep = set(samples)
    biological = set(samples.values())
    for name in expanded:
        if name in samples:
            continue
        own = _sample_assembly(name, guide)
        key = own if own in biological else None
        if key not in profiles:
            peers = {n: expanded[n] for n in samples if samples[n] != key}
            profiles[key] = _profile(peers, samples, settings["backbone-min-samples"])
        decision = _assess(
            expanded[name], profiles[key], settings["backbone-min-sites"], guide, method
        )
        decisions[name] = decision
        if not decision["reason"]:
            keep.add(name)
    return keep


def _column_map(core, panel, side):
    """Index shared codons and give each independent insertion its own column."""
    width = len(next(iter(core.values())))
    sizes = {len(s) for s in panel.values()}
    if len(sizes) != 1 or next(iter(sizes)) % 3 or not core.keys() <= panel.keys():
        raise TwigError("Invalid fixed-core alignment dimensions or identifiers")
    cursor = 0
    columns = {}
    # Sort both sets of inserts (sides 0 and 1) before the next shared
    # column (side 2). Each backend retains its original insertion order.
    for pos in range(0, next(iter(sizes)), 3):
        if any(panel[n][pos : pos + 3] != "---" for n in core):
            if any(
                panel[n][pos : pos + 3] != row[cursor : cursor + 3]
                for n, row in core.items()
            ):
                raise TwigError("Placement changed a fixed core codon")
            columns[cursor, 2, 0] = pos
            cursor += 3
        elif any(row[pos : pos + 3] != "---" for row in panel.values()):
            # The two backends never compared these inserts to one another.
            # Keep within-backend homology and skip rejected-only columns.
            columns[cursor, side, pos] = pos
    if cursor != width:
        raise TwigError("Placement lost a fixed core codon")
    return columns


def _merge_placements(core, ordinary, enriched):
    """Combine two independently verified profiles on the original codon axis."""
    if ordinary.keys() & enriched.keys() != core.keys():
        raise TwigError("Placement groups disagree on core membership")
    left = _column_map(core, ordinary, 0)
    right = _column_map(core, enriched, 1)
    axis = sorted(left.keys() | right.keys())
    output = {}
    for panel, index in ((ordinary, left), (enriched, right)):
        positions = [index.get(key) for key in axis]
        for name, row in panel.items():
            if name not in output:
                output[name] = "".join(
                    "---" if p is None else row[p : p + 3] for p in positions
                )
    return output


def _extend_core(
    msa, additions, guide, settings, work, decisions, *, args, records, reviews
):
    """Place both sets against the same core and preserve their raw codons."""
    from twig.seqlab.protein_alignment import _project

    samples = {n: _sample_assembly(n, guide) for n in msa}
    profile = _profile(msa, samples, settings["backbone-min-samples"])
    if sum(x is not None for x in profile) < settings["backbone-min-sites"]:
        return {}, "insufficient_informative_core"

    core = _project({n: records[n] for n in msa}, msa)
    if not additions:
        return core, None
    pending = {n: records[n] for n, r in reviews.items() if r["route"] == "macse"}
    ordinary = {n: s for n, s in additions.items() if n not in pending}
    mafft = macse = core
    if ordinary:
        expanded = _extend(msa, ordinary, "addfragments", work)
        keep = _screen_additions(
            expanded, samples, guide, settings, "addfragments", decisions
        )
        mafft = _project({n: records[n] for n in expanded if n in keep}, expanded)
    if pending:
        placed, excluded = _enrich_frames(args, core, pending, work, reviews)
        for name, reason in excluded.items():
            decisions[name] = dict(placed_by="excluded", reason=reason)
        translated = {n: _scoring_protein(row) for n, row in placed.items()}
        keep = _screen_additions(
            translated, samples, guide, settings, "macse", decisions
        )
        macse = {n: row for n, row in placed.items() if n in keep}

    combined = _merge_placements(core, mafft, macse)
    for name, row in combined.items():
        if row.replace("-", "").replace("!", "") != records[name]:
            raise TwigError(f"Core placement changed submitted bases for {name}")
        if name in pending:
            # Preserve the raw marker ledger for review and downstream masking.
            reviews[name]["partial_codons_1based"] = [
                pos // 3 + 1
                for pos in range(0, len(row), 3)
                if "!" in row[pos : pos + 3]
            ]
    # Keep downstream ordering independent of which backend placed each row.
    return {n: combined[n] for n in sorted(combined)}, None


def _align_core(args, records, flags, guide, settings, source_sha, evidence_sha, rows):
    """Keep the core fixed and record exclusions before the ordinary post-filter."""
    from twig.seqlab.align_cds import _write_fasta_records
    from twig.seqlab.protein_alignment import _protein_msa, _shared_backbone

    start = perf_counter()
    min_samples, min_sites = (
        settings["backbone-min-samples"],
        settings["backbone-min-sites"],
    )
    core, additions, decisions = {}, {}, {}
    nominated = set(guide["core"])
    selected = {
        n.split()[0]: rows.get(n, {}).get("retained_intervals", []) for n in records
    }
    reviews = {}
    for name in sorted(records):
        pid = name.split()[0]
        if set(flags[name]) & {
            "ambiguous_partial_or_internal_stop",
            "user_designated_uncertain",
            "internal_stop",
            "partial_terminal_codon",
        }:
            decisions[name] = dict(
                placed_by="excluded", reason="uncertain_coding_frame"
            )
            continue
        remaining = set(flags[name])
        if "alternative_frame_hit" in remaining:
            review = _review_frame(name, rows[name], selected, guide, min_samples)
            reviews[name] = review
            if review["route"] == "original_frame":
                remaining.remove("alternative_frame_hit")
        protein = _translate(records[name]).removesuffix("*")
        if pid in nominated and not remaining:
            core[name] = protein
            decisions[name] = dict(placed_by="backbone", reason=None)
        else:
            additions[name] = protein

    samples = {n: _sample_assembly(n, guide) for n in core}
    with TemporaryDirectory(dir=args.outpath.parent, prefix=".twig-core-") as temp:
        work = Path(temp)
        reason = None
        if len(set(samples.values()) - {""}) < min_samples:
            reason = "too_few_independent_core_samples"
        else:
            msa = _protein_msa(core, work)
            if not _shared_backbone(msa, samples, min_samples, min_sites):
                reason = "insufficient_shared_core"
            else:
                projected, reason = _extend_core(
                    msa,
                    additions,
                    guide,
                    settings,
                    work,
                    decisions,
                    args=args,
                    records=records,
                    reviews=reviews,
                )
        if digest_file(args.input) != source_sha or (
            evidence_sha and digest_file(args.pre_evidence) != evidence_sha
        ):
            raise TwigError("Core alignment inputs changed during placement")
        if reason:
            for name in records:
                if not decisions.get(name, {}).get("reason"):
                    decisions[name] = dict(placed_by="excluded", reason=reason)
        else:
            aligned = _write_fasta_records(list(projected.items()), work / "result.fa")
        for name, review in reviews.items():
            decisions[name]["frame_review"] = review
        if reviews:
            logger.info(
                "Reviewed {} alternative-frame flags. Cleared {} before alignment, checked {} with MACSE, retained {} MACSE placements.",
                len(reviews),
                sum(r["route"] == "original_frame" for r in reviews.values()),
                sum("macse" in r for r in reviews.values()),
                sum(d["placed_by"] == "macse" for d in decisions.values()),
            )
        excluded = [n for n, p in decisions.items() if p["placed_by"] == "excluded"]
        for n in excluded:
            record_event(
                "core_first", "exclude", sequence_id=n.split()[0], **decisions[n]
            )
        receipt = dict(
            used="core-first",
            requested=args.engine,
            fallback=None,
            hybrid_settings=settings,
            core_first={
                k: v for k, v in guide.items() if k not in {"core", "assembly_map"}
            },
            core_samples=len(set(samples.values())),
            core_rows=len(core),
            rejection=reason,
            input_sha256=source_sha,
            pre_evidence_sha256=evidence_sha,
            output_sha256=None if reason else digest_file(aligned),
            placements=decisions,
            flags=flags,
            seconds={"total": perf_counter() - start},
        )
        path = Path(str(args.outpath) + ".engine.json")
        _atomic_json(path, receipt)
        capture_artifact(path, "alignment_engine_decisions")
        if reason:
            record_event("core_first", "reject_locus", reason=reason)
            logger.info("Rejected copy alignment: {}", reason)
            return
        aligned.replace(args.outpath)
        record_stage(args.outpath, "alignment")
        logger.info(
            "Fixed core of {} rows. Added {}. Excluded {}.",
            len(core),
            len(projected) - len(core),
            len(excluded),
        )
