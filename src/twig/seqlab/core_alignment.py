"""Opt-in fixed-core alignment of confidently assigned copies and screened additions."""

from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from loguru import logger

from twig.locus.annotation import _translate
from twig.seqlab.adaptive_enrichment import _extend
from twig.seqlab.alignment_identity import _sample_taxon
from twig.seqlab.core_frames import _check_frames, _review_frame
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, record_event, record_stage
from twig.utils.provenance_schema import _atomic_json, digest_file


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
    samples = json.loads((prepared / "prepare.json").read_text())["samples"]
    unknown = set(options["hold"]) - samples.keys()
    if unknown:
        raise TwigError(f"Unknown --add-after-core sample IDs: {sorted(unknown)}")


def _guide(options, members, policy):
    """Identify reliable loci before pretrim and restrict to surviving representatives later."""
    core = []
    for pid, row in members.items():
        if row["taxon"] in options["hold"] or row["support"] == "review":
            continue
        if row.get("native_group") or row["rank"] >= 2:
            core.append(pid)
    return dict(options, core=sorted(core), taxon_map=policy.get("taxon_map", {}))


def _profile(msa, taxa, minimum):
    """Build a consensus with at most one observation per biological taxon per column."""
    names = list(msa)
    quorum = max(minimum, (len(set(taxa.values())) + 1) // 2)
    profile = []
    for col in zip(*msa.values(), strict=True):
        residues = defaultdict(set)
        for name, aa in zip(names, col):
            if aa != "-":
                residues[taxa[name]].add(aa)
        # Different copies of one taxon can disagree. In that case that
        # taxon abstains instead of choosing the most frequent isoform.
        counts = Counter(next(iter(r)) for r in residues.values() if len(r) == 1)
        total = sum(counts.values())
        winner = None
        if total >= quorum:
            aa, n = counts.most_common(1)[0]
            if 2 * n > total:
                winner = aa
        profile.append(winner)
    return profile


def _assess(sequence, profile, minimum, options):
    """Require enough of the core and enough of the query to overlap."""
    shared = sum(
        aa != "-" and ref is not None for aa, ref in zip(sequence, profile, strict=True)
    )
    agree = sum(aa == ref for aa, ref in zip(sequence, profile))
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
        placed_by="excluded" if reason else "addfragments",
    )


def _extend_core(
    msa,
    additions,
    guide,
    min_taxa,
    min_sites,
    work,
    decisions,
    *,
    args,
    records,
    reviews,
):
    """Fit query fragments to a fixed alignment and remove rejected-only columns."""
    taxa = {n: _sample_taxon(n, guide) for n in msa}
    profile = _profile(msa, taxa, min_taxa)
    if sum(x is not None for x in profile) < min_sites:
        return {}, "insufficient_informative_core"
    if not additions:
        return msa, None
    pending = {n: records[n] for n, r in reviews.items() if r["route"] == "macse"}
    if pending:
        from twig.seqlab.protein_alignment import _project

        projected = _project({n: records[n] for n in msa}, msa)
        excluded = _check_frames(args, projected, pending, work, reviews)
        for name, reason in excluded.items():
            decisions[name] = dict(placed_by="excluded", reason=reason)
            del additions[name]
        if not additions:
            return msa, None
    expanded = _extend(msa, additions, "addfragments", work)
    # MAFFT may insert all-gap columns in the original rows. Such columns
    # carry no evidence for or against identity to an ancestral core residue.
    profiles = {}
    keep = set(msa)
    for name in additions:
        own = _sample_taxon(name, guide)
        key = own if own in taxa.values() else None
        if key not in profiles:
            # A second allele or paralog must not be able to support itself.
            peers = {n: expanded[n] for n in msa if taxa[n] != key}
            profiles[key] = _profile(peers, {n: taxa[n] for n in peers}, min_taxa)
        decision = _assess(expanded[name], profiles[key], min_sites, guide)
        decisions[name] = decision
        if not decision["reason"]:
            keep.add(name)
    retained = [expanded[n] for n in sorted(keep)]
    columns = [
        i
        for i, col in enumerate(zip(*retained, strict=True))
        if any(c != "-" for c in col)
    ]
    return {n: "".join(expanded[n][i] for i in columns) for n in sorted(keep)}, None


def _align_core(args, records, flags, guide, settings, source_sha, evidence_sha, rows):
    """Keep the core fixed and record exclusions before the ordinary post-filter."""
    from twig.seqlab.align_cds import _write_fasta_records
    from twig.seqlab.protein_alignment import _project, _protein_msa, _shared_backbone

    start = perf_counter()
    min_taxa, min_sites = settings["backbone-min-taxa"], settings["backbone-min-sites"]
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
            review = _review_frame(name, rows[name], selected, guide, min_taxa)
            reviews[name] = review
            if review["route"] == "original_frame":
                remaining.remove("alternative_frame_hit")
        protein = _translate(records[name]).removesuffix("*")
        if pid in nominated and not remaining:
            core[name] = protein
            decisions[name] = dict(placed_by="backbone", reason=None)
        else:
            additions[name] = protein

    taxa = {n: _sample_taxon(n, guide) for n in core}
    with TemporaryDirectory(dir=args.outpath.parent, prefix=".twig-core-") as temp:
        work = Path(temp)
        reason = None
        if len(set(taxa.values()) - {""}) < min_taxa:
            reason = "too_few_independent_core_taxa"
        else:
            msa = _protein_msa(core, work)
            if not _shared_backbone(msa, taxa, min_taxa, min_sites):
                reason = "insufficient_shared_core"
            else:
                msa, reason = _extend_core(
                    msa,
                    additions,
                    guide,
                    min_taxa,
                    min_sites,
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
            projected = _project({n: records[n] for n in msa}, msa)
            aligned = _write_fasta_records(list(projected.items()), work / "result.fa")
        for name, review in reviews.items():
            decisions[name]["frame_review"] = review
        if reviews:
            logger.info(
                "Reviewed {} alternative-frame flags. Cleared {} before alignment, checked {} with MACSE, excluded {} after MACSE.",
                len(reviews),
                sum(r["route"] == "original_frame" for r in reviews.values()),
                sum("macse" in r for r in reviews.values()),
                sum(
                    r.get("macse") in {"internal_partial_codon", "not_placed"}
                    for r in reviews.values()
                ),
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
                k: v for k, v in guide.items() if k not in {"core", "taxon_map"}
            },
            core_taxa=len(set(taxa.values())),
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
            len(msa) - len(core),
            len(excluded),
        )
