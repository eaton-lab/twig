"""Experimental alignment of intact nuclear CDS and MACSE placement of uncertain copies."""

import hashlib
import json
import shutil
from copy import copy
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from loguru import logger

from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab.adaptive_enrichment import _place, _plan
from twig.seqlab.alignment_identity import _assembly
from twig.seqlab.calibration_reuse import _cached_operation
from twig.seqlab.enrichment_options import _HYBRID_DEFAULTS, LOCAL_METHODS
from twig.seqlab.local_frame import _check_paths, _local_plan, _merge_paths
from twig.seqlab.private_insertions import _restore_private
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, record_stage, run_command
from twig.utils.provenance_schema import _atomic_json, digest_file


def _hybrid_settings(args):
    settings = {
        key: getattr(args, key.replace("-", "_"), default)
        for key, default in _HYBRID_DEFAULTS.items()
    }
    for key in (
        "fallback-on-enrichment-error",
        "enrichment-heap-gb",
        "enrichment-workers",
        "traceback-mb",
        "audit-frames",
    ):
        if value := getattr(args, key.replace("-", "_"), None):
            settings[key] = value
    if getattr(args, "backbone_strategy", "auto") != "auto":
        settings["backbone-strategy"] = args.backbone_strategy
    if getattr(args, "enrichment_method", "macse") != "macse":
        settings["enrichment-method"] = args.enrichment_method
    if getattr(args, "insertion_policy", "all") != "all":
        settings["insertion-policy"] = args.insertion_policy
    return settings


def _protein_msa(proteins, work, *, fast=False, merge=None):
    """Use opaque identifiers so MAFFT cannot truncate or reinterpret a source header."""
    from twig.seqlab.align_cds import _write_fasta_records

    binary = shutil.which("mafft")
    if not binary:
        raise TwigError("The experimental protein alignment needs mafft on PATH")
    names = list(proteins)
    source = _write_fasta_records(
        [(str(i), proteins[n]) for i, n in enumerate(names)], work / "input.aa.fa"
    )
    strategy = ["--amino", "--retree", "1", "--maxiterate", "0"] if fast else ["--auto"]
    if merge is not None:
        strategy = ["--amino", "--merge", str(merge)]
    proc = run_command(
        [binary, "--quiet", "--inputorder", "--thread", "1", *strategy, str(source)],
        text=True,
        capture_output=True,
    )
    if proc.returncode:
        raise TwigError(f"MAFFT failed: {proc.stderr}")
    out = work / "msa.aa.fa"
    out.write_text(proc.stdout)
    msa = dict(_unique_fasta(out))
    if (
        set(msa) != {str(i) for i in range(len(names))}
        or len({len(s) for s in msa.values()}) != 1
    ):
        raise TwigError("MAFFT changed IDs or emitted unequal row widths")
    result = {n: msa[str(i)].upper() for i, n in enumerate(names)}
    if any(
        result[n].replace("-", "")
        != (proteins[n].replace("-", "") if merge else proteins[n])
        for n in names
    ):
        raise TwigError("MAFFT changed submitted residues")
    return result


def _project(coding, msa):
    """Project residues through the original triplets, retaining a submitted terminal stop."""
    result = {}
    has_stop = any(_translate(s).endswith("*") for s in coding.values())
    for n, s in coding.items():
        protein = _translate(s)
        stop = protein.endswith("*")
        if msa[n].replace("-", "") != protein.removesuffix("*"):
            raise TwigError(f"Translation or projection changed for {n}")
        codons = iter(s[i : i + 3] for i in range(0, len(s) - 3 * stop, 3))
        projected = "".join("---" if aa == "-" else next(codons) for aa in msa[n])
        if has_stop:
            projected += s[-3:] if stop else "---"
        if projected.replace("-", "") != s:
            raise TwigError(f"Codon projection lost bases for {n}")
        result[n] = projected
    return result


def _evidence_rows(path):
    if not path:
        return {}
    data = json.loads(path.read_text())
    if data.get("method") != "homolog-blocks" or not isinstance(
        data.get("sequences"), dict
    ):
        raise TwigError("Expected homolog-blocks evidence with per-copy checksums")
    return data["sequences"]


def _screen(records, evidence, selectors, *, reports=None):
    from twig.seqlab.align_cds import _split_records_by_selectors

    if reports is None:
        reports = _evidence_rows(evidence)
    nominated = dict(_split_records_by_selectors(list(records.items()), selectors)[1])
    out = {}
    for name, seq in records.items():
        aa = _translate(seq)
        flags = []
        if (
            set(seq) - set("ACGT")
            or len(seq) % 3
            or not aa.rstrip("*")
            or "*" in aa[:-1]
        ):
            flags.append("ambiguous_partial_or_internal_stop")
        if name in nominated:
            flags.append("user_designated_uncertain")
        if evidence:
            row = reports.get(name)
            key = hashlib.sha256(seq.encode()).hexdigest()
            if not row or row.get("trimmed_cds_sha256") != key:
                raise TwigError(f"Unverified pretrim evidence for {name}")
            flags.extend(
                f
                for f in row["flags"]
                if f
                in {
                    "alternative_frame_hit",
                    "insufficient_peer_samples",
                    "low_independent_coverage",
                    "unassessed_terminal_extension",
                    "internal_below_peer_quorum",
                    "internal_stop",
                    "partial_terminal_codon",
                    "protected_disputed_fragment",
                }
            )
        out[name] = list(dict.fromkeys(flags))
    return out


def _shared_backbone(msa, samples, min_samples, min_sites):
    """Count occupied positions supported by enough distinct samples in every row."""
    occupancy = [
        len({samples[n] for n in msa if samples[n] and msa[n][i] != "-"})
        for i in range(len(next(iter(msa.values()))))
    ]
    return all(
        sum(aa != "-" and count >= min_samples for aa, count in zip(s, occupancy))
        >= min_sites
        for s in msa.values()
    )


def _align_experimental(args, *, multi_anchor=False, guide=None):
    from twig.seqlab.align_cds import (
        _align_to_backbone,
        _BackboneChanged,
        _EnrichmentFailed,
        _load_seq_lr_selectors,
        _write_fasta_records,
        call_macse_align,
    )

    started = perf_counter()
    timings = {}
    source_sha = digest_file(args.input)
    records = {n: s.upper() for n, s in _unique_fasta(args.input)}
    if not records or any(
        not s or set(s) - set("ACGTRYSWKMBDHVN") for s in records.values()
    ):
        raise TwigError("Expected nonempty unaligned DNA CDS")
    if args.max_refine_iter != -1:
        raise TwigError("--max-refine-iter applies only to the macse engine")
    evidence = getattr(args, "pre_evidence", None)
    evidence_sha = digest_file(evidence) if evidence else None
    selectors = _load_seq_lr_selectors(args.seq_lr or [])
    settings = _hybrid_settings(args)
    min_samples = settings["backbone-min-samples"]
    min_sites = settings["backbone-min-sites"]
    fallback_limit = settings["fallback-max-refine-iter"]
    if min_samples < 2 or min_sites < 1 or fallback_limit < -1:
        raise TwigError(
            "Hybrid requires at least two backbone samples, one shared position, and fallback refinement >= -1"
        )
    rows = _evidence_rows(evidence)
    flags = _screen(records, evidence, selectors, reports=rows)
    if guide and guide.get("method") == "core-first":
        from twig.seqlab.core_alignment import _align_core

        return _align_core(
            args, records, flags, guide, settings, source_sha, evidence_sha, rows
        )
    method = settings.get("enrichment-method", "macse")
    policy = settings.get("insertion-policy", "all")
    private = {}
    checked_paths = 0
    if multi_anchor and policy == "checked":
        raise TwigError("Checked placement requires single-anchor paths")
    if multi_anchor and method != "independent-local":
        raise TwigError("Anchor comparison requires independent-local")
    plan = _plan(records, flags, rows, method)
    timings["screen"] = perf_counter() - started
    clean = {n: s for n, s in records.items() if not flags[n]}
    unsure = {n: s for n, s in records.items() if flags[n]}
    if args.engine == "mafft-protein" and unsure:
        raise TwigError(
            f"{len(unsure)} uncertain CDSs require hybrid or macse: {next(iter(unsure))}"
        )
    if guide and not records.keys() <= guide["child"].keys():
        raise TwigError("Pretrim copies missing from the family calibration")
    guide_report = {"status": "no_backbone"}
    with TemporaryDirectory(dir=args.outpath.parent, prefix=".twig-engine-") as temp:
        work = Path(temp)
        aligned = work / "result.fa"
        # Tokens outside the prepared sample-scoped convention require a verified assembly map
        # before they can contribute an independent vote for a hybrid backbone.
        samples = {n: _assembly(n, rows) for n in clean}
        insertion_blocks = []
        fallback = None
        if len(clean) < 2 or (
            args.engine == "hybrid" and len(set(samples.values()) - {""}) < min_samples
        ):
            fallback = "too_few_independent_backbone_copies"
        else:
            step = perf_counter()
            proteins = {n: _translate(s).removesuffix("*") for n, s in clean.items()}
            if guide:
                from twig.seqlab.alignment_groups import _guided_msa

                msa = _guided_msa(proteins, work, guide, guide_report)
            else:
                # Each strategy has its own calibration cache entry, even
                # when the protein sequences and ordering are identical.
                fast = settings.get("backbone-strategy") == "fast"
                msa = _cached_operation(
                    "backbone",
                    (fast, proteins),
                    lambda: (
                        _protein_msa(proteins, work, fast=True)
                        if fast
                        else _protein_msa(proteins, work)
                    ),
                )
            timings["backbone"] = perf_counter() - step
            if args.engine == "hybrid":
                step = perf_counter()
                if not _shared_backbone(msa, samples, min_samples, min_sites):
                    fallback = "insufficient_shared_backbone"
                timings["backbone_check"] = perf_counter() - step
        if fallback and args.engine == "mafft-protein":
            raise TwigError("At least two intact coding sequences are required")
        if not fallback:
            paths = {}
            if method in LOCAL_METHODS and unsure:
                step = perf_counter()
                paths = _local_plan(
                    msa,
                    records,
                    plan,
                    method,
                    traceback_mb=settings.get("traceback-mb", 0),
                    **(
                        {"consensus_samples": {n: _assembly(n, rows) for n in records}}
                        if multi_anchor
                        else {}
                    ),
                )
                if policy == "checked":
                    checked_paths = len(paths)
                    _check_paths(paths, plan, flags)
                    logger.info(
                        "Checked {} independent paths. Sent {} to MACSE.",
                        checked_paths,
                        checked_paths - len(paths),
                    )
                timings["local_frame"] = perf_counter() - step
            if method != "macse" and unsure:
                msa = _place(msa, records, plan, work, timings)
                unsure = {
                    n: s for n, s in unsure.items() if n not in msa and n not in paths
                }
            step = perf_counter()
            projected = _project({n: records[n] for n in msa}, msa)
            timings["project"] = perf_counter() - step
            if not unsure:
                _write_fasta_records(
                    [(n, projected[n]) for n in records if n in projected], aligned
                )
            else:
                # Enrichment uses first tokens internally. Opaque IDs protect descriptions;
                # restore the full originals and original row order after validation.
                ids = {n: f"copy{i}" for i, n in enumerate(records)}
                backbone = _write_fasta_records(
                    [(ids[n], s) for n, s in projected.items()], work / "backbone.fa"
                )
                placement = copy(args)
                placement.input = _write_fasta_records(
                    [(ids[n], s) for n, s in unsure.items()], work / "add.fa"
                )
                placement.outpath = work / "enriched.fa"
                placement.seq_lr = [".*"]
                placement._source_names = {v: k for k, v in ids.items()}
                step = perf_counter()
                try:
                    _cached_operation(
                        "enrichment",
                        (
                            ids,
                            projected,
                            unsure,
                            settings.get("enrichment-heap-gb", 0),
                            settings.get("enrichment-workers", 1),
                        ),
                        lambda: _align_to_backbone(
                            placement, backbone, True, False, stage_snapshot=False
                        ),
                        (
                            placement.outpath,
                            placement.outpath.with_suffix(".fa.additions.tsv"),
                        ),
                    )
                except _EnrichmentFailed as error:
                    if not getattr(args, "fallback_on_enrichment_error", False):
                        raise
                    logger.warning("{}; retrying original CDSs with joint MACSE", error)
                    fallback = "enrichment_backend_failed"
                except _BackboneChanged:
                    fallback = "enrichment_changed_backbone"
                else:
                    enriched = dict(_unique_fasta(placement.outpath))
                    if set(enriched) != {v for n, v in ids.items() if n not in paths}:
                        fallback = "enrichment_did_not_retain_all_copies"
                    else:
                        _write_fasta_records(
                            [(n, enriched[ids[n]]) for n in records if n not in paths],
                            aligned,
                        )
                    capture_artifact(
                        placement.outpath.with_suffix(".fa.additions.tsv"),
                        "hybrid_additions",
                    )
                timings["enrichment"] = perf_counter() - step
            if paths and not fallback:
                step = perf_counter()
                profile = dict(_unique_fasta(aligned))
                local_work = None
                if method == "independent-local":
                    local_work = work / "insertions"
                    local_work.mkdir()
                merged = _merge_paths(
                    profile,
                    paths,
                    local_work=local_work,
                    report=insertion_blocks,
                    private=private if policy != "all" else None,
                )
                _write_fasta_records([(n, merged[n]) for n in records], aligned)
                timings["merge"] = perf_counter() - step
                original_width = len(next(iter(profile.values())))
                final_width = len(next(iter(merged.values())))
                if final_width > 2 * original_width:
                    logger.warning(
                        "Independent insertions expanded the backbone from {} to {} nt. "
                        "Inspect occupancy before using this alignment.",
                        original_width,
                        final_width,
                    )
        if fallback:
            step = perf_counter()
            _cached_operation(
                "joint",
                (source_sha, fallback_limit),
                lambda: call_macse_align(
                    args.input, aligned, fallback_limit, args.verbose
                ),
                (aligned,),
            )
            timings["joint"] = perf_counter() - step
        observed = dict(_unique_fasta(aligned))
        if (
            len({len(s) for s in observed.values()}) != 1
            or len(next(iter(observed.values()))) % 3
        ):
            raise TwigError("Expected equal, codon-aligned rows")
        # Check the full input, including codons represented solely by the
        # ledger. Keep the audit on the original pretrimmed coordinate axis.
        restored = (
            {
                n: _restore_private(row, private.get(n), annotate=True)
                for n, row in observed.items()
            }
            if private
            else observed
        )
        if (
            not private.keys() <= observed.keys()
            or set(observed) != set(records)
            or any(
                restored[n].replace("-", "").replace("!", "").upper() != s
                for n, s in records.items()
            )
        ):
            raise TwigError(
                "Alignment engine changed copy identity or nucleotide content"
            )
        audit = None
        if settings.get("audit-frames"):
            from twig.seqlab.frame_audit import _audit_frames

            step = perf_counter()
            copies = _audit_frames(records, rows, restored)
            extra = sum(
                not e["marked"] for r in copies.values() for e in r["supported_events"]
            )
            priority = sum(
                not interval["both_marked"]
                for r in copies.values()
                for interval in r["paired_intervals"]
            )
            audit = dict(
                coordinates="zero-based ungapped pretrimmed CDS offsets, half-open intervals",
                copies=copies,
                additional_events=extra,
                additional_paired_intervals=priority,
            )
            logger.info(
                "Frame audit checked {} alternate-frame copies. {} candidate partial "
                "codons absent from alignment. Inspect {} paired intervals first "
                "under frame_audit in engine JSON.",
                len(copies),
                extra,
                priority,
            )
            timings["frame_audit"] = perf_counter() - step
        if digest_file(args.input) != source_sha or (
            evidence and digest_file(evidence) != evidence_sha
        ):
            raise TwigError("CDS or pretrim evidence changed during alignment")
        for n, info in plan.items():
            info["placed_by"] = "joint" if fallback else info["route"]
            info["frameshift_markers"] = observed[n].count("!")
        timings["total"] = perf_counter() - started
        receipt = dict(
            placements=plan,
            seconds=timings,
            requested=args.engine,
            hybrid_settings=settings,
            backbone_assembly_check=args.engine == "hybrid" and len(clean) >= 2,
            backbone_site_check=args.engine == "hybrid"
            and fallback != "too_few_independent_backbone_copies",
            fallback_refinement=fallback_limit if fallback else None,
            used="macse"
            if fallback
            else (
                "mafft+enrichAlignment"
                if unsure
                else (
                    "mafft+independent"
                    if paths
                    else "mafft+additions"
                    if "add" in timings or "addfragments" in timings
                    else "mafft-protein"
                )
            ),
            fallback=fallback,
            flags=flags,
            reliability_selectors=selectors,
            pre_evidence_sha256=evidence_sha,
            input_sha256=source_sha,
            output_sha256=digest_file(aligned),
            internal_ids={f"copy{i}": n for i, n in enumerate(records)}
            if unsure
            else {},
        )
        if guide:
            receipt["family_calibration"] = dict(
                **guide_report,
                inflation=guide["inflation"],
                hgt_at_risk=guide["hgt_at_risk"],
                used=not fallback and guide_report["status"] == "merged",
            )
        if multi_anchor:
            receipt["experimental_anchor_count"] = 3
        if audit is not None:
            receipt["frame_audit"] = audit
        if policy == "checked":
            receipt["checked_paths"] = checked_paths
        if policy != "all":
            saved = sum(
                len(x["sequence"]) for entries in private.values() for x in entries
            )
            width = len(next(iter(observed.values())))
            receipt["private_insertions"] = dict(
                coordinates="Zero-based NT offsets. [start_nt,end_nt) on pretrimmed CDS. compact_nt and expanded_nt are alignment boundaries.",
                copies=private,
                compact_width_nt=width,
                expanded_width_nt=width + saved,
                omitted_columns_nt=saved,
            )
            logger.info(
                "Kept {} nt columns. Stored {} private nt from {} copies in the engine JSON.",
                width,
                saved,
                len(private),
            )
        if method == "independent-local":
            receipt["insertion_blocks"] = insertion_blocks
            logger.info(
                "Local insertion alignment merged {} blocks, saving {} nt columns",
                sum(bool(b["aligned_nt"]) for b in insertion_blocks),
                sum(
                    b["separate_nt"] - b["aligned_nt"]
                    for b in insertion_blocks
                    if b["aligned_nt"]
                ),
            )
        path = Path(str(args.outpath) + ".engine.json")
        _atomic_json(path, receipt)
        capture_artifact(path, "alignment_engine_decisions")
        aligned.replace(args.outpath)
        record_stage(args.outpath, "alignment")
        if method != "macse":
            from collections import Counter

            counts = Counter(p["placed_by"] for p in plan.values())
            logger.info(
                "Hybrid placements in {:.2f}s. {}",
                timings["total"],
                ", ".join(
                    f"{route} {count}" for route, count in sorted(counts.items())
                ),
            )
