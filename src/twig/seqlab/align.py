"""Run default alignments on eligible families, retaining stage-level decisions."""

import csv
import fcntl
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Thread
from time import monotonic
from uuid import uuid4

from loguru import logger

from twig.locus.annotation import _unique_fasta
from twig.seqlab.align_settings import (
    _DEFAULT_PRESET,
    _calibration_profile,
    _read_settings,
)
from twig.seqlab.alignment_checkpoint import _Checkpoints
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.alignment_publication import _publish
from twig.seqlab.enrichment_options import TERMINAL_MODES, _validate_trim
from twig.seqlab.family_workflow import _PROJECT_HIT_CACHE, _align_steps, _load_panel
from twig.seqlab.orthogroup_cds import _sha256
from twig.utils import TwigError, set_log_level
from twig.utils.activity import _working
from twig.utils.provenance_schema import _atomic_json
from twig.utils.stages import _bounded_command
from twig.utils.legacy import upgrade_receipt


def _outputs(root, group):
    return (
        root / "twig-pre" / group / "pre.nt.fa",
        root / "twig-align" / group / "aligned.nt.fa",
        root / "twig-post" / group / "filtered",
    )


def _name_products(post, preview):
    """Expose purpose-specific FASTAs without duplicating the stage artifacts."""
    sources = {"phylogeny": post}
    if preview == "selection-mask":
        adaptive = json.loads(post.with_suffix(".adaptive.json").read_bytes())
        audit = adaptive["local_homology"]
        if audit["status"] == "unchanged":
            sources["selection"] = post
        elif audit.get("preview") == "local":
            sources["selection"] = post.with_suffix(".candidates") / "local/filtered"
    for name, source in sources.items():
        for ext in (".nt.fa", ".aa.fa"):
            path = source.with_suffix(ext)
            if path.is_file():
                (post.parent / (name + ext)).symlink_to(path.relative_to(post.parent))


def _stop_on_disconnect(reader):
    """Stop this isolated worker and its tools if the alignment controller exits."""
    # A hard-killed controller cannot run a cleanup handler, but the kernel
    # still closes its pipe writer. No Java processes should outlive this run.
    with os.fdopen(reader, "rb") as pipe:
        pipe.read(1)
    os.killpg(os.getpid(), signal.SIGKILL)


def _worker(path):
    if (reader := os.environ.pop("TWIG_ALIGN_CONTROLLER_FD", None)) is not None:
        if os.getpid() != os.getpgrp():
            raise TwigError("Expected an isolated alignment worker process group")
        Thread(target=_stop_on_disconnect, args=(int(reader),), daemon=True).start()
    spec = json.loads(path.read_text())
    pre, aligned, post = _outputs(Path(spec["attempt_root"]), spec["group"])
    hit_cache = spec.get("hit_cache", _PROJECT_HIT_CACHE)
    stages = _align_steps(
        Path(spec["cds"]),
        Path(spec["parents"]) if spec["parents"] else None,
        pre,
        aligned,
        post,
        {},
        spec["post_options"],
        settings=spec.get("settings"),
        core_policy=spec.get("core_policy"),
        adaptive_policy=spec.get("adaptive_policy"),
        assembly_map=spec.get("local_samples"),
        limits=spec.get("limits"),
        hit_cache=hit_cache,
        guide=spec.get("guide"),
        locus=spec.get("locus"),
        checkpoints=_Checkpoints(
            Path(spec["project"]), spec["group"], spec["identity"]
        ),
    )
    # Stay within the worker timeout. A recovered post checkpoint contains only
    # the primary files, so re-create the sensitivity pair on every fresh attempt.
    if (
        "mask_policy" in spec
        and stages.get("align-post", {}).get("status") == "completed"
    ):
        from twig.seqlab.selection_copy_mask import _write_copy_mask

        _write_copy_mask(post, spec["mask_policy"])
    if (
        "insertion_policy" in spec
        and stages.get("align-post", {}).get("status") == "completed"
    ):
        from twig.seqlab.insertion_homology import _write_insertions

        _write_insertions(post, spec["insertion_policy"], masked="mask_policy" in spec)
    (path.parent / "stages.json").write_text(json.dumps(stages, indent=2) + "\n")


def _family(
    item,
    *,
    root,
    policy,
    post_options,
    timeout,
    settings=None,
    core_warning=False,
    adaptive_post=False,
    selection_copy_mask=False,
    selection_insertions=False,
    check_recovered_blocks=False,
    check_alignment_blocks=False,
    review_alignment_blocks=False,
    homology_preview=None,
    run_digest=None,
    retry_source=None,
    limits=None,
    worker_fds=(),
    hit_cache=_PROJECT_HIT_CACHE,
    guide=None,
    locus=None,
):
    group, (cds, parents) = item
    record = root / "twig-post" / group / "family.json"
    stamp = {
        "cds_sha256": _sha256(cds),
        "parent_sha256": _sha256(parents) if parents else None,
        "settings": settings,
    }
    if locus:
        stamp["locus_sha256"] = locus["sha256"]
    if record.exists():
        previous = json.loads(record.read_text())
        if previous["inputs"] != stamp:
            raise TwigError(f"{group}: prepared inputs have changed")
        if (
            previous["files"]
            and previous["family"][1] in {"completed", "rejected", "deferred"}
            and all(
                (root / name).resolve().is_relative_to(root)
                and (root / name).is_file()
                and _sha256(root / name) == digest
                for name, digest in previous["files"].items()
            )
        ):
            return previous["family"], previous["copies"]
    if (
        retry_source
        and retry_source.get("strategy")
        and not (root / ".align-checkpoints" / f"{group}.json").exists()
    ):
        from twig.seqlab.align_retry import _seed_retry

        _seed_retry(root, group, stamp, retry_source, run_digest)
    # Preserve every previous attempt when retrying a timeout or incomplete write.
    attempt = root
    if any(path.parent.exists() for path in _outputs(root, group)):
        attempt = root / "attempts" / uuid4().hex
    pre, aligned, post = _outputs(attempt, group)
    for target in (pre, aligned, post):
        target.parent.mkdir(parents=True)
    work = post.parent
    if locus:
        from twig.seqlab.family_workflow import _locked_path

        path = root / "locus-inputs" / group / "evidence.json"
        shutil.copyfile(_locked_path(path, locus["sha256"]), work / "locus.json")
        _locked_path(work / "locus.json", locus["sha256"])
        evidence = json.loads((work / "locus.json").read_text())
        if options := evidence.get("core_first"):
            from twig.seqlab.core_alignment import _guide

            guide = _guide(options, evidence["records"], policy)
    spec = work / "inputs.json"
    mask_policy = {"assembly_map": policy.get("assembly_map") or {}}
    if selection_copy_mask == "indels":
        mask_policy["indels_only"] = True
    _atomic_json(
        spec,
        dict(
            project=str(root),
            **(
                {
                    "locus": dict(
                        path=str(work / "locus.json"), prepared=locus["prepared"]
                    )
                }
                if locus
                else {}
            ),
            **({"guide": guide} if guide else {}),
            identity={"run": run_digest, **stamp},
            group=group,
            cds=str(cds),
            parents=str(parents) if parents else None,
            attempt_root=str(attempt),
            post_options=post_options,
            core_policy=policy if core_warning else None,
            **({"mask_policy": mask_policy} if selection_copy_mask else {}),
            **(
                {
                    "insertion_policy": {
                        "assembly_map": mask_policy["assembly_map"],
                        "boundaries": selection_insertions
                        in ("boundaries", "discontinuous"),
                        "discontinuous": selection_insertions == "discontinuous",
                        "shift": selection_insertions == "shift",
                        "realign": selection_insertions == "realign",
                        **(
                            {selection_insertions: True}
                            if selection_insertions in ("guarded", "scan")
                            else {}
                        ),
                    }
                }
                if selection_insertions
                else {}
            ),
            **(
                {"local_samples": policy.get("assembly_map")}
                if (settings or {}).get("align-post", {}).get("local-post")
                else {}
            ),
            adaptive_policy=dict(
                policy,
                check_recovered_blocks=check_recovered_blocks,
                check_alignment_blocks=check_alignment_blocks,
                review_alignment_blocks=review_alignment_blocks,
                homology_preview=homology_preview,
                keep_configured=not adaptive_post,
            )
            if adaptive_post or homology_preview in TERMINAL_MODES
            else None,
            limits=limits,
            **(
                {"hit_cache": str(hit_cache) if hit_cache is not None else None}
                if hit_cache is not _PROJECT_HIT_CACHE
                else {}
            ),
            **stamp,
        ),
    )
    env = dict(os.environ)
    if worker_fds:
        env["TWIG_ALIGN_CONTROLLER_FD"] = str(worker_fds[0])
    env.pop("PYTHONPATH", None)
    with (work / "execution.log").open("x") as stream:
        try:
            rc = _bounded_command(
                [sys.executable, "-m", "twig.seqlab.align", str(spec)],
                work,
                env,
                stream,
                timeout,
                pass_fds=worker_fds,
            )
            status = "failed"
            if not rc:
                stages = json.loads((work / "stages.json").read_text())
                status = list(stages.values())[-1]["status"]
        except subprocess.TimeoutExpired:
            status = "timeout"
    final = post.with_suffix(".nt.fa")
    originals = [h.split()[0] for h, _ in _unique_fasta(cds)]
    retained = set()
    coverage = "unassessed"
    if status == "completed":
        _name_products(post, homology_preview)
        retained = {h.split()[0] for h, _ in _unique_fasta(final)}
        if not retained <= set(originals):
            raise TwigError(f"{group}: post-alignment IDs absent from input")
        if policy.get("min_samples_map"):
            coverage = json.loads(post.with_suffix(".coverage.json").read_text())[
                "coverage_status"
            ]
        else:
            coverage = (
                "eligible"
                if len({_sample_assembly(k, policy) for k in retained})
                >= policy["min_samples"]
                else "below_min_samples"
            )
    pre_ids = {h.split()[0] for h, _ in _unique_fasta(pre)} if pre.is_file() else None
    copies = []
    for name in originals:
        pre_state = (
            "unassessed"
            if pre_ids is None
            else "retained"
            if name in pre_ids
            else "excluded"
        )
        copy_state = "unassessed"
        if status == "completed":
            copy_state = "retained" if name in retained else "excluded"
        elif status == "rejected":
            copy_state = "family_rejected"
        copies.append((group, name, name.split("__", 1)[0], pre_state, copy_state))
    target = (
        str((post.parent / "phylogeny.nt.fa").relative_to(root))
        if coverage == "eligible"
        else ""
    )
    family = (
        group,
        status,
        coverage,
        len(originals),
        len(retained) if status in {"completed", "rejected"} else "",
        target,
        _sha256(final) if target else "",
    )
    # A resume must revalidate both sequence products and exclusion evidence.
    files = {
        str(path.relative_to(root)): _sha256(path)
        for target in (pre, aligned, post)
        for path in target.parent.rglob("*")
        if path.is_file() and path.name != "family.json"
    }
    record.parent.mkdir(parents=True, exist_ok=True)
    decision = dict(inputs=stamp, family=family, copies=copies, files=files)
    if locus:
        # The review queue can display conflicts without opening every placement.
        evidence = json.loads((work / "locus.json").read_text())
        decision["locus_flags"] = [
            p
            for p, r in evidence["records"].items()
            if r.get("copy_switch")
            or r["support"] == "review"
            or "native_projection_conflict" in r["flags"]
        ]
    _atomic_json(record, decision)
    return family, copies


def run_align(args: Namespace) -> None:
    """Align families and write a traceable handoff for tree inference.

    Alignment runs and Slurm workers send every temporary file, including those
    of MAFFT, MACSE and trimAl, to one node-local scratch directory chosen by
    ``--tmpdir`` or ``TWIG_TMPDIR`` (see :mod:`twig.utils.scratch`).

    Args
    ----
    args : argparse.Namespace
        Prepared project, optional eligible IDs, new output root and worker limits.

    Returns
    -------
    None
        Writes family and copy outcomes including rejections, timeouts and failures.

    Raises
    ------
    TwigError
        If inputs or worker limits are invalid or a backend fails.
    OSError
        If inputs or output directories cannot be accessed.
    """
    planning = (
        getattr(args, "status", False)
        or getattr(args, "retry_plan", False)
        or getattr(args, "slurm_init", None) is not None
        or getattr(args, "finalize", False)
    )
    if planning:
        return _run_align(args)
    from twig.utils.scratch import process_scratch

    with process_scratch(getattr(args, "tmpdir", None), command="align"):
        return _run_align(args)


def _run_align(args: Namespace) -> None:
    """Align families and write a traceable handoff for tree inference.

    Args
    ----
    args : argparse.Namespace
        Prepared project, optional eligible IDs, new output root and worker limits.

    Returns
    -------
    None
        Writes family and copy outcomes including rejections, timeouts and failures.

    Raises
    ------
    TwigError
        If inputs or worker limits are invalid or a backend fails.
    OSError
        If inputs or output directories cannot be accessed.
    """
    preview = getattr(args, "homology_preview", None)
    if getattr(args, "selection_copy_mask", False) or getattr(
        args, "selection_insertions", False
    ):
        if (
            not args.prepared
            or args.status
            or args.retry_plan
            or args.retry_from
            or args.finalize
        ):
            raise TwigError(
                "Set --selection-copy-mask or --selection-insertions on the prepared run. Workers and retries inherit them."
            )
        if preview == "selection-mask":
            raise TwigError(
                "Choose one selection export. Run --homology-preview selection-mask "
                "separately from --selection-copy-mask and --selection-insertions."
            )
    local_post = getattr(args, "local_post", False)
    if local_post and (
        not args.prepared
        or args.status
        or args.retry_plan
        or args.retry_from
        or args.finalize
    ):
        raise TwigError(
            "Set --local-post on the prepared run. Workers and retries inherit it."
        )
    if (
        preview
        and preview not in TERMINAL_MODES
        and not getattr(args, "adaptive_post", False)
    ):
        raise TwigError("--homology-preview requires --adaptive-post")
    if getattr(args, "review_alignment_blocks", False) and not getattr(
        args, "adaptive_post", False
    ):
        raise TwigError("--review-alignment-blocks requires --adaptive-post")
    if getattr(args, "check_alignment_blocks", False) and not getattr(
        args, "adaptive_post", False
    ):
        raise TwigError("--check-alignment-blocks requires --adaptive-post")
    if getattr(args, "check_recovered_blocks", False) and not getattr(
        args, "adaptive_post", False
    ):
        raise TwigError("--check-recovered-blocks requires --adaptive-post")
    if (getattr(args, "adaptive_post", False) or preview in TERMINAL_MODES) and (
        not args.prepared
        or args.status
        or args.retry_plan
        or args.finalize
        or args.retry_from
    ):
        raise TwigError(
            "Supply post comparisons when starting or resuming a prepared project. Workers and retries inherit them."
        )
    from twig.seqlab.core_alignment import _options as _core_options

    core_first = _core_options(args)
    reference_map = getattr(args, "reference_map", None)
    split = getattr(args, "split_copies", False)
    if (reference_map or split) and (
        not args.prepared
        or args.status
        or args.retry_plan
        or args.retry_from
        or args.finalize
    ):
        raise TwigError(
            "Set --reference-map or --split-copies on the prepared run. Workers and retries inherit them."
        )
    calibration = getattr(args, "family_calibration", None)
    native = getattr(args, "neighborhood_anchors", False)
    if (calibration or native) and (
        not args.prepared
        or args.status
        or args.retry_plan
        or args.retry_from
        or args.finalize
    ):
        raise TwigError(
            "Supply alignment guides only with a prepared input for a new alignment or resume"
        )
    limits = {
        k: getattr(args, "defer_over_" + k)
        for k in ("copies", "nt", "additions")
        if getattr(args, "defer_over_" + k, None) is not None
    }
    if limits and (
        any(v < 1 for v in limits.values())
        or args.batch is not None
        or args.status
        or args.retry_plan
        or args.finalize
    ):
        raise TwigError("Specify positive deferral limits when initializing a run")
    retry_plan = getattr(args, "retry_plan", False)
    retry = None
    strategy = getattr(args, "retry_fallback", None)
    heap = getattr(args, "enrichment_heap_gb", None)
    if heap is not None and (
        heap < 1
        or strategy
        or retry_plan
        or getattr(args, "status", False)
        or getattr(args, "batch", None) is not None
        or getattr(args, "finalize", False)
    ):
        raise TwigError(
            "Use a positive --enrichment-heap-gb on a hybrid run without --retry-fallback"
        )
    if strategy and not getattr(args, "retry_from", None):
        raise TwigError("--retry-fallback requires --retry-from")
    if getattr(args, "retry_from", None):
        from twig.seqlab.align_retry import _retry_inputs

        retry, ancestry = _retry_inputs(args)
        if heap is not None:
            strategy = "enrichment"
    size = getattr(args, "families_per_task", None)
    if size is not None and (size < 1 or getattr(args, "slurm_init", None) is None):
        raise TwigError(
            "--families-per-task requires a positive integer and --slurm-init"
        )
    if getattr(args, "status", False) or retry_plan:
        from twig.seqlab.align_status import _show_slurm_status

        set_log_level("INFO")
        if any(
            getattr(args, name, None) is not None
            for name in (
                "prepared",
                "batch",
                "groups",
                "group_range",
                "settings",
                "preset",
                "resume_source",
            )
        ) or getattr(args, "resume", False):
            raise TwigError("Use twig align -o DIR --status to check a Slurm project")
        return _show_slurm_status(args.output, retry=retry_plan)

    from twig.cli.receipt import _Invocation
    from twig.seqlab.align_selection import _select_align_groups
    from twig.seqlab.alignment_provenance import (
        _alignment_code,
        _resume_signature,
        _tool_pins,
    )
    from twig.utils.slurm_plan import (
        _batch_assignments,
        _batches,
        _initialize,
        _slurm_options,
    )

    slurm_init = getattr(args, "slurm_init", None)
    finalize = getattr(args, "finalize", False)
    if finalize or (
        args.prepared is None
        and getattr(args, "batch", None) is not None
        and slurm_init is None
    ):
        from twig.seqlab.align_slurm import _align_batch

        if args.prepared is not None or (
            finalize and getattr(args, "batch", None) is not None
        ):
            raise TwigError(
                "Use -o alone with --finalize, or -o with --batch for a Slurm worker"
            )
        set_log_level("INFO")
        return _align_batch(args)
    if args.prepared is None:
        raise TwigError("Supply a prepared project with -i")
    if (args.output / "slurm-plan.json").is_file():
        raise TwigError("Use -o with --batch to resume an initialized Slurm project")
    if slurm_init is not None and args.resume:
        raise TwigError("--slurm-init requires a new output directory")

    invocation = _Invocation(args)
    started = invocation.started
    set_log_level("INFO")
    logger.info("Starting family alignment from {} in {}", args.prepared, args.output)
    if args.workers < 1 or (args.timeout is not None and args.timeout < 1):
        raise TwigError("Worker count and timeout must be positive")
    legacy_source = getattr(args, "resume_source", None)
    if legacy_source is not None and not args.resume:
        raise TwigError("--resume-source requires --resume")
    from twig.seqlab.locus_evidence import _discover

    if not retry:
        reference_map = _discover(args.prepared, reference_map)
    profile = getattr(args, "settings", None)
    preset = getattr(args, "preset", None) or _DEFAULT_PRESET
    calibration_profile = None
    if retry:
        from twig.seqlab.align_settings import _resolve

        settings = _resolve(retry["settings"])
        if strategy == "joint":
            if settings["align-cds"]["engine"] != "hybrid":
                raise TwigError("Joint fallback requires a hybrid alignment")
            settings["align-cds"] = {
                "engine": "macse",
                "max-refine-iter": settings["align-cds"]["fallback-max-refine-iter"],
            }
        if strategy == "edges":
            settings["align-post"]["edge-index-fallback"] = True
        if args.timeout is None:
            args.timeout = json.loads((args.retry_from / "run.json").read_bytes())[
                "timeout"
            ]
    elif profile is not None and profile.is_dir():
        settings, calibration_profile = _calibration_profile(profile)
        saved_map = (
            json.loads((profile / "calibration.json").read_text())
            .get("locus_evidence", {})
            .get("reference_map")
        )
        if saved_map and (
            not reference_map
            or not (reference_map / "map.json").is_file()
            or _sha256(reference_map / "map.json") != saved_map["sha256"]
        ):
            logger.warning(
                "Calibration used a different reference map. Pass --reference-map {} to reproduce its locus decisions.",
                saved_map["directory"],
            )
        logger.info(
            "Using recommended calibration profile {}", calibration_profile["profile"]
        )
    else:
        settings = _read_settings(profile, preset=preset)
        if profile is not None:
            logger.info("Using alignment settings from {}", profile)
        else:
            logger.info("Using the {} alignment preset", preset)
    enrich_workers = getattr(args, "enrichment_workers", None)
    if enrich_workers is not None:
        if enrich_workers < 1 or settings["align-cds"]["engine"] != "hybrid":
            raise TwigError(
                "--enrichment-workers requires a positive value and hybrid alignment"
            )
        if enrich_workers > 1:
            settings["align-cds"]["enrichment-workers"] = enrich_workers
            logger.info(
                "Parallel MACSE enrichment: {} calls per family", enrich_workers
            )
    if heap is not None:
        if settings["align-cds"]["engine"] != "hybrid":
            raise TwigError("--enrichment-heap-gb requires hybrid alignment")
        settings["align-cds"]["enrichment-heap-gb"] = heap
        logger.info("MACSE enrichment Java heap limit: {} GiB per worker", heap)
    adaptive = getattr(args, "adaptive_post", False) or settings["align-post"].get(
        "adaptive-post", False
    )
    args.adaptive_post = adaptive
    copy_mask = getattr(args, "selection_copy_mask", False)
    insertions = getattr(args, "selection_insertions", False)
    compare_post = adaptive or getattr(args, "homology_preview", None) in TERMINAL_MODES
    if local_post:
        settings["align-post"]["local-post"] = True
    if settings["align-post"].get("local-post"):
        if compare_post or settings["align-post"].get("skip-trimal"):
            raise TwigError(
                "Local post-filtering cannot be combined with adaptive comparisons, terminal previews or skip-trimal."
            )
        logger.info(
            "Screening weak codon blocks after edge trimming. Retaining supported lineages and recording local-post evidence."
        )
    if compare_post:
        if settings["align-post"].get("skip-trimal"):
            raise TwigError("Post comparisons require a profile with trimAl enabled")
        logger.info(
            "Adaptive post-filtering enabled. Comparing configured trimAl and skip-trimal per family."
            if adaptive
            else "Checking terminal support against skip-trimal. Keeping configured filtering."
        )
    logger.info("Verifying prepared family inputs")
    verification_started = monotonic()
    selection = _select_align_groups(args)
    retry_evidence = None
    if prior := (retry or {}).get("locus_evidence"):
        from twig.seqlab.locus_evidence import _original_groups

        retry_evidence = {g: prior["groups"][g] for g in args.groups}
        selection = Namespace(
            **{**vars(args), "groups": _original_groups(prior, args.groups)}
        )
        split = prior["split"]
        core_first = prior.get("core_first")
        if prior["reference_map"]:
            reference_map = Path(prior["reference_map"]["directory"])
            if _sha256(reference_map / "map.json") != prior["reference_map"]["sha256"]:
                raise TwigError("Reference map changed since the source alignment")
    panel, policy, post_options, selection_sha256 = _load_panel(
        selection, all_eligible=True
    )
    if core_first:
        from twig.seqlab.core_alignment import _validate as _validate_core

        _validate_core(core_first, settings, args.prepared)
        logger.info(
            "Using core-first copy alignment. Minimum overlap {} and identity {}.",
            core_first["overlap"],
            core_first["identity"],
        )
    if split and (native or calibration):
        raise TwigError(
            "Use full-family alignment guides separately from --split-copies"
        )
    guides = {}
    guide_pin = None
    inherited = (retry or {}).get("family_calibration")
    if inherited and strategy != "joint":
        calibration = Path(inherited["directory"])
    if calibration or native:
        from twig.seqlab.alignment_groups import _load_guides

        if settings["align-cds"].get("backbone-strategy", "auto") != "auto":
            raise TwigError("A guided profile merge requires --backbone-strategy auto")
        if settings["align-cds"].get("engine") != "hybrid":
            raise TwigError("Alignment guides require the hybrid engine")
        guide_pin, guides = _load_guides(
            calibration, args.prepared, panel, policy, inherited, native=native
        )
    _validate_trim(
        settings["align-pre"],
        parents=all(parents for _, parents in panel.values())
        if settings["align-pre"].get("reuse-identical-cds")
        else None,
    )
    logger.info(
        "Verified {:,} prepared families in {:.2f}s",
        len(panel),
        monotonic() - verification_started,
    )

    def schedule(panel, evidence):
        from twig.seqlab.align_retry import _repack

        if retry and (
            selection_sha256 != retry["selection_sha256"] or policy != retry["coverage"]
        ):
            raise TwigError("Prepared inputs or coverage changed since the prior run")
        if not size:
            assignments = _batch_assignments(args.prepared.resolve())
            if evidence:
                assignments = {
                    g: assignments[row["parent"]]
                    for g, row in evidence["groups"].items()
                }
        batches = _repack(panel, size) if size else _batches(panel, assignments)
        if size:
            args.workers = min(args.workers, max(map(len, batches.values())))
        slurm_options = _slurm_options(slurm_init, "align", batches, args.workers)
        return batches, slurm_options

    if slurm_init is not None and not split:
        batches, slurm_options = schedule(panel, None)
    root = args.output.resolve()
    if (root / "calibration.json").is_file():
        raise TwigError(
            f"{root} is a calibration directory. Choose a new directory with -o "
            "for the full alignment."
        )
    try:
        root.mkdir(exist_ok=args.resume)
    except FileExistsError as exc:
        raise TwigError(
            f"Output already exists: {root}. Choose a new directory with -o."
        ) from exc
    with (root / ".align.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise TwigError(f"Another alignment run is using {root}") from error
        run_file = root / "run.json"
        if not run_file.exists() and any(
            p.name != ".align.lock" for p in root.iterdir()
        ):
            raise TwigError(f"Cannot resume from an unrecognized directory: {root}")
        evidence = None
        if reference_map or split:
            from twig.seqlab.locus_evidence import _freeze

            panel, evidence = _freeze(
                root,
                args.prepared,
                panel,
                policy,
                reference_map,
                split,
                retry=retry_evidence,
                core_first=core_first,
            )
        if slurm_init is not None and split:
            batches, slurm_options = schedule(panel, evidence)
        # A half-finished prior run can be retried only with the same scientific inputs.
        # Execution concurrency and deadlines may change between attempts.
        source = Path(__file__).resolve().parents[1]
        pins = {}
        tools = ["macse", "trimal"]
        reference_pep = None
        if settings["align-pre"].get("trim-method") == "homolog-blocks":
            tools.append("diamond")
            receipt = args.prepared / "prepare.json"
            pins["reference_context"] = _sha256(receipt)
            prepared_info = upgrade_receipt(json.loads(receipt.read_text()))
            if coordinates := prepared_info.get("validated_coordinates"):
                if (
                    _sha256(args.prepared / coordinates["path"])
                    != coordinates["sha256"]
                ):
                    raise TwigError("Prepared validation coordinate index changed")
            ref = prepared_info.get("external_reference")
            if ref and not reference_map:
                reference_pep = ref["files"]["pep"]
                if _sha256(Path(reference_pep["path"])) != reference_pep["sha256"]:
                    raise TwigError("Prepared external protein checksum changed")
        core_warning = getattr(args, "shared_core_warning", False)
        if (
            copy_mask
            or core_warning
            or settings["align-cds"].get("engine", "macse") != "macse"
        ):
            mafft = shutil.which("mafft")
            if not mafft:
                raise TwigError(
                    "MAFFT is required for the requested alignment, selection mask or shared-core warning"
                )
        else:
            mafft = None
        pins.update(_tool_pins(tools, mafft))
        signature = dict(
            prepared=str(args.prepared.resolve()),
            selection_sha256=selection_sha256,
            coverage=policy,
            groups=sorted(panel),
            code_and_tools=pins,
            alignment_code=_alignment_code(source),
            settings=settings,
        )
        if copy_mask:
            signature["selection_copy_mask"] = copy_mask
            logger.info(
                "Checking codon placement near {} with reverse MAFFT. Writing selection.nt.fa, "
                "selection.aa.fa and selection.copy-mask.json alongside the primary alignment.",
                "internal gaps only"
                if copy_mask == "indels"
                else "internal gaps or sequence ends",
            )
        if insertions:
            signature["selection_insertions"] = insertions
            logger.info(
                "Checking insertion homology on primary codons ({}). Writing separate "
                "selection.insertions FASTAs and JSON from {}.",
                {
                    True: "whole gaps",
                    "boundaries": "supported boundaries",
                    "discontinuous": "independent runs within gaps",
                    "shift": "short gap placements between conserved flanks",
                    "realign": "local expansion between conserved codons",
                    "guarded": "local expansion with conserved edge protection",
                    "scan": "guarded expansion and copy checks including ungapped windows",
                }[insertions],
                "masked copies" if copy_mask else "primary copies",
            )
        if guide_pin:
            signature["family_calibration"] = guide_pin
        if limits:
            signature["deferral_limits"] = limits
        if retry:
            signature["retry_from"] = dict(ancestry, strategy=strategy)
        if reference_pep is not None:
            signature["external_reference_pep"] = reference_pep
        if compare_post:
            signature["adaptive_post"] = adaptive
            if getattr(args, "homology_preview", None):
                signature["homology_preview"] = args.homology_preview
                logger.info(
                    "Preparing experimental {} previews. Keeping primary NT and AA alignments unchanged.",
                    args.homology_preview,
                )
            if getattr(args, "check_recovered_blocks", False):
                signature["check_recovered_blocks"] = True
                logger.info("Checking recovered blocks for local amino-acid agreement")
            if getattr(args, "review_alignment_blocks", False):
                signature["review_alignment_blocks"] = True
                logger.info(
                    "Flagging divergent blocks and preparing sensitivity previews. Selected alignments stay unchanged."
                )
            if getattr(args, "check_alignment_blocks", False):
                signature["check_alignment_blocks"] = True
                logger.info(
                    "Checking the full selected alignment for weak blocks and close-assembly signal"
                )
        if core_warning:
            signature["shared_core_warning"] = True
        if evidence:
            signature["locus_evidence"] = evidence
        previous = json.loads(run_file.read_text()) if run_file.exists() else None
        if previous is not None:
            signature = _resume_signature(
                root, previous["signature"], signature, legacy_source
            )
        receipt = dict(signature=signature, workers=args.workers, timeout=args.timeout)
        if origin := (previous or {}).get("calibration_profile") or calibration_profile:
            receipt["calibration_profile"] = origin
        _atomic_json(run_file, receipt)
        if slurm_init is not None:
            with invocation.record(
                root / "align.json", history=True, details={"action": "slurm-init"}
            ):
                _initialize(
                    root,
                    "align",
                    batches,
                    slurm_options,
                    {"run_sha256": _sha256(run_file)},
                    '--workers "$SLURM_CPUS_PER_TASK"',
                )
            return
        # Keep timing out of the scientific receipt, which downstream readers pin.
        with invocation.record(
            root / "align.json",
            history=True,
            details={"workers": args.workers, "timeout": args.timeout},
        ):
            (root / "gene-trees").mkdir(exist_ok=True)
            logger.info(
                "Aligning {:,} families (workers: {}, engine: {})",
                len(panel),
                args.workers,
                settings["align-cds"].get("engine", "macse"),
            )
            with TemporaryDirectory(prefix=".summaries-", dir=root) as temporary:
                failures = _run_panel(
                    panel,
                    root,
                    policy,
                    post_options,
                    args,
                    Path(temporary),
                    settings,
                    lock.fileno(),
                    **({"guides": guides} if guides else {}),
                )
            logger.info(
                "Alignment decisions published to {} in {:.2f}s",
                root,
                monotonic() - started,
            )
            if failures:
                raise TwigError(
                    f"{len(failures)} families failed or timed out. See {root / 'families.tsv'}"
                )
    print(f"Wrote {len(panel)} family decisions to {root}")


def _run_panel(
    panel, root, policy, post_options, args, scratch, settings, lock_fd, *, guides=None
):
    """Publish complete summary tables after each family has a durable receipt."""

    signature = json.loads((root / "run.json").read_text())["signature"]
    run_digest = hashlib.sha256(
        json.dumps(signature, sort_keys=True).encode()
    ).hexdigest()

    def process(item):
        if controller.closed:
            raise TwigError("Alignment run interrupted")
        with _working(root, item[0]):
            return _family(
                item,
                **(
                    {
                        "locus": dict(
                            signature["locus_evidence"]["groups"][item[0]],
                            prepared=signature["prepared"],
                        )
                    }
                    if signature.get("locus_evidence")
                    else {}
                ),
                root=root,
                policy=policy,
                post_options=post_options,
                timeout=args.timeout,
                settings=settings,
                run_digest=run_digest,
                guide=(guides or {}).get(item[0]),
                worker_fds=(reader.fileno(), lock_fd),
                core_warning=getattr(args, "shared_core_warning", False),
                adaptive_post=getattr(args, "adaptive_post", False),
                selection_copy_mask=getattr(args, "selection_copy_mask", False),
                selection_insertions=getattr(args, "selection_insertions", False),
                check_recovered_blocks=getattr(args, "check_recovered_blocks", False),
                check_alignment_blocks=getattr(args, "check_alignment_blocks", False),
                review_alignment_blocks=getattr(args, "review_alignment_blocks", False),
                homology_preview=getattr(args, "homology_preview", None),
                limits={
                    k: getattr(args, "defer_over_" + k)
                    for k in ("copies", "additions", "nt")
                    if getattr(args, "defer_over_" + k, None)
                },
            )

    failures = []
    alignments = {}
    coverage_decision = (
        "default_passed_coverage"
        if settings == _read_settings(None)
        and not getattr(args, "adaptive_post", False)
        else "profile_passed_coverage"
    )
    # Close the writer before the executor waits on interruption. Workers inherit
    # the run lock until they exit, preventing concurrent publication on resume.
    read_fd, write_fd = os.pipe()
    with (
        os.fdopen(read_fd, "rb") as reader,
        ThreadPoolExecutor(max_workers=args.workers) as pool,
        os.fdopen(write_fd, "wb") as controller,
        (scratch / "families.tsv").open("x") as families,
        (scratch / "copies.tsv").open("x") as copies,
        (scratch / "input-manifest.tsv").open("x") as trees,
    ):
        fw, cw, tw = (
            csv.writer(f, delimiter="\t", lineterminator="\n")
            for f in (families, copies, trees)
        )
        fw.writerow(
            (
                "orthogroup",
                "status",
                "coverage",
                "input_copies",
                "retained_copies",
                "selected_alignment",
                "sha256",
            )
        )
        cw.writerow(
            (
                "orthogroup",
                "protein_id",
                "assembly",
                "pretrim_status",
                "baseline_status",
            )
        )
        tw.writerow(("orthogroup", "alignment_from_project_root", "sha256", "decision"))
        # Submission order can follow the requested schedule. Publishing in family
        # order keeps the public ledgers independent of concurrency and scheduling.
        jobs = {g: pool.submit(process, (g, inputs)) for g, inputs in panel.items()}
        total = len(jobs)
        report_every = max(1, (total + 9) // 10)
        for count, group in enumerate(sorted(jobs), 1):
            family, rows = jobs[group].result()
            selected = ""
            if family[-2]:
                alignments[group] = family[-2]
                selected = f".align-summaries/current/alignments/{group}/{Path(family[-2]).name}"
                tw.writerow((group, selected, family[-1], coverage_decision))
            fw.writerow((*family[:-2], selected, family[-1]))
            cw.writerows(sorted(rows, key=lambda row: row[1]))
            families.flush()
            copies.flush()
            trees.flush()
            if family[1] not in {"completed", "rejected", "deferred"}:
                failures.append(family[0])
            if count == 1 or count == total or count % report_every == 0:
                logger.info("Family decisions recorded: {:,}/{:,}", count, total)
    _publish(
        root,
        scratch,
        alignments,
        core_first=bool(signature.get("locus_evidence", {}).get("core_first")),
        adaptive_post=signature.get("adaptive_post", False)
        or signature.get("homology_preview") in TERMINAL_MODES,
    )
    logger.info(
        "{:,}/{:,} families eligible for tree inference. {:,} failed or timed out. See families.tsv.",
        len(alignments),
        len(panel),
        len(failures),
    )
    return failures


if __name__ == "__main__":
    _worker(Path(sys.argv[1]))
