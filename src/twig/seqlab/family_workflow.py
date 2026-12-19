"""Shared prepared-worklist validation and default family alignment stages."""

import hashlib
import json
import os
from functools import partial
from importlib import import_module
from pathlib import Path

from twig.cli.subcommands import (
    get_parser_align_cds,
    get_parser_align_post,
    get_parser_align_pre,
)
from twig.seqlab.align_settings import _argv
from twig.seqlab.calibration_reuse import _reuse_scope
from twig.seqlab.orthogroup_cds import GROUP_LABEL, _sha256
from twig.utils import TwigError
from twig.utils.stages import _run_stage
from twig.utils.legacy import renamed, upgrade_receipt
from twig.utils.legacy import DictReader


def _locked_path(path, expected):
    if not path.is_file() or _sha256(path) != expected:
        raise TwigError(f"Prepared input checksum failed: {path}")
    return path


_PROJECT_HIT_CACHE = object()


def _load_panel(args, *, all_eligible=False):
    """Select eligible groups only and use the source checksums from prepare."""
    root = args.prepared.resolve()
    receipt = upgrade_receipt(json.loads((root / "prepare.json").read_text()))
    export = receipt.get("orthogroups")
    if not export or not export.get("selection"):
        raise TwigError("A prepared orthogroup work list is required")
    groups = root / "orthogroups"
    selection = groups / "selection" / "eligible.tsv"
    if pin := export["selection"].get("eligible_sha256"):
        _locked_path(selection, pin)
    elif export["selection"].get("manifest_sha256"):
        _locked_path(groups / "manifest.tsv", export["selection"]["manifest_sha256"])
    with selection.open(newline="") as stream:
        reader = DictReader(stream, delimiter="\t")
        if not {"orthogroup", "members", "max_cds_bases", "sha256"} <= set(
            reader.fieldnames or []
        ):
            raise TwigError(f"Malformed prepared work list: {selection}")
        rows = {}
        for row in reader:
            og = row["orthogroup"]
            if not GROUP_LABEL.fullmatch(og or "") or og in rows:
                raise TwigError(f"Invalid or repeated group in work list: {og!r}")
            rows[og] = row
    if args.groups:
        selected = args.groups
        if len(set(selected)) != len(selected) or set(selected) - rows.keys():
            raise TwigError(
                "Request unique groups present in the prepared eligible list"
            )
    elif all_eligible:
        selected = list(rows)
    else:
        # Hash ranking is independent of eligibility-table order and never uses
        # the resulting alignment to pick test groups.
        candidates = [
            og
            for og, row in rows.items()
            if int(row["members"]) <= args.max_members
            and int(row["max_cds_bases"]) <= args.max_cds_bases
        ]
        selected = sorted(
            candidates,
            key=lambda og: hashlib.sha256(f"{args.seed}:{og}".encode()).digest(),
        )[: args.sample_size or 8]
    if not selected:
        raise TwigError("No eligible groups match this selection")

    panel = {}
    for og in selected:
        row = rows[og]
        cds = _locked_path(groups / og / "input.cds.fa", row["sha256"])
        parent_map = None
        if row.get("isoform_parent_map"):
            parent_map = _locked_path(
                groups / og / "isoform-parents.tsv", row["isoform_parent_map_sha256"]
            )
        panel[og] = (cds, parent_map)
    policy = renamed(export["selection"])
    post_options = []
    if policy.get("min_samples_map"):
        local = receipt.get("coverage_files", {})
        rule = _locked_path(
            root / local["rule"] if local else Path(policy["min_samples_map"]),
            policy["min_samples_map_sha256"],
        )
        samples = _locked_path(
            root / local["samples"] if local else Path(receipt["sample_manifest"]),
            receipt["sample_manifest_sha256"],
        )
        post_options = ["--samples", str(samples), "--min-samples-map", str(rule)]
    return panel, policy, post_options, _sha256(selection)


def _align_steps(
    cds,
    parents,
    pre,
    aligned,
    post,
    overrides,
    post_options,
    *,
    revision=False,
    settings=None,
    cache=None,
    core_policy=None,
    adaptive_policy=None,
    assembly_map=None,
    limits=None,
    checkpoints=None,
    hit_cache=_PROJECT_HIT_CACHE,
    guide=None,
    locus=None,
):
    """Execute the alignment stages for production, calibration, or locus revision."""
    settings = settings or {}
    pre_options = ["-i", cds, "-o", pre, *_argv(settings.get("align-pre", {}))]
    if locus:
        pre_options.extend(["--locus-evidence", locus["path"]])
    if settings.get("align-pre", {}).get("trim-method") == "homolog-blocks":
        prepared = Path(locus["prepared"]) if locus else cds.parent.parent.parent
        if (locus or cds.parent.parent.name == "orthogroups") and (
            prepared / "prepare.json"
        ).is_file():
            pre_options.extend(
                [
                    "--prepared",
                    prepared,
                    "--reference-cache",
                    pre.parents[2] / ".twig-reference-cache",
                ]
            )
        if settings["align-pre"].get("fragment-policy") in {
            "reviewed",
            "reviewed-short",
        }:
            if hit_cache is _PROJECT_HIT_CACHE:
                hit_cache = pre.parents[2] / ".twig-hit-cache"
            if hit_cache is not None:
                pre_options.extend(["--hit-cache", hit_cache])
    if revision and "trim-method" not in settings.get("align-pre", {}):
        pre_options.extend(["--trim-method", "macse"])
    if revision:
        pre_options.append("--keep")
        post_options = [*post_options, "--keep"]
    for flag, value in overrides.items():
        pre_options.extend(["--" + flag.replace("_", "-"), value])
    if parents:
        pre_options.extend(["--isoform-parent-map", parents])
    jobs = (
        ("align-pre", get_parser_align_pre, pre_options, pre, pre),
        (
            "align-cds",
            get_parser_align_cds,
            ["-i", pre, "-o", aligned, *_argv(settings.get("align-cds", {}))],
            aligned,
            aligned,
        ),
        (
            "align-post",
            get_parser_align_post,
            [
                "-i",
                aligned,
                "-o",
                post,
                *post_options,
                *_argv(settings.get("align-post", {})),
            ],
            post.with_suffix(".nt.fa"),
            post,
        ),
    )
    stages = {}
    prefix_key = ()
    for name, parser, options, expected, prefix in jobs:
        if name == "align-cds" and limits:
            from twig.seqlab.align_resolve import _complexity
            from twig.utils.provenance_schema import _atomic_json

            # Assess restored pretrim checkpoints as well as newly trimmed inputs.
            _, _, metrics = _complexity(pre, limits, settings.get("align-cds"))
            _atomic_json(Path(str(pre) + ".complexity.json"), metrics)
            if metrics["reasons"]:
                stages["complexity"] = dict(status="deferred", **metrics)
                break
        if checkpoints is not None:
            restored = checkpoints.restore(name, expected, prefix)
            if restored is not None:
                stages[name] = restored
                continue
        # Cache only within one family, keyed by every upstream scientific option.
        # Each consumer retains its own path and the original execution receipt.
        prefix_key += ((name, tuple(sorted(settings.get(name, {}).items()))),)
        configured = None
        if cache is not None and name == "align-post":
            # Coverage rules and sample metadata are fixed for this family worker.
            # Equivalent upstream engines may produce exactly the same NT rows.
            prefix_key = (
                name,
                _sha256(aligned),
                prefix_key[-1],
                tuple(map(str, post_options)),
            )
            # Only share the fixed arm of an adaptive comparison when the
            # raw rows and every active post-filter option agree.
            if adaptive_policy is not None:
                fixed = tuple(
                    (k, v) for k, v in prefix_key[2][1] if k != "adaptive-post"
                )
                key = (name, prefix_key[1], (name, fixed), prefix_key[3])
                if hit := cache.get(key):
                    source, receipt, products = hit
                    if receipt.get("manifest") and all(
                        path.is_file() and _sha256(path) == pin
                        for path, pin in products
                    ):
                        configured = (source, receipt, products)
                prefix_key += ("adaptive",)
            if prefix_key in cache:
                source, receipt, products = cache[prefix_key]
                if all(
                    path.is_file() and _sha256(path) == pin for path, pin in products
                ):
                    for path, _ in products:
                        (post.parent / path.name).symlink_to(
                            os.path.relpath(path, post.parent)
                        )
                    stages[name] = dict(
                        receipt,
                        reused_from=str(source),
                        source_seconds=receipt["seconds"],
                        seconds=0.0,
                    )
                    continue
                del cache[prefix_key]
        if cache is not None and prefix_key in cache:
            source, receipt = cache[prefix_key]
            if source.is_file():
                expected.symlink_to(os.path.relpath(source, expected.parent))
            stages[name] = dict(
                receipt,
                reused_from=str(source),
                source_seconds=receipt.get("source_seconds", receipt.get("seconds")),
                seconds=0.0,
            )
            if receipt["status"] != "completed":
                break
            continue
        if (
            name == "align-cds"
            and settings.get(name, {}).get("engine", "macse") != "macse"
            and settings.get("align-pre", {}).get("trim-method") == "homolog-blocks"
        ):
            options.extend(
                ["--pre-evidence", str(pre.resolve()) + ".homolog-blocks.json"]
            )
        # Load a backend only if neither a checkpoint nor a cached stage can serve it.
        module_name = name.replace("-", "_")
        operation = getattr(
            import_module(f".{module_name}", __package__), f"run_{module_name}"
        )
        if name == "align-post" and assembly_map and "--local-post" in options:
            operation = partial(operation, assembly_map=assembly_map)
        if name == "align-cds" and guide:
            operation = partial(operation, guide=guide)
        status = stages[name] = {}
        with _reuse_scope(
            cache if name == "align-cds" else None, expected.parent.name, status
        ):
            if name == "align-post" and adaptive_policy is not None:
                from twig.seqlab.adaptive_post import _adaptive_post

                status.update(
                    _adaptive_post(
                        operation,
                        parser,
                        options,
                        prefix,
                        cds,
                        adaptive_policy,
                        configured=configured,
                    )
                )
            else:
                status.update(_run_stage(operation, parser, options, expected, prefix))
        if (
            cache is not None
            and name == "align-post"
            and status["status"] == "completed"
        ):
            products = [expected, post.with_suffix(".aa.fa")]
            if adaptive_policy is not None:
                products.append(post.with_suffix(".adaptive.json"))
            if "--local-post" in options:
                products.append(post.with_suffix(".local-post.json"))
            if "--min-samples-map" in options:
                products.append(post.with_suffix(".coverage.json"))
            if all(path.is_file() for path in products):
                cache[prefix_key] = (
                    expected,
                    status,
                    [(path, _sha256(path)) for path in products],
                )
        if (
            name == "align-pre"
            and status["status"] == "completed"
            and not expected.stat().st_size
        ):
            # align-pre can legitimately export an empty FASTA with the
            # default of zero required copies. There is nothing to align.
            status.update(status="rejected", reason="no_sequences_after_pretrim")
        if (
            name == "align-pre"
            and status["status"] == "completed"
            and core_policy is not None
        ):
            from twig.seqlab.shared_core import _write_core

            _write_core(pre, core_policy)
        if checkpoints is not None:
            checkpoints.save(name, expected, prefix, status)
        if (
            cache is not None
            and name != "align-post"
            and status["status"] in {"completed", "rejected"}
        ):
            cache[prefix_key] = (expected, status)
        # Revision also accepts an empty intermediate as a terminal observation.
        if (
            revision
            and name != "align-post"
            and status["status"] == "completed"
            and not expected.read_text().strip()
        ):
            break
        if status["status"] != "completed":
            break
    if (
        settings.get("align-cds", {}).get("audit-frames")
        and stages.get("align-post", {}).get("status") == "completed"
    ):
        from twig.seqlab.frame_table import _write_frames

        # Per-profile metadata stays distinct even with identical shared FASTAs.
        stages["align-post"]["frames"] = _write_frames(pre, aligned, post)
    return stages
