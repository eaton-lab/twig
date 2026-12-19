"""Compare two post filters on a single fixed family alignment."""

import json
import shutil
from functools import partial
from pathlib import Path
from time import monotonic

from twig.locus.annotation import _unique_fasta
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.post_metrics import _codon_support, _informative_sites, _utility
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.stages import _run_stage


def _measure(rows, samples, policy):
    shared, occupancy = _codon_support(rows, samples, policy.get("assembly_map"))
    return dict(
        copies=len(rows),
        samples=len({_sample_assembly(name, policy) for name in rows}),
        nt_columns=len(next(iter(rows.values()))),
        callable_nt=sum(seq.upper().count(b) for seq in rows.values() for b in "ACGT"),
        informative_nt_sites=_informative_sites(rows),
        shared_codons=shared,
        assembly_codon_occupancy=occupancy,
    )


def _describe(receipt, prefix, samples, policy):
    """Audit the actual post snapshots, including removals before final masking."""
    status = receipt["status"]
    result = dict(**receipt, stages={}, coverage="unassessed", score=None)
    if status not in {"completed", "rejected"}:
        return result
    manifest = Path(receipt["manifest"])
    steps = result["stages"]
    previous = None
    for artifact in json.loads(manifest.read_bytes())["artifacts"]:
        role = artifact["role"]
        if role not in {
            "input",
            "user_selection",
            "edge_trim",
            "local_homology",
            "trimal",
            "min_overlap",
            "final_export",
        }:
            continue
        path = manifest.parent / artifact["path"]
        if digest_file(path) != artifact["sha256"]:
            raise TwigError(f"Changed post-filter evidence: {path}")
        metrics = _measure(dict(_unique_fasta(path)), samples, policy)
        if previous:
            metrics["lost"] = {
                k: previous[k] - metrics[k]
                for k in (
                    "copies",
                    "callable_nt",
                    "informative_nt_sites",
                    "shared_codons",
                )
            }
        steps[role] = previous = metrics
    if status == "completed":
        final = steps["final_export"]
        report = prefix.with_suffix(".coverage.json")
        if policy.get("min_samples_map"):
            result["coverage"] = json.loads(report.read_bytes())["coverage_status"]
        else:
            result["coverage"] = (
                "eligible"
                if final["samples"] >= policy["min_samples"]
                else "below_min_samples"
            )
        result["nt_sha256"] = digest_file(prefix.with_suffix(".nt.fa"))
        result["aa_sha256"] = digest_file(prefix.with_suffix(".aa.fa"))
        edge = steps["edge_trim"]["callable_nt"]
        result["half_or_more_lost_after_edges"] = (
            edge > 0 and 2 * final["callable_nt"] <= edge
        )
    return result


def _choose(trials):
    """Consider eligible exports first and keep configured filtering on ties."""
    eligible = {name: r for name, r in trials.items() if r["coverage"] == "eligible"}
    if not eligible:
        # Preserve a below-coverage alignment for inspection when possible.
        return next(
            (k for k, v in trials.items() if v["status"] == "completed"), "configured"
        )
    maximum = max(
        r["stages"]["final_export"]["shared_codons"] for r in eligible.values()
    )
    for r in eligible.values():
        final = r["stages"]["final_export"]
        r["score"] = round(
            _utility(
                final["shared_codons"], maximum, final["assembly_codon_occupancy"], 0.5
            ),
            8,
        )
    return max(eligible, key=lambda key: (eligible[key]["score"], key == "configured"))


def _local_trial(operation, parser, options, target, samples, policy, expanded, check):
    """Reapply all post constraints after removing only weak recovered intervals."""
    source = Path(expanded["manifest"])
    manifest = json.loads(source.read_bytes())
    configured = check["initial"] == "configured"
    role = "trimal" if configured else "edge_trim"
    (edge,) = [a for a in manifest["artifacts"] if a["role"] == role]
    mask = dict(
        sha256=edge["sha256"],
        width=expanded["stages"]["final_export"]["nt_columns"],
        intervals=[
            [b["start"], b["end"]] for b in check["blocks"] if b["status"] == "weak"
        ],
    )
    width = expanded["stages"][role]["nt_columns"]
    if check.get("scope") == "alignment":
        (previous,) = [a for a in manifest["artifacts"] if a["role"] == "final_export"]
        retained = source.parent / previous["path"]
        if digest_file(retained) != previous["sha256"]:
            raise TwigError("Changed alignment before local block check")
        mask["retained"] = [n.split()[0] for n, _ in _unique_fasta(retained)]
    if width != mask["width"]:
        from twig.seqlab.local_homology import _project_mask

        (final,) = [a for a in manifest["artifacts"] if a["role"] == "final_export"]
        for artifact in (edge, final):
            if digest_file(source.parent / artifact["path"]) != artifact["sha256"]:
                raise TwigError("Changed block projection evidence")
        _project_mask(mask, source.parent / edge["path"], source.parent / final["path"])
    args = list(options)
    args[args.index("-o") + 1] = target
    receipt = _run_stage(
        partial(operation, local_mask=mask),
        parser,
        args if configured else args + ["--skip-trimal"],
        target.with_suffix(".nt.fa"),
        target,
    )
    return _describe(receipt, target, samples, policy)


def _adaptive_post(operation, parser, options, prefix, cds, policy, *, configured=None):
    """Run independent post stages and publish the winner with matching evidence."""
    start = monotonic()
    samples = {name.split("__", 1)[0] for name, _ in _unique_fasta(cds)}
    trials = {}
    root = prefix.with_suffix(".candidates")
    selected = None
    extra = {}
    for name, flags in (("configured", []), ("skip-trimal", ["--skip-trimal"])):
        target = root / name / prefix.name
        args = list(options)
        args[args.index("-o") + 1] = target
        if name == "configured" and configured:
            source, cached, products = configured
            target.parent.mkdir(parents=True)
            # Keep the original provenance, including checksums on intermediate
            # coordinates. _describe verifies each stage before scoring it.
            for product, _ in products:
                shutil.copyfile(product, target.parent / product.name)
            prov = Path(cached["manifest"]).parent.parent
            shutil.copytree(prov, target.parent / prov.name)
            receipt = dict(
                cached,
                seconds=0.0,
                reused_from=str(source),
                source_seconds=cached["seconds"],
            )
        else:
            receipt = _run_stage(
                operation, parser, args + flags, target.with_suffix(".nt.fa"), target
            )
        trials[name] = _describe(receipt, target, samples, policy)
        # A tool failure cannot serve as evidence for preferring another filter.
        if receipt["status"] not in {"completed", "rejected"}:
            break
    else:
        selected = _choose(trials)
        # A terminal-only preview must preserve configured rejections and
        # coverage decisions even when the second trial scores higher.
        if policy.get("keep_configured"):
            extra["adaptive_preference"] = selected
            selected = "configured"
        full_scan = policy.get("check_alignment_blocks") or policy.get(
            "review_alignment_blocks"
        )
        if policy.get("homology_preview"):
            from twig.seqlab.homology_preview import _preview

            limits = parser().parse_args([str(option) for option in options])
            extra["local_homology"], preview = _preview(
                root, trials, selected, policy, limits, root / "local"
            )
            if preview:
                trials["local"] = preview
        elif policy.get("check_recovered_blocks") or full_scan:
            from twig.seqlab.local_homology import _check_alignment, _check_blocks

            assess = _check_alignment if full_scan else _check_blocks
            selected, extra["local_homology"] = assess(root, policy, trials, selected)
            check = extra["local_homology"]
            if check["status"] == "veto":
                local = trials["local"] = _local_trial(
                    operation,
                    parser,
                    options,
                    root / "local" / prefix.name,
                    samples,
                    policy,
                    trials[check["initial"]],
                    check,
                )
                if check.get("advisory") and local["status"] in {
                    "completed",
                    "rejected",
                }:
                    # Weak identity alone cannot distinguish saturation from
                    # nonhomology. Only publish this trial as a sensitivity input.
                    check["status"] = "advisory"
                    check["preview"] = (
                        "local" if local["coverage"] == "eligible" else None
                    )
                    if not check["preview"]:
                        check["reason"] = "local_ineligible"
                elif local["coverage"] == "eligible":
                    selected = "local"
                    check["status"] = "trimmed"
                elif local["status"] not in {"completed", "rejected"}:
                    selected = None
                    receipt = local
                    check["status"] = "failed"
                else:
                    check["reason"] = "local_ineligible"
    if selected:
        folder = root / selected
        # Keep the complete trial receipts separate. The canonical output must
        # include only the winner's provenance for review and coordinate lookup.
        shutil.copytree(folder, prefix.parent, dirs_exist_ok=True)
        receipt = trials[selected]
    _atomic_json(
        prefix.with_suffix(".adaptive.json"),
        dict(
            schema=1, selected=selected, shared_weight=0.5, candidates=trials, **extra
        ),
    )
    elapsed = round(monotonic() - start, 2)
    return dict(
        status=receipt["status"],
        error=receipt["error"],
        manifest=receipt["manifest"],
        seconds=elapsed,
        **(
            {
                "reused_configured": str(configured[0]),
                "source_seconds": round(elapsed + configured[1]["seconds"], 2),
            }
            if configured
            else {}
        ),
        selected=selected,
    )
