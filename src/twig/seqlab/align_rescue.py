"""Retry evidence-backed copies on the archived default alignment backbone."""

from __future__ import annotations

import csv
import json
import re
import shutil
from argparse import Namespace
from pathlib import Path
from subprocess import SubprocessError

from twig.cli.subcommands import (
    get_parser_align_cds,
    get_parser_align_post,
    get_parser_align_roles,
)
from twig.locus.annotation import _translate
from twig.seqlab.align_cds import (
    _profile_records,
    _verify_profile,
    _write_fasta_records,
    run_align_cds,
)
from twig.seqlab.align_post import _load_coverage, _retained_samples, run_align_post
from twig.seqlab.align_roles import _read_cds, _read_evidence, run_align_roles
from twig.seqlab.locus_rescue_review import _review_loci
from twig.seqlab.orthogroup_cds import _coverage_counts, _sha256
from twig.seqlab.profile_agreement import _concordant_profiles
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, provenance_workflow, record_event
from twig.utils.stages import _run_stage
from twig.utils.legacy import DictReader

_POST_FILTERS = (
    "exclude",
    "subsample",
    "edge_min_coverage",
    "edge_window_size",
    "trimal_algorithm",
    "trimal_res_overlap",
    "trimal_seq_overlap",
    "skip_trimal",
    "local_post",
    "min_pair_overlap",
    "min_retained_seqs",
    "min_retained_nt_length",
)


def _artifacts(manifest, role):
    return [row for row in manifest["artifacts"] if row["role"] == role]


def _snapshot(path: Path, manifest: dict, role: str) -> Path:
    entries = _artifacts(manifest, role)
    if len(entries) != 1:
        raise TwigError(f"{path}: expected one archived {role}")
    item = entries[0]
    artifact = path.parent / item["path"]
    if (
        not artifact.resolve().is_relative_to(path.parent.resolve())
        or not artifact.is_file()
        or _sha256(artifact) != item["sha256"]
    ):
        raise TwigError(f"Baseline evidence failed checksum verification: {artifact}")
    return artifact


def _baseline_manifest(baseline: Path, override: Path | None) -> tuple[Path, dict]:
    """Bind the current final FASTA to its raw input and filtering settings."""
    key = _sha256(baseline)
    prefix = baseline.with_name(baseline.name.removesuffix(".nt.fa"))
    paths = (
        [override]
        if override
        else sorted(Path(f"{prefix}.provenance").glob("*/manifest.json"))
    )
    matches = []
    signatures = set()
    for path in paths:
        try:
            manifest = json.loads(path.read_text())
            if (
                manifest.get("workflow") != "align_post"
                or manifest.get("status") != "completed"
            ):
                continue
            entries = _artifacts(manifest, "final_export")
            if len(entries) != 1 or entries[0]["sha256"] != key:
                continue
            parameters = manifest["parameters"]
            signatures.add(
                json.dumps(
                    {
                        "filters": {
                            name: parameters.get(name) for name in _POST_FILTERS
                        },
                        "inputs": {
                            role: [r["sha256"] for r in _artifacts(manifest, role)]
                            for role in (
                                "input",
                                "min_samples_map",
                                "coverage_samples",
                                "subsample_tree",
                            )
                        },
                    },
                    sort_keys=True,
                )
            )
            matches.append((path, manifest))
        except (ValueError, KeyError, TypeError) as error:
            raise TwigError(f"Invalid baseline manifest: {path}") from error
    if not matches:
        raise TwigError(
            "The baseline needs a completed align-post manifest matching the final FASTA checksum"
        )
    if len(signatures) > 1:
        raise TwigError(
            "Matching baseline runs have different inputs or settings. Supply --baseline-manifest"
        )
    path, manifest = matches[-1]
    _snapshot(path, manifest, "final_export")
    return path, manifest


def _policy(args, path, manifest):
    if bool(args.samples) != bool(args.min_samples_map):
        raise TwigError("Supply --min-samples-map and --samples together")
    if manifest["parameters"].get("min_samples_map"):
        coverage = _snapshot(path, manifest, "min_samples_map")
        samples = _snapshot(path, manifest, "coverage_samples")
        if args.samples and (
            _sha256(args.samples) != _sha256(samples)
            or _sha256(args.min_samples_map) != _sha256(coverage)
        ):
            raise TwigError(
                "Supplied coverage files differ from the recorded baseline coverage rules"
            )
    else:
        coverage, samples = args.min_samples_map, args.samples
    return (
        (coverage, samples, _load_coverage(coverage, samples))
        if coverage
        else (None, None, None)
    )


def _coverage(names, policy):
    if not policy:
        return {"status": "not_requested", "failed_groups": []}, set()
    roster, rules, inputs = policy
    present = _retained_samples(names, roster)
    observed, failed = _coverage_counts(present, rules)
    missing = set().union(*(rules[group][1] - present for group in failed))
    report = {
        "status": "below_min_samples" if failed else "eligible",
        "failed_groups": failed,
        "samples": sorted(present),
        "counts": observed,
        "inputs": inputs,
    }
    return report, missing


def _nominate(evidence, baseline, missing):
    return {
        name
        for name, row in evidence.items()
        if name not in baseline
        and row["homology_status"] == "supported"
        and row["model_status"] in {"intact", "partial", "disrupted"}
        and (
            name.partition("__")[0] in missing
            or row.get("placement_status") == "defer"
            or row["model_status"] in {"partial", "disrupted"}
        )
    }


def _role_inputs(args, out, evidence, nominations, decision):
    roles = out / "roles"
    # Keep the original evidence immutable and record why this run defers a copy.
    effective = out / "trial-evidence.tsv"
    fields = list(next(iter(evidence.values())))
    if "placement_status" not in fields:
        fields.append("placement_status")
    with effective.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(
            row | {"placement_status": "defer"} if name in nominations else row
            for name, row in evidence.items()
        )
    options = [
        "-i",
        args.input,
        "--pre",
        args.pre,
        "--isoform-parent-map",
        args.isoform_parent_map,
        "--evidence",
        effective,
        "-o",
        roles,
    ]
    if args.candidates:
        options.extend(["--candidates", args.candidates])
    decision["stages"]["align_roles"] = _run_stage(
        run_align_roles, get_parser_align_roles, options, roles / "roles.tsv", roles
    )
    if decision["stages"]["align_roles"]["status"] != "completed":
        raise TwigError("Alignment role assignment failed. See the trial provenance")
    with (roles / "roles.tsv").open(newline="") as stream:
        records = {r["sequence_id"]: r for r in DictReader(stream, delimiter="\t")}
    decision["role_table"] = str(roles / "roles.tsv")
    return {
        name: records[name]
        for name in sorted(nominations)
        if records[name]["addition_eligible"] == "True"
    }


def _project_trial(args, out, backbone, expanded, additions, decision):
    inserted = {
        name: {"added": "yes" if name in expanded else "no"} for name in additions
    }
    positions, _ = _verify_profile(backbone, additions, expanded, inserted, True)
    retained = [name for name in additions if name in expanded]
    projected = {
        name: "".join(expanded[name][p : p + 3] for p in positions) for name in retained
    }
    decisions = decision["placement"]
    for name, original in additions.items():
        translation = _translate(original).removesuffix("*")
        checkable = (
            len(original) % 3 == 0
            and "*" not in translation
            and "X" not in translation
            and bool(translation)
        )
        decisions[name] = {
            "status": "requires_locus_placement_review"
            if name in retained
            else "excluded_by_macse"
        }
        if (
            name in retained
            and checkable
            and decision["admitted"][name]["role"] != "defer_low"
        ):
            decisions[name] = {"status": "independent_placement_unavailable"}
    peptides = {
        name: _translate(additions[name]).removesuffix("*")
        for name in sorted(retained)
        if decisions[name]["status"] == "independent_placement_unavailable"
    }
    tool = str(args.mafft.resolve()) if args.mafft else shutil.which("mafft")
    if peptides and not tool:
        decision["placement_error"] = "MAFFT executable was not found"
    if peptides and tool:
        work = out / "placement"
        work.mkdir()
        try:
            agreed_rows, metrics = _concordant_profiles(
                tool, work, backbone, expanded, positions, peptides
            )
        except (TwigError, ValueError, OSError, SubprocessError) as error:
            # Keep the MACSE evidence even if the independent tool cannot verify it.
            decision["placement_error"] = str(error)
        else:
            projected.update(agreed_rows)
            for name, record in metrics.items():
                supported = (
                    record["agree"] >= 30
                    and 5 * record["agree"] >= 4 * record["both_placed"]
                )
                decisions[name] = record | {
                    "status": "concordant" if supported else "insufficient_agreement"
                }
    return backbone | {
        name: seq for name, seq in projected.items() if set(seq) & set("ACGT")
    }


def _report(out, decision, baseline, original, supplemental, final, evidence):
    added = sorted(final.keys() - baseline.keys())
    lost = sorted(baseline.keys() - final.keys()) if final else None
    decision.update(retained_additions=added, lost_baseline_copies=lost)
    names = sorted(
        original.keys() | supplemental.keys() | baseline.keys() | final.keys()
    )
    with (out / "copies.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "sequence_id",
                "baseline_retained",
                "nominated",
                "role",
                "model_status",
                "homology_status",
                "evidence_reference",
                "placement_status",
                "trial_retained",
            ]
        )
        for name in names:
            writer.writerow(
                [
                    name,
                    name in baseline,
                    name in decision["nominations"],
                    decision["admitted"].get(name, {}).get("role", ""),
                    evidence.get(name, {}).get("model_status", ""),
                    evidence.get(name, {}).get("homology_status", ""),
                    evidence.get(name, {}).get("evidence_reference", ""),
                    decision["placement"].get(name, {}).get("status", ""),
                    name in final if final else "",
                ]
            )
    note = out / "decision.json"
    note.write_text(json.dumps(decision, indent=2) + "\n")
    capture_artifact(note, "rescue_decision")
    capture_artifact(out / "copies.tsv", "rescue_copy_decisions")
    record_event(
        "alignment_rescue",
        "decision",
        status=decision["status"],
        baseline=str(decision["baseline"]),
    )


def _run_trial(
    args,
    out,
    archived,
    manifest_path,
    manifest,
    coverage,
    samples,
    policy,
    baseline,
    original,
    supplemental,
    evidence,
    decision,
):
    nominations = set(decision["nominations"])
    if not nominations:
        decision["status"] = (
            "no_supported_retry"
            if decision["baseline_coverage"]["failed_groups"]
            else "keep_default"
        )
        return {}
    admitted = _role_inputs(args, out, evidence, nominations, decision)
    decision["admitted"] = admitted
    if not admitted:
        decision["status"] = "no_supported_retry"
        return {}
    backbone = _profile_records(archived, aligned=True)
    sources = original | supplemental
    additions = {name: sources[name] for name in admitted}
    # A post-filtered copy may still be present in the raw alignment. Remove
    # only that nominated row and any codons now wholly gaps across the core.
    backbone = {name: seq for name, seq in backbone.items() if name not in additions}
    width = len(next(iter(backbone.values())))
    offsets = [
        i
        for i in range(0, width, 3)
        if any(s[i : i + 3] != "---" for s in backbone.values())
    ]
    backbone = {
        name: "".join(seq[i : i + 3] for i in offsets) for name, seq in backbone.items()
    }
    backbone_path = _write_fasta_records(
        list(backbone.items()), out / "backbone.raw.nt.fa"
    )
    add_path = _write_fasta_records(list(additions.items()), out / "additions.cds.fa")
    profile = out / "expanded.raw.nt.fa"
    options = [
        "-i",
        add_path,
        "--backbone",
        backbone_path,
        "--allow-backbone-insertions",
        "-o",
        profile,
    ]
    low = [name for name, role in admitted.items() if role["role"] == "defer_low"]
    if low:
        flags = out / "less-reliable.regex"
        flags.write_text("".join(f"^{re.escape(name)}$\n" for name in low))
        options.extend(["--seq-lr", flags])
    result = _run_stage(run_align_cds, get_parser_align_cds, options, profile, profile)
    decision["stages"]["align_cds"] = result
    if result["status"] != "completed":
        raise TwigError("Profile alignment failed. See the trial provenance")
    expanded = _profile_records(profile, aligned=True)
    projected = _project_trial(args, out, backbone, expanded, additions, decision)
    if projected.keys() == backbone.keys():
        decision["status"] = "no_projected_additions"
        return {}
    projection = _write_fasta_records(
        list(projected.items()), out / "projected.raw.nt.fa"
    )
    prefix = out / "alternative"
    output = prefix.with_suffix(".nt.fa")
    post_options = ["-i", projection, "-o", prefix]
    if policy:
        post_options.extend(["--samples", samples, "--min-samples-map", coverage])

    def baseline_post_settings(post_args):
        recorded = manifest["parameters"]
        for field in _POST_FILTERS:
            if field in recorded:
                setattr(post_args, field, recorded[field])
        if recorded.get("subsample_tree"):
            post_args.subsample_tree = _snapshot(
                manifest_path, manifest, "subsample_tree"
            )
        run_align_post(post_args)

    result = _run_stage(
        baseline_post_settings, get_parser_align_post, post_options, output, prefix
    )
    decision["stages"]["align_post"] = result
    if result["status"] == "rejected":
        decision["status"] = "trial_rejected_by_postfilter"
        return {}
    if result["status"] != "completed":
        raise TwigError("Post-alignment filtering failed. See the trial provenance")
    final = _profile_records(output, aligned=True)
    if final.keys() - projected.keys():
        raise TwigError("Postfilter added unexpected copies")
    trial_coverage, _ = _coverage(final, policy)
    added = final.keys() - baseline.keys()
    # Pre-existing raw rows may pass after refiltering. They were not nominated
    # rescue additions and need separate review before recommending this trial.
    preserved = baseline.keys() <= final.keys()
    verified = bool(added) and all(
        decision["placement"].get(n, {}).get("status") == "concordant" for n in added
    )
    decision.update(
        alternative=str(output),
        alternative_sha256=_sha256(output),
        alternative_coverage=trial_coverage,
    )
    decision["criteria"] = dict(
        baseline_copies_preserved=preserved,
        coverage_passes=not trial_coverage["failed_groups"],
        additions_independently_placed=verified,
    )
    decision["status"] = (
        "alternative_ready_for_review"
        if all(decision["criteria"].values())
        else "hold_alternative"
    )
    return final


@provenance_workflow
def run_align_rescue(args: Namespace) -> None:
    """Test nominated copies using the exact raw backbone and baseline filters.

    Args
    ----
    args : argparse.Namespace
        Prepared CDS, pretrim and parent evidence, a completed align-post
        output, optional candidate evidence and coverage, and a new trial path.

    Returns
    -------
    None
        Writes trial evidence, per-copy decisions, and any separate alternative.

    Raises
    ------
    TwigError
        If baseline evidence, inputs, or a required alignment stage fails.
    OSError
        If paths cannot be read or output cannot be written.
    """
    args.outpath.mkdir(parents=True, exist_ok=False)
    out = args.outpath.resolve()
    manifest_path, manifest = _baseline_manifest(args.baseline, args.baseline_manifest)
    archived = _snapshot(manifest_path, manifest, "input")
    baseline = _profile_records(args.baseline, aligned=True)
    raw = _profile_records(archived, aligned=True)
    if baseline.keys() - raw.keys():
        raise TwigError(
            "Baseline contains copies absent from the archived raw backbone"
        )
    coverage, samples, policy = _policy(args, manifest_path, manifest)
    original = _read_cds(args.input)
    supplemental = _read_cds(args.candidates) if args.candidates else {}
    if original.keys() & supplemental.keys() or raw.keys() - original.keys():
        raise TwigError(
            "Prepared, raw backbone and supplemental candidate IDs disagree"
        )
    evidence = (
        _read_evidence(args.evidence, original | supplemental) if args.evidence else {}
    )
    baseline_coverage, missing = _coverage(baseline, policy)
    nominations = _nominate(evidence, baseline, missing)
    if nominations or args.review_all_loci:
        pretrimmed = _read_cds(args.pre)
        remove_markers = str.maketrans("", "", "-!")
        if any(
            seq.translate(remove_markers) != pretrimmed.get(name)
            for name, seq in raw.items()
        ):
            raise TwigError(
                "The pretrimmed CDSs do not match the archived raw backbone"
            )
    for tag, path in (
        ("baseline_manifest", manifest_path),
        ("baseline_final", args.baseline),
        ("baseline_raw", archived),
        ("source_evidence", args.evidence),
    ):
        if path:
            capture_artifact(path, tag)
    decision = dict(
        baseline=str(args.baseline.resolve()),
        baseline_sha256=_sha256(args.baseline),
        baseline_manifest=str(manifest_path.resolve()),
        raw_backbone_sha256=_sha256(archived),
        baseline_coverage=baseline_coverage,
        missing_samples=sorted(missing),
        nominations=sorted(nominations),
        admitted={},
        placement={},
        stages={},
        alternative=None,
    )

    def trial(work, names):
        record = dict(
            decision, nominations=sorted(names), stages={}, placement={}, admitted={}
        )
        final = {}
        try:
            final = _run_trial(
                args,
                work,
                archived,
                manifest_path,
                manifest,
                coverage,
                samples,
                policy,
                baseline,
                original,
                supplemental,
                evidence,
                record,
            )
        except (TwigError, OSError, ValueError) as error:
            record.update(status="trial_failed", error=str(error))
            raise
        finally:
            _report(work, record, baseline, original, supplemental, final, evidence)
        return record, final

    if args.review_all_loci:
        capture_artifact(args.isoform_parent_map, "review_parent_map")
        _review_loci(
            args,
            out,
            baseline,
            raw,
            pretrimmed,
            original,
            supplemental,
            evidence,
            manifest_path,
            trial,
        )
        print(f"Locus review: {out / 'loci.tsv'}")
    else:
        result, _ = trial(out, nominations)
        print(f"{result['status']}: {out / 'decision.json'}")
