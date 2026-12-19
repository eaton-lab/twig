"""Provenance-linked contextual validation with immutable local-search caching."""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

from twig.locus.annotation import _fasta
from twig.locus.bundles import _completed_bundle
from twig.locus.cache import _cached_stage
from twig.locus.context import (
    CONTEXT_RULE_VERSION,
    _features,
    compare_locus_contexts,
    evaluate_locus_context,
    lift_window_alignment,
)
from twig.locus.homolog_recover import (
    _attach_genome_evidence,
    _command,
    _reference_records,
)
from twig.locus.locus_validate import _identity
from twig.locus.miniprot import _parse_miniprot
from twig.locus.read_evidence import (
    READ_FLAGS,
    _attach_read_evidence,
    _load_read_evidence,
    _read_flags,
    _retain_inherited_read_evidence,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file

WORKFLOW_RULE = "contextual-cli-1"


def _jsonl(path, records):
    with path.open("w") as stream:
        for record in records:
            stream.write(json.dumps(record, allow_nan=False) + "\n")


def _inputs(path):
    """Resolve paths and require explicit case/model/family and reference identities."""
    data = json.loads(path.read_text())
    if (
        data.get("schema_version") != 1
        or not isinstance(data.get("cases"), list)
        or not data["cases"]
    ):
        raise TwigError("Context manifest requires schema_version=1 and nonempty cases")
    if not isinstance(data.get("references"), list):
        raise TwigError("Context manifest requires an explicit references array")
    for collection, keys, paths, identity in [
        (
            data["cases"],
            ("case_id", "family_id", "validation_run", "source_model_id"),
            ("validation_run",),
            "case_id",
        ),
        (
            data["references"],
            (
                "reference_id",
                "family_id",
                "sample_id",
                "assembly_release",
                "annotation_release",
                "protein_fasta",
                "protein_id",
                "validation_run",
                "source_model_id",
            ),
            ("protein_fasta", "validation_run"),
            "reference_id",
        ),
    ]:
        seen = set()
        for row in collection:
            if (
                not isinstance(row, dict)
                or any(not isinstance(row.get(k), str) or not row[k] for k in keys)
                or row[identity] in seen
            ):
                raise TwigError(
                    f"Require unique {identity} and explicit identities: {keys}"
                )
            seen.add(row[identity])
            for key in paths:
                row[key] = str((path.parent / row[key]).resolve())
    families = {c["family_id"] for c in data["cases"]}
    if any(r["family_id"] not in families for r in data["references"]):
        raise TwigError("Reference family is not requested by a case")
    attachments = data.setdefault("supporting_evidence", [])
    if not isinstance(attachments, list):
        raise TwigError("supporting_evidence must be an array")
    for row in attachments:
        if (
            not isinstance(row, dict)
            or not all(
                isinstance(row.get(k), str) and row[k]
                for k in ("path", "sha256", "role")
            )
            or len(row["sha256"]) != 64
            or set(row["sha256"]) - set("0123456789abcdef")
        ):
            raise TwigError("Supporting evidence requires path, SHA256, and role")
        row["path"] = str((path.parent / row["path"]).resolve())
    return data


def _variants(args):
    if args.sensitivity:
        if (
            args.flank != 10000
            or args.splice_model != 1
            or args.frameshift_penalty is not None
        ):
            raise TwigError(
                "--sensitivity uses fixed benchmark settings; omit individual setting overrides"
            )
        return [
            {
                "name": "local_2kb",
                "flank": 2000,
                "splice_model": 1,
                "frameshift_penalty": None,
            },
            {
                "name": "local_10kb",
                "flank": 10000,
                "splice_model": 1,
                "frameshift_penalty": None,
            },
            {
                "name": "local_20kb",
                "flank": 20000,
                "splice_model": 1,
                "frameshift_penalty": None,
            },
            {
                "name": "local_10kb_splice0",
                "flank": 10000,
                "splice_model": 0,
                "frameshift_penalty": None,
            },
            {
                "name": "local_10kb_frameshift12",
                "flank": 10000,
                "splice_model": 1,
                "frameshift_penalty": 12,
            },
        ]
    return [
        {
            "name": "default",
            "flank": args.flank,
            "splice_model": args.splice_model,
            "frameshift_penalty": args.frameshift_penalty,
        }
    ]


def _originals(cases, run, retain):
    """Select version-scoped models and bind their assemblies to baseline locks."""
    groups = defaultdict(list)
    for case in cases:
        groups[case["validation_run"]].append(case)
    result, locks = {}, {}
    for path, requested in groups.items():
        root, manifest = _completed_bundle(path, "locus-validate")
        run.manifest["parent_run_ids"].append(manifest["run_id"])
        for name in ("manifest.json", "inputs.lock.json", "loci.jsonl"):
            retain(root / name, "original_validation_" + name, name != "loci.jsonl")
        locked = json.loads((root / "inputs.lock.json").read_text())["samples"]
        wanted = {c["source_model_id"] for c in requested}
        records = {}
        with (root / "loci.jsonl").open() as stream:
            for line in stream:
                record = json.loads(line)
                key = record["entity"]["model_id"]
                if key in wanted:
                    if key in records:
                        raise TwigError("Duplicate baseline model identity")
                    records[key] = record
        for case in requested:
            record = records.get(case["source_model_id"])
            if record is None:
                raise TwigError(f"Unknown original source model: {case['case_id']}")
            entity = record["entity"]
            matched = [
                row
                for row in locked
                if all(
                    row.get(k) == entity.get(k)
                    for k in ("sample_id", "assembly_release", "annotation_release")
                )
            ]
            if len(matched) != 1 or any(
                matched[0]["sources"][role]["sha256"] != entity[field]
                for role, field in (("genome", "assembly_id"), ("gff", "annotation_id"))
            ):
                raise TwigError(
                    "Original model differs from its locked assembly/annotation"
                )
            result[case["case_id"]] = record
            locks[case["case_id"]] = matched[0]
    return result, locks


def _windows(cases, originals, locks, flank, retain):
    """Read each genome once, preserving case, clipping, and missing-coordinate states."""
    groups, windows, problems = defaultdict(list), {}, {}
    for case in cases:
        cid = case["case_id"]
        original, lock = originals[cid], locks[cid]
        if lock.get("genetic_code") != 1 or lock.get("compartment") != "nuclear":
            problems[cid] = "unsupported_genetic_code_or_compartment"
            continue
        try:
            fs = _features(original["features"])
        except TwigError as exc:
            problems[cid] = "invalid_original_coordinates: " + str(exc)
            continue
        if not fs:
            problems[cid] = "missing_original_coordinates"
            continue
        genome = Path(lock["sources"]["genome"]["source_path"])
        groups[genome].append((case, fs))
    for genome, requested in groups.items():
        if not genome.is_file():
            for case, _ in requested:
                problems[case["case_id"]] = "missing_genome"
            continue
        retain(genome, "target_genome", False)
        checksum = digest_file(genome)
        bycontig = defaultdict(list)
        for case, fs in requested:
            if checksum != originals[case["case_id"]]["entity"]["assembly_id"]:
                raise TwigError(
                    "Target genome checksum changed since baseline validation"
                )
            bycontig[fs[0]["contig"]].append((case, fs))
        seen = set()
        for header, seq in _fasta(genome, preserve_case=True):
            contig = header.split()[0]
            if contig in seen:
                raise TwigError("Duplicate target genome contig ID")
            seen.add(contig)
            for case, fs in bycontig.get(contig, []):
                a, b = min(f["start"] for f in fs), max(f["end"] for f in fs)
                cid = case["case_id"]
                if b > len(seq):
                    problems[cid] = "original_coordinates_outside_contig"
                    continue
                start, end = max(0, a - flank), min(len(seq), b + flank)
                windows[cid] = {
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "contig_length": len(seq),
                    "sequence": seq[start:end],
                }
        for case, fs in requested:
            if fs[0]["contig"] not in seen:
                problems[case["case_id"]] = "original_contig_missing"
    return windows, problems


def _recover(
    case, original, window, refs, variant, args, backend, code_hashes, run, retain
):
    """Cache raw alignments only; always recompute context from retained evidence."""
    fs = original["features"]
    a, b = min(f["start"] for f in fs), max(f["end"] for f in fs)
    start, end = (
        max(0, a - variant["flank"]),
        min(window["contig_length"], b + variant["flank"]),
    )
    sequence = window["sequence"][start - window["start"] : end - window["start"]]
    query = "".join(f">{q}\n{r['sequence']}\n" for q, r in sorted(refs.items()))
    options = [
        "--gff",
        "--aln",
        "-t",
        str(args.threads),
        "-j",
        str(variant["splice_model"]),
        "-N",
        "100",
        "-p",
        "0.5",
        "--outn=100",
        "--outs=0.5",
        "--outc=0.1",
    ]
    if variant["frameshift_penalty"] is not None:
        options.extend(["-F", str(variant["frameshift_penalty"])])
    metadata = {
        "contig": window["contig"],
        "start": start,
        "end": end,
        "contig_length": window["contig_length"],
        "left_flank_clipped": a - variant["flank"] < 0,
        "right_flank_clipped": b + variant["flank"] > window["contig_length"],
        "coordinate_space": "genome_0based_half_open",
        "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
    }
    payload = {
        "stage": "context-window-1",
        "original_entity": original["entity"],
        "window": metadata,
        "query_sha256": hashlib.sha256(query.encode()).hexdigest(),
        "reference_identities": [
            {
                k: r[k]
                for k in ("reference_id", "family_id", "sample_id", "source_model_id")
            }
            for _, r in sorted(refs.items())
        ],
        "backend": backend,
        "options": options,
        "code_sha256": code_hashes,
    }
    attempts = []

    def produce(directory):
        attempts.append(directory)
        (directory / "window.fa").write_text(">window\n" + sequence + "\n")
        (directory / "queries.fa").write_text(query)
        _command(
            [
                backend["path"],
                *options,
                str(directory / "window.fa"),
                str(directory / "queries.fa"),
            ],
            directory,
            "alignments.gff",
            args.timeout,
        )
        models = _parse_miniprot(directory / "alignments.gff", refs)
        _attach_genome_evidence(directory / "window.fa", models, variant["flank"])
        for model in models:
            model.update(
                assembly_id=original["entity"]["assembly_id"],
                sample_id=original["entity"]["sample_id"],
                reference_id=refs[model["query_id"]]["reference_id"],
                candidate_id="cache-validation",
            )
        # Invalid coordinates/CIGAR must not become a successful cached result.
        checked = [lift_window_alignment(m, metadata) for m in models]
        evaluate_locus_context(
            original, checked, {r["reference_id"]: r for r in refs.values()}
        )

    outputs = [
        "window.fa",
        "queries.fa",
        "alignments.gff",
        "command.json",
        "stderr.log",
    ]
    cache_root = (
        args.cache_dir if args.cache_mode != "off" else run.root / "private-cache"
    )
    try:
        directory, cache = _cached_stage(
            cache_root,
            "context-window",
            payload,
            outputs,
            produce,
            run.run_id,
            args.cache_mode,
        )
    except Exception:
        for attempt in attempts:
            for path in attempt.iterdir():
                if path.is_file():
                    retain(path, "failed_window_search_" + path.name)
        raise
    aids = [
        retain(directory / name, "window_search_" + name)
        for name in [*outputs, "complete.json"]
    ]
    models = _parse_miniprot(directory / "alignments.gff", refs)
    _attach_genome_evidence(directory / "window.fa", models, variant["flank"])
    candidates = []
    for model in models:
        model = lift_window_alignment(model, metadata)
        model.update(
            case_id=case["case_id"],
            family_id=case["family_id"],
            sample_id=original["entity"]["sample_id"],
            assembly_id=original["entity"]["assembly_id"],
            assembly_release=original["entity"]["assembly_release"],
            annotation_release=original["entity"]["annotation_release"],
            reference_id=refs[model["query_id"]]["reference_id"],
            variant=variant["name"],
            model_origin="inferred_miniprot_alignment",
            biological_classification=None,
            analysis_eligibility="not_evaluated",
            annotation_check="original_model_overlap_only",
            overlapping_annotation_models=[],
        )
        model["candidate_id"] = _identity(
            [
                case["case_id"],
                cache["key"],
                model["backend_model_id"],
                model["location"],
                model["protein_cigar"],
            ]
        )
        candidates.append(model)
    return candidates, cache, metadata, aids


def run_locus_context(args) -> Path:
    """Recover local homolog evidence and write report-only contextual validation.

    Args
    ----
    args : argparse.Namespace
        Contextual locus-validate arguments, including a case/reference manifest,
        cache settings, backend, resource limits, and optional sensitivity panel.

    Returns
    -------
    Path
        Immutable completed evidence run. Planning runs do not publish latest.

    Raises
    ------
    TwigError
        If inputs are inconsistent or any backend/context operation fails.
        Failed runs retain attempts and never replace a successful latest pointer.
    OSError
        If evidence cannot be read or retained.
    ValueError
        If input JSON or backend fields are malformed.
    """
    parameters = {
        k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()
    }
    parameters.update(
        rule_version=WORKFLOW_RULE,
        context_rule=CONTEXT_RULE_VERSION,
        sequence_eligibility="unchanged",
    )
    run = EvidenceRun(args.outdir, "locus-context", parameters)
    sources = {}

    def retain(path, role, copy=True):
        path = Path(path).resolve()
        if str(path) not in sources:
            aid = run.artifact(path, role, retain=copy)
            sources[str(path)] = {
                "artifact_id": aid,
                "sha256": run.manifest["artifacts"][-1]["sha256"],
            }
        return sources[str(path)]["artifact_id"]

    try:
        if (
            args.threads < 1
            or args.timeout < 1
            or args.flank < 0
            or (args.frameshift_penalty is not None and args.frameshift_penalty < 0)
        ):
            raise TwigError("Invalid contextual resource or alignment setting")
        if args.cache_mode != "off" and args.cache_dir is None:
            raise TwigError(
                "Contextual validation requires --cache-dir, or --cache-mode off"
            )
        variants = _variants(args)
        manifest_aid = retain(args.manifest, "input_manifest")
        data = _inputs(args.manifest.resolve())
        originals, locks = _originals(data["cases"], run, retain)
        cases = data["cases"]
        if args.samples != "all":
            retain(Path(args.samples), "assembly_selection")
            selected = set(Path(args.samples).read_text().split())
            known = {r["entity"]["sample_id"] for r in originals.values()}
            if not selected or selected - known:
                raise TwigError("Invalid contextual assembly selection")
            cases = [
                c
                for c in cases
                if originals[c["case_id"]]["entity"]["sample_id"] in selected
            ]
        for attachment in data["supporting_evidence"]:
            path = Path(attachment["path"])
            retain(path, "supporting_" + attachment["role"])
            if digest_file(path) != attachment["sha256"]:
                raise TwigError("Supporting evidence checksum mismatch")
        if args.dry_run:
            (run.root / "dry-run.json").write_text(
                json.dumps(
                    {
                        "cases": cases,
                        "variants": variants,
                        "baseline_bundles_verified": True,
                        "genomes_and_references_verified": False,
                    },
                    indent=2,
                )
                + "\n"
            )
            retain(run.root / "dry-run.json", "output_dry-run.json", False)
            run.finish("completed", publish=False)
            return run.root
        retain(Path(__file__).with_name("read_evidence.py"), "implementation_source")
        reviews = _load_read_evidence(getattr(args, "read_evidence", None), run)
        _retain_inherited_read_evidence([originals[c["case_id"]] for c in cases], run)
        _attach_read_evidence([originals[c["case_id"]] for c in cases], reviews)
        code = {
            name: digest_file(Path(__file__).with_name(name))
            for name in (
                "locus_context.py",
                "context.py",
                "annotation.py",
                "miniprot.py",
                "cache.py",
                "homolog_recover.py",
            )
        }
        for name in code:
            retain(Path(__file__).with_name(name), "implementation_source")
        requested_families = {c["family_id"] for c in cases}
        references, decisions = _reference_records(
            [r for r in data["references"] if r["family_id"] in requested_families],
            run,
            retain,
        )
        ref_by_id = {r["reference_id"]: r for r in references.values()}
        bycase = {}
        for case in cases:
            cid = case["case_id"]
            bycase[cid] = {
                q: r
                for q, r in references.items()
                if r["family_id"] == case["family_id"]
                and r["sample_id"] != originals[cid]["entity"]["sample_id"]
            }
        windows, problems = _windows(
            cases, originals, locks, max(v["flank"] for v in variants), retain
        )
        backend = None
        if any(bycase[c["case_id"]] and c["case_id"] not in problems for c in cases):
            executable = shutil.which(str(args.miniprot))
            if not executable:
                raise TwigError("miniprot is unavailable; supply --miniprot PATH")
            executable = str(Path(executable).resolve())
            retain(Path(executable), "backend_executable", False)
            version = subprocess.run(
                [executable, "--version"],
                capture_output=True,
                text=True,
                check=True,
                timeout=30,
            )
            help_result = subprocess.run(
                [executable, "--help"], capture_output=True, text=True, timeout=30
            )
            (run.root / "backend-help.txt").write_text(
                help_result.stdout + help_result.stderr
            )
            retain(run.root / "backend-help.txt", "output_backend-help.txt", False)
            backend = {
                "path": executable,
                "version": version.stdout.strip(),
                "sha256": digest_file(Path(executable)),
            }
        originals_out = [
            {
                "case": c,
                "record": originals[c["case_id"]],
                "locked_inputs": locks[c["case_id"]],
            }
            for c in cases
        ]
        _jsonl(run.root / "originals.jsonl", originals_out)
        original_aid = retain(
            run.root / "originals.jsonl", "output_originals.jsonl", False
        )
        _jsonl(run.root / "references.jsonl", decisions)
        refs_aid = retain(
            run.root / "references.jsonl", "output_references.jsonl", False
        )
        requests, contexts, all_candidates, comparisons, failures = [], [], [], [], []
        # Serial searches make --threads a total budget, not a multiplier per case.
        for case in cases:
            cid = case["case_id"]
            original, independent = originals[cid], bycase[cid]
            case_contexts = {}
            for variant in variants:
                request = {
                    **case,
                    "sample_id": original["entity"]["sample_id"],
                    "variant": variant["name"],
                    "original_cds_id": original["cds_id"],
                    "original_protein_id": original["protein_id"],
                    "source_sequence_id": original["source_sequence_id"],
                    "baseline_pair_consistency": original["pair_consistency"],
                    "baseline_extraction_consistency": original[
                        "extraction_consistency"
                    ],
                    "baseline_model_integrity": original["model_integrity"],
                    "alignment_participation": "not_linked",
                    "selected_reference_ids": sorted(
                        r["reference_id"] for r in independent.values()
                    ),
                    "excluded_self_reference_ids": sorted(
                        r["reference_id"]
                        for r in references.values()
                        if r["family_id"] == case["family_id"]
                        and r["sample_id"] == original["entity"]["sample_id"]
                    ),
                    "analysis_eligibility": "unchanged",
                    "candidate_count": 0,
                }
                issue = problems.get(cid) or (
                    "no_eligible_nonself_references" if not independent else None
                )
                if issue:
                    request.update(status="not_assessable", reason=issue)
                    requests.append(request)
                    run.event(
                        "contextual",
                        "not_assessable",
                        original["entity"],
                        request,
                        [manifest_aid, original_aid, refs_aid],
                    )
                    contexts.append(
                        {
                            "case_id": cid,
                            "variant": variant["name"],
                            "status": "not_assessable",
                            "reason": issue,
                            "context": None,
                        }
                    )
                    continue
                try:
                    models, cache, metadata, aids = _recover(
                        case,
                        original,
                        windows[cid],
                        independent,
                        variant,
                        args,
                        backend,
                        code,
                        run,
                        retain,
                    )
                    result = evaluate_locus_context(original, models, ref_by_id)
                    case_contexts[variant["name"]] = result
                    status = "candidates_found" if models else "not_recovered"
                    request.update(
                        status=status,
                        candidate_count=len(models),
                        search_cache=cache,
                        search_window=metadata,
                    )
                    event_id = run.event(
                        "contextual",
                        "observe",
                        original["entity"],
                        {
                            **request,
                            "context_rule": CONTEXT_RULE_VERSION,
                            "priority_interior_lesions": result[
                                "priority_interior_lesions"
                            ],
                            "uncertainty_flags": result["uncertainty_flags"],
                        },
                        [manifest_aid, original_aid, refs_aid, *aids],
                    )
                    all_candidates.extend(models)
                    contexts.append(
                        {
                            "case_id": cid,
                            "family_id": case["family_id"],
                            "variant": variant["name"],
                            "status": status,
                            "observation_event_id": event_id,
                            "context": result,
                        }
                    )
                except Exception as exc:
                    request.update(
                        status="failed", reason=f"{type(exc).__name__}: {exc}"
                    )
                    failures.append(request)
                    contexts.append(
                        {
                            "case_id": cid,
                            "variant": variant["name"],
                            "status": "failed",
                            "reason": request["reason"],
                            "context": None,
                        }
                    )
                    run.event(
                        "contextual",
                        "failed",
                        original["entity"],
                        request,
                        [manifest_aid, original_aid, refs_aid],
                    )
                requests.append(request)
            # Missing or failed settings must not silently disappear from a
            # sensitivity comparison and make the remaining evidence look stable.
            if len(case_contexts) == len(variants):
                comparison = compare_locus_contexts(case_contexts)
                comparisons.append(
                    {"case_id": cid, "status": "assessed", "comparison": comparison}
                )
            else:
                comparisons.append(
                    {
                        "case_id": cid,
                        "status": "not_assessable",
                        "comparison": None,
                        "reason": "one_or_more_settings_unassessable_or_failed",
                        "planned_variants": [v["name"] for v in variants],
                    }
                )
        _jsonl(run.root / "requests.jsonl", requests)
        _jsonl(run.root / "candidates.jsonl", all_candidates)
        _jsonl(run.root / "contexts.jsonl", contexts)
        _jsonl(run.root / "sensitivity.jsonl", comparisons)
        fields = [
            "case_id",
            "family_id",
            "sample_id",
            "source_model_id",
            "source_sequence_id",
            "original_cds_id",
            "original_protein_id",
            "variant",
            "status",
            "reason",
            "baseline_pair_consistency",
            "baseline_extraction_consistency",
            "baseline_model_integrity",
            "alignment_participation",
            "analysis_eligibility",
            "candidate_count",
            "priority_interior_lesions",
            "uncertainty_flags",
            *READ_FLAGS,
        ]
        with (run.root / "summary.tsv").open("w") as stream:
            writer = csv.DictWriter(
                stream, fieldnames=fields, extrasaction="ignore", delimiter="\t"
            )
            writer.writeheader()
            for request, context in zip(requests, contexts):
                details = context["context"] or {}
                writer.writerow(
                    {
                        **request,
                        **_read_flags(originals[request["case_id"]]),
                        "priority_interior_lesions": details.get(
                            "priority_interior_lesions"
                        ),
                        "uncertainty_flags": ",".join(
                            details.get("uncertainty_flags", [])
                        ),
                    }
                )
        (run.root / "summary.json").write_text(
            json.dumps(
                {
                    "cases": len(cases),
                    "variants": variants,
                    "request_status": dict(Counter(r["status"] for r in requests)),
                    "reported_candidates": len(all_candidates),
                    "cache_status": dict(
                        Counter(
                            r["search_cache"]["status"]
                            for r in requests
                            if "search_cache" in r
                        )
                    ),
                    "analysis_eligibility": "unchanged",
                    "biological_classification": None,
                },
                indent=2,
            )
            + "\n"
        )
        for name in (
            "requests.jsonl",
            "candidates.jsonl",
            "contexts.jsonl",
            "sensitivity.jsonl",
            "summary.tsv",
            "summary.json",
            "events.jsonl",
        ):
            retain(run.root / name, "output_" + name, False)
        for source, info in sources.items():
            if digest_file(Path(source)) != info["sha256"]:
                raise TwigError(
                    "Evidence changed during contextual validation: " + source
                )
        run.manifest["parent_run_ids"] = sorted(set(run.manifest["parent_run_ids"]))
        if failures:
            raise TwigError(
                f"{len(failures)} contextual searches failed; requests and raw evidence retained"
            )
        run.finish("completed")
        return run.root
    except BaseException as exc:
        if run.manifest["status"] == "running":
            run.finish("failed", f"{type(exc).__name__}: {exc}")
        raise
