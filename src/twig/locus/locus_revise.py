"""Bounded, evidence-preserving revision trials; never replace selected inputs."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

from twig.locus.alignment_evidence import (
    _alignment_attempt,
    _fasta_records,
    _sequence_attempt,
)
from twig.locus.annotation import _strip_stop, _translate
from twig.locus.bundles import _completed_bundle
from twig.locus.cache import _cached_stage
from twig.locus.context import _features
from twig.locus.locus_export import _export_reasons
from twig.locus.locus_summary import _bundle, _rows, _write_table
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file
from twig.utils.stages import _bounded_command

RULE_VERSION = "locus-revise-1"


def _positions(features, sequence, offset=0):
    """Use only exact genomic exon concatenations; never guess an edit mapping."""
    ordered = _features(features)
    if not ordered or any("sequence" not in f for f in ordered):
        return None
    raw = "".join(f["sequence"] for f in ordered)
    if raw[offset:].upper() != sequence.upper():
        return None
    positions = []
    for f in ordered:
        coords = range(f["start"], f["end"])
        if f["strand"] == "-":
            coords = reversed(coords)
        positions.extend((f["contig"], f["strand"], p) for p in coords)
    if len(positions) != len(raw):
        raise TwigError("Genomic features and sequences have inconsistent lengths")
    return positions[offset:]


def _proposals(record, context, models, limit):
    """Generate bounded alternatives without editing bases to repair disruptions."""
    original = record["original_cds_records"][0]["sequence"]
    proposals = [
        dict(
            kind="original",
            sequence=original,
            positions=_positions(record["features"], original),
            source_ids=[],
        )
    ]
    coding = record.get("reconstructed_phase_adjusted_CDS")
    if coding and coding != original and not _export_reasons(record):
        phases = record.get("phase_resolution", {}).get("effective_phases")
        offset = phases[0] if phases else record["features"][0]["phase"]
        proposals.append(
            dict(
                kind="verified_phase",
                sequence=coding,
                positions=_positions(record["features"], coding, offset or 0),
                source_ids=[record["entity"]["model_id"]],
            )
        )
    elif (
        coding
        and coding != original
        and record.get("phase_resolution", {}).get("status", "literal")
        in {"literal", "resolved", "equivalent"}
        and record["model_integrity"] in {"no_disruption_detected", "partial"}
        and record["extraction_consistency"] == "mismatch"
        and len(record["original_protein_records"]) == 1
        and _strip_stop(_translate(coding))
        == _strip_stop(record["original_protein_records"][0]["sequence"])
        and "*" not in _strip_stop(_translate(coding))
    ):
        phases = record.get("phase_resolution", {}).get("effective_phases")
        offset = phases[0] if phases else record["features"][0]["phase"]
        positions = _positions(record["features"], coding, offset or 0)
        if positions is not None:
            proposals.append(
                dict(
                    kind="annotation_consistent_extraction",
                    sequence=coding,
                    positions=positions,
                    source_ids=[record["entity"]["model_id"]],
                )
            )
    metrics = {
        m["candidate_id"]: m for m in (context or {}).get("candidate_metrics", [])
    }
    grouped = {}
    for model in models:
        metric = metrics.get(model["candidate_id"])
        # An overlapping local hypothesis is distinct from an ortholog call.
        if (
            not metric
            or not metric["independent_reference"]
            or not metric["shared_original_coding_bases"]
        ):
            continue
        sequence = model["inferred_exon_concatenation"]
        positions = _positions(model["features"], sequence)
        if positions is None:
            raise TwigError(
                "Recovered candidate does not match its retained genomic exons"
            )
        if sequence == original:
            continue
        key = json.dumps([sequence, positions])
        if key not in grouped:
            grouped[key] = dict(
                kind="genomic_hypothesis",
                sequence=sequence,
                positions=positions,
                source_ids=[],
            )
        grouped[key]["source_ids"].append(model["candidate_id"])
    # Stable identity order avoids selecting whichever alternative looks cleanest.
    alternatives = sorted(grouped.values(), key=lambda x: sorted(x["source_ids"]))
    proposals.extend(alternatives[:limit])
    return proposals, alternatives[limit:]


def _load_case(case, base, retain):
    source = case["source"]
    context, sensitivity, models = None, None, []
    if source["kind"] == "summary_subject":
        root = (base / source["run"]).resolve()
        _bundle(
            root, "locus-summary", ("subjects.jsonl", "sequence-attempts.jsonl"), retain
        )
        subjects = [
            r
            for r in _rows(root / "subjects.jsonl")
            if r["subject_id"] == source["subject_id"]
        ]
        if len(subjects) != 1:
            raise TwigError("Require one explicitly selected summary subject")
        subject = subjects[0]
        record, context, sensitivity = (
            subject["original_record"],
            subject["context"],
            subject["sensitivity"],
        )
        context_root = Path(subject["context_run"])
        _bundle(context_root, "locus-context", ("candidates.jsonl",), retain)
        models = [
            m
            for m in _rows(context_root / "candidates.jsonl")
            if m["case_id"] == subject["case_id"] and m["variant"] == subject["variant"]
        ]
        for m in models:
            if (
                m["assembly_id"] != record["entity"]["assembly_id"]
                or m["taxon_id"] != record["entity"]["taxon_id"]
            ):
                raise TwigError(
                    "Recovered model does not match the subject assembly/taxon"
                )
    elif source["kind"] == "validation_model":
        root, _ = _completed_bundle(base / source["run"], "locus-validate")
        lock = json.loads((root / "inputs.lock.json").read_text())
        if len(lock["taxa"]) != 1 or lock["taxa"][0]["genetic_code"] != 1:
            raise TwigError("Revision currently requires nuclear genetic code 1")
        retain(root / "manifest.json", "validation_manifest")
        retain(root / "inputs.lock.json", "validation_inputs")
        records = [
            r
            for r in _rows(root / "loci.jsonl")
            if r["entity"]["model_id"] == source["model_id"]
        ]
        if len(records) != 1:
            raise TwigError("Require one explicitly selected validation model")
        record = records[0]
    else:
        raise TwigError("Unsupported revision source kind")
    if len(record["original_cds_records"]) != 1:
        raise TwigError("Revision requires one uniquely bound original CDS")
    path = (base / case["input_fasta"]).resolve()
    if digest_file(path) != case["input_sha256"]:
        raise TwigError("Modified revision alignment input")
    retain(path, "original_alignment_input")
    records = _fasta_records(path)
    original = record["original_cds_records"][0]["sequence"]
    if records.get(case["alignment_header"]) != original:
        raise TwigError("Alignment target does not match its original evidence")
    if any(not s or set(s.upper()) - set("ACGTRYSWKMBDHVN") for s in records.values()):
        raise TwigError("Require nonempty unaligned nucleotide inputs")
    return record, context, sensitivity, models, records


def _execute(directory, records, coverage, tools, timeout, *, mem_length=None):
    """Isolate process state and terminate the whole process group on timeout."""
    (directory / "input.fa").write_text(
        "".join(f">{h}\n{s}\n" for h, s in records.items())
    )
    spec = dict(macse=tools["macse"], trimal=tools["trimal"], coverage=coverage)
    if mem_length is not None:
        spec["mem_length"] = mem_length
    (directory / "worker.json").write_text(json.dumps(spec))
    argv = [
        sys.executable,
        "-m",
        "twig.locus.revise_worker",
        str(directory / "worker.json"),
    ]
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(str(Path(p).resolve()) for p in sys.path if p)
    env["TMPDIR"] = str(directory)
    env["JAVA_TOOL_OPTIONS"] = "-Djava.io.tmpdir=" + str(directory)
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[name] = "1"
    (directory / "command.json").write_text(json.dumps(argv))
    with (directory / "execution.log").open("w") as stream:
        try:
            code = _bounded_command(argv, directory, env, stream, timeout)
        except subprocess.TimeoutExpired:
            raise TwigError(
                f"Revision trial timed out; evidence retained at {directory}"
            )
    if code:
        raise TwigError(
            f"Revision trial failed ({code}); inspect {directory / 'execution.log'}"
        )
    inventory = {
        str(p.relative_to(directory)): digest_file(p)
        for p in directory.rglob("*")
        if p.is_file()
    }
    (directory / "inventory.json").write_text(json.dumps(inventory, sort_keys=True))


def _inventory_valid(directory):
    try:
        inventory = json.loads((directory / "inventory.json").read_text())
        return bool(inventory) and all(
            (directory / name).resolve().is_relative_to(directory.resolve())
            and digest_file(directory / name) == sha
            for name, sha in inventory.items()
        )
    except (OSError, ValueError, TypeError):
        return False


def _exact_post_columns(raw, final):
    """Return the raw-to-final codon map only for a unique subsequence match."""
    if not final or not final.keys() <= raw.keys():
        return None
    keys = tuple(final)
    widths = [{len(records[key]) for key in keys} for records in (raw, final)]
    if any(len(width) != 1 or next(iter(width)) % 3 for width in widths):
        return None

    def codons(records, width, mask):
        for start in range(0, width, 3):
            triplets = tuple(records[key][start : start + 3].upper() for key in keys)
            yield tuple(
                "NNN"
                if mask and ("!" in codon or codon in {"TAA", "TAG", "TGA"})
                else codon
                for codon in triplets
            )

    original = list(enumerate(codons(raw, next(iter(widths[0])), True)))
    trimmed = list(codons(final, next(iter(widths[1])), False))

    def match(wanted, candidates):
        positions = []
        for pattern in wanted:
            for index, column in candidates:
                if column == pattern:
                    positions.append(index)
                    break
            else:
                return None
        return positions

    # Earliest and latest embeddings agreeing proves a unique placement even
    # when repeated codon patterns occur in the alignment.
    forward = match(trimmed, iter(original))
    backward = match(reversed(trimmed), reversed(original))
    if forward is not None and backward is not None and forward == backward[::-1]:
        return {start: retained for retained, start in enumerate(forward)}
    return None


def _trace_post(runs, header, sequence, kept):
    """Trace exact original CDS offsets through the retained codon columns."""
    snapshots = {
        snap["stage"]: snap["records"]
        for run in runs
        for snap in run["snapshots"]
        if snap["stage"] in {"alignment", "final_export"}
    }
    raw, final = snapshots.get("alignment", {}), snapshots.get("final_export", {})
    if header not in raw or header not in final:
        return None
    unaligned = raw[header].upper().translate(str.maketrans("", "", "-!"))
    offsets = sorted(kept) if kept is not None else range(len(sequence))
    if "".join(sequence[i] for i in offsets).upper() != unaligned:
        return None
    anchored = _exact_post_columns(raw, final)
    if anchored is None:
        return None
    positions = {}
    original = iter(offsets)
    for column, base in enumerate(raw[header]):
        if base in "-!":
            continue
        offset = next(original)
        codon, phase = divmod(column, 3)
        if codon in anchored:
            positions[offset] = 3 * anchored[codon] + phase
    return positions, final[header]


def _trace(proposal, context, runs, header):
    """Report exact CDS/genome mappings where the alignment supports them."""
    sequence, positions = proposal["sequence"], proposal["positions"]
    pre = runs[0]
    masks = [
        a
        for a in pre["artifacts"].values()
        if a["role"].endswith("output:-out_mask_detail")
    ]
    kept = None
    if len(masks) == 1:
        mask = _fasta_records(Path(pre["root"]) / masks[0]["path"]).get(header)
        if mask is None or mask.upper() != sequence.upper():
            raise TwigError("MACSE mask does not match the exact trial input")
        kept = {i for i, c in enumerate(mask) if c.isupper()}
        snapshot = pre["snapshots"][-1]
        value = snapshot["records"].get(header)
        if snapshot["stage"] == "sequence_filters" and value is not None:
            if "".join(sequence[i] for i in sorted(kept)).upper() != value.upper():
                raise TwigError("MACSE mask does not reconstruct pre-trim output")
    lesions = []
    post = _trace_post(runs, header, sequence, kept) if positions is not None else None
    for lesion in (context or {}).get("lesions", []):
        offsets = (
            None
            if positions is None
            else [
                i
                for i, (contig, strand, pos) in enumerate(positions)
                if contig == lesion["contig"]
                and strand == lesion["strand"]
                and any(a <= pos < b for a, b in lesion["segments"])
            ]
        )
        evidence = dict(
            original_lesion=lesion,
            trial_CDS_offsets=offsets,
            bases_in_trial=None if offsets is None else len(offsets),
            bases_after_pretrim=None
            if offsets is None or kept is None
            else sum(i in kept for i in offsets),
        )
        if post is not None and offsets is not None:
            columns, final = post
            selected = [columns[i] for i in offsets if i in columns]
            evidence["final_nt_columns_0based"] = selected
            evidence["final_site_bases"] = "".join(final[i] for i in selected)
        lesions.append(evidence)
    snapshots = []
    for stage in runs:
        for snap in stage["snapshots"]:
            seq = snap["records"].get(header)
            snapshots.append(
                dict(
                    workflow=stage["manifest"]["workflow"],
                    stage=snap["stage"],
                    present=seq is not None,
                    columns=len(seq) if seq is not None else None,
                    ACGT=sum(c.upper() in "ACGT" for c in seq)
                    if seq is not None
                    else None,
                    frameshift_columns=[i for i, c in enumerate(seq or "") if c == "!"],
                    masked_N_columns=[
                        i for i, c in enumerate(seq or "") if c.upper() == "N"
                    ],
                    stop_codons=[
                        i
                        for i in range(0, len(seq or ""), 3)
                        if seq[i : i + 3].upper() in {"TAA", "TAG", "TGA"}
                    ],
                    artifact=snap["artifact"],
                    source_run=stage["root"],
                )
            )
    return dict(
        lesions=lesions,
        snapshots=snapshots,
        coordinate_map_status="exact_to_pretrim"
        if positions is not None and kept is not None
        else "unavailable",
        posttrim_genomic_map="exact_codon_subsequence"
        if post is not None
        else "not_inferred",
    )


def _decision(kind, sensitivity, result):
    if result["participation"] in {"failed", "incomplete", "unvalidated_skip"}:
        return "execution_unresolved"
    if sensitivity is not None:
        return "sensitivity_only"
    if kind in {"genomic_hypothesis", "annotation_consistent_extraction"}:
        return "needs_review"
    if kind == "verified_phase":
        return "verified_convention_candidate"
    return "original_control"


def run_locus_revise(args) -> Path:
    """Run bounded revision trials with immutable evidence and verified cache reuse.

    Args
    ----
    args : argparse.Namespace
        A genomic manifest, a completed alignment project and explicit rescue
        targets, a reference-linked alignment baseline for transcript placement,
        or a completed reference review for reporting retained transcript pairs.
        Targeted searches accept miniprot and genome index cache options.

    Returns
    -------
    Path
        Completed evidence directory. Targeted rescue publishes a separate
        alignment project for each tested model and records its path.

    Raises
    ------
    TwigError
        If identities, input hashes, backend execution or retained evidence fail.
    OSError
        If inputs, tools or outputs cannot be accessed.
    ValueError
        If the manifest or recorded JSON is invalid.
    """
    if getattr(args, "rna_libraries", None):
        from twig.locus.rna_revision import _run as _rna_run

        return _rna_run(args)
    if getattr(args, "rna_mask", None) is not None:
        option = "--rna-mask" if args.rna_mask else "--no-rna-mask"
        raise TwigError(f"{option} requires --rna-libraries")
    if getattr(args, "workers", None) is not None:
        raise TwigError("--workers requires --rna-libraries")
    placements_only = getattr(args, "placements_only", False)
    baseline = getattr(args, "reference_baseline", None)
    if baseline and not any(
        getattr(args, key, None)
        for key in (
            "reference_map",
            "reference_prepared",
            "diamond",
            "minimap2",
            "macse",
            "trimal",
        )
    ):
        from twig.seqlab.locus_evidence import _discover

        signature = json.loads((baseline / "run.json").read_text())["signature"]
        saved = (signature.get("locus_evidence") or {}).get("reference_map")
        args.reference_map = (
            Path(saved["directory"])
            if saved
            else _discover(Path(signature["prepared"]))
        )
    if getattr(args, "reference_map", None):
        from twig.locus.mapped_review import _report_map

        if (
            not getattr(args, "reference_baseline", None)
            or args.reference_prepared
            or args.diamond
            or args.minimap2
            or args.macse
            or args.trimal
        ):
            raise TwigError(
                "Use --reference-map with --reference-baseline and no search or trial overrides"
            )
        return _report_map(args)
    if placements_only and not getattr(args, "reference_baseline", None):
        raise TwigError("--placements-only requires --reference-baseline")
    if getattr(args, "reference_prepared", None) and not placements_only:
        raise TwigError("--reference-prepared requires --placements-only")
    if getattr(args, "aligned", None):
        from twig.locus.targeted_rescue import _run

        if (
            args.macse
            or args.trimal
            or args.tool_resource
            or args.coverage_test
            or args.mem_length_test
            or args.diamond
            or args.minimap2
        ):
            raise TwigError("Targeted rescue replays the saved alignment settings")
        return _run(args)
    if any(
        getattr(args, flag, None)
        for flag in ("rescue_taxa", "targets", "miniprot", "one_per_locus")
    ):
        raise TwigError("Targeted rescue options require -i/--aligned")
    if getattr(args, "groups", None) and not placements_only:
        raise TwigError("--groups requires targeted rescue or --placements-only")
    retained_review = getattr(args, "retained_copy_review", None)
    if retained_review or getattr(args, "reference_baseline", None):
        if (
            args.macse
            or args.trimal
            or args.coverage_test
            or getattr(args, "mem_length_test", None)
            or args.cache_dir
            or args.tool_resource
            or args.cache_mode != "reuse"
            or args.max_genomic_candidates != 2
        ):
            raise TwigError("Genomic revision options require --manifest")
        if retained_review:
            from twig.locus.retained_copies import _report

            if (
                args.diamond
                or args.minimap2
                or args.threads != 1
                or args.timeout != 600
            ):
                raise TwigError(
                    "Search and trial options do not apply to a cached pair report"
                )
            return _report(retained_review, args.outdir)
        from twig.locus.transcript_review import _review

        return _review(args)
    if not args.macse or not args.trimal:
        raise TwigError("--manifest requires --macse and --trimal")
    if (
        getattr(args, "diamond", None)
        or getattr(args, "minimap2", None)
        or getattr(args, "threads", 1) != 1
    ):
        raise TwigError("Reference-search options require --reference-baseline")
    mem_test = getattr(args, "mem_length_test", None)
    if mem_test is not None and (mem_test < 1 or args.coverage_test is not None):
        raise TwigError(
            "Use a positive anchor length and one sensitivity test at a time"
        )
    variants = [(None, None)]
    if args.coverage_test is not None or mem_test is not None:
        variants.append((args.coverage_test, mem_test))
    run = EvidenceRun(
        args.outdir,
        "locus-revise",
        dict(
            rule_version=RULE_VERSION,
            coverage_test=args.coverage_test,
            mem_length_test=mem_test,
            max_genomic_candidates=args.max_genomic_candidates,
            automatic_promotion=False,
            filtering_defaults_unchanged=True,
        ),
    )
    try:
        spec = json.loads(args.manifest.read_text())
        cases = spec.get("cases", [])
        if spec.get("schema_version") != 1 or not cases:
            raise TwigError("Require revision manifest version 1 with cases")
        ids = [c["case_id"] for c in cases]
        if len(set(ids)) != len(ids) or any(
            not isinstance(x, str) or not x for x in ids
        ):
            raise TwigError("Require unique nonempty revision case IDs")
        if args.max_genomic_candidates not in range(0, 3) or args.timeout <= 0:
            raise TwigError(
                "Allow at most two genomic hypotheses and a positive timeout"
            )
        run.artifact(args.manifest, "input_manifest")
        base = args.manifest.resolve().parent
        for evidence in spec.get("supporting_evidence", []):
            path = (base / evidence["path"]).resolve()
            if digest_file(path) != evidence["sha256"]:
                raise TwigError("Modified supporting revision evidence")
            run.artifact(path, evidence["role"])
        tools = {
            name: str(getattr(args, name).resolve()) for name in ("macse", "trimal")
        }
        fingerprints = {}
        for name, path in tools.items():
            if not os.access(path, os.X_OK):
                raise TwigError(f"Backend is not executable: {path}")
            fingerprints[name] = digest_file(Path(path))
            run.artifact(Path(path), "backend_" + name, retain=False)
        for path in args.tool_resource:
            fingerprints[str(path.resolve())] = digest_file(path)
            run.artifact(path, "backend_resource", retain=False)
        # Hash actual runtime sources, including filter defaults and provenance,
        # so a cache cannot conceal changed implementation or backend resources.
        source_root = Path(__file__).resolve().parents[1]
        code = {
            str(p.relative_to(source_root)): digest_file(p)
            for p in source_root.rglob("*.py")
        }
        runtime = dict(
            python=sys.version,
            executable=sys.executable,
            environment={
                k: os.environ.get(k) for k in ("PATH", "JAVA_HOME", "CLASSPATH")
            },
        )
        trials, inputs, omitted = [], [], []
        cache_root = (args.cache_dir or run.root / "cache").resolve()
        retained = {}

        def retain(path, role):
            key = (str(path.resolve()), role)
            if key not in retained:
                retained[key] = run.artifact(path, role)
            return retained[key]

        for index, case in enumerate(cases):
            record, context, sensitivity, models, records = _load_case(
                case, base, retain
            )
            inputs.append(
                dict(
                    case=case,
                    record=record,
                    context=context,
                    sensitivity=sensitivity,
                    recovered_models=models,
                )
            )
            (run.root / "inputs.jsonl").write_text(
                "".join(json.dumps(item) + "\n" for item in inputs)
            )
            proposals, skipped = _proposals(
                record, context, models, args.max_genomic_candidates
            )
            print(
                f"[locus-revise] Case {index + 1}/{len(cases)} {case['case_id']}: "
                f"original CDS and {len(proposals) - 1} alternative model(s), "
                f"{len(variants)} settings per model, {len(skipped)} omitted.",
                file=sys.stderr,
                flush=True,
            )
            omitted.append(dict(case_id=case["case_id"], proposals=skipped))
            for proposal_index, proposal in enumerate(proposals):
                for coverage, mem_length in variants:
                    trial_id = f"case-{index:03d}-model-{proposal_index}-cov-{coverage or 'default'}"
                    if mem_length is not None:
                        trial_id += f"-mem-{mem_length}"
                    members = dict(records)
                    members[case["alignment_header"]] = proposal["sequence"]
                    payload = dict(
                        rule=RULE_VERSION,
                        records=list(members.items()),
                        coverage=coverage,
                        code=code,
                        tools=tools,
                        fingerprints=fingerprints,
                        runtime=runtime,
                    )
                    execution_options = {}
                    if mem_length is not None:
                        payload["mem_length"] = mem_length
                        execution_options["mem_length"] = mem_length

                    def producer(directory):
                        _execute(
                            directory,
                            members,
                            coverage,
                            tools,
                            args.timeout,
                            **execution_options,
                        )

                    directory, cache = _cached_stage(
                        cache_root,
                        "alignments",
                        payload,
                        ["attempt.json", "inventory.json"],
                        producer,
                        run.run_id,
                        args.cache_mode,
                    )
                    if not _inventory_valid(directory):
                        directory, cache = _cached_stage(
                            cache_root,
                            "alignments",
                            payload,
                            ["attempt.json", "inventory.json"],
                            producer,
                            run.run_id,
                            "refresh",
                        )
                        cache["invalid_previous_artifacts"] = True
                    inventory = json.loads((directory / "inventory.json").read_text())
                    for name in [*inventory, "inventory.json", "complete.json"]:
                        retain(directory / name, "trial_artifact")
                    attempt_spec = json.loads((directory / "attempt.json").read_text())
                    runs = _alignment_attempt(attempt_spec, directory, retain)
                    result = _sequence_attempt(
                        dict(alignment_header=case["alignment_header"]),
                        runs,
                        proposal["sequence"],
                    )
                    trace = _trace(proposal, context, runs, case["alignment_header"])
                    trial = dict(
                        trial_id=trial_id,
                        case_id=case["case_id"],
                        entity=record["entity"],
                        proposal=proposal,
                        coverage_override=coverage,
                        mem_length_override=mem_length,
                        cache=cache,
                        execution_directory=str(directory),
                        alignment_attempt=attempt_spec,
                        participation=result["participation"],
                        alignment_result=result,
                        trace=trace,
                        decision=_decision(
                            proposal["kind"], coverage or mem_length, result
                        ),
                        promoted=False,
                        biological_classification=None,
                    )
                    trials.append(trial)
                    # Persist each completed comparison before starting another
                    # backend trial, including when a later trial fails.
                    with (run.root / "trials.jsonl").open("a") as stream:
                        stream.write(json.dumps(trial) + "\n")
                    run.event(
                        "revision",
                        "compare",
                        record["entity"],
                        {
                            k: trial[k]
                            for k in ("trial_id", "decision", "participation", "cache")
                        },
                        [],
                    )
        for name, rows in (
            ("inputs.jsonl", inputs),
            ("trials.jsonl", trials),
            ("omitted.jsonl", omitted),
        ):
            (run.root / name).write_text("".join(json.dumps(r) + "\n" for r in rows))
            run.artifact(run.root / name, "output_" + name, retain=False)
        comparison = []
        for trial in trials:
            original = next(
                t
                for t in trials
                if t["case_id"] == trial["case_id"]
                and t["proposal"]["kind"] == "original"
                and t["coverage_override"] is None
                and t["mem_length_override"] is None
            )
            final = next(
                (
                    s
                    for s in trial["trace"]["snapshots"]
                    if s["stage"] == "final_export"
                ),
                {},
            )
            comparison.append(
                dict(
                    case_id=trial["case_id"],
                    trial_id=trial["trial_id"],
                    kind=trial["proposal"]["kind"],
                    coverage_override=trial["coverage_override"],
                    mem_length_override=trial["mem_length_override"],
                    original_participation=original["participation"],
                    participation=trial["participation"],
                    trial_nt=len(trial["proposal"]["sequence"]),
                    final_columns=final.get("columns"),
                    final_ACGT=final.get("ACGT"),
                    decision=trial["decision"],
                    cache=trial["cache"]["status"],
                )
            )
        _write_table(run.root / "comparison.tsv", comparison, list(comparison[0]))
        run.artifact(run.root / "comparison.tsv", "output_comparison.tsv", retain=False)
        run.finish("completed")
        print(
            f"[locus-revise] Completed {len(trials)} alignment comparisons "
            f"({sum(t['cache']['status'] == 'hit' for t in trials)} cache hits). "
            f"Review {run.root / 'comparison.tsv'} before choosing a model. "
            "Gene-tree inference is a separate step.",
            file=sys.stderr,
        )
        return run.root
    except BaseException as exc:
        run.finish("failed", str(exc))
        raise
