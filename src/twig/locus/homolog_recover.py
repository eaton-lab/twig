"""Reference-driven genomic homolog proposals with miniprot and durable evidence."""

import csv
import json
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

from twig.locus.annotation import (
    _annotation,
    _fasta,
    _records,
    _strip_stop,
    _translate,
)
from twig.locus.bundles import _completed_bundle
from twig.locus.cache import _cached_stage
from twig.locus.locus_validate import _identity
from twig.locus.miniprot import _parse_miniprot
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file
from twig.utils.legacy import DictReader

RECOVERY_RULE = "miniprot-candidates-1"


def _json(path):
    return json.loads(Path(path).read_text())


def _inputs(args):
    """Require explicit request/reference identities; never infer legacy ID links."""
    data = _json(args.manifest)
    if data.get("schema_version") != 1 or not isinstance(data.get("samples"), list):
        raise TwigError("Expected schema_version=1 assembly manifest")
    samples = {}
    for row in data["samples"]:
        if (
            not all(
                isinstance(row.get(k), str) and row[k]
                for k in ("sample_id", "assembly_release")
            )
            or row["sample_id"] in samples
        ):
            raise TwigError(
                "Require unique assembly IDs and explicit assembly releases"
            )
        row = dict(row)
        for role in ("genome", "gff", "phase_review", "validation_run"):
            if row.get(role):
                row[role] = str((args.manifest.parent / row[role]).resolve())
        samples[row["sample_id"]] = row
    refdata = _json(args.references)
    if refdata.get("schema_version") != 1 or not isinstance(
        refdata.get("references"), list
    ):
        raise TwigError("Expected schema_version=1 reference manifest")
    refs, seen = [], set()
    for row in refdata["references"]:
        keys = (
            "reference_id",
            "family_id",
            "sample_id",
            "assembly_release",
            "annotation_release",
            "protein_fasta",
            "protein_id",
            "validation_run",
            "source_model_id",
        )
        if (
            not all(isinstance(row.get(k), str) and row[k] for k in keys)
            or row["reference_id"] in seen
        ):
            raise TwigError(
                "References require unique IDs, explicit releases, FASTA and validation model links"
            )
        seen.add(row["reference_id"])
        row = dict(row)
        for role in ("protein_fasta", "validation_run"):
            row[role] = str((args.references.parent / row[role]).resolve())
        refs.append(row)
    with args.targets.open() as stream:
        reader = DictReader(stream, delimiter="\t")
        if not {"family_id", "sample_id", "reason"} <= set(reader.fieldnames or []):
            raise TwigError("Targets need family_id, sample_id, reason columns")
        requests = list(reader)
    seen = set()
    for request in requests:
        key = (request["family_id"], request["sample_id"])
        if (
            not all(request[k] for k in ("family_id", "sample_id", "reason"))
            or key in seen
            or key[1] not in samples
        ):
            raise TwigError("Empty, duplicate or unknown assembly recovery request")
        seen.add(key)
    if not requests:
        raise TwigError("No requested family/assembly combinations")
    return samples, refs, requests


def _reference_records(refs, run, retain):
    """Accept only exact, frame-validated proteins; retain every rejection reason."""
    fastas, bundles, wanted = {}, {}, defaultdict(set)
    for ref in refs:
        wanted[ref["validation_run"]].add(ref["source_model_id"])
    for path, ids in wanted.items():
        root, manifest = _completed_bundle(path, "locus-validate")
        retain(root / "manifest.json", "reference_validation_manifest")
        retain(root / "loci.jsonl", "reference_validation_loci", False)
        if manifest["run_id"] not in run.manifest["parent_run_ids"]:
            run.manifest["parent_run_ids"].append(manifest["run_id"])
        bundles[path] = {}
        with (root / "loci.jsonl").open() as stream:
            for line in stream:
                record = json.loads(line)
                if record["entity"]["model_id"] in ids:
                    bundles[path][record["entity"]["model_id"]] = record
    eligible, decisions = {}, []
    for ref in refs:
        path = ref["protein_fasta"]
        if path not in fastas:
            retain(Path(path), "reference_proteins")
            fastas[path] = _records(Path(path))
        records = fastas[path].get(ref["protein_id"], [])
        model = bundles[ref["validation_run"]].get(ref["source_model_id"])
        reasons, protein = [], None
        if len(records) != 1:
            reasons.append("missing_or_duplicate_protein_id")
        else:
            protein = _strip_stop(records[0]["sequence"])
            if len(protein) < 30 or set(protein) - set("ACDEFGHIKLMNPQRSTVWYX"):
                reasons.append("short_or_unsupported_reference_protein")
        if model is None:
            reasons.append("missing_validation_model")
        else:
            if any(
                model["entity"][k] != ref[k]
                for k in ("sample_id", "assembly_release", "annotation_release")
            ):
                reasons.append("reference_release_mismatch")
            if model["model_integrity"] != "no_disruption_detected" or model[
                "extraction_consistency"
            ] not in {"consistent", "consistent_under_convention"}:
                reasons.append("reference_not_intact_under_validation")
            coding = model["reconstructed_phase_adjusted_CDS"]
            if coding is None or protein != _strip_stop(_translate(coding)):
                reasons.append("protein_not_exact_verified_translation")
        query_id = "q" + _identity(ref)[:24]
        decision = {
            **ref,
            "query_id": query_id,
            "original_records": records,
            "reasons": reasons,
            "status": "excluded" if reasons else "eligible",
        }
        decisions.append(decision)
        if not reasons:
            if query_id in eligible:
                raise TwigError("Reference identity collision")
            eligible[query_id] = {**decision, "sequence": protein}
    return eligible, decisions


def _command(argv, directory, stdout, timeout):
    """Preserve argv and stderr even when execution fails or times out."""
    (directory / "command.json").write_text(json.dumps(argv, indent=2) + "\n")
    with (directory / stdout).open("w") as out, (directory / "stderr.log").open(
        "w"
    ) as err:
        completed = subprocess.run(
            argv, stdout=out, stderr=err, timeout=timeout, check=False
        )
    if completed.returncode:
        raise TwigError(
            f"miniprot exited {completed.returncode}; see {directory / 'stderr.log'}"
        )


def _attach_genome_evidence(genome, models, flank):
    """Keep unmodified genomic windows and exon slices; do not repair backend models."""
    grouped = defaultdict(list)
    for model in models:
        grouped[model["location"]["contig"]].append(model)
    seen = set()
    for header, sequence in _fasta(genome, preserve_case=True):
        contig = header.split()[0]
        if contig in seen:
            raise TwigError("Duplicate genome contig ID")
        seen.add(contig)
        for model in grouped.get(contig, []):
            loc = model["location"]
            if loc["end"] > len(sequence):
                raise TwigError("Backend alignment lies outside its genome contig")
            start, end = (
                max(0, loc["start"] - flank),
                min(len(sequence), loc["end"] + flank),
            )
            model["genomic_window"] = {
                "contig": contig,
                "start": start,
                "end": end,
                "strand": "+",
                "coordinate_space": "genome_0based_half_open",
                "sequence": sequence[start:end],
                "left_flank_clipped": loc["start"] - flank < 0,
                "right_flank_clipped": loc["end"] + flank > len(sequence),
            }
            for feature in model["features"] + model["stop_features"]:
                seq = sequence[feature["start"] : feature["end"]]
                feature["sequence"] = (
                    seq
                    if loc["strand"] == "+"
                    else seq.translate(
                        str.maketrans(
                            "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
                            "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
                        )
                    )[::-1]
                )
            model["inferred_exon_concatenation"] = "".join(
                f["sequence"] for f in model["features"]
            )
    if set(grouped) - seen:
        raise TwigError("Backend reported unknown genome contigs")


def run_homolog_recover(args) -> Path:
    """Search explicit genomic targets with validated references and retain all hits.

    Args
    ----
    args : argparse.Namespace
        Source/reference manifests, requests, backend, cache and resource settings.

    Returns
    -------
    Path
        New evidence run, including a row for every requested family and assembly.

    Raises
    ------
    TwigError
        If configuration, references, backend output or source identities are invalid.
    OSError
        If files or the backend cannot be accessed.
    ValueError
        If a supplied manifest or backend numeric field is malformed.
    """
    params = {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()}
    params["rule_version"] = RECOVERY_RULE
    run = EvidenceRun(args.outdir, "homolog-recover", params)
    sources, failures = {}, []

    def retain(path, role, copy=True):
        path = Path(path).resolve()
        if str(path) not in sources:
            aid = run.artifact(path, role, retain=copy)
            sources[str(path)] = {"artifact_id": aid, "sha256": digest_file(path)}
        return sources[str(path)]["artifact_id"]

    try:
        if (
            args.threads < 1
            or args.flank < 0
            or not 0 < args.near_complete <= 1
            or args.timeout < 1
        ):
            raise TwigError("Invalid threads, flank, coverage or timeout")
        for role in ("manifest", "references", "targets"):
            retain(getattr(args, role), role)
        samples, refs, requests = _inputs(args)
        if args.dry_run:
            (run.root / "dry-run.json").write_text(
                json.dumps(
                    {
                        "samples": samples,
                        "references": refs,
                        "requests": requests,
                        "content_validated": False,
                    },
                    indent=2,
                )
            )
            run.finish("completed", publish=False)
            return run.root
        executable = shutil.which(str(args.miniprot))
        if not executable:
            raise TwigError("miniprot is not installed; provide --miniprot PATH")
        retain(Path(executable), "backend_executable", False)
        version = subprocess.run(
            [executable, "--version"],
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        ).stdout.strip()
        help_text = subprocess.run(
            [executable, "--help"], capture_output=True, text=True, timeout=30
        )
        (run.root / "backend-help.txt").write_text(help_text.stdout + help_text.stderr)
        backend = {
            "path": executable,
            "version": version,
            "sha256": digest_file(Path(executable)),
        }
        reference_records, decisions = _reference_records(refs, run, retain)
        (run.root / "references.jsonl").write_text(
            "".join(json.dumps(r) + "\n" for r in decisions)
        )
        results, candidates = [], []
        cache_root = (
            args.cache_dir if args.cache_mode != "off" else run.root / "private-cache"
        )
        # Serial targets enforce one index/search at a time; threads are a total
        # budget, not multiplied by the number of genomes or requested families.
        for assembly in dict.fromkeys(r["sample_id"] for r in requests):
            row = samples[assembly]
            assembly_requests = [r for r in requests if r["sample_id"] == assembly]
            genome = Path(row["genome"]) if row.get("genome") else None
            problem = None
            if genome is None or not genome.is_file():
                problem = "missing_genome"
            elif row.get("genetic_code") != 1 or row.get("compartment") != "nuclear":
                problem = "unsupported_genetic_code_or_compartment"
            active = {}
            selected = {
                q: r
                for q, r in reference_records.items()
                if args.allow_self_reference or r["sample_id"] != assembly
            }
            for request in assembly_requests:
                ids = [
                    q
                    for q, r in selected.items()
                    if r["family_id"] == request["family_id"]
                ]
                if problem or not ids:
                    results.append(
                        {
                            **request,
                            "status": "not_assessable",
                            "detail": problem or "no_eligible_nonself_references",
                            "candidate_count": 0,
                        }
                    )
                else:
                    active[request["family_id"]] = ids
            if not active:
                continue
            directory = run.root / ("target-" + _identity(assembly)[:16])
            directory.mkdir()
            retain(genome, "target_genome", False)
            sha = sources[str(genome.resolve())]["sha256"]
            subset = {
                q: selected[q]
                for q in sorted({q for ids in active.values() for q in ids})
            }
            query = directory / "queries.fa"
            query.write_text(
                "".join(f">{q}\n{r['sequence']}\n" for q, r in subset.items())
            )
            retain(query, "backend_queries")
            try:
                # Bind reviewed target annotations to the exact validated genome
                # and GFF. Recovery itself uses coordinates, not GFF phase values.
                if row.get("validation_run"):
                    target_root, target_manifest = _completed_bundle(
                        row["validation_run"], "locus-validate"
                    )
                    for name in ("manifest.json", "inputs.lock.json"):
                        retain(target_root / name, "target_validation_" + name)
                    retain(target_root / "loci.jsonl", "target_validation_loci", False)
                    if target_manifest["run_id"] not in run.manifest["parent_run_ids"]:
                        run.manifest["parent_run_ids"].append(target_manifest["run_id"])
                    locked_rows = _json(target_root / "inputs.lock.json")["samples"]
                    matched = [
                        r
                        for r in locked_rows
                        if all(
                            r.get(k) == row.get(k)
                            for k in (
                                "sample_id",
                                "assembly_release",
                                "annotation_release",
                            )
                        )
                    ]
                    if len(matched) != 1:
                        raise TwigError("Target validation release mismatch")
                    for role in ("genome", "gff", "phase_review"):
                        if row.get(role):
                            retain(Path(row[role]), "target_" + role, role != "genome")
                            if sources[str(Path(row[role]).resolve())][
                                "sha256"
                            ] != matched[0]["sources"].get(role, {}).get("sha256"):
                                raise TwigError(
                                    "Target validation source checksum mismatch: "
                                    + role
                                )
                index_payload = {
                    "stage": "index-1",
                    "genome_sha256": sha,
                    "backend": backend,
                    "options": ["-t", args.threads, "-T", 1],
                }

                def index_job(work):
                    _command(
                        [
                            executable,
                            "-t",
                            str(args.threads),
                            "-T",
                            "1",
                            "-d",
                            str(work / "index.mpi"),
                            str(genome),
                        ],
                        work,
                        "stdout.log",
                        args.timeout,
                    )
                    if (
                        not (work / "index.mpi").is_file()
                        or not (work / "index.mpi").stat().st_size
                    ):
                        raise TwigError("miniprot did not produce a usable index")
                    if digest_file(genome) != sha:
                        raise TwigError("Genome changed during indexing")

                index, index_cache = _cached_stage(
                    cache_root,
                    "index",
                    index_payload,
                    ["index.mpi", "command.json", "stderr.log", "stdout.log"],
                    index_job,
                    run.run_id,
                    args.cache_mode,
                )
                retain(index / "complete.json", "index_cache_manifest")
                options = [
                    "--gff",
                    "--aln",
                    "-j",
                    "1",
                    "-t",
                    str(args.threads),
                    "-N",
                    "100",
                    "-p",
                    "0.5",
                    "--outn=100",
                    "--outs=0.5",
                    "--outc=0.1",
                ]
                payload = {
                    "stage": "search-1",
                    "index_key": index_cache["key"],
                    "index_sha256": digest_file(index / "index.mpi"),
                    "backend": backend,
                    "query_sha256": digest_file(query),
                    "options": options,
                    "parser_sha256": digest_file(
                        Path(__file__).with_name("miniprot.py")
                    ),
                }

                def search_job(work):
                    _command(
                        [executable, *options, str(index / "index.mpi"), str(query)],
                        work,
                        "alignments.gff",
                        args.timeout,
                    )
                    _parse_miniprot(work / "alignments.gff", subset)
                    if digest_file(genome) != sha:
                        raise TwigError("Genome changed during search")

                search, search_cache = _cached_stage(
                    cache_root,
                    "search",
                    payload,
                    ["alignments.gff", "command.json", "stderr.log"],
                    search_job,
                    run.run_id,
                    args.cache_mode,
                )
                for work, stage in ((index, "index"), (search, "search")):
                    for name in ("command.json", "stderr.log", "complete.json"):
                        retain(work / name, stage + "_" + name)
                retain(search / "alignments.gff", "raw_miniprot_output")
                models = _parse_miniprot(search / "alignments.gff", subset)
                _attach_genome_evidence(genome, models, args.flank)
                annotated = None
                if row.get("gff") and Path(row["gff"]).is_file():
                    retain(Path(row["gff"]), "target_annotation")
                    annotated = _annotation(Path(row["gff"]))
                overlaps = defaultdict(list)
                if annotated is not None:
                    for mid, model in annotated.items():
                        for f in model["features"]:
                            overlaps[f["contig"]].append(
                                (f["start"], f["end"], f["strand"], mid)
                            )
                totals = defaultdict(int)
                for model in models:
                    reference = subset[model["query_id"]]
                    family = reference["family_id"]
                    loc = {
                        k: model["location"][k]
                        for k in ("contig", "start", "end", "strand")
                    }
                    loc["coordinate_space"] = "genome_0based_half_open"
                    model["source_mRNA_feature"] = model["location"]
                    model.update(
                        family_id=family,
                        sample_id=assembly,
                        assembly_release=row["assembly_release"],
                        assembly_id=sha,
                        annotation_release=row.get("annotation_release"),
                        locus_id=_identity([sha, loc]),
                        location=loc,
                        reference_id=reference["reference_id"],
                        candidate_id=_identity(
                            [
                                sha,
                                family,
                                model["query_id"],
                                model["backend_model_id"],
                                loc,
                            ]
                        ),
                        interpretation="homolog_candidate",
                        biological_classification=None,
                        analysis_eligibility="not_evaluated",
                        model_origin="inferred_miniprot_alignment",
                        coverage_class="near_complete"
                        if model["query_coverage"] >= args.near_complete
                        else "partial",
                        annotation_check="assessed"
                        if annotated is not None
                        else "unavailable",
                        overlapping_annotation_models=sorted(
                            {
                                mid
                                for a, b, strand, mid in overlaps[loc["contig"]]
                                if strand == loc["strand"]
                                and any(
                                    a < f["end"] and b > f["start"]
                                    for f in model["features"]
                                )
                            }
                        ),
                    )
                    totals[family] += 1
                    candidates.append(model)
                    run.event(
                        "recovery_candidate",
                        "observe",
                        {
                            k: model[k]
                            for k in (
                                "candidate_id",
                                "locus_id",
                                "sample_id",
                                "family_id",
                            )
                        },
                        {
                            "query_coverage": model["query_coverage"],
                            "backend_frameshifts": model["backend_frameshifts"],
                            "backend_internal_stops": model["backend_internal_stops"],
                            "biological_classification": None,
                        },
                        [v["artifact_id"] for v in sources.values()],
                    )
                for request in assembly_requests:
                    if request["family_id"] in active:
                        count = totals[request["family_id"]]
                        results.append(
                            {
                                **request,
                                "status": "candidates_found"
                                if count
                                else "not_recovered",
                                "detail": "completed_search_not_a_gene_absence_call",
                                "candidate_count": count,
                                "index_cache": index_cache,
                                "search_cache": search_cache,
                            }
                        )
            except (TwigError, OSError, ValueError, subprocess.SubprocessError) as exc:
                failures.append(
                    {"sample_id": assembly, "error": f"{type(exc).__name__}: {exc}"}
                )
                for request in assembly_requests:
                    if request["family_id"] in active:
                        results.append(
                            {
                                **request,
                                "status": "not_assessable",
                                "detail": str(exc),
                                "candidate_count": 0,
                            }
                        )
        (run.root / "candidates.jsonl").write_text(
            "".join(json.dumps(c) + "\n" for c in candidates)
        )
        (run.root / "requests.jsonl").write_text(
            "".join(json.dumps(r) + "\n" for r in results)
        )
        with (run.root / "requests.tsv").open("w") as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=[
                    "family_id",
                    "sample_id",
                    "reason",
                    "status",
                    "detail",
                    "candidate_count",
                ],
                delimiter="\t",
                extrasaction="ignore",
            )
            writer.writeheader()
            writer.writerows(results)
        for result in results:
            run.event(
                "recovery",
                "classify",
                {k: result[k] for k in ("family_id", "sample_id")},
                result,
                [v["artifact_id"] for v in sources.values()],
            )
        (run.root / "inputs.lock.json").write_text(
            json.dumps(
                {
                    "sources": sources,
                    "backend": backend,
                    "samples": samples,
                    "failures": failures,
                },
                indent=2,
            )
        )
        for path, entry in sources.items():
            if digest_file(Path(path)) != entry["sha256"]:
                raise TwigError(f"Source changed during recovery: {path}")
        for name in (
            "candidates.jsonl",
            "requests.jsonl",
            "requests.tsv",
            "references.jsonl",
            "inputs.lock.json",
            "backend-help.txt",
            "events.jsonl",
        ):
            run.artifact(run.root / name, "output_" + name, retain=False)
        run.manifest["rule_version"] = RECOVERY_RULE
        run.manifest["source_sha256"] = {
            str(p): digest_file(p)
            for p in (
                Path(__file__),
                *[
                    Path(__file__).with_name(n)
                    for n in ("cache.py", "miniprot.py", "annotation.py", "bundles.py")
                ],
            )
        }
        run.finish(
            "failed" if failures else "completed",
            json.dumps(failures) if failures else None,
        )
        if failures:
            raise TwigError(f"Recovery backend failed; requests retained in {run.root}")
        return run.root
    except BaseException as exc:
        if run.manifest["status"] == "running":
            run.finish("failed", f"{type(exc).__name__}: {exc}")
        raise
