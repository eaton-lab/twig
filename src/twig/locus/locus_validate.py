"""Report-only baseline validation of versioned genome annotations."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

from twig.locus.annotation import (
    _annotation,
    _extract,
    _records,
    _segments,
    _strip_stop,
    _translate,
)
from twig.locus.phase import _load_phase_review, _resolve_phases
from twig.locus.read_evidence import (
    READ_FLAGS,
    _attach_read_evidence,
    _load_read_evidence,
    _read_flags,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file

RULE_VERSION = "baseline-4"
_REQUIRED = (
    "taxon_id",
    "assembly_release",
    "annotation_release",
    "genome",
    "gff",
    "cds",
    "pep",
)


def _identity(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def _manifest(path):
    data = json.loads(path.read_text())
    if (
        not isinstance(data, dict)
        or data.get("schema_version") != 1
        or not isinstance(data.get("taxa"), list)
        or not data["taxa"]
    ):
        raise TwigError(
            "Expected input manifest schema_version=1 and a nonempty taxa list"
        )
    seen = set()
    for row in data["taxa"]:
        if not isinstance(row, dict) or any(
            not isinstance(row.get(k), str) or not row[k] for k in _REQUIRED
        ):
            raise TwigError(f"Each taxon requires nonempty string fields: {_REQUIRED}")
        key = tuple(
            row[k] for k in ("taxon_id", "assembly_release", "annotation_release")
        ) + (row.get("specimen_id"),)
        if key in seen:
            raise TwigError("Duplicate taxon/specimen/assembly/annotation entry")
        seen.add(key)
        if "genetic_code" not in row or row.get("compartment") not in {
            "nuclear",
            "plastid",
            "mitochondrial",
        }:
            raise TwigError(
                "Declare genetic_code and compartment explicitly for every taxon"
            )
        if type(row["genetic_code"]) is not int or row["genetic_code"] < 1:
            raise TwigError("genetic_code must be a positive integer")
        if "phase_review" in row and (
            not isinstance(row["phase_review"], str) or not row["phase_review"]
        ):
            raise TwigError("phase_review must be a nonempty file path")
        for k in ("genome", "gff", "cds", "pep", "id_map", "phase_review"):
            if row.get(k):
                row[k] = str((path.parent / row[k]).resolve())
                if not Path(row[k]).is_file():
                    raise TwigError(f"Input {k} does not exist: {row[k]}")
    return data


def _mapping(row, models, cds, pep):
    """Apply explicit ID links and keep all unmatched sequence records visible."""
    mapping = {mid: (mid, mid) for mid in models}
    if row.get("id_map"):
        used = set()
        with Path(row["id_map"]).open() as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if not {"transcript_id", "cds_id", "protein_id"} <= set(
                reader.fieldnames or []
            ):
                raise TwigError(
                    "ID map requires transcript_id, cds_id, protein_id columns"
                )
            for entry in reader:
                mid = entry["transcript_id"]
                if not mid or mid in used or mid not in models:
                    raise TwigError(f"Unknown or duplicate transcript in ID map: {mid}")
                used.add(mid)
                mapping[mid] = (entry["cds_id"], entry["protein_id"])
    # Orphans are explicit subjects, rather than being silently dropped by an inner join.
    mapped_cds = {x[0] for x in mapping.values()}
    mapped_pep = {x[1] for x in mapping.values()}
    result = [(mid, cid, pid, models[mid]) for mid, (cid, pid) in mapping.items()]
    for sid in sorted((set(cds) - mapped_cds) | (set(pep) - mapped_pep)):
        result.append(
            (
                sid,
                sid if sid not in mapped_cds else None,
                sid if sid not in mapped_pep else None,
                None,
            )
        )
    return result


def _assess_literal(mid, cid, pid, model, cds, pep, code):
    """Keep pair agreement, extraction agreement and model integrity independent."""
    observations = []

    def note(code, **details):
        observations.append({"code": code, **details})

    cr, pr = cds.get(cid, []), pep.get(pid, [])
    for role, records in [("cds", cr), ("protein", pr)]:
        if len(records) != 1:
            note(f'{"missing" if not records else "duplicate"}_{role}_id')
    if model is None:
        note("missing_annotation_model")
    else:
        for issue in sorted(set(model["issues"])):
            note(issue)
    cs = cr[0]["sequence"] if len(cr) == 1 else None
    ps = pr[0]["sequence"] if len(pr) == 1 else None
    pair = "unassessed"
    if code != 1:
        note("unsupported_genetic_code", genetic_code=code)
    if cs is not None and set(cs) - set("ACGTRYSWKMBDHVN"):
        note("invalid_CDS_alphabet")
        code = None
    if cs is not None and code == 1:
        translated = _translate(cs)
        note(
            "CDS_translation_diagnostics",
            partial_terminal_bases=len(cs) % 3,
            internal_stop_counts_by_offset=[
                _strip_stop(_translate(cs[i:])).count("*") for i in range(3)
            ],
        )
        if ps is not None:
            pair = (
                "consistent"
                if _strip_stop(translated) == _strip_stop(ps)
                else "mismatch"
            )
            if pair == "mismatch":
                # Recognize only the stated convention; never pick a stop-free frame as a repair.
                normalized = _strip_stop(ps)
                if len(cs) % 3 and normalized == translated + "X":
                    note("terminal_partial_X_convention")
                    pair = "consistent_under_convention"
                elif (
                    cs[:3] in {"TTG", "CTG"}
                    and translated
                    and _strip_stop(translated)[1:] == normalized[1:]
                    and normalized[:1] == "M"
                ):
                    note("alternative_start_M_convention", codon=cs[:3])
                    pair = "consistent_under_convention"
                else:
                    note(
                        "CDS_protein_mismatch",
                        translated_length=len(_strip_stop(translated)),
                        protein_length=len(normalized),
                    )
    extraction, integrity = "unassessed", "unassessed"
    raw, coding, features = None, None, []
    if model is not None:
        features = model["features"]
        invalid = set(model["issues"]) - {"unsupported_convention"}
        if not invalid and all("sequence" in f for f in features):
            raw = "".join(f["sequence"] for f in features)
            initial = features[0]["phase"]
            coding = raw[initial:]
            # Phase refers to the next codon boundary; internal exon bases must be retained.
            length = -initial
            for index, f in enumerate(features):
                expected = initial if index == 0 else (-length) % 3
                if f["phase"] != expected:
                    note(
                        "phase_inconsistency",
                        line=f["line"],
                        observed=f["phase"],
                        expected=expected,
                    )
                length += f["end"] - f["start"]
            if initial:
                note("initial_partial_phase", bases=initial)
            # GTF commonly represents the terminal stop outside CDS features.
            stops = sorted(
                model.get("stop_features", []),
                key=lambda f: f["start"],
                reverse=features[0]["strand"] == "-",
            )
            separate_stop = "".join(f.get("sequence", "") for f in stops)
            downstream = all(
                f["contig"] == features[0]["contig"]
                and f["strand"] == features[0]["strand"]
                and (
                    f["start"] >= features[-1]["end"]
                    if f["strand"] == "+"
                    else f["end"] <= features[-1]["start"]
                )
                for f in stops
            )
            valid_stop = (
                len(separate_stop) == 3
                and _translate(separate_stop) == "*"
                and downstream
                and len(coding) % 3 == 0
            )
            if cs is not None:
                extraction = "consistent" if cs == coding else "mismatch"
                if initial and cs == raw:
                    extraction = "consistent_under_convention"
                    note("CDS_includes_initial_phase_bases", bases=initial)
                elif valid_stop and cs == coding + separate_stop:
                    extraction = "consistent_under_convention"
                    note("CDS_includes_separate_stop_codon", codon=separate_stop)
                elif extraction == "mismatch":
                    note(
                        "genome_CDS_mismatch",
                        reconstructed_length=len(coding),
                        supplied_length=len(cs),
                    )
            if set(raw) - set("ACGT"):
                note("ambiguous_genome_bases", count=sum(b not in "ACGT" for b in raw))
            if (
                code == 1
                and not model["issues"]
                and not any(x["code"] == "phase_inconsistency" for x in observations)
            ):
                aa = _translate(coding)
                if (
                    initial
                    and cs == raw
                    and ps is not None
                    and _strip_stop(aa) == _strip_stop(ps)
                ):
                    pair = "consistent_under_convention"
                    for observation in observations:
                        if observation["code"] == "CDS_protein_mismatch":
                            observation["code"] = (
                                "frame_zero_difference_explained_by_initial_phase"
                            )
                    note("protein_matches_GFF_initial_phase", phase=initial)
                positions = [
                    i for i, value in enumerate(_strip_stop(aa)) if value == "*"
                ]
                integrity = (
                    "disrupted"
                    if positions
                    else (
                        "partial"
                        if initial or len(coding) % 3
                        else "no_disruption_detected"
                    )
                )
                for pos in positions:
                    offset = initial + pos * 3
                    note(
                        "internal_stop",
                        codon=coding[pos * 3 : pos * 3 + 3],
                        coordinate_space="genome_0based_half_open",
                        contig=features[0]["contig"],
                        strand=features[0]["strand"],
                        segments=_segments(features, offset),
                        cds_offset_0based=pos * 3,
                        amino_acid_position_1based=pos + 1,
                    )
                if initial or len(coding) % 3:
                    note(
                        "partial_coding_model",
                        initial_bases=initial,
                        terminal_bases=len(coding) % 3,
                    )
                if aa[:1] != "M":
                    note("non_M_initial_translation")
                if not aa.endswith("*") and not valid_stop:
                    note("terminal_stop_absent")
    if model and "unsupported_convention" in model["issues"]:
        # Literal comparisons remain measurements, but exceptions invalidate ordinary inference.
        pair, integrity = "unassessed", "unassessed"
    return {
        "source_sequence_id": mid,
        "cds_id": cid,
        "protein_id": pid,
        "original_cds_records": cr,
        "original_protein_records": pr,
        "features": features,
        "stop_features": model.get("stop_features", []) if model else [],
        "reconstructed_raw_CDS": raw,
        "reconstructed_phase_adjusted_CDS": coding,
        "pair_consistency": pair,
        "extraction_consistency": extraction,
        "model_integrity": integrity,
        "observations": observations,
        "interpretation": "unresolved",
        "analysis_eligibility": "not_evaluated",
        "biological_classification": None,
    }


def _assess(mid, cid, pid, model, cds, pep, code, phase_review=None):
    """Retain literal evidence alongside an explicitly reviewed interpretation."""
    source = _assess_literal(mid, cid, pid, model, cds, pep, code)
    if phase_review is None:
        return source
    literal = {
        key: source[key]
        for key in (
            "reconstructed_phase_adjusted_CDS",
            "pair_consistency",
            "extraction_consistency",
            "model_integrity",
            "observations",
        )
    }
    literal["observations"] = list(literal["observations"])
    if model is None or model["issues"] or source["reconstructed_raw_CDS"] is None:
        resolution = {
            "policy": phase_review["policy"],
            "status": "unassessed",
            "selected_encoding": None,
            "effective_phases": None,
            "candidates": {},
        }
        result = source
    else:
        resolution = _resolve_phases(model["features"])
        phases = resolution["effective_phases"]
        if phases is not None:
            # Work on copies: the parsed GFF phases and retained genomic slices
            # must remain exactly as supplied, including in downstream records.
            effective = {
                **model,
                "features": [
                    {**f, "phase": phase} for f, phase in zip(model["features"], phases)
                ],
            }
            result = _assess_literal(mid, cid, pid, effective, cds, pep, code)
            result["features"] = source["features"]
        else:
            unanchored = _assess_literal(mid, cid, pid, None, cds, pep, code)
            result = {
                **source,
                "model_integrity": "unassessed",
                "pair_consistency": unanchored["pair_consistency"],
                "reconstructed_phase_adjusted_CDS": None,
                "observations": [
                    o
                    for o in unanchored["observations"]
                    if o["code"] != "missing_annotation_model"
                ]
                + [
                    o
                    for o in source["observations"]
                    if o["code"] in {"phase_inconsistency", "ambiguous_genome_bases"}
                ],
            }
            # Extraction can still be measured without choosing a frame if the
            # supplied CDS is the concatenation of the original genomic slices.
            if (
                source["original_cds_records"]
                and len(source["original_cds_records"]) == 1
            ):
                if (
                    source["original_cds_records"][0]["sequence"]
                    == source["reconstructed_raw_CDS"]
                ):
                    result["extraction_consistency"] = (
                        "consistent"
                        if model["features"][0]["phase"] == 0
                        else "consistent_under_convention"
                    )
                    result["observations"].append(
                        {"code": "CDS_matches_raw_genomic_slices"}
                    )
                else:
                    result["extraction_consistency"] = "unassessed"
    result["source_phase_assessment"] = literal
    result["phase_resolution"] = resolution
    result["observations"].append({"code": "phase_convention_review", **resolution})
    return result


def run_locus_validate(args) -> Path:
    """Write baseline or contextual evidence without modifying or filtering inputs.

    Args
    ----
    args : argparse.Namespace
        Parsed arguments from the locus-validate command.

    Returns
    -------
    Path
        Completed run directory, or dry-run report directory.

    Raises
    ------
    TwigError
        If manifest, annotation, identifiers, or file formats are invalid.
    OSError
        If sources or evidence cannot be read or written.
    ValueError
        If the input JSON is invalid.
    """
    if args.stage == "contextual":
        from twig.locus.locus_context import run_locus_context

        return run_locus_context(args)
    manifest_path = args.manifest.resolve()
    parameters = {
        "manifest": str(manifest_path),
        "stage": args.stage,
        "taxa": args.taxa,
        "dry_run": args.dry_run,
        "rule_version": RULE_VERSION,
        "read_evidence": str(args.read_evidence)
        if getattr(args, "read_evidence", None)
        else None,
    }
    run = EvidenceRun(args.outdir, "locus-validate", parameters)
    try:
        manifest_aid = run.artifact(manifest_path, "input_manifest")
        # Verify the retained manifest matches the path-resolved manifest used below.
        retained = run.root / run.manifest["artifacts"][-1]["retained_path"]
        data = _manifest(manifest_path)
        if digest_file(manifest_path) != digest_file(retained):
            raise TwigError("Manifest changed during ingestion")
        if args.taxa != "all":
            selected = set(Path(args.taxa).read_text().split())
            run.artifact(Path(args.taxa), "taxon_selection")
            unknown = selected - {r["taxon_id"] for r in data["taxa"]}
            if unknown or not selected:
                raise TwigError(f"Invalid taxon selection: {sorted(unknown)}")
            data["taxa"] = [r for r in data["taxa"] if r["taxon_id"] in selected]
        if args.dry_run:
            (run.root / "dry-run.json").write_text(json.dumps(data, indent=2) + "\n")
            run.event(
                "planning", "dry_run", {}, {"content_validated": False}, [manifest_aid]
            )
            # A planning run must not displace an actual validation result.
            run.finish("completed", publish=False)
            return run.root
        locked, results = [], []
        for row in data["taxa"]:
            sources, aids = {}, [manifest_aid]
            for role in ("genome", "gff", "cds", "pep", "id_map", "phase_review"):
                if row.get(role):
                    aid = run.artifact(Path(row[role]), role, retain=role != "genome")
                    aids.append(aid)
                    sources[role] = dict(run.manifest["artifacts"][-1])
            lock = {**row, "sources": sources}
            locked.append(lock)
            phase_review = None
            if row.get("phase_review"):
                retained_review = run.root / sources["phase_review"]["retained_path"]
                phase_review = _load_phase_review(retained_review, row, sources)
                parent = phase_review.get("parent_run_id")
                if parent and parent not in run.manifest["parent_run_ids"]:
                    run.manifest["parent_run_ids"].append(parent)
            models = _annotation(Path(row["gff"]))
            cds, pep = _records(Path(row["cds"])), _records(Path(row["pep"]))
            if not models or not cds or not pep:
                raise TwigError(
                    "Annotation must have CDS features and CDS/PEP FASTAs must not be empty"
                )
            _extract(Path(row["genome"]), models)
            for mid, cid, pid, model in _mapping(row, models, cds, pep):
                identity = {
                    "taxon_id": row["taxon_id"],
                    "specimen_id": row.get("specimen_id"),
                    "assembly_release": row["assembly_release"],
                    "annotation_release": row["annotation_release"],
                    "assembly_id": sources["genome"]["sha256"],
                    "annotation_id": sources["gff"]["sha256"],
                    "source_sequence_id": mid,
                }
                fs = model["features"] if model else []
                location = None
                if fs and len({(f["contig"], f["strand"]) for f in fs}) == 1:
                    location = {
                        "contig": fs[0]["contig"],
                        "start": min(f["start"] for f in fs),
                        "end": max(f["end"] for f in fs),
                        "strand": fs[0]["strand"],
                        "coordinate_space": "genome_0based_half_open",
                    }
                identity["location"] = location
                identity["locus_id"] = (
                    _identity([identity["assembly_id"], location]) if location else None
                )
                identity["subject_kind"] = (
                    "annotated_model" if model else "unmapped_records"
                )
                identity["model_id"] = _identity(identity)
                result = _assess(
                    mid, cid, pid, model, cds, pep, row["genetic_code"], phase_review
                )
                result["entity"] = identity
                result["schema_version"] = 2
                event_ids = []
                for observation in result.get("source_phase_assessment", {}).get(
                    "observations", []
                ):
                    event_ids.append(
                        run.event(
                            "source_phase", "observe", identity, observation, aids
                        )
                    )
                for observation in result["observations"]:
                    event_ids.append(
                        run.event("baseline", "observe", identity, observation, aids)
                    )
                result["observation_event_ids"] = event_ids
                run.event(
                    "baseline",
                    "classify",
                    identity,
                    {
                        "rule_version": RULE_VERSION,
                        "observation_event_ids": event_ids,
                        **{
                            k: result[k]
                            for k in (
                                "pair_consistency",
                                "extraction_consistency",
                                "model_integrity",
                                "interpretation",
                                "analysis_eligibility",
                            )
                        },
                    },
                    aids,
                )
                results.append(result)
            # A changed source invalidates this run; do not publish a successful pointer.
            for source in sources.values():
                if digest_file(Path(source["source_path"])) != source["sha256"]:
                    raise TwigError(
                        f'Input changed during validation: {source["source_path"]}'
                    )
        reviews = _load_read_evidence(getattr(args, "read_evidence", None), run)
        _attach_read_evidence(results, reviews)
        (run.root / "inputs.lock.json").write_text(
            json.dumps({"schema_version": 1, "taxa": locked}, indent=2) + "\n"
        )
        with (run.root / "loci.jsonl").open("w") as stream:
            for result in results:
                stream.write(json.dumps(result, allow_nan=False) + "\n")
        with (run.root / "summary.tsv").open("w") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(
                [
                    "taxon_id",
                    "annotation_release",
                    "source_sequence_id",
                    "pair_consistency",
                    "extraction_consistency",
                    "model_integrity",
                    "observations",
                    *READ_FLAGS,
                ]
            )
            for r in results:
                writer.writerow(
                    [
                        r["entity"]["taxon_id"],
                        r["entity"]["annotation_release"],
                        r["source_sequence_id"],
                        r["pair_consistency"],
                        r["extraction_consistency"],
                        r["model_integrity"],
                        ",".join(sorted({x["code"] for x in r["observations"]})),
                        *(_read_flags(r)[k] for k in READ_FLAGS),
                    ]
                )
        for name in ("inputs.lock.json", "loci.jsonl", "summary.tsv", "events.jsonl"):
            run.artifact(run.root / name, "output_" + name, retain=False)
        run.manifest["rule_version"] = RULE_VERSION
        run.manifest["source_sha256"] = {
            str(p): digest_file(p)
            for p in [
                Path(__file__),
                Path(__file__).with_name("annotation.py"),
                Path(__file__).with_name("phase.py"),
                Path(__file__).with_name("read_evidence.py"),
                Path(__file__).parents[1] / "utils" / "provenance_schema.py",
            ]
        }
        run.finish("completed")
        return run.root
    except BaseException as exc:
        if run.manifest["status"] == "running":
            run.finish("failed", f"{type(exc).__name__}: {exc}")
        raise
