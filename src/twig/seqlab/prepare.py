"""Prepare an auditable set of inputs for Twig's downstream commands."""

from loguru import logger

from twig.utils import set_log_level
import csv
import gzip
import io
import json
import shutil
from argparse import Namespace
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, wait
from contextlib import nullcontext
from functools import partial
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.cli.receipt import _Invocation
from twig.locus.reference_ids import _check_reference_ids
from twig.seqlab.fragment_coordinates import _validated_coordinates
from twig.seqlab.isoform_map import _build_maps, _open_text, _reader
from twig.seqlab.orthogroup_cds import (
    AUDIT_PARENT_COLUMNS,
    MAP,
    OLD_MAP,
    _export,
    _sha256,
)
from twig.seqlab.prepare_ids import _build_id_tables, _fasta_ids
from twig.seqlab.protein_identity import (
    _namespace_check,
    _sample_rows,
    _verify_group_receipt,
)
from twig.utils.exceptions import TwigError

_INPUTS = ("gff", "cds", "pep", "genome")
_LOCUS_FIELDS = ("specimen_id", "assembly_release", "annotation_release", "compartment")
_PATH_FIELDS = (
    *_INPUTS,
    "id_map",
    "phase_review",
    "assembler_parent_map",
    "transcripts",
    "validation_manifest",
)


def _read_samples(path):
    """Read the existing sample schema, including its annotation column alias."""
    samples = {}
    for row in _sample_rows(path, set()):
        assembly = row["assembly"]
        gff, annotation = row.get("gff"), row.get("annotation")
        if (
            gff
            and annotation
            and (path.parent / gff).resolve() != (path.parent / annotation).resolve()
        ):
            raise TwigError(f"{assembly}: gff and annotation paths disagree")
        row["gff"] = gff or annotation or ""
        files = {
            key: (path.parent / row[key]).resolve()
            for key in _PATH_FIELDS
            if row.get(key)
        }
        if not set(files).intersection(_INPUTS):
            raise TwigError(f"{assembly}: supply a GFF, CDS, PEP or genome path")
        for key, source in files.items():
            if not source.is_file():
                raise TwigError(f"{assembly}: {key} file is unavailable at {source}")
        metadata = {
            key: row[key]
            for key in (
                *_LOCUS_FIELDS,
                "genetic_code",
                "proteins",
                "source_kind",
                "reference_role",
            )
            if row.get(key)
        }
        if metadata.get("source_kind", "genome") not in {"genome", "transcriptome"}:
            raise TwigError(f"{assembly}: source_kind must be genome or transcriptome")
        if "validation_manifest" in files and (
            metadata.get("source_kind") == "transcriptome"
            or not {"genome", "gff"} <= files.keys()
        ):
            raise TwigError(
                f"{assembly}: validation_manifest requires the sample's genome and genomic GFF"
            )
        if "transcripts" in files and (
            metadata.get("source_kind") != "transcriptome"
            or not {"cds", "gff"} <= files.keys()
        ):
            raise TwigError(
                f"{assembly}: transcripts requires source_kind=transcriptome, CDS and transcript-coordinate GFF"
            )
        if "id" in row:
            from twig.seqlab.phases import _identity

            metadata["assembly_identity"] = _identity(row)
        samples[assembly] = (files, metadata)
    return samples


def _protein_links(samples, crosswalk):
    """Index exported IDs and the explicit source links for selected samples."""
    links = defaultdict(dict)
    check_namespace = _namespace_check(samples)
    with _open_text(crosswalk) as stream:
        rows = _reader(
            stream, crosswalk, {"assembly", "exported_protein_id", "source_protein_id"}
        )
        for row in rows:
            assembly, protein = row["assembly"], row["exported_protein_id"]
            if assembly not in samples:
                continue
            if (
                None in row
                or None in row.values()
                or not protein
                or not row["source_protein_id"]
                or protein in links[assembly]
            ):
                raise TwigError(
                    f"{crosswalk}:{rows.line_num}: invalid or duplicate protein link"
                )
            check_namespace(assembly, protein)
            links[assembly][protein] = (
                row["source_protein_id"],
                row.get("source_cds_id", ""),
            )
    return links


def _check_proteins(path, expected, links, require_complete=False):
    """Match each exported ID or its explicit source alias to one PEP record."""
    observed = _fasta_ids(path)
    matched = set()
    for protein in expected:
        options = {protein}
        if protein in links:
            options.add(links[protein][0])
        hits = options & observed
        if len(hits) != 1 or hits & matched:
            raise TwigError(
                f"{path}: expected one distinct protein record for {protein}"
            )
        matched.update(hits)
    if require_complete and matched != observed:
        raise TwigError(
            f"{path}: --infer-unassigned requires a mapping for every submitted PEP record"
        )


def _assembler_parents(root, assembly, path, links):
    """Resolve explicitly supplied source protein IDs to within-sample assembler groups."""
    assignments = {}
    sources = {value[0] for value in links.values()}
    with _open_text(path) as stream:
        reader = _reader(stream, path, {"protein_id", "parent_id"})
        for row in reader:
            protein, parent = row["protein_id"], row["parent_id"]
            if (
                None in row
                or protein not in sources
                or protein in assignments
                or not parent
                or parent != parent.strip()
            ):
                raise TwigError(
                    f"{path}:{reader.line_num}: invalid or duplicate assembler parent"
                )
            assignments[protein] = parent
    target = root / "assembler-parents"
    target.mkdir(exist_ok=True)
    destination = target / f"{assembly}.tsv.gz"
    with destination.open("xb") as raw, gzip.GzipFile(
        filename="", fileobj=raw, mode="wb", mtime=0
    ) as compressed, io.TextIOWrapper(compressed, newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(AUDIT_PARENT_COLUMNS)
        for protein, (source, _) in links.items():
            writer.writerow((protein, source, "", assignments.get(source, "")))
    return destination


def _group_inputs(args, samples, links, root, pins, parent_paths, generated, execute):
    """Build checked alignment inputs from an explicit CDS map or the crosswalk."""
    mapping = generated
    if mapping is None:
        raise TwigError("--groups requires sample sequence files with exact CDS links")
    map_pin = _sha256(mapping)

    expected = defaultdict(set)
    with mapping.open(newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if next(rows, None) not in (MAP, OLD_MAP):
            raise TwigError(f"{mapping}: expected {' '.join(MAP)} columns")
        for assembly, protein, cds in rows:
            if assembly not in samples or protein in expected[assembly]:
                raise TwigError(
                    f"{mapping}:{rows.line_num}: unexpected assembly or repeated protein"
                )
            crosswalk_cds = links.get(assembly, {}).get(protein, ("", ""))[1]
            if crosswalk_cds and crosswalk_cds != cds:
                raise TwigError(
                    f"{mapping}:{rows.line_num}: CDS mapping disagrees with the crosswalk for {protein}"
                )
            expected[assembly].add(protein)
    exports, validations = {}, []
    for assembly, (files, metadata) in samples.items():
        if "cds" not in files or not expected[assembly]:
            raise TwigError(
                f"{assembly}: groups require a CDS FASTA and exact protein-to-CDS links"
            )
        if "pep" in files:
            validations.append(
                (files["pep"], expected[assembly], links.get(assembly, {}))
            )
        elif args.infer_unassigned:
            raise TwigError(
                f"{assembly}: --infer-unassigned requires the submitted PEP FASTA"
            )
        count = int(metadata["proteins"]) if "proteins" in metadata else None
        exports[assembly] = (files["cds"], count, pins[assembly]["cds"]["sha256"])
    if validations:
        check = partial(_check_proteins, require_complete=args.infer_unassigned)
        for _ in execute(check, *zip(*validations, strict=True)):
            pass
    return _export(
        exports,
        args.groups.resolve(strict=True),
        mapping,
        map_pin,
        root / "orthogroups",
        args.batches,
        parent_paths,
        (1 if args.min_samples is None else args.min_samples)
        if not args.min_samples_map
        else None,
        unassigned_path=args.unassigned.resolve(strict=True)
        if args.unassigned
        else None,
        infer_unassigned=args.infer_unassigned,
        min_samples_map=args.min_samples_map.resolve(strict=True)
        if args.min_samples_map
        else None,
        execute=execute,
        source_links=links,
        assembly_map={
            s: m["assembly_identity"]["sample"]
            for s, (_, m) in samples.items()
            if "assembly_identity" in m
        },
        parent_types={
            t: (
                "assembler"
                if "assembler_parent_map" in f
                else "transcript_gff"
                if m.get("source_kind") == "transcriptome"
                else "gff"
            )
            for t, (f, m) in samples.items()
        },
    )


def _locus_references(root, samples):
    """Write reference availability and a validator manifest for fully specified bundles."""
    references, validator = {}, []
    for assembly, (files, metadata) in samples.items():
        missing = [role for role in _INPUTS if role not in files]
        missing.extend(
            key
            for key in ("assembly_release", "annotation_release")
            if key not in metadata
        )
        if "genetic_code" in metadata and int(metadata["genetic_code"]) < 1:
            raise TwigError(f"{assembly}: genetic_code must be a positive integer")
        if "compartment" in metadata and metadata["compartment"] not in {
            "nuclear",
            "plastid",
            "mitochondrial",
        }:
            raise TwigError(f"{assembly}: unrecognized compartment")
        genome, gff = (
            str(files[role]) if role in files else "" for role in ("genome", "gff")
        )
        transcriptome = metadata.get("source_kind") == "transcriptome"
        references[assembly] = (
            genome,
            gff,
            "transcript_coordinates"
            if transcriptome
            else ("available" if genome and gff else "incomplete"),
            ",".join(missing),
        )
        if not missing and not transcriptome:
            entry = {
                "sample_id": assembly,
                **{
                    key: str(path)
                    for key, path in files.items()
                    if key != "validation_manifest"
                },
            }
            entry.update(
                {key: metadata[key] for key in _LOCUS_FIELDS if key in metadata}
            )
            # Ingest removes organelle contigs, so sheet genomes are nuclear
            # unless an old sheet still says otherwise.
            entry["genetic_code"] = int(metadata.get("genetic_code", 1))
            entry.setdefault("compartment", "nuclear")
            validator.append(entry)
    with (root / "locus-references.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "assembly",
                "genome",
                "gff",
                "reference_status",
                "missing_for_baseline_validation",
            )
        )
        writer.writerows((assembly, *values) for assembly, values in references.items())
    if validator:
        _write_json(
            root / "locus-validate.json", {"schema_version": 1, "samples": validator}
        )
    return len(validator)


def _write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def _file_state(path):
    status = path.stat()
    return (
        status.st_dev,
        status.st_ino,
        status.st_size,
        status.st_mtime_ns,
        status.st_ctime_ns,
    )


def _parallel_map(pool, function, *inputs):
    """Finish worker writes before any stage can remove its temporary files."""
    futures = []
    try:
        for values in zip(*inputs, strict=True):
            futures.append(pool.submit(function, *values))
        return [future.result() for future in futures]
    finally:
        for future in futures:
            future.cancel()
        wait(futures)


def _pin_sample(files, parent_receipt):
    return {
        role: {
            "path": str(path),
            "sha256": parent_receipt["gff_sha256"]
            if role == "gff" and parent_receipt
            else _sha256(path),
        }
        for role, path in files.items()
    }


def _register(targets, references, samples, sample_path, reference_path, source_states):
    """Use identical identity and assembly rules on new and added panels."""
    assemblies = {r["files"]["genome"]["sha256"]: t for t, r in references.items()}
    for name, (files, metadata) in targets.items():
        study = name in samples
        role = metadata.get("reference_role", "anchor")
        if role not in {"anchor", "supplemental"}:
            raise TwigError(f"{name}: reference_role must be anchor or supplemental")
        reference_files = {k: v for k, v in files.items() if k in {*_INPUTS, "id_map"}}
        if (
            not set(_INPUTS) <= reference_files.keys()
            or metadata.get("source_kind", "genome") != "genome"
            or metadata.get("genetic_code", "1") != "1"
            or metadata.get("compartment", "nuclear") != "nuclear"
            or (not study and files.keys() - reference_files.keys())
        ):
            raise TwigError(
                "External review requires a nuclear code-1 genome, GFF, CDS and PEP; optional id_map"
            )
        source_states.update(
            {path: _file_state(path) for path in reference_files.values()}
        )
        manifest = sample_path if study else reference_path
        pins = _pin_sample(reference_files, {})
        genome = pins["genome"]["sha256"]
        if genome in assemblies:
            raise TwigError(
                f"{name} and {assemblies[genome]} share a reference assembly. Register it once."
            )
        assemblies[genome] = name
        references[name] = dict(
            assembly=name,
            role=role,
            study=study,
            metadata=metadata,
            files=pins,
            manifest=str(manifest),
            manifest_sha256=_sha256(manifest),
        )
    if references and not any(ref["role"] == "anchor" for ref in references.values()):
        raise TwigError("Provide at least one anchor reference")


def _add_references(meta, path, output):
    """Append external targets to an independent map without changing the original project."""
    path = path.resolve(strict=True)
    refs = _read_samples(path)
    targets = dict(meta.get("reference_targets", {}))
    if not targets and meta.get("external_reference"):
        from twig.locus.reference_index import _targets

        targets = _targets(meta)
    if duplicates := refs.keys() & (meta["assemblies"].keys() | targets.keys()):
        raise TwigError(f"Reference names already registered: {sorted(duplicates)}")
    states = {path: _file_state(path)}
    _register(refs, targets, meta["assemblies"], None, path, states)
    for name in refs:
        ref = targets[name]
        ref["id_links"] = _check_reference_ids(
            {k: Path(p["path"]) for k, p in ref["files"].items()},
            name,
            path,
            output / f"reference-id-links.{name}.tsv",
        )
        ref["added"] = True
    for file, state in states.items():
        if _file_state(file) != state:
            raise TwigError(f"Reference input changed: {file}")
    return targets


def _prepare(args):
    invocation = _Invocation(args)
    output = args.output.absolute()
    if output.exists() or output.is_symlink():
        raise TwigError(f"Output already exists: {output}")
    if args.workers < 1:
        raise TwigError("--workers must be at least 1")
    if args.groups is None and (
        args.min_samples is not None
        or args.min_samples_map is not None
        or args.unassigned is not None
        or args.infer_unassigned
    ):
        raise TwigError(
            "--min-samples, --min-samples-map, --unassigned and --infer-unassigned require --groups"
        )
    if (
        args.groups
        and args.groups.is_dir()
        and (args.unassigned or args.infer_unassigned)
    ):
        raise TwigError(
            "Use an explicit grouped MCL TSV with --unassigned or --infer-unassigned"
        )
    sample_path = args.samples.resolve(strict=True)
    ingested = None
    if args.groups is None:
        logger.warning(
            "Running twig graft without --groups is deprecated: twig "
            "ingest now runs these input checks. It will be removed in a later "
            "release."
        )
    else:
        from twig.utils.ingested import require_ingested

        ingested = require_ingested(sample_path, "graft")
    sample_pin = _sha256(sample_path)
    samples = _read_samples(sample_path)
    if args.groups is not None and ingested:
        # Ingest counted every protein; the export must account for each one.
        for assembly, count in ingested.get("checks", {}).get("proteins", {}).items():
            if assembly in samples:
                samples[assembly][1]["proteins"] = str(count)
    logger.info(f"Checking sequence identities for {len(samples)} assemblies.")
    source_states = {
        path: _file_state(path)
        for files, _ in samples.values()
        for path in files.values()
    }
    group_source = args.groups.resolve(strict=True) if args.groups else None
    family_receipt = (
        _verify_group_receipt(group_source, samples) if group_source else None
    )
    if family_receipt:
        source_states[group_source] = _file_state(group_source)
    references = {}
    targets = {
        name: data for name, data in samples.items() if data[1].get("reference_role")
    }
    if reference_path := getattr(args, "external_reference", None):
        reference_path = reference_path.resolve(strict=True)
        source_states[reference_path] = _file_state(reference_path)
        refs = _read_samples(reference_path)
        if shared := refs.keys() & samples.keys():
            raise TwigError(
                f"Use reference_role in samples.tsv for study targets: {sorted(shared)}"
            )
        targets.update(refs)
    _register(
        targets,
        references,
        samples,
        sample_path,
        reference_path if getattr(args, "external_reference", None) else None,
        source_states,
    )
    executor = (
        ProcessPoolExecutor(
            max_workers=args.workers,
            mp_context=get_context("spawn"),
            # Spawned workers start with loguru's default format.
            initializer=set_log_level,
            initargs=("INFO",),
        )
        if args.workers > 1
        else nullcontext()
    )
    with (
        TemporaryDirectory(prefix=".twig-prepare-", dir=output.parent) as work,
        executor as pool,
    ):
        execute = partial(_parallel_map, pool) if pool else map
        root = Path(work) / "prepared"
        root.mkdir()
        for name, reference in references.items():
            filename = (
                "reference-id-links.tsv"
                if len(references) == 1
                else f"reference-id-links.{name}.tsv"
            )
            reference["id_links"] = _check_reference_ids(
                {key: Path(pin["path"]) for key, pin in reference["files"].items()},
                name,
                Path(reference["manifest"]),
                root / filename,
            )
        crosswalk, generated, inferred = None, None, {}
        if any(
            "pep" in files or (args.groups is not None and "cds" in files)
            for files, _ in samples.values()
        ):
            crosswalk, generated, inferred, translation = _build_id_tables(
                root, samples, include_cds_only=args.groups is not None, execute=execute
            )
            if args.groups is not None:
                unresolved = {
                    assembly: sum(statuses.values()) - statuses.get("matched", 0)
                    for assembly, statuses in inferred.items()
                    if sum(statuses.values()) != statuses.get("matched", 0)
                }
                if unresolved:
                    raise TwigError(
                        f"Unresolved CDS links by assembly: {unresolved}. "
                        "Run twig ingest and review its review/id-link-review.tsv."
                    )
        crosswalk_pin = _sha256(crosswalk) if crosswalk else None
        links = _protein_links(samples, crosswalk) if crosswalk else {}
        if crosswalk and not links:
            raise TwigError(
                "Protein crosswalk contains no records for the assemblies in this run"
            )
        annotations = {
            assembly: files["gff"]
            for assembly, (files, _) in samples.items()
            if "gff" in files and links.get(assembly)
        }
        parents = (
            _build_maps(
                annotations,
                crosswalk.resolve(),
                root / "isoform-parents",
                f"../{crosswalk.name}" if generated else None,
                execute=execute,
            )
            if annotations
            else None
        )
        parent_info = parents["assemblies"] if parents else {}
        pins = dict(
            zip(
                samples,
                execute(
                    _pin_sample,
                    (files for files, _ in samples.values()),
                    (parent_info.get(assembly, {}) for assembly in samples),
                ),
                strict=True,
            )
        )
        parent_paths = {
            assembly: root / "isoform-parents" / entry["map"]
            for assembly, entry in parent_info.items()
        }
        for name, reference in references.items():
            if reference["study"]:
                continue
            for sample, inputs in pins.items():
                if (
                    inputs.get("genome", {}).get("sha256")
                    == reference["files"]["genome"]["sha256"]
                ):
                    raise TwigError(
                        f"{name} duplicates study genome {sample}. Set reference_role on the study row."
                    )

        for assembly, (files, metadata) in samples.items():
            if "assembler_parent_map" in files:
                if metadata.get("source_kind") != "transcriptome" or not links.get(
                    assembly
                ):
                    raise TwigError(
                        f"{assembly}: assembler parents require transcriptome protein identities"
                    )
                parent_paths[assembly] = _assembler_parents(
                    root, assembly, files["assembler_parent_map"], links[assembly]
                )
        receipt = {
            "effective_parent_maps": {
                t: str(path.relative_to(root)) for t, path in parent_paths.items()
            },
            "schema_version": 1,
            "sample_manifest": str(sample_path),
            "sample_manifest_sha256": sample_pin,
            "assemblies": pins,
            "source_kind": {
                t: m.get("source_kind", "unspecified") for t, (_, m) in samples.items()
            },
            "workers": args.workers,
            "protein_crosswalk": (
                crosswalk.name
                if generated
                else str(crosswalk.resolve())
                if crosswalk
                else None
            ),
            "protein_crosswalk_sha256": crosswalk_pin,
            "parent_maps": sorted(parent_paths),
            "assemblies_without_parent_maps": sorted(
                samples.keys() - parent_paths.keys()
            ),
            "locus_validation_assemblies": _locus_references(root, samples),
        }
        identities = {
            s: m["assembly_identity"]
            for s, (_, m) in samples.items()
            if "assembly_identity" in m
        }
        if identities:
            receipt["assembly_identities"] = identities
        if coordinates := _validated_coordinates(root, pins):
            receipt["validated_coordinates"] = coordinates
        if family_receipt:
            receipt["family_inference_sha256"] = family_receipt
        if references:
            receipt["reference_targets"] = references
            # The legacy single-reference path must never silently pick a panel member.
            if len(references) == 1 and not next(iter(references.values()))["study"]:
                receipt["external_reference"] = next(iter(references.values()))
        if generated:
            receipt["translation_qc"] = {
                "path": "translation-qc.tsv",
                "sha256": _sha256(root / "translation-qc.tsv"),
                "by_assembly": translation,
                "default_genetic_code": 1,
            }
            receipt["generated_identity_links"] = {
                "pep": "pep",
                "protein_to_cds": generated.name,
                "protein_to_cds_sha256": _sha256(generated),
                "review": "id-link-review.tsv",
                "by_assembly": inferred,
            }
        if generated:
            matched = sum(counts.get("matched", 0) for counts in inferred.values())
            total = sum(sum(counts.values()) for counts in inferred.values())
            logger.info(
                f"Matched {matched}/{total} CDS links. "
                f"Parent maps available for {len(parent_paths)}/{len(samples)} assemblies."
            )
        if args.groups is not None:
            logger.info("Exporting family CDS and checking sample coverage.")
            receipt["orthogroups"] = _group_inputs(
                args, samples, links, root, pins, parent_paths, generated, execute
            )
        if family_receipt:
            family_path = group_source.parent / "twig-families.json"
            if (
                _sha256(family_path) != family_receipt
                or receipt["orthogroups"]["orthogroups_sha256"]
                != json.loads(family_path.read_text())["memberships_sha256"]
            ):
                raise TwigError(
                    f"{args.groups}: family evidence changed during preparation"
                )
            from twig.seqlab.native_neighborhoods import _prepare_native

            receipt["family_inputs"] = {
                "families": str(group_source.parent),
                "search": json.loads(family_path.read_text()).get("search_path"),
            }
            _prepare_native(root, group_source, receipt)
        if args.groups is not None and args.min_samples_map:
            # Coverage needs only these two small tables after a handoff to a cluster.
            policy_dir = root / "coverage"
            policy_dir.mkdir()
            for name, source, pin in (
                ("samples", sample_path, sample_pin),
                (
                    "rule",
                    args.min_samples_map,
                    receipt["orthogroups"]["selection"]["min_samples_map_sha256"],
                ),
            ):
                target = policy_dir / (
                    name + (".tsv.gz" if source.suffix == ".gz" else ".tsv")
                )
                shutil.copyfile(source, target)
                if _sha256(target) != pin:
                    raise TwigError(f"Coverage input changed: {source}")
                receipt.setdefault("coverage_files", {})[name] = str(
                    target.relative_to(root)
                )
        if _sha256(sample_path) != sample_pin:
            raise TwigError("Sample manifest changed during preparation")
        for path, state in source_states.items():
            if _file_state(path) != state:
                raise TwigError(f"Sample file changed during preparation: {path}")
        if (
            references
            and receipt.get("orthogroups", {}).get("selection", {}).get("eligible")
            and not getattr(args, "skip_mapping", False)
        ):
            if hasattr(args, "map_groups"):
                from twig.locus.reference_map import _tools

                # A missing executable should not strand a new preparation.
                _tools(args)
            receipt["automatic_mapping"] = "reference-map"
        receipt.update(invocation.fields())
        _write_json(root / "prepare.json", receipt)
        if output.exists() or output.is_symlink():
            raise TwigError(f"Output already exists: {output}")
        root.rename(output)
    return receipt


def _map_options(args, prepared, output):
    """Keep the membership table separate from the optional family selector."""
    return Namespace(
        **{
            **vars(args),
            "prepared": prepared,
            "output": output,
            "groups": getattr(args, "map_groups", None),
        }
    )


def _existing(args):
    """Handle remapping, restart and Slurm workers without re-exporting CDS."""
    from twig.locus.reference_map import run_reference_map

    if args.samples:
        if args.finalize or args.resume or args.batch is not None:
            raise TwigError("Use -o DIR alone with --resume, --batch or --finalize")
        if args.workers < 1 or args.threads < 1:
            raise TwigError("--workers and --threads must be positive")
        return False
    if any(
        (
            args.groups,
            args.unassigned,
            args.infer_unassigned,
            args.min_samples is not None,
            args.min_samples_map,
            args.skip_mapping,
        )
    ):
        raise TwigError("Family membership, coverage and --skip-mapping require -i TSV")
    if args.prepared is None and not (
        args.resume or args.finalize or args.batch is not None
    ):
        raise TwigError("Supply -i TSV or --prepared DIR")
    if not args.prepared and args.external_reference:
        raise TwigError("Use --prepared with a new output to add references")
    root = args.output.resolve()
    if not args.prepared and (root / "prepare.json").is_file():
        root = root / "reference-map"
    run_reference_map(_map_options(args, args.prepared, root))
    return True


def run_prepare(args: Namespace) -> None:
    """Verify sample inputs and prepare optional parent maps and alignment work lists.

    Args
    ----
    args : argparse.Namespace
        Sample manifest, optional group source and coverage rules, worker
        count, and a new directory for the downstream handoff.

    Returns
    -------
    None
        Writes a versioned handoff, source references and requested outputs.

    Raises
    ------
    TwigError
        If an input or group membership cannot be verified.

    Notes
    -----
    Preparation and mapping workers send temporary files, including DIAMOND
    and minimap2 scratch, to a node-local directory chosen by ``--tmpdir`` or
    ``TWIG_TMPDIR`` (see :mod:`twig.utils.scratch`).
    """
    if getattr(args, "slurm_scripts", None) or getattr(args, "slurm_init", None):
        return _run_prepare(args)
    from twig.utils.scratch import process_scratch

    with process_scratch(getattr(args, "tmpdir", None), command="prepare"):
        return _run_prepare(args)


def _run_prepare(args: Namespace) -> None:
    """Run preparation; see :func:`run_prepare`."""
    try:
        if getattr(args, "slurm_scripts", None):
            from twig.seqlab.prepare_slurm import _write_scripts

            _write_scripts(args)
            return
        if hasattr(args, "map_groups") and _existing(args):
            return
        requested = any(
            (
                getattr(args, "map_groups", None),
                getattr(args, "group_range", None),
                getattr(args, "slurm_init", None) is not None,
            )
        )
        if getattr(args, "skip_mapping", False) and (args.diamond or args.minimap2):
            raise TwigError("Tool overrides require enabled reference mapping")
        if requested and (not args.groups or args.skip_mapping):
            raise TwigError(
                "Mapping options need family membership and enabled reference mapping"
            )
        receipt = _prepare(args)
        if dest := receipt.get("automatic_mapping"):
            from twig.locus.reference_map import run_reference_map

            mapping = _map_options(args, args.output, args.output / dest)
            mapping.external_reference = None
            run_reference_map(mapping)
        elif requested:
            raise TwigError("No reference targets or eligible families for mapping")
    except (KeyError, OSError, ValueError) as error:
        raise TwigError(str(error)) from error
    if groups := receipt.get("orthogroups"):
        selection = groups["selection"]
        logger.info(
            f"{selection['eligible']}/{groups['groups']} families eligible. "
            "See orthogroups/selection/eligible.tsv."
        )
    print(
        json.dumps(
            {
                "assemblies": len(receipt["assemblies"]),
                "parent_maps": len(receipt["parent_maps"]),
                "locus_validation_assemblies": receipt["locus_validation_assemblies"],
                "orthogroups": receipt.get("orthogroups", {}).get("groups", 0),
                **(
                    {"reference_id_links": receipt["external_reference"]["id_links"]}
                    if "external_reference" in receipt
                    else {
                        "reference_id_links": {
                            k: v["id_links"]
                            for k, v in receipt["reference_targets"].items()
                        }
                    }
                    if "reference_targets" in receipt
                    else {}
                ),
                "output": str(args.output.absolute()),
            },
            indent=2,
        )
    )
