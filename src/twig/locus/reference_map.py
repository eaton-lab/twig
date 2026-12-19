"""Project a prepared panel of candidate copies before alignment."""

import csv
from concurrent.futures import ThreadPoolExecutor
import json
import os
import shutil
import subprocess
from argparse import Namespace
from pathlib import Path
from tempfile import TemporaryDirectory

from loguru import logger

from twig.cli.receipt import _Invocation
from twig.locus.annotation import _annotation, _unique_fasta
from twig.locus.projection_calls import _call, _placement, _protect
from twig.locus.reference_ids import (
    _LINKED,
    _reference_phases,
    _report_reference_phases,
)
from twig.locus.reference_index import _index, _models, _targets
from twig.locus.reference_projection import _genome, _proteins
from twig.locus.transcript_review import _queries, _search
from twig.seqlab.align_selection import _select_align_groups
from twig.seqlab.family_workflow import _load_panel, _locked_path
from twig.utils import TwigError, set_log_level
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.slurm_plan import (
    _batch_assignments,
    _batches,
    _finalize,
    _initialize,
    _load_slurm,
    _lock,
    _run_batch,
    _slurm_options,
)
from twig.utils.legacy import DictReader, upgrade_receipt

_COMMAND = "prepare"


def _tools(args):
    tools = {}
    for key in ("diamond", "minimap2"):
        path = shutil.which(str(getattr(args, key) or key))
        if not path:
            raise TwigError(f"Cannot locate {key} for reference mapping")
        path = Path(path).resolve()
        tools[key] = dict(path=str(path), sha256=digest_file(path))
    return tools


def _code():
    root = Path(__file__).resolve().parents[1]
    code = {
        name: digest_file(Path(__file__).with_name(name + ".py"))
        for name in (
            "reference_map",
            "reference_index",
            "reference_graph",
            "gene_parts",
            "reference_projection",
            "projection_calls",
            "transcript_review",
            "reference_ids",
            "annotation",
            "phase",
            "locus_validate",
        )
    }
    for module in (
        "seqlab/homolog_blocks",
        "seqlab/family_context",
        "hgt/neighborhood",
    ):
        code[module] = digest_file(root / (module + ".py"))
    return code


def _map_target(work, index, ref, groups, args):
    name = ref["assembly"]
    folder = work / name
    folder.mkdir()
    # Never count an assembly's own sequence as independent support.
    native = {
        r["pid"] for rows in groups.values() for r in rows if r["assembly"] == name
    }
    for f in ("peptides.fa", "coding.fa", "transcripts.fa"):
        if not native or not (work / f).stat().st_size:
            os.link(work / f, folder / f)
        else:
            with (folder / f).open("x") as stream:
                for header, seq in _unique_fasta(work / f):
                    if header.split()[0] not in native:
                        stream.write(f">{header}\n{seq}\n")
    if (folder / "peptides.fa").stat().st_size:
        _search(folder, {}, args, index=index / name)
    else:
        for fname in ("hits.tsv", "coding.paf", "transcripts.paf"):
            (folder / fname).touch()
    models, bins, exons, orders = _models(index / name)
    hits = _proteins(folder / "hits.tsv", models)
    coding = _genome(folder / "coding.paf", bins)
    transcripts = _genome(folder / "transcripts.paf", bins, coding=False)
    exceptions = {p for p, r in models.items() if r["status"] != "verified"}
    for rows in groups.values():
        for row in rows:
            if name == row["assembly"]:
                # The assembly's own verified annotation has no independent vote.
                model = models.get(row["source_protein"], {})
                gene = (
                    model.get("gene", "") if model.get("status") == "verified" else ""
                )
                result = dict(
                    gene=gene,
                    disposition="native_target" if gene else "unresolved_native",
                )
            else:
                result = _placement(
                    row, hits, coding, transcripts, exceptions, exons, orders
                )
            row["placements"][name] = result


def _batch(root, batch, plan, pin, args):
    prepared = Path(plan["prepared"])
    prep = upgrade_receipt(
        json.loads(
            _locked_path(prepared / "prepare.json", plan["prepared_sha256"]).read_text()
        )
    )
    targets = plan.get("targets") or _targets(prep)
    for ref in targets.values():
        ids = ref.get("id_links")
        if ids:
            _locked_path(
                (root if ref.get("added") else prepared) / ids["path"], ids["sha256"]
            )
    if plan["code"] != _code():
        raise TwigError("Reference mapping code changed. Start a new mapping project.")
    for key, tool in plan["tools"].items():
        setattr(args, key, _locked_path(Path(tool["path"]), tool["sha256"]))
    names = plan["batches"][batch]
    panel, _, _, _ = _load_panel(
        Namespace(prepared=prepared, groups=names), all_eligible=True
    )
    index, links = getattr(args, "_shared_index", None) or _index(
        root, targets, args, pin
    )
    logger.info("Mapping {:,} families in batch {}", len(panel), batch)
    work = root / "searches" / batch
    work.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=work) as temp:
        folder = Path(temp)
        groups = _queries(prepared, prep, panel, None, folder)
        for name, ref in targets.items():
            logger.info("Projecting batch {} onto {}", batch, name)
            try:
                _map_target(folder, index, ref, groups, args)
            finally:
                for f in (
                    "commands.json",
                    "search.log",
                    "diamond.version",
                    "minimap2.version",
                ):
                    if (folder / name / f).is_file():
                        shutil.copyfile(folder / name / f, work / f"{name}.{f}")
        files = {}
        for g, members in groups.items():
            records = {r["pid"]: r for r in members}
            for row in members:
                _call(row, targets, links)
            _protect(records)
            path = root / "families" / f"{g}.json"
            _atomic_json(path, dict(parent=g, records=records))
            files[g] = digest_file(path)
    _atomic_json(
        work / "batch.json",
        dict(plan=pin, files=files, index=digest_file(index / "index.json")),
    )


def _verify_batch(root, plan, pin, batch):
    meta = json.loads((root / "searches" / batch / "batch.json").read_text())
    if meta["plan"] != pin or set(meta["files"]) != set(plan["batches"][batch]):
        raise TwigError(f"Inconsistent reference mapping batch {batch}")
    _locked_path(root / "index/index.json", meta["index"])
    for g, sha in meta["files"].items():
        _locked_path(root / "families" / f"{g}.json", sha)
    return meta["files"]


def _publish(root, plan, pin):
    index = root / "index"
    metadata = json.loads((index / "index.json").read_text())
    if metadata["plan"] != pin or plan["code"] != _code():
        raise TwigError("Mapping plan or code changed before publication")
    for name in ("correspondence.tsv", "relationships.tsv"):
        _locked_path(index / name, metadata["files"][name])
    _locked_path(Path(plan["prepared"]) / "prepare.json", plan["prepared_sha256"])
    files = {}
    with TemporaryDirectory(dir=root) as temp:
        table = Path(temp) / "assignments.tsv"
        with table.open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "family",
                    "protein_id",
                    "assembly",
                    "parent_type",
                    "contig",
                    "source_parent",
                    "candidate_copy",
                    "support",
                    "protect",
                    "flags",
                    "copy_loci",
                    "missing_anchors",
                    "ambiguous_anchors",
                    "supplemental_support",
                ]
            )
            for batch in plan["batches"]:
                files.update(_verify_batch(root, plan, pin, batch))
                for g in plan["batches"][batch]:
                    data = json.loads((root / "families" / f"{g}.json").read_text())
                    for p, r in data["records"].items():
                        writer.writerow(
                            [
                                g,
                                p,
                                r["assembly"],
                                r["parent_type"],
                                r["contig"],
                                r["parent"],
                                r["copy"],
                                r["support"],
                                bool(r["protect"]),
                                ",".join(r["flags"]),
                                json.dumps(r["copy_loci"], sort_keys=True),
                                ",".join(r["missing_anchors"]),
                                ",".join(r["ambiguous_anchors"]),
                                ",".join(r["supplemental_support"]),
                            ]
                        )
        table.replace(root / table.name)
    _atomic_json(
        root / "map.json",
        dict(
            format="twig-reference-map-v1",
            plan_sha256=pin,
            prepared_sha256=plan["prepared_sha256"],
            families=files,
            assignments=digest_file(root / "assignments.tsv"),
            index=digest_file(root / "index/index.json"),
        ),
    )
    logger.info("Published {:,} mapped families in {}", len(files), root)


def _check_prepared_phases(prepared, targets):
    """Warn once at submission, including for projects prepared before phase checks."""
    for name, ref in targets.items():
        ids = ref.get("id_links")
        if not ids:
            logger.warning(
                "{}: no stored reference links to check CDS phases. Run twig graft again.",
                name,
            )
            continue
        gff = ref["files"]["gff"]
        table = _locked_path(prepared / ids["path"], ids["sha256"])
        summary = ids.get("phase_check")
        if summary is None:
            # Read the pinned inputs once, never mutating an older PREP or
            # repeating the annotation scan in every Slurm worker.
            models = _annotation(_locked_path(Path(gff["path"]), gff["sha256"]))
            with table.open(newline="") as stream:
                pairs = (
                    (r["protein_id"], r["transcript_id"])
                    for r in DictReader(stream, delimiter="\t")
                    if r["status"] in _LINKED
                )
                _, summary = _reference_phases(models, pairs)
            del models
            table = None
        _report_reference_phases(name, gff["path"], summary, table)


def _run(args):
    root = args.output.resolve()
    invocation = _Invocation(args)
    plan_path = root / "mapping-plan.json"
    if getattr(args, "workers", 1) < 1:
        raise TwigError("--workers must be positive")
    if args.resume and (args.external_reference or args.batch is not None):
        raise TwigError("Resume uses the original reference targets and batches")
    if args.resume and not args.prepared:
        if args.groups or args.group_range or args.batch is not None:
            raise TwigError("Resume uses the original group selection")
        previous = json.loads(plan_path.read_text())
        args.prepared = Path(previous["prepared"])
        args.groups = [g for names in previous["batches"].values() for g in names]
        for tool, item in previous["tools"].items():
            if not getattr(args, tool):
                setattr(args, tool, Path(item["path"]))
    if args.threads < 1:
        raise TwigError("--threads must be positive")
    if args.prepared is None:
        if (
            (not args.finalize and args.batch is None)
            or (args.finalize and args.batch is not None)
            or args.resume
            or args.slurm_init is not None
            or args.groups
            or args.group_range
            or args.diamond
            or args.minimap2
        ):
            raise TwigError(
                "Supply --prepared PREP or use -o DIR with --batch N or --finalize alone"
            )
        slurm, token = _load_slurm(root, _COMMAND)
        pin = slurm["configuration"]["mapping_sha256"]
        plan = json.loads(_locked_path(plan_path, pin).read_text())
        if plan["batches"] != slurm["batches"]:
            raise TwigError("Mapping groups differ from the Slurm plan")

        def publish():
            _publish(root, plan, pin)

        if args.finalize:
            with (
                _lock(root / ".map-check.lock"),
                invocation.record(root / "finalize.json", history=True),
            ):
                _finalize(
                    root,
                    slurm,
                    token,
                    publish,
                    required=True,
                    product=root / "map.json",
                )
                for batch in plan["batches"]:
                    _verify_batch(root, plan, pin, batch)
            return
        batch = str(args.batch)
        with _run_batch(root, slurm, token, batch) as fd:
            if fd is not None:
                with invocation.record(
                    root / ".slurm-batches" / f"{batch}.map.json", history=True
                ):
                    _batch(root, batch, plan, pin, args)
            else:
                _verify_batch(root, plan, pin, batch)
        _finalize(root, slurm, token, publish, product=root / "map.json")
        return
    if args.finalize or (root / "slurm-plan.json").exists():
        raise TwigError(
            "Use -o DIR without --prepared for a Slurm worker or --finalize"
        )
    prepared = args.prepared.resolve()
    prep = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))
    if prep.get("reference_targets") or prep.get("external_reference"):
        _check_prepared_phases(prepared, _targets(prep))
    elif not args.external_reference and not args.resume:
        raise TwigError("Declare a target with -e or reference_role")
    panel, *_ = _load_panel(_select_align_groups(args), all_eligible=True)
    # Refuse incomplete query inputs before building any large index.
    missing = {t for t, files in prep["assemblies"].items() if "pep" not in files}
    if missing:
        used = {
            h.split("__", 1)[0]
            for cds, _ in panel.values()
            for h, _ in _unique_fasta(cds)
        }
        if bad := missing & used:
            raise TwigError(
                f"Reference mapping needs source PEP for {sorted(bad)}. Provide pep or use --skip-mapping."
            )
    batches = _batches(panel, _batch_assignments(prepared))
    plan = dict(
        prepared=str(prepared),
        prepared_sha256=digest_file(prepared / "prepare.json"),
        tools=_tools(args),
        code=_code(),
        batches=batches,
    )
    if args.slurm_init is not None:
        options = _slurm_options(args.slurm_init, _COMMAND, batches, args.threads)
    if not args.resume:
        if root.exists():
            raise TwigError(f"Output already exists: {root}")
        root.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=root.parent) as work:
            tmp = Path(work) / "map"
            (tmp / "families").mkdir(parents=True)
            if args.external_reference:
                from twig.seqlab.prepare import _add_references

                plan["targets"] = _add_references(prep, args.external_reference, tmp)
            _atomic_json(tmp / "mapping-plan.json", plan)
            tmp.rename(root)
    elif targets := json.loads(plan_path.read_text()).get("targets"):
        plan["targets"] = targets
    with _lock(root / ".map.lock", blocking=False):
        if json.loads(plan_path.read_text()) != plan:
            raise TwigError(
                "Reference mapping inputs, selection, code or tools changed"
            )
        pin = digest_file(plan_path)
        with invocation.record(
            root / "reference-map.json", history=True, details=dict(plan_sha256=pin)
        ):
            if args.slurm_init is not None:
                _initialize(
                    root,
                    _COMMAND,
                    batches,
                    options,
                    dict(mapping_sha256=pin),
                    '--threads "$SLURM_CPUS_PER_TASK"',
                )
                return
            # A local worker pool shares the verified, read-only reference index.
            targets = plan.get("targets") or _targets(prep)
            for tool, item in plan["tools"].items():
                setattr(args, tool, _locked_path(Path(item["path"]), item["sha256"]))
            shared = _index(root, targets, args, pin)

            def run_batch(batch):
                if (root / "searches" / batch / "batch.json").is_file():
                    _verify_batch(root, plan, pin, batch)
                    logger.info("Reusing verified batch {}", batch)
                else:
                    _batch(
                        root,
                        batch,
                        plan,
                        pin,
                        Namespace(**vars(args), _shared_index=shared),
                    )

            workers = min(len(batches), getattr(args, "workers", 1))
            logger.info(
                "Mapping {} batches with {} workers and {} threads per search",
                len(batches),
                workers,
                args.threads,
            )
            with ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(run_batch, batches))
            _publish(root, plan, pin)


def run_reference_map(args: Namespace) -> None:
    """Map eligible coding isoforms to registered reference genomes.

    Args
    ----
    args : Namespace
        Prepared input and output, selection, search tools and execution mode.

    Returns
    -------
    None
        Writes checked placements and copy assignments or a Slurm template.

    Raises
    ------
    TwigError
        If a source, executable, mapping batch or project receipt fails verification.
    """
    set_log_level("INFO")
    try:
        _run(args)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise TwigError(f"Reference mapping failed: {exc}") from exc
