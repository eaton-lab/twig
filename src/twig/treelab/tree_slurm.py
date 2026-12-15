"""Freeze tree inputs and infer independent batches in one project."""

import csv
import hashlib
import json
import os
import shutil
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

import toytree

from twig.cli.receipt import _Invocation
from twig.utils import TwigError
from twig.utils.activity import _working
from twig.utils.provenance_schema import _atomic_json, _now, digest_file
from twig.utils.slurm_plan import (
    _batch_assignments,
    _batches,
    _finalize,
    _initialize,
    _load_slurm,
    _run_batch,
    _slurm_options,
)

_TREE_FIELDS = "orthogroup decision reason status alignment_sha256 tree tree_sha256 tips seconds error".split()
_COPY_FIELDS = "in_inferred_tree tree tree_sha256 inference_status".split()


def _tree_batches(families, origins, signatures):
    by_root = {}
    for root in dict.fromkeys(origins[g] for g in families):
        signature = signatures.get(root) or {}
        prepared = signature.get("prepared")
        if (root / "slurm-plan.json").is_file():
            plan, _ = _load_slurm(root, "align")
            by_root[root] = {
                group: int(batch)
                for batch, groups in plan["batches"].items()
                for group in groups
            }
        elif prepared and (Path(prepared) / "prepare.json").is_file():
            by_root[root] = _batch_assignments(Path(prepared))
            if evidence := signature.get("locus_evidence"):
                by_root[root].update(
                    {
                        g: by_root[root][entry["parent"]]
                        for g, entry in evidence["groups"].items()
                    }
                )

    assigned = {
        g: by_root[origins[g]][g] for g in families if g in by_root.get(origins[g], {})
    }
    fallback = max(assigned.values(), default=-1) + 1
    for index, group in enumerate(g for g in families if g not in assigned):
        assigned[group] = fallback + index // 250
    return _batches(families, assigned)


def _initialize_trees(
    args,
    invocation,
    out,
    meta,
    families,
    copies,
    origins,
    snapshots,
    header,
    signatures,
):
    if set(_COPY_FIELDS) & set(header):
        raise TwigError("Copy table already has inference columns")
    prior = getattr(args, "extend", None)
    reused = {}
    pending = families
    if prior:
        prior = prior.resolve()
        plan, prior_pin = _load_slurm(prior, "tree-infer")
        old = plan["configuration"]["run"]
        if old.get("block_sensitivity") or meta.get("block_sensitivity"):
            raise TwigError(
                "Use a fresh Slurm plan for block sensitivity. An unchanged primary tree can have a different preview."
            )
        keys = (
            "sequence_type",
            "model",
            "bootstrap",
            "iqtree_sha256",
            "toytree",
            "seed",
            "codon_partitions",
        )
        changed = [k for k in keys if old[k] != meta[k]]
        if changed:
            raise TwigError(
                "Incompatible --extend inference settings: " + ", ".join(changed)
            )
        missing = {g for ids in plan["batches"].values() for g in ids} | set(
            old.get("reused", {})
        )
        missing -= families.keys()
        if missing:
            raise TwigError(f"Missing earlier input receipts, including {min(missing)}")
        # Reuse is per-family. Changed alignments and broken tree checksums
        # become new fits, even when the prior array reported success.
        for g, fam in families.items():
            if fam["decision"] != "hold" and (row := _fit_result(prior, g, fam)):
                reused[g] = row["tree_sha256"]
        pending = {
            g: f
            for g, f in families.items()
            if g not in reused and f["decision"] != "hold"
        }
        if not pending:
            raise TwigError("No new or changed eligible families to infer")
        meta.update(
            extended_from=str(prior), prior_plan_sha256=prior_pin, reused=reused
        )
    batches = _tree_batches(pending, origins, signatures)
    options = _slurm_options(
        args.slurm_init, "tree-infer", batches, args.threads * args.workers
    )
    cpus = int(options["cpus-per-task"])
    if args.threads == args.workers == 1:
        meta["threads"] = cpus
    elif args.threads * args.workers > cpus:
        raise TwigError("Tree workers times threads exceeds Slurm cpus-per-task")
    if prior and old["threads"] != meta["threads"]:
        raise TwigError("Use the same IQ-TREE thread count as the prior run")
    out.mkdir(parents=True)
    with invocation.record(out / "tree-infer.json", details={"action": "slurm-init"}):
        for relative, raw in snapshots.items():
            destination = out / relative
            destination.parent.mkdir(exist_ok=True)
            destination.write_bytes(raw)
        frozen = out / ".slurm-inputs"
        frozen.mkdir()
        for group, fam in families.items():
            if fam["decision"] == "hold":
                continue
            source = origins[group] / fam["selected_alignment"]
            dest = frozen / f"{group}.nt.fa"
            if "edited_alignment" in fam:
                if digest_file(source) != fam.pop("source_sha256"):
                    raise TwigError(
                        f"{group}: baseline alignment changed during initialization"
                    )
                dest.write_bytes(fam.pop("edited_alignment"))
            else:
                shutil.copyfile(source, dest)
            if digest_file(dest) != fam["sha256"]:
                raise TwigError(f"{group}: alignment checksum mismatch")
            fam["selected_alignment"] = str(dest.relative_to(out))
            preview = fam.get("block_test", {})
            if preview.get("status") == "pending":
                alt = frozen / f"{group}.preview.nt.fa"
                shutil.copyfile(origins[group] / preview["selected_alignment"], alt)
                if digest_file(alt) != preview["sha256"]:
                    raise TwigError(f"{group}: preview changed during initialization")
                preview["selected_alignment"] = str(alt.relative_to(out))
            if group in reused:
                # Make the new project independent of the earlier output tree.
                shutil.copytree(prior / "families" / group, out / "families" / group)
                row = _fit_result(out, group, fam)
                if not row or row["tree_sha256"] != reused[group]:
                    raise TwigError(f"{group}: prior fit changed during extension")
        if any(digest_file(Path(p)) != h for p, h in meta["sources"].items()):
            raise TwigError("Reviewed source tables changed during initialization")
        worklist = frozen / "families.json"
        _atomic_json(worklist, dict(families=families, copies=copies, header=header))
        # Each worker needs only its own alignments and selected IDs. Reading
        # the multi-gigabyte copy ledger once per task overwhelms shared storage.
        shards = {}
        for batch, groups in batches.items():
            path = frozen / f"task-{batch}.json"
            _atomic_json(
                path,
                dict(
                    families={g: families[g] for g in groups},
                    tips={
                        g: [
                            pid
                            for pid, row in copies[g].items()
                            if row["tree_included"] == "True"
                        ]
                        for g in groups
                    },
                ),
            )
            shards[batch] = digest_file(path)
        run = out / "run.json"
        _atomic_json(
            run, dict(**meta, **invocation.fields(finished=False), status="running")
        )
        _initialize(
            out,
            "tree-infer",
            batches,
            options,
            {
                "worklist_sha256": digest_file(worklist),
                "task_sha256": shards,
                "run": meta,
            },
            "",
        )
    return out


def _fit_result(root, group, family):
    path = root / "families" / group / "inference.json"
    if path.is_file():
        row = json.loads(path.read_bytes())
        tree = (root / row["tree"]).resolve()
        if (
            row["orthogroup"] == group
            and row["status"] == "completed"
            and row["alignment_sha256"] == family["sha256"]
            and tree == (path.parent / "gene-tree.nwk").resolve()
            and tree.is_relative_to(root)
            and tree.is_file()
            and digest_file(tree) == row["tree_sha256"]
        ):
            return row
    return None


def _publish_trees(root, families, copies, header):
    with TemporaryDirectory(prefix=".tree-tables-", dir=root) as tmp:
        temp = Path(tmp)
        with (
            (temp / "trees.tsv").open("x", newline="") as ft,
            (temp / "copies.tsv").open("x", newline="") as fc,
        ):
            tw = csv.DictWriter(
                ft, fieldnames=_TREE_FIELDS, delimiter="\t", lineterminator="\n"
            )
            cw = csv.DictWriter(
                fc,
                fieldnames=header + _COPY_FIELDS,
                delimiter="\t",
                lineterminator="\n",
            )
            tw.writeheader()
            cw.writeheader()
            for g, fam in families.items():
                if fam["decision"] == "hold":
                    result = {"status": "held"}
                elif not (result := _fit_result(root, g, fam)):
                    raise TwigError(f"{g}: missing verified tree at finalization")
                tw.writerow(
                    {
                        **result,
                        "orthogroup": g,
                        "decision": fam["decision"],
                        "reason": fam["reason"],
                        "alignment_sha256": fam["sha256"],
                    }
                )
                for copy in copies[g].values():
                    cw.writerow(
                        dict(
                            **copy,
                            in_inferred_tree=result["status"] == "completed"
                            and copy["tree_included"] == "True",
                            tree=result.get("tree", ""),
                            tree_sha256=result.get("tree_sha256", ""),
                            inference_status=result["status"],
                        )
                    )
        for name in ("trees.tsv", "copies.tsv"):
            (temp / name).replace(root / name)
    if any("block_test" in fam for fam in families.values()):
        from twig.treelab.block_sensitivity import _publish_blocks

        _publish_blocks(root, families)
    run = root / "run.json"
    receipt = json.loads(run.read_bytes())
    end = _now()
    elapsed = (
        datetime.fromisoformat(end) - datetime.fromisoformat(receipt["started_at"])
    ).total_seconds()
    _atomic_json(
        run,
        dict(
            receipt,
            finished_at=end,
            elapsed_seconds=round(elapsed, 3),
            status="completed",
            errors=[],
        ),
    )


def _tree_batch(args):
    from twig.treelab.tree_infer import _infer

    root = args.output.resolve()
    plan, pin = _load_slurm(root, "tree-infer")
    config = plan["configuration"]
    cfg = config["run"]

    def load(path, expected):
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise TwigError("Frozen tree work list changed after Slurm initialization")
        return json.loads(raw)

    def full():
        return load(root / ".slurm-inputs" / "families.json", config["worklist_sha256"])

    ledger_cache = None

    def publish():
        ledger = ledger_cache if ledger_cache is not None else full()
        _publish_trees(root, ledger["families"], ledger["copies"], ledger["header"])

    if args.finalize:
        _finalize(root, plan, pin, publish, required=True)
        return root
    batch = str(args.batch)
    if batch not in plan["batches"]:
        raise TwigError(f"Batch {batch} is absent from the tree plan")
    if "task_sha256" in config:
        work = load(
            root / ".slurm-inputs" / f"task-{batch}.json", config["task_sha256"][batch]
        )
        families = work["families"]
        copies = {
            g: {p: {"tree_included": "True"} for p in tips}
            for g, tips in work["tips"].items()
        }
    else:
        # Plans initialized before task shards still pin the complete ledger.
        work = ledger_cache = full()
        families, copies = work["families"], work["copies"]
    invocation = _Invocation(args)
    with _run_batch(root, plan, pin, args.batch) as lock_fd:
        if lock_fd is not None:
            groups = [
                g for g in plan["batches"][batch] if families[g]["decision"] != "hold"
            ]
            binary = cfg["iqtree"]
            if groups and (
                not binary or digest_file(Path(binary)) != cfg["iqtree_sha256"]
            ):
                raise TwigError("IQ-TREE executable changed after Slurm initialization")
            if toytree.__version__ != cfg["toytree"]:
                raise TwigError("ToyTree version changed after Slurm initialization")
            cores = os.environ.get("SLURM_CPUS_PER_TASK")
            if cores and int(cores) < cfg["threads"] * cfg["workers"]:
                raise TwigError(
                    "Slurm allocated fewer CPUs than the initialized tree plan"
                )
            settings = Namespace(**cfg, worker_fds=(lock_fd,))

            def fit(g):
                fam = families[g]
                with _working(root, g, fam["sha256"]):
                    if _fit_result(root, g, fam):
                        return None
                    folder = root / "families" / g
                    if folder.exists():
                        # Keep prior diagnostics, and start the failed fit cleanly.
                        archive = root / ".slurm-attempts"
                        archive.mkdir(exist_ok=True)
                        folder.rename(archive / f"{g}-{uuid4().hex}")
                    try:
                        data, _ = _infer(
                            g, fam, copies[g], root, root, binary, settings
                        )
                        _atomic_json(
                            folder / "inference.json",
                            dict(
                                orthogroup=g,
                                alignment_sha256=fam["sha256"],
                                status="completed",
                                **data,
                            ),
                        )
                    except Exception as exc:
                        return f"{g}: {exc}"
                return None

            with (
                invocation.record(
                    root / ".slurm-batches" / f"{batch}.tree-infer.json",
                    history=True,
                    details={"batch": batch},
                ) as receipt,
                ThreadPoolExecutor(max_workers=cfg["workers"]) as pool,
            ):
                errors = receipt["errors"] = [
                    error for error in pool.map(fit, groups) if error
                ]
                if errors:
                    raise TwigError(f"Tree batch {batch} failed: {'; '.join(errors)}")
    _finalize(root, plan, pin, publish)
    return root
