"""Distribute directed DIAMOND pairs with the shared Twig Slurm project protocol."""

import heapq
import json
import os
import shutil
import subprocess
from argparse import Namespace
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

from loguru import logger

from twig.cli.receipt import _Invocation
from twig.seqlab.diamond_bl import resolve_diamond_binary
from twig.seqlab.diamond_pw import (
    STALL_MINUTES,
    _blast_pair,
    _databases,
    _extension,
    _hit_index,
    _inputs,
    _inventory,
    _local_pair,
    _lock,
    _pair_key,
    _run_pairs,
    _search_config,
    _settings,
)
from twig.utils import TwigError
from twig.utils.legacy import upgrade_receipt
from twig.utils.scratch import scratch_dir
from twig.utils.provenance_schema import _atomic_json, _now, digest_file
from twig.utils.slurm_plan import (
    _array,
    _finalize,
    _initialize,
    _load_slurm,
    _run_batch,
    _slurm_options,
)


def _schedule(samples, within_assembly, count):
    """Keep each target together and balance estimated residue comparisons."""
    n = len(samples)
    jobs = [[(i, j) for i in range(n) if within_assembly or i != j] for j in range(n)]
    residues = [s["residues"] for s in samples]
    targets = [
        (sum(residues[i] * residues[j] for i, j in pairs), j, pairs)
        for j, pairs in enumerate(jobs)
        if pairs
    ]
    if not targets:
        raise TwigError("No directed pairs are available for Slurm batches")
    heap = [(0, i) for i in range(min(count, len(targets)))]
    batches = {str(i): [] for _, i in heap}
    for estimate, _, pairs in sorted(targets, key=lambda t: (-t[0], t[1])):
        size, batch = heapq.heappop(heap)
        batches[str(batch)].extend(sorted(pairs, key=lambda p: -residues[p[0]]))
        heapq.heappush(heap, (size + max(estimate, 1), batch))
    return batches


def _initialize_diamond(args):
    root = args.outdir.resolve()
    if root.exists() or root.is_symlink():
        raise TwigError(f"Choose a new Slurm search directory: {root}")
    parent = args.extend_from.resolve() if args.extend_from else None
    if parent and (root in parent.parents or parent in root.parents):
        raise TwigError("Parent and destination must be separate search directories")
    if parent and args.dbdir and args.dbdir.resolve().is_relative_to(parent):
        raise TwigError("The child database cache must be outside the parent search")
    invocation = _Invocation(args)
    binary = Path(resolve_diamond_binary(args.binary)).resolve()
    version = subprocess.check_output([str(binary), "version"], text=True).strip()
    paths = _inputs(args)
    ordered = {}
    root.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".diamond-inventory-", dir=root.parent) as temp:
        stage = Path(temp) / "inputs"
        stage.mkdir()
        samples = _inventory(paths, stage, ordered=ordered)
        inventory = stage / "inventory.tsv"
        config = _search_config(args, version, samples, digest_file(inventory))
        batches = _schedule(samples, config["within_assembly"], args.batches or 64)
        opts = _slurm_options(
            args.slurm_init, "diamond-pw", batches, args.jobs * args.threads
        )
        if args.jobs * args.threads > int(opts["cpus-per-task"]):
            raise TwigError("DIAMOND jobs times threads exceeds Slurm cpus-per-task")
        inherited = {}
        if parent:
            with _lock(parent, exclusive=False):
                _, inherited = _extension(parent, config, ordered)
                config["extended_from"] = {
                    "path": str(parent),
                    "sha256": digest_file(parent / "search.json"),
                }
        fasta = {p.name: digest_file(p) for p in stage.glob("sample*.fa")}
        root.mkdir()
        with invocation.record(
            root / "diamond-pw.json", details={"action": "slurm-init"}, history=True
        ) as attempt:
            inventory.replace(root / "inventory.tsv")
            stage.rename(root / ".slurm-inputs")
            _atomic_json(root / "parameters.json", config)
            settings = {
                "search": config,
                "sources": {assembly: str(path) for assembly, path in paths.items()},
                "sample_manifest": str(args.samples.resolve()),
                "ordered": ordered,
                "fasta_sha256": fasta,
                "binary": str(binary),
                "binary_sha256": digest_file(binary),
                "dbdir": str(args.dbdir.resolve())
                if args.dbdir
                else str(root / "databases"),
                "jobs": args.jobs,
                "threads": args.threads,
                "stall_minutes": getattr(args, "stall_minutes", STALL_MINUTES),
                "parent_pairs": {f"{i}:{j}": r for (i, j), r in inherited.items()},
                "invocation": {
                    k: attempt[k] for k in ("command", "started_at", "attempt_id")
                },
            }
            _initialize(root, "diamond-pw", batches, opts, settings, "", unit="pairs")


def _key(i, j, cfg):
    samples = upgrade_receipt(cfg["search"])["assemblies"]
    ordered = cfg["ordered"]
    return _pair_key(
        ordered[samples[i]["assembly"]],
        ordered[samples[j]["assembly"]],
        _settings(upgrade_receipt(cfg["search"])),
    )


def _publish_search(root, plan):
    cfg = plan["configuration"]
    expected = cfg["search"]["inventory_sha256"]
    if digest_file(root / "inventory.tsv") != expected:
        raise TwigError("The DIAMOND inventory changed")
    pairs = sorted(tuple(pair) for batch in plan["batches"].values() for pair in batch)
    hits = []
    for i, j in pairs:
        hit = _local_pair(root, i, j, _key(i, j, cfg), None)
        if hit is None:
            raise TwigError(f"Missing verified DIAMOND pair {i} -> {j}")
        hits.append(hit)
    end = _now()
    elapsed = (
        datetime.fromisoformat(end)
        - datetime.fromisoformat(cfg["invocation"]["started_at"])
    ).total_seconds()
    receipt = dict(
        **upgrade_receipt(cfg["search"]),
        **cfg["invocation"],
        hits=hits,
        sources=cfg["sources"],
        sample_manifest=cfg["sample_manifest"],
        finished_at=end,
        elapsed_seconds=round(elapsed, 3),
    )
    _hit_index(receipt)
    _atomic_json(root / "search.json", receipt)


def _matches_plan(path, pin):
    try:
        return json.loads(path.read_text()).get("plan_sha256") == pin
    except FileNotFoundError:
        return False


def _pair_progress(root, plan, completed_batches):
    """Count finished batches and inspect pair receipts for unfinished work."""
    cfg = plan["configuration"]
    total = complete = 0
    unfinished = []
    for batch, pairs in plan["batches"].items():
        recorded = len(pairs)
        if batch not in completed_batches:
            recorded = sum(
                _local_pair(root, i, j, _key(i, j, cfg), None, verify_bytes=False)
                is not None
                for i, j in pairs
            )
        total += len(pairs)
        complete += recorded
        if recorded < len(pairs):
            unfinished.append(batch)
    progress = (
        f"Directed pairs: {complete:,}/{total:,} recorded ({complete / total:.1%})"
        f" | {total - complete:,} remaining",
        f"Batches with all pairs recorded: {len(plan['batches']) - len(unfinished)}"
        f"/{len(plan['batches'])}",
    )
    return progress, unfinished


def _diamond_batch(args):
    root = args.outdir.resolve()
    plan, pin = _load_slurm(root, "diamond-pw")
    cfg = plan["configuration"]

    status = getattr(args, "status", False)
    if status:
        completed_batches = {
            batch
            for batch in plan["batches"]
            if _matches_plan(root / ".slurm-batches" / f"{batch}.json", pin)
        }
        progress, _ = _pair_progress(root, plan, completed_batches)
        print(f"Search: {root}")
        for line in progress:
            print(line)
        if _matches_plan(root / ".slurm-finalized.json", pin):
            state = (
                "published"
                if (root / "search.json").is_file()
                else "search.json missing"
            )
        elif len(completed_batches) == len(plan["batches"]):
            state = "ready to finalize"
        else:
            state = "waiting for batches"
        print(f"Finalization: {state}")
        return

    def publish():
        _publish_search(root, plan)

    if args.finalize:
        # Check all receipts, including those belonging to previously completed batches.
        progress, unfinished = _pair_progress(root, plan, set())
        for line in progress:
            logger.info(line)
        if unfinished:
            raise TwigError(
                f"Unfinished Slurm batches (missing or invalid pair results): {_array(unfinished)}"
            )
        _finalize(root, plan, pin, publish, required=True, product=root / "search.json")
        print(root / "search.json")
        return
    batch = str(args.batch)
    with _run_batch(root, plan, pin, args.batch) as fd:
        if fd is not None:
            _search_batch(root, args, plan["batches"][batch], cfg, fd)
    if _finalize(root, plan, pin, publish):
        print(root / "search.json")


def _search_batch(root, args, pairs, cfg, fd):
    binary = Path(cfg["binary"])
    if digest_file(binary) != cfg["binary_sha256"]:
        raise TwigError("DIAMOND executable changed after Slurm initialization")
    cores = os.environ.get("SLURM_CPUS_PER_TASK")
    if cores and int(cores) < cfg["jobs"] * cfg["threads"]:
        raise TwigError("Slurm allocated fewer CPUs than the initialized DIAMOND plan")
    config = upgrade_receipt(cfg["search"])
    stage = root / ".slurm-inputs"
    pairs = [tuple(pair) for pair in pairs]
    pending = [
        pair
        for pair in pairs
        if _local_pair(root, *pair, _key(*pair, cfg), None) is None
    ]
    parents = cfg["parent_pairs"]
    to_search = {pair for pair in pending if f"{pair[0]}:{pair[1]}" not in parents}
    for i in {k for pair in to_search for k in pair}:
        name = f"sample{i}.fa"
        if digest_file(stage / name) != cfg["fasta_sha256"][name]:
            raise TwigError(f"Frozen DIAMOND FASTA changed: {name}")
    settings = Namespace(
        threads=cfg["threads"],
        force=False,
        worker_fds=(fd,),
        min_bitscore=config["min_score"],
        evalue=config["evalue"],
        max_target_seqs=config["max_targets"],
        stall_minutes=cfg.get("stall_minutes", STALL_MINUTES),
    )
    invocation = _Invocation(args)
    with (
        invocation.record(
            root / ".slurm-batches" / f"{args.batch}.diamond-pw.json",
            details={
                "batch": args.batch,
                "pairs": len(pairs),
                "pending_at_start": len(pending),
            },
            history=True,
        ) as receipt,
        TemporaryDirectory(prefix=".diamond-batch-", dir=root) as tmp,
        scratch_dir(getattr(args, "tmpdir", None), command="diamond-pw") as chosen,
    ):
        # Hits are staged beside the results (same filesystem, atomic rename);
        # DIAMOND's own large scratch files go to node-local temp.
        settings.scratch = chosen.run
        receipt["scratch"] = chosen.receipt()
        logger.info(
            "DIAMOND batch {}: {} of {} pairs to complete",
            args.batch,
            len(pending),
            len(pairs),
        )
        dbs = (
            _databases(
                settings,
                Path(cfg["dbdir"]),
                binary,
                stage,
                config["diamond"],
                {j for _, j in to_search},
            )
            if to_search
            else {}
        )
        scratch = Path(tmp)

        def fit(pair):
            i, j = pair
            name = f"hits-{i}-{j}.tsv.gz"
            output = scratch / name
            inherited = parents.get(f"{i}:{j}")
            if inherited:
                path = Path(config["extended_from"]["path"]) / inherited["path"]
                shutil.copyfile(path, output)
            else:
                _blast_pair(binary, stage / f"sample{i}.fa", dbs[j], output, settings)
            sha = digest_file(output)
            if inherited and sha != inherited["sha256"]:
                raise TwigError(f"Parent DIAMOND pair changed: {path}")
            row = dict(
                query=i, target=j, path=name, sha256=sha, search_key=_key(i, j, cfg)
            )
            output.replace(root / name)
            _atomic_json(root / f"pair-{i}-{j}.json", row)
            return row

        done = (
            _run_pairs(fit, pending, config["assemblies"], cfg["jobs"])
            if pending
            else {}
        )
        receipt.update(
            searched=sum(pair in to_search for pair in done),
            copied=len(done) - sum(pair in to_search for pair in done),
        )
