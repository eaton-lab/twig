"""Plan isolated retries without modifying the original Slurm plan."""

import json
from pathlib import Path

from twig.seqlab.align_status import _scheduler_batches
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.utils import TwigError
from twig.utils.activity import _busy
from twig.utils.provenance_schema import digest_file
from twig.utils.slurm_plan import _load_slurm


def _retry_inputs(args):
    """Bind explicit retry groups to an unchanged parent run and its coverage."""
    root = args.retry_from.resolve()
    if (
        not args.groups
        or args.prepared
        or args.resume
        or args.preset
        or args.settings
        or args.batch is not None
        or args.finalize
        or args.slurm_init is None
    ):
        raise TwigError(
            "Use --retry-from with --groups, a new -o and --slurm-init; settings come from the parent run"
        )
    plan, _ = _load_slurm(root, "align")
    path = root / "run.json"
    sha = digest_file(path)
    if sha != plan["configuration"]["run_sha256"]:
        raise TwigError("Parent run changed after initialization")
    sig = json.loads(path.read_bytes())["signature"]
    scheduled = set().union(*_scheduler_batches(root))
    active = set(_busy(root))
    batches = {g: b for b, groups in plan["batches"].items() for g in groups}
    for g in args.groups:
        if not GROUP_LABEL.fullmatch(g) or g not in batches or g not in sig["groups"]:
            raise TwigError(f"{g}: not in the prior alignment plan")
        if batches[g] in scheduled or g in active:
            raise TwigError(f"{g}: prior batch still scheduled or running")
        if args.retry_fallback or args.enrichment_heap_gb is not None:
            checkpoint = root / ".align-checkpoints" / f"{g}.json"
            stage = "align-cds" if args.retry_fallback == "edges" else "align-pre"
            if (
                not checkpoint.is_file()
                or stage not in json.loads(checkpoint.read_bytes())["stages"]
            ):
                raise TwigError(
                    f"{g}: missing {stage} checkpoint for {args.retry_fallback or 'enrichment'}"
                )
        receipt = root / "twig-post" / g / "family.json"
        if receipt.exists():
            row = json.loads(receipt.read_bytes())["family"]
            if row[0] != g or row[1] not in {"failed", "timeout", "deferred"}:
                raise TwigError(f"{g}: only unfinished families may be retried")
    args.prepared = Path(sig["prepared"])
    args.adaptive_post = sig.get("adaptive_post", False)
    args.selection_copy_mask = sig.get("selection_copy_mask", False)
    args.selection_insertions = sig.get("selection_insertions", False)
    args.check_recovered_blocks = sig.get("check_recovered_blocks", False)
    args.check_alignment_blocks = sig.get("check_alignment_blocks", False)
    args.homology_preview = sig.get("homology_preview")
    args.review_alignment_blocks = sig.get("review_alignment_blocks", False)
    args.shared_core_warning = sig.get("shared_core_warning", False)
    if args.families_per_task is None:
        args.families_per_task = 1
    return sig, dict(path=str(root), run_sha256=sha)


def _repack(panel, size):
    """Spread the longest inputs over tasks, bounding concurrent families."""
    count = (len(panel) + size - 1) // size
    ordered = sorted(panel, key=lambda g: (-panel[g][0].stat().st_size, g))
    return {str(i): ordered[i::count] for i in range(count)}


def _seed_retry(root, group, stamp, source, run_digest):
    """Import only explicitly requested, successful stages from a failed fit."""
    import hashlib
    import shutil

    from twig.utils.provenance_schema import _atomic_json

    prior = Path(source["path"])
    run = prior / "run.json"
    if digest_file(run) != source["run_sha256"]:
        raise TwigError(f"{group}: retry source changed")
    sig = json.loads(run.read_bytes())["signature"]
    original = dict(stamp, settings=sig["settings"])
    identity = dict(
        original,
        run=hashlib.sha256(json.dumps(sig, sort_keys=True).encode()).hexdigest(),
    )
    old = json.loads((prior / ".align-checkpoints" / f"{group}.json").read_bytes())
    if old["identity"] != identity:
        raise TwigError(f"{group}: checkpoint inputs differ from the source")
    stages = {}
    # Do not trust a pointer to an earlier installation's stage directory.
    # Verify and materialize the pinned prefix under the *new* project.
    for stage, filename in [("align-pre", "pre.nt.fa"), ("align-cds", "aligned.nt.fa")]:
        if stage == "align-cds" and source["strategy"] != "edges":
            break
        entry = old["stages"].get(stage)
        if (
            not entry
            or entry["receipt"]["status"] != "completed"
            or filename not in entry["files"]
            or sig["settings"][stage] != stamp["settings"][stage]
        ):
            raise TwigError(f"{group}: missing or incompatible {stage} checkpoint")
        folder = (prior / entry["folder"]).resolve()
        if not folder.is_relative_to(prior) or folder.name != group:
            raise TwigError(f"{group}: unexpected source checkpoint path")
        local = root / ".retry-inputs" / stage / group
        local.mkdir(parents=True, exist_ok=True)
        for rel, expected in entry["files"].items():
            src = folder / rel
            target = local / rel
            if (
                Path(rel).is_absolute()
                or ".." in Path(rel).parts
                or not src.resolve().is_relative_to(folder)
                or not target.resolve().is_relative_to(root)
            ):
                raise TwigError(f"{group}: invalid checkpoint path")
            target.parent.mkdir(parents=True, exist_ok=True)
            if not target.exists():
                shutil.copyfile(src, target)
            if digest_file(target) != expected:
                raise TwigError(f"{group}: changed checkpoint {rel}")
        stages[stage] = dict(entry, folder=str(local.relative_to(root)))
    dest = root / ".align-checkpoints" / f"{group}.json"
    dest.parent.mkdir(exist_ok=True)
    _atomic_json(dest, dict(identity=dict(stamp, run=run_digest), stages=stages))
