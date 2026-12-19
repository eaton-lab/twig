"""Checksum-bound reuse of standalone alignment products."""

import json
import shutil
from pathlib import Path

from loguru import logger
from twig.utils import TwigError
from twig.utils.provenance import _ACTIVE, _STAGE_MANIFEST, record_event
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.legacy import upgrade_receipt


def _signature(args, stage):
    """Include auxiliary files even when a selector can be a regex or a path."""
    options = {}
    files = {}
    ignored = {
        "force",
        "verbose",
        "log_level",
        "func",
        "outpath",
        "out_prefix",
        "hit_cache",
        "reference_cache",
    }
    for key, value in vars(args).items():
        if key in ignored or key.startswith("_") or callable(value):
            continue
        options[key] = value
        if isinstance(value, Path) and value.is_file():
            files[key] = value
        if key in {"seq_lr", "exclude", "subsample"} and value and len(value) == 1:
            candidate = Path(value[0])
            if candidate.is_file():
                files[key] = candidate
    if stage == "pre" and getattr(args, "skip_macse_trim", False):
        # A pre-existing trim table participates in isoform ranking.
        source = args.input
        info = Path(f"{source}.trim_info")
        if not info.exists() and source.name.endswith(".tmp.trimmed.nt.fa"):
            info = source.with_name(
                source.name.removesuffix(".tmp.trimmed.nt.fa") + ".trim_info"
            )
        if info.is_file():
            files["prior_trim_info"] = info
    prepared = getattr(args, "prepared", None)
    if prepared:
        files["context"] = prepared / "prepare.json"
        context = upgrade_receipt(json.loads(files["context"].read_text()))
        if not getattr(args, "locus_evidence", None) and (
            ref := context.get("external_reference")
        ):
            files["reference"] = Path(ref["files"]["pep"]["path"])
        if coords := context.get("validated_coordinates"):
            files["coordinates"] = prepared / coords["path"]
    # Use the same source and executable fingerprints as the project workflow.
    from twig.seqlab.alignment_provenance import _alignment_code, _tool_pins

    pins = _tool_pins(("macse", "trimal", "diamond"), shutil.which("mafft"))
    return dict(
        stage=stage,
        version=1,
        settings=json.loads(json.dumps(options, default=str)),
        files={key: digest_file(f) for key, f in files.items()},
        code=_alignment_code(Path(__file__).resolve().parents[1]),
        tools=pins,
    )


def _stage_outputs(args, stage):
    if stage == "post":
        return (
            [".nt.fa", ".aa.fa"]
            + ([".local-post.json"] if getattr(args, "local_post", False) else [])
            + ([".coverage.json"] if getattr(args, "min_samples_map", None) else [])
        )
    outputs = [""]
    if stage == "pre":
        if args.trim_method == "homolog-blocks":
            outputs.extend(
                [".homolog-blocks.json", ".fragment-review.tsv", ".trim_info"]
            )
        if getattr(args, "reuse_identical_cds", False):
            outputs.append(".trim-aliases.json")
    elif getattr(args, "engine", "macse") != "macse":
        outputs.append(".engine.json")
    elif getattr(args, "backbone", None):
        outputs.append(".additions.tsv")
    return outputs


def _start_stage(args, stage):
    """Return a commit callback, or None for a fully verified existing result."""
    prefix = args.out_prefix if stage == "post" else args.outpath
    receipt = Path(str(prefix) + ".complete.json")
    outputs = {s: Path(str(prefix) + s) for s in _stage_outputs(args, stage)}
    exists = any(p.exists() or p.is_symlink() for p in [receipt, *outputs.values()])
    # Managed workers have their own immutable attempts, input pins and
    # checkpoints. Never use a standalone skip inside a managed attempt.
    if _STAGE_MANIFEST.get() is not None:
        if exists and not args.force:
            raise TwigError(f"Unexpected existing stage output at {prefix}")
        return lambda: None
    products = {p.resolve() for p in [receipt, *outputs.values()]}
    if any(
        isinstance(v, Path)
        and k not in {"outpath", "out_prefix"}
        and v.resolve() in products
        for k, v in vars(args).items()
    ):
        raise TwigError(
            "Choose outputs separate from the CDS and pretrim evidence or other inputs"
        )
    signature = _signature(args, stage)

    def hashes():
        return {s: digest_file(p) for s, p in outputs.items()}

    if exists and not args.force:
        try:
            saved = json.loads(receipt.read_text())
            if saved != dict(signature=signature, outputs=hashes()):
                raise ValueError("receipt mismatch")
        except (OSError, ValueError) as exc:
            raise TwigError(
                f"Existing alignment at {prefix} is incomplete, unverified or uses a different engine, settings or inputs. Choose a new output or --force."
            ) from exc
        record_event("workflow", "skip", reason="verified_output", receipt=str(receipt))
        logger.info("Verified existing align-{} products at {}", stage, prefix)
        return None
    # A failed overwrite must never leave a previous proof of completion.
    if receipt.exists():
        _atomic_json(receipt, dict(status="incomplete"))

    def complete():
        run = _ACTIVE.get()
        if run and run.manifest["status"] == "rejected":
            return
        if _signature(args, stage) != signature:
            raise TwigError("Alignment inputs changed during execution")
        if not all(p.is_file() for p in outputs.values()):
            raise TwigError(f"Missing align-{stage} products at {prefix}")
        _atomic_json(receipt, dict(signature=signature, outputs=hashes()))

    return complete
