"""Run disjoint alignment batches against one pinned project signature."""

import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from loguru import logger

from twig.cli.receipt import _Invocation
from twig.seqlab.align_settings import _read_settings
from twig.seqlab.alignment_provenance import _alignment_code
from twig.seqlab.alignment_publication import _publish
from twig.seqlab.enrichment_options import TERMINAL_MODES
from twig.seqlab.family_workflow import _load_panel
from twig.utils import TwigError
from twig.utils.activity import _working
from twig.utils.provenance_schema import digest_file
from twig.utils.slurm_plan import _finalize, _load_slurm, _run_batch


def _publish_alignments(root, signature):
    sources = {}
    disposition = (
        "default_passed_coverage"
        if signature["settings"] == _read_settings(None)
        and not signature.get("adaptive_post")
        else "profile_passed_coverage"
    )
    with TemporaryDirectory(prefix=".summaries-", dir=root) as tmp:
        scratch = Path(tmp)
        with (
            (scratch / "families.tsv").open("x") as families,
            (scratch / "copies.tsv").open("x") as copies,
            (scratch / "input-manifest.tsv").open("x") as trees,
        ):
            fw, cw, tw = (
                csv.writer(stream, delimiter="\t", lineterminator="\n")
                for stream in (families, copies, trees)
            )
            fw.writerow(
                "orthogroup status coverage input_copies retained_copies selected_alignment sha256".split()
            )
            cw.writerow(
                "orthogroup protein_id taxon pretrim_status baseline_status".split()
            )
            tw.writerow(
                "orthogroup alignment_from_project_root sha256 decision".split()
            )
            for group in signature["groups"]:
                doc = json.loads(
                    (root / "twig-post" / group / "family.json").read_bytes()
                )
                g, status, coverage, count, retained, rel, sha = doc["family"]
                selected = ""
                if g != group or status not in {"completed", "rejected", "deferred"}:
                    raise TwigError(f"{group}: missing successful alignment receipt")
                if rel:
                    source = (root / rel).resolve()
                    if (
                        not source.is_relative_to(root)
                        or doc["files"].get(rel) != sha
                        or digest_file(source) != sha
                    ):
                        raise TwigError(
                            f"{group}: alignment checksum mismatch at finalization"
                        )
                    sources[group] = rel
                    selected = (
                        f".align-summaries/current/alignments/{group}/{Path(rel).name}"
                    )
                    tw.writerow((group, selected, sha, disposition))
                fw.writerow((group, status, coverage, count, retained, selected, sha))
                cw.writerows(sorted(doc["copies"], key=lambda row: row[1]))
        (root / "gene-trees").mkdir(exist_ok=True)
        _publish(
            root,
            scratch,
            sources,
            core_first=bool(signature.get("locus_evidence", {}).get("core_first")),
            adaptive_post=signature.get("adaptive_post", False)
            or signature.get("homology_preview") in TERMINAL_MODES,
        )


def _checked_panel(signature, groups, root=None):
    from twig.seqlab.locus_evidence import _frozen_panel, _original_groups

    prepared = Path(signature["prepared"])
    evidence = signature.get("locus_evidence")
    panel, policy, post_options, pin = _load_panel(
        Namespace(prepared=prepared, groups=_original_groups(evidence, groups)),
        all_eligible=True,
    )
    if evidence:
        if digest_file(prepared / "prepare.json") != evidence["prepared_sha256"]:
            raise TwigError("Prepared locus evidence changed after initialization")
        panel = _frozen_panel(root, evidence, panel, groups)
    if pin != signature["selection_sha256"] or policy != signature["coverage"]:
        raise TwigError(
            "Prepared inputs or coverage changed after Slurm initialization"
        )
    if (
        _alignment_code(Path(__file__).resolve().parents[1])
        != signature["alignment_code"]
    ):
        raise TwigError("Alignment code changed after Slurm initialization")
    for name, expected in signature["code_and_tools"].items():
        key = name.removeprefix("binary:")
        if name == "reference_context":
            path = prepared / "prepare.json"
        elif key == "mafft":
            path = Path(shutil.which("mafft") or "")
        elif key.startswith("macse/"):
            jar = key.split("/", 1)[1]
            candidates = list((Path(sys.prefix) / "share").glob(f"macse*/{jar}"))
            path = candidates[0] if len(candidates) == 1 else Path()
        else:
            path = Path(sys.prefix) / "bin" / key
        if not path.is_file() or digest_file(path) != expected:
            raise TwigError(f"Alignment input or executable changed: {name}")
    if ref := signature.get("external_reference_pep"):
        if digest_file(Path(ref["path"])) != ref["sha256"]:
            raise TwigError("Prepared external protein checksum changed")
    return panel, policy, post_options


@contextmanager
def _task_hit_cache():
    """Share a disposable DIAMOND hit cache only among workers on this task."""
    local_filesystems = {"ext2/ext3", "xfs", "btrfs", "zfs", "tmpfs", "ramfs", "f2fs"}
    for candidate in dict.fromkeys(
        (os.environ.get("SLURM_TMPDIR"), os.environ.get("TMPDIR"), "/tmp")
    ):
        if not candidate or not Path(candidate).is_absolute():
            continue
        # Scratch environment variables can point at the same shared filesystem.
        try:
            filesystem = subprocess.check_output(
                ["stat", "-f", "-c", "%T", "--", candidate],
                stderr=subprocess.DEVNULL,
                text=True,
            ).strip()
            if filesystem not in local_filesystems:
                continue
            scratch = TemporaryDirectory(
                prefix="twig-align-hits-", dir=candidate, ignore_cleanup_errors=True
            )
        except (OSError, subprocess.CalledProcessError):
            continue
        with scratch as path:
            logger.info("Using task-local DIAMOND hit cache in {}", path)
            yield Path(path)
        return
    logger.info("No node-local scratch detected. Running DIAMOND without a hit cache.")
    yield None


def _align_batch(args):
    from twig.seqlab.align import _family

    root = args.output.resolve()
    plan, pin = _load_slurm(root, "align")
    run_file = root / "run.json"
    raw = run_file.read_bytes()
    if hashlib.sha256(raw).hexdigest() != plan["configuration"]["run_sha256"]:
        raise TwigError(
            "The alignment settings receipt changed after Slurm initialization"
        )
    run = json.loads(raw)
    sig = run["signature"]
    invocation = _Invocation(args)

    def publish():
        _publish_alignments(root, sig)

    if getattr(args, "finalize", False):
        _finalize(root, plan, pin, publish, required=True)
        return

    batch = str(args.batch)
    if args.workers < 1:
        raise TwigError("Worker count must be positive")
    with _run_batch(root, plan, pin, args.batch) as lock_fd:
        if lock_fd is not None:
            panel, policy, post = _checked_panel(sig, plan["batches"][batch], root)
            guides = {}
            if pin_guide := sig.get("family_calibration"):
                from twig.seqlab.alignment_groups import _load_guides

                _, guides = _load_guides(
                    pin_guide["directory"],
                    Path(sig["prepared"]),
                    panel,
                    policy,
                    pin_guide,
                )
            run_digest = hashlib.sha256(
                json.dumps(sig, sort_keys=True).encode()
            ).hexdigest()
            read_fd, write_fd = os.pipe()

            def fit(item):
                if controller.closed:
                    raise TwigError("Alignment batch interrupted")
                with _working(root, item[0]):
                    return _family(
                        item,
                        **(
                            {
                                "locus": dict(
                                    sig["locus_evidence"]["groups"][item[0]],
                                    prepared=sig["prepared"],
                                )
                            }
                            if sig.get("locus_evidence")
                            else {}
                        ),
                        root=root,
                        policy=policy,
                        post_options=post,
                        timeout=run["timeout"],
                        settings=sig["settings"],
                        run_digest=run_digest,
                        retry_source=sig.get("retry_from"),
                        guide=guides.get(item[0]),
                        limits=sig.get("deferral_limits"),
                        worker_fds=(read_fd, lock_fd),
                        hit_cache=hit_cache,
                        core_warning=sig.get("shared_core_warning", False),
                        adaptive_post=sig.get("adaptive_post", False),
                        selection_copy_mask=sig.get("selection_copy_mask", False),
                        selection_insertions=sig.get("selection_insertions", False),
                        check_recovered_blocks=sig.get("check_recovered_blocks", False),
                        check_alignment_blocks=sig.get("check_alignment_blocks", False),
                        homology_preview=sig.get("homology_preview"),
                        review_alignment_blocks=sig.get(
                            "review_alignment_blocks", False
                        ),
                    )[0]

            with invocation.record(
                root / ".slurm-batches" / f"{batch}.align.json",
                history=True,
                details={"batch": batch},
            ):
                with (
                    _task_hit_cache() as hit_cache,
                    os.fdopen(read_fd, "rb"),
                    ThreadPoolExecutor(max_workers=args.workers) as pool,
                    os.fdopen(write_fd, "wb") as controller,
                ):
                    failures = [
                        r[0]
                        for r in pool.map(fit, panel.items())
                        if r[1] not in {"completed", "rejected", "deferred"}
                    ]
                if failures:
                    raise TwigError(
                        f"Batch {batch}: failed or timed out: {', '.join(failures)}"
                    )
    _finalize(root, plan, pin, publish)
