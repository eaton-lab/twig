"""Run default alignments on eligible families, retaining stage-level decisions."""

import csv
import fcntl
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Thread
from uuid import uuid4

from twig.locus.annotation import _unique_fasta
from twig.seqlab.alignment_checkpoint import _Checkpoints
from twig.seqlab.alignment_publication import _publish
from twig.seqlab.align_settings import _DEFAULT_PRESET, _read_settings
from twig.seqlab.family_workflow import _align_steps, _load_panel
from twig.seqlab.orthogroup_cds import _sha256
from twig.utils import TwigError
from twig.utils.activity import _working
from twig.utils.provenance_schema import _atomic_json
from twig.utils.stages import _bounded_command


def _outputs(root, group):
    return (
        root / "twig-pre" / group / "pre.nt.fa",
        root / "twig-align" / group / "aligned.nt.fa",
        root / "twig-post" / group / "filtered",
    )


def _stop_on_disconnect(reader):
    """Stop this isolated worker and its tools if the alignment controller exits."""
    # A hard-killed controller cannot run a cleanup handler, but the kernel
    # still closes its pipe writer. No Java processes should outlive this run.
    with os.fdopen(reader, "rb") as pipe:
        pipe.read(1)
    os.killpg(os.getpid(), signal.SIGKILL)


def _worker(path):
    if (reader := os.environ.pop("TWIG_ALIGN_CONTROLLER_FD", None)) is not None:
        if os.getpid() != os.getpgrp():
            raise TwigError("Expected an isolated alignment worker process group")
        Thread(target=_stop_on_disconnect, args=(int(reader),), daemon=True).start()
    spec = json.loads(path.read_text())
    pre, aligned, post = _outputs(Path(spec["attempt_root"]), spec["group"])
    stages = _align_steps(
        Path(spec["cds"]),
        Path(spec["parents"]) if spec["parents"] else None,
        pre,
        aligned,
        post,
        {},
        spec["post_options"],
        settings=spec.get("settings"),
        core_policy=spec.get("core_policy"),
        checkpoints=_Checkpoints(
            Path(spec["project"]), spec["group"], spec["identity"]
        ),
    )
    (path.parent / "stages.json").write_text(json.dumps(stages, indent=2) + "\n")


def _family(
    item,
    *,
    root,
    policy,
    post_options,
    timeout,
    settings=None,
    core_warning=False,
    run_digest=None,
    worker_fds=(),
):
    group, (cds, parents) = item
    record = root / "twig-post" / group / "family.json"
    stamp = {
        "cds_sha256": _sha256(cds),
        "parent_sha256": _sha256(parents) if parents else None,
        "settings": settings,
    }
    if record.exists():
        previous = json.loads(record.read_text())
        if previous["inputs"] != stamp:
            raise TwigError(f"{group}: prepared inputs have changed")
        if (
            previous["files"]
            and previous["family"][1] in {"completed", "rejected"}
            and all(
                (root / name).resolve().is_relative_to(root)
                and (root / name).is_file()
                and _sha256(root / name) == digest
                for name, digest in previous["files"].items()
            )
        ):
            return previous["family"], previous["copies"]
    # Preserve every previous attempt when retrying a timeout or incomplete write.
    attempt = root
    if any(path.parent.exists() for path in _outputs(root, group)):
        attempt = root / "attempts" / uuid4().hex
    pre, aligned, post = _outputs(attempt, group)
    for target in (pre, aligned, post):
        target.parent.mkdir(parents=True)
    work = post.parent
    spec = work / "inputs.json"
    _atomic_json(
        spec,
        dict(
            project=str(root),
            identity={"run": run_digest, **stamp},
            group=group,
            cds=str(cds),
            parents=str(parents) if parents else None,
            attempt_root=str(attempt),
            post_options=post_options,
            core_policy=policy if core_warning else None,
            **stamp,
        ),
    )
    env = dict(os.environ)
    if worker_fds:
        env["TWIG_ALIGN_CONTROLLER_FD"] = str(worker_fds[0])
    env["PYTHONPATH"] = os.pathsep.join(str(Path(p).resolve()) for p in sys.path if p)
    with (work / "execution.log").open("x") as stream:
        try:
            rc = _bounded_command(
                [sys.executable, "-m", "twig.seqlab.align", str(spec)],
                work,
                env,
                stream,
                timeout,
                pass_fds=worker_fds,
            )
            status = "failed"
            if not rc:
                stages = json.loads((work / "stages.json").read_text())
                status = list(stages.values())[-1]["status"]
        except subprocess.TimeoutExpired:
            status = "timeout"
    final = post.with_suffix(".nt.fa")
    originals = [h.split()[0] for h, _ in _unique_fasta(cds)]
    retained = set()
    coverage = "unassessed"
    if status == "completed":
        retained = {h.split()[0] for h, _ in _unique_fasta(final)}
        if not retained <= set(originals):
            raise TwigError(f"{group}: post-alignment IDs absent from input")
        if policy.get("min_taxa_map"):
            coverage = json.loads(post.with_suffix(".coverage.json").read_text())[
                "coverage_status"
            ]
        else:
            coverage = (
                "eligible"
                if len({k.split("__", 1)[0] for k in retained}) >= policy["min_taxa"]
                else "below_min_taxa"
            )
    pre_ids = {h.split()[0] for h, _ in _unique_fasta(pre)} if pre.is_file() else None
    copies = []
    for name in originals:
        pre_state = (
            "unassessed"
            if pre_ids is None
            else "retained"
            if name in pre_ids
            else "excluded"
        )
        copy_state = "unassessed"
        if status == "completed":
            copy_state = "retained" if name in retained else "excluded"
        elif status == "rejected":
            copy_state = "family_rejected"
        copies.append((group, name, name.split("__", 1)[0], pre_state, copy_state))
    target = str(final.relative_to(root)) if coverage == "eligible" else ""
    family = (
        group,
        status,
        coverage,
        len(originals),
        len(retained) if status in {"completed", "rejected"} else "",
        target,
        _sha256(final) if target else "",
    )
    # A resume must revalidate both sequence products and exclusion evidence.
    files = {
        str(path.relative_to(root)): _sha256(path)
        for target in (pre, aligned, post)
        for path in target.parent.rglob("*")
        if path.is_file() and path.name != "family.json"
    }
    record.parent.mkdir(parents=True, exist_ok=True)
    _atomic_json(record, dict(inputs=stamp, family=family, copies=copies, files=files))
    return family, copies


def run_align(args: Namespace) -> None:
    """Align families and write a traceable handoff for tree inference.

    Args
    ----
    args : argparse.Namespace
        Prepared project, optional eligible IDs, new output root and worker limits.

    Returns
    -------
    None
        Writes family and copy outcomes including rejections, timeouts and failures.

    Raises
    ------
    TwigError
        If inputs or worker limits are invalid or a backend fails.
    OSError
        If inputs or output directories cannot be accessed.
    """
    if args.workers < 1 or (args.timeout is not None and args.timeout < 1):
        raise TwigError("Worker count and timeout must be positive")
    panel, policy, post_options, selection_sha256 = _load_panel(args, all_eligible=True)
    settings = _read_settings(
        getattr(args, "settings", None),
        preset=getattr(args, "preset", None) or _DEFAULT_PRESET,
    )
    root = args.output.resolve()
    if (root / "calibration.json").is_file():
        raise TwigError(
            f"{root} is a calibration directory. Choose a new directory with -o "
            "for the full alignment."
        )
    try:
        root.mkdir(exist_ok=args.resume)
    except FileExistsError as exc:
        raise TwigError(
            f"Output already exists: {root}. Choose a new directory with -o."
        ) from exc
    with (root / ".align.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise TwigError(f"Another alignment run is using {root}") from error
        # A half-finished prior run can be retried only with the same scientific inputs.
        # Execution concurrency and deadlines may change between attempts.
        source = Path(__file__).resolve().parents[1]
        pins = {
            str(path.relative_to(source)): _sha256(path)
            for path in sorted(source.rglob("*.py"))
        }
        tools = ["macse", "trimal"]
        reference_pep = None
        if settings["align-pre"].get("trim-method") == "homolog-blocks":
            tools.append("diamond")
            receipt = args.prepared / "prepare.json"
            pins["reference_context"] = _sha256(receipt)
            prepared_info = json.loads(receipt.read_text())
            if coordinates := prepared_info.get("validated_coordinates"):
                if (
                    _sha256(args.prepared / coordinates["path"])
                    != coordinates["sha256"]
                ):
                    raise TwigError("Prepared validation coordinate index changed")
            ref = prepared_info.get("external_reference")
            if ref:
                reference_pep = ref["files"]["pep"]
                if _sha256(Path(reference_pep["path"])) != reference_pep["sha256"]:
                    raise TwigError("Prepared external protein checksum changed")
        core_warning = getattr(args, "shared_core_warning", False)
        if core_warning or settings["align-cds"].get("engine", "macse") != "macse":
            mafft = shutil.which("mafft")
            if not mafft:
                raise TwigError(
                    "MAFFT is required for the requested alignment or shared-core warning"
                )
            pins["binary:mafft"] = _sha256(Path(mafft))
        for name in tools:
            tool = Path(sys.prefix) / "bin" / name
            if tool.is_file():
                pins["binary:" + name] = _sha256(tool)
        for jar in sorted((Path(sys.prefix) / "share").glob("macse*/*.jar")):
            pins["binary:macse/" + jar.name] = _sha256(jar)
        signature = dict(
            prepared=str(args.prepared.resolve()),
            selection_sha256=selection_sha256,
            coverage=policy,
            groups=sorted(panel),
            code_and_tools=pins,
            settings=settings,
        )
        if reference_pep is not None:
            signature["external_reference_pep"] = reference_pep
        if core_warning:
            signature["shared_core_warning"] = True
        run_file = root / "run.json"
        if not run_file.exists() and any(
            p.name != ".align.lock" for p in root.iterdir()
        ):
            raise TwigError(f"Cannot resume from an unrecognized directory: {root}")
        if (
            run_file.exists()
            and json.loads(run_file.read_text())["signature"] != signature
        ):
            raise TwigError(
                "The prior run used different inputs, settings or executables. Use a new output directory."
            )
        _atomic_json(
            run_file,
            dict(signature=signature, workers=args.workers, timeout=args.timeout),
        )
        (root / "gene-trees").mkdir(exist_ok=True)
        print(
            f"[align] {len(panel)} families, {args.workers} workers, "
            f"engine={settings['align-cds'].get('engine', 'macse')}.",
            file=sys.stderr,
            flush=True,
        )
        with TemporaryDirectory(prefix=".summaries-", dir=root) as temporary:
            failures = _run_panel(
                panel,
                root,
                policy,
                post_options,
                args,
                Path(temporary),
                settings,
                lock.fileno(),
            )
        if failures:
            raise TwigError(
                f"{len(failures)} families failed or timed out. See {root / 'families.tsv'}"
            )
    print(f"Wrote {len(panel)} family decisions to {root}")


def _run_panel(panel, root, policy, post_options, args, scratch, settings, lock_fd):
    """Publish complete summary tables after each family has a durable receipt."""

    signature = json.loads((root / "run.json").read_text())["signature"]
    run_digest = hashlib.sha256(
        json.dumps(signature, sort_keys=True).encode()
    ).hexdigest()

    def process(item):
        if controller.closed:
            raise TwigError("Alignment run interrupted")
        with _working(root, item[0]):
            return _family(
                item,
                root=root,
                policy=policy,
                post_options=post_options,
                timeout=args.timeout,
                settings=settings,
                run_digest=run_digest,
                worker_fds=(reader.fileno(), lock_fd),
                core_warning=getattr(args, "shared_core_warning", False),
            )

    failures = []
    alignments = {}
    coverage_decision = (
        "default_passed_coverage"
        if settings == _read_settings(None)
        else "profile_passed_coverage"
    )
    # Close the writer before the executor waits on interruption. Workers inherit
    # the run lock until they exit, preventing concurrent publication on resume.
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, "rb") as reader, ThreadPoolExecutor(
        max_workers=args.workers
    ) as pool, os.fdopen(write_fd, "wb") as controller, (scratch / "families.tsv").open(
        "x"
    ) as families, (scratch / "copies.tsv").open("x") as copies, (
        scratch / "input-manifest.tsv"
    ).open("x") as trees:
        fw, cw, tw = (
            csv.writer(f, delimiter="\t", lineterminator="\n")
            for f in (families, copies, trees)
        )
        fw.writerow(
            (
                "orthogroup",
                "status",
                "coverage",
                "input_copies",
                "retained_copies",
                "selected_alignment",
                "sha256",
            )
        )
        cw.writerow(
            ("orthogroup", "protein_id", "taxon", "pretrim_status", "baseline_status")
        )
        tw.writerow(("orthogroup", "alignment_from_project_root", "sha256", "decision"))
        # Submission order can follow the requested schedule. Publishing in family
        # order keeps the public ledgers independent of concurrency and scheduling.
        jobs = {g: pool.submit(process, (g, inputs)) for g, inputs in panel.items()}
        for group in sorted(jobs):
            family, rows = jobs[group].result()
            selected = ""
            if family[-2]:
                alignments[group] = family[-2]
                selected = f".align-summaries/current/alignments/{group}/filtered.nt.fa"
                tw.writerow((group, selected, family[-1], coverage_decision))
            fw.writerow((*family[:-2], selected, family[-1]))
            cw.writerows(sorted(rows, key=lambda row: row[1]))
            families.flush()
            copies.flush()
            trees.flush()
            if family[1] not in {"completed", "rejected"}:
                failures.append(family[0])
    _publish(root, scratch, alignments)
    print(
        f"[align] {len(alignments)}/{len(panel)} families eligible for tree inference; "
        f"{len(failures)} failed or timed out. See families.tsv.",
        file=sys.stderr,
        flush=True,
    )
    return failures


if __name__ == "__main__":
    _worker(Path(sys.argv[1]))
