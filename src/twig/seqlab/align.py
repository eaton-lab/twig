"""Run default alignments on eligible families, retaining stage-level decisions."""

import csv
import fcntl
import json
import os
import subprocess
import sys
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from twig.locus.annotation import _unique_fasta
from twig.seqlab.family_workflow import _align_steps, _load_panel
from twig.seqlab.orthogroup_cds import _sha256
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json
from twig.utils.stages import _bounded_command


def _outputs(root, group):
    return (
        root / "twig-pre" / group / "pre.nt.fa",
        root / "twig-align" / group / "aligned.nt.fa",
        root / "twig-post" / group / "filtered",
    )


def _worker(path):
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
    )
    (path.parent / "stages.json").write_text(json.dumps(stages, indent=2) + "\n")


def _family(item, *, root, policy, post_options, timeout):
    group, (cds, parents) = item
    record = root / "twig-post" / group / "family.json"
    stamp = {
        "cds_sha256": _sha256(cds),
        "parent_sha256": _sha256(parents) if parents else None,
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
            group=group,
            cds=str(cds),
            parents=str(parents) if parents else None,
            attempt_root=str(attempt),
            post_options=post_options,
            **stamp,
        ),
    )
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(str(Path(p).resolve()) for p in sys.path if p)
    with (work / "execution.log").open("x") as stream:
        try:
            rc = _bounded_command(
                [sys.executable, "-m", "twig.seqlab.align", str(spec)],
                work,
                env,
                stream,
                timeout,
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
    panel, policy, post_options, pin = _load_panel(args, all_eligible=True)
    root = args.output.resolve()
    root.mkdir(exist_ok=args.resume)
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
        for name in ("macse", "trimal"):
            tool = Path(sys.prefix) / "bin" / name
            if tool.is_file():
                pins["binary:" + name] = _sha256(tool)
        signature = dict(
            prepared=str(args.prepared.resolve()),
            selection_sha256=pin,
            coverage=policy,
            groups=list(panel),
            code_and_tools=pins,
        )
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
        with TemporaryDirectory(prefix=".summaries-", dir=root) as temporary:
            failures = _run_panel(
                panel, root, policy, post_options, args, Path(temporary)
            )
        if failures:
            raise TwigError(
                f"{len(failures)} families failed or timed out. See {root / 'families.tsv'}"
            )
    print(f"Wrote {len(panel)} family decisions to {root}")


def _run_panel(panel, root, policy, post_options, args, scratch):
    """Publish complete summary tables after each family has a durable receipt."""
    process = partial(
        _family,
        root=root,
        policy=policy,
        post_options=post_options,
        timeout=args.timeout,
    )
    failures = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool, (
        scratch / "families.tsv"
    ).open("x") as families, (scratch / "copies.tsv").open("x") as copies, (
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
        for family, rows in pool.map(process, panel.items()):
            fw.writerow(family)
            cw.writerows(rows)
            if family[-2]:
                tw.writerow(
                    (family[0], family[-2], family[-1], "default_passed_coverage")
                )
            families.flush()
            copies.flush()
            trees.flush()
            if family[1] not in {"completed", "rejected"}:
                failures.append(family[0])
    for name in ("families.tsv", "copies.tsv", "input-manifest.tsv"):
        dest = root / ("gene-trees" if name == "input-manifest.tsv" else "") / name
        (scratch / name).replace(dest)
    return failures


if __name__ == "__main__":
    _worker(Path(sys.argv[1]))
