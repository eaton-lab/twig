"""Generate Slurm templates and coordinate disjoint batches on shared storage."""

import csv
import fcntl
import hashlib
import json
import re
import shlex
import shutil
import subprocess
from collections import defaultdict
from contextlib import contextmanager

from loguru import logger

from twig.cli.names import public_name
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, _now, digest_file
from twig.utils.legacy import DictReader, upgrade_receipt

_PLAN = "slurm-plan.json"
_OPTIONS = {
    "account",
    "array",
    "constraint",
    "cpus-per-task",
    "job-name",
    "mem",
    "mem-per-cpu",
    "partition",
    "qos",
    "time",
}
# Twig keys accepted by --slurm-init that are not Slurm headers.
_TWIG_KEYS = {"tmpdir"}


def _batch_assignments(prepared):
    receipt = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))
    path = prepared / "orthogroups" / "selection" / "eligible.tsv"
    expected = receipt["orthogroups"]["selection"].get("eligible_sha256")
    if not expected or digest_file(path) != expected:
        raise TwigError(f"Slurm batches need a checksummed prepared work list: {path}")
    with path.open(newline="") as stream:
        rows = DictReader(stream, delimiter="\t")
        if not {"batch", "orthogroup"} <= set(rows.fieldnames or ()):
            raise TwigError(f"Prepared work list has no batch IDs: {path}")
        assignments = {}
        for row in rows:
            if not (batch := row["batch"]) or not re.fullmatch(r"[0-9]+", batch):
                raise TwigError(f"Invalid prepared batch ID in {path}: {batch}")
            assignments[row["orthogroup"]] = int(batch)
    return assignments


def _batches(groups, assignments):
    batches = defaultdict(list)
    for group in groups:
        batches[str(assignments[group])].append(group)
    if not batches:
        raise TwigError("No loci are available for Slurm batches")
    return dict(sorted(batches.items(), key=lambda row: int(row[0])))


def _array(ids):
    ranges = []
    for n in sorted(map(int, ids)):
        if not ranges or n != ranges[-1][1] + 1:
            ranges.append([n, n])
        else:
            ranges[-1][1] = n
    return ",".join(str(a) if a == b else f"{a}-{b}" for a, b in ranges)


def _slurm_resources(tokens, command, cpus):
    options = {}
    # Keep commas in Slurm array, partition, and constraint values. A comma
    # before another key introduces a separate KEY=VALUE token.
    for token in (
        part for value in tokens for part in re.split(r",(?=[a-z][a-z-]*=)", value)
    ):
        key, sep, value = token.partition("=")
        if (
            not sep
            or key not in _OPTIONS | _TWIG_KEYS
            or key in options
            or not re.fullmatch(r"[A-Za-z0-9_.:,/%&|+-]+", value)
        ):
            raise TwigError(f"Invalid or repeated --slurm-init option: {token!r}")
        options[key] = value
    options.setdefault("job-name", f"twig-{command}")
    options.setdefault("cpus-per-task", str(cpus))
    if not re.fullmatch(r"[1-9][0-9]*", options["cpus-per-task"]):
        raise TwigError("Slurm cpus-per-task must be a positive integer")
    if {"mem", "mem-per-cpu"} <= options.keys():
        raise TwigError("Choose either Slurm mem or mem-per-cpu")
    return options


def _sbatch_headers(options, skip=()):
    """Return #SBATCH lines for Slurm options, leaving out Twig-only keys."""
    return [
        f"#SBATCH --{key}={value}"
        for key, value in options.items()
        if key not in _TWIG_KEYS and key not in skip
    ]


def _scratch_export(options):
    """Return the TWIG_TMPDIR export line for a ``tmpdir=`` option, if any.

    ``%j`` expands to the job ID and ``%u`` to the user at run time, so a
    per-job node-local directory such as ``/local/slurm-job-%j`` can be named.
    """
    value = options.get("tmpdir")
    if not value:
        return []
    if not value.startswith("/"):
        raise TwigError(f"Slurm tmpdir must be an absolute path: {value}")
    expanded = value.replace("%j", "${SLURM_JOB_ID}").replace("%u", "${USER}")
    if "%" in expanded:
        raise TwigError(f"Slurm tmpdir supports only %j and %u: {value}")
    return [f'export TWIG_TMPDIR="{expanded}"']


def _slurm_options(tokens, command, batches, cpus):
    options = _slurm_resources(tokens, command, cpus)
    array = options.setdefault("array", _array(batches))
    indices, throttle, limit = array.partition("%")
    if throttle and not re.fullmatch(r"[1-9][0-9]*", limit):
        raise TwigError(f"Invalid Slurm array concurrency limit: {array}")
    remaining = set(map(int, batches))
    for block in indices.split(","):
        match = re.fullmatch(r"([0-9]+)(?:-([0-9]+)(?::([1-9][0-9]*))?)?", block)
        if not match:
            raise TwigError(f"Invalid Slurm array: {array}")
        first, last, step = match.groups()
        first, last, step = int(first), int(last or first), int(step or 1)
        count = (last - first) // step + 1
        if first > last or count > len(remaining):
            raise TwigError("Slurm array must select each planned batch exactly once")
        for i in range(first, last + 1, step):
            if i not in remaining:
                raise TwigError(
                    "Slurm array must select each planned batch exactly once"
                )
            remaining.remove(i)
    if remaining:
        raise TwigError("Slurm array must select each planned batch exactly once")
    return options


def _initialize(
    root, command, batches, options, configuration, runtime, *, unit="loci"
):
    """Publish the plan and validate the exact template without queuing work."""
    if any(c in str(root) for c in '\r\n"\\%'):
        raise TwigError(f"Unsupported character in Slurm output directory: {root}")
    (root / "logs").mkdir()
    (root / ".slurm-batches").mkdir()
    with (root / "batches.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("batch", unit))
        writer.writerows((batch, len(groups)) for batch, groups in batches.items())
    script = root / f"{command}.sbatch"
    headers = _sbatch_headers(options)
    if "account" not in options:
        headers.append("##SBATCH --account=YOUR_ACCOUNT")
    lines = [
        "#!/usr/bin/env bash",
        *headers,
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        f'#SBATCH --chdir="{root}"',
        f"#SBATCH --output=logs/{command}-%A_%a.log",
        "#SBATCH --open-mode=append",
        "#SBATCH --export=ALL",
        "",
        "set -euo pipefail",
        "",
        *_scratch_export(options),
        f'exec twig {public_name(command)} -o ./ --batch "$SLURM_ARRAY_TASK_ID" {runtime}'.rstrip(),
    ]
    script.write_text("\n".join(lines) + "\n")
    _atomic_json(
        root / _PLAN,
        dict(
            command=command, batches=batches, slurm=options, configuration=configuration
        ),
    )
    if "account" not in options:
        logger.info("Set the Slurm account in {} if required by your cluster", script)
    sbatch = shutil.which("sbatch")
    if sbatch:
        try:
            check = subprocess.run(
                [sbatch, "--test-only", str(script)],
                cwd=root,
                capture_output=True,
                text=True,
                check=False,
                timeout=30,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise TwigError(
                f"Could not validate {script} with sbatch --test-only: {exc}"
            ) from exc
        if check.returncode:
            raise TwigError(
                f"Slurm rejected {script}. Edit the template and rerun sbatch --test-only.\n"
                f"{check.stderr.strip() or check.stdout.strip()}"
            )
        logger.info("Slurm validated {}", script)
    else:
        logger.warning(
            "sbatch is unavailable. Validate on the login node with sbatch --test-only {}",
            shlex.quote(str(script)),
        )
    logger.info(
        "Prepared {} batches. Submit with sbatch {}",
        len(batches),
        shlex.quote(str(script)),
    )


def _load_slurm(root, command):
    path = root / _PLAN
    if not path.is_file():
        raise TwigError(f"Initialize {root} with twig {command} --slurm-init first")
    raw = path.read_bytes()
    plan = json.loads(raw)
    if plan["command"] != command:
        raise TwigError(f"{root}: Slurm plan belongs to twig {plan['command']}")
    return plan, hashlib.sha256(raw).hexdigest()


@contextmanager
def _lock(path, *, blocking=True):
    with path.open("a") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB))
        except BlockingIOError as exc:
            raise TwigError(f"Another worker holds {path}") from exc
        yield stream.fileno()


def _finalize(root, plan, pin, publish, *, required=False, product=None):
    """Publish under a short lock once every batch has recorded success."""
    with _lock(root / ".slurm-finalize.lock"):
        missing = []
        for batch in plan["batches"]:
            path = root / ".slurm-batches" / f"{batch}.json"
            if (
                not path.is_file()
                or json.loads(path.read_bytes())["plan_sha256"] != pin
            ):
                missing.append(batch)
        if missing:
            if required:
                raise TwigError(f"Unfinished Slurm batches: {_array(missing)}")
            return False
        marker = root / ".slurm-finalized.json"
        sealed = marker.is_file()
        if sealed and json.loads(marker.read_bytes())["plan_sha256"] != pin:
            raise TwigError(f"Slurm plan changed after finalization: {root}")
        if not sealed or (product is not None and not product.is_file()):
            publish()
            _atomic_json(marker, dict(plan_sha256=pin, finished_at=_now()))
            logger.info("Finalized {}", root)
        return True


@contextmanager
def _run_batch(root, plan, pin, batch):
    batch = str(batch)
    if batch not in plan["batches"]:
        raise TwigError(f"Batch {batch} is absent from the Slurm plan for {root}")
    directory = root / ".slurm-batches"
    with _lock(directory / f"{batch}.lock", blocking=False) as fd:
        receipt = directory / f"{batch}.json"
        if receipt.is_file():
            if json.loads(receipt.read_bytes())["plan_sha256"] != pin:
                raise TwigError(f"Slurm plan changed after batch {batch} finished")
            yield None
        else:
            yield fd
            _atomic_json(receipt, dict(plan_sha256=pin, finished_at=_now()))
