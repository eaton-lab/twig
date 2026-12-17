"""Create reviewable, non-submitting Slurm jobs around reference mapping."""

import shlex
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.utils import TwigError
from twig.utils.slurm_plan import _sbatch_headers, _scratch_export, _slurm_resources


def _write_scripts(args):
    """Defer exports to compute nodes, where the eligible array IDs become known."""
    if (
        args.slurm_init is None
        or not args.samples
        or not args.groups
        or args.skip_mapping
        or args.batch is not None
        or args.workers < 1
        or args.threads < 1
    ):
        raise TwigError(
            "Use --slurm-scripts with -i, -g, positive workers and threads, and --slurm-init for a new reference project"
        )
    root = args.slurm_scripts.resolve()
    output = args.output.resolve()
    cwd = Path.cwd()
    if (
        output.exists()
        or root.exists()
        or output == root
        or output in root.parents
        or root in output.parents
    ):
        raise TwigError(
            "Choose new output and script directories. Use separate directories for scripts and the prepared project."
        )
    if any(c in str(cwd) for c in '\r\n"\\%'):
        raise TwigError(f"Unsupported Slurm working directory: {cwd}")

    # Preserve user-defined paths and quoting, without passing this option to
    # the setup job itself. Require the full flag to avoid recursive scripts.
    argv = list(getattr(args, "_command", []))[2:]
    positions = [
        i for i, v in enumerate(argv) if v.partition("=")[0] == "--slurm-scripts"
    ]
    if len(positions) != 1:
        raise TwigError("Spell out --slurm-scripts exactly once")
    i = positions[0]
    del argv[i : i + (1 if "=" in argv[i] else 2)]
    # Use the same resource allowlist as the mapping array. Setup and
    # verification are individual tasks. Let Twig infer the array after export.
    options = _slurm_resources(args.slurm_init, "prepare", args.threads)
    if "array" in options:
        raise TwigError(
            "Omit array with --slurm-scripts. Eligible batch IDs are determined by the setup job."
        )
    resources = _sbatch_headers(options, skip={"array", "job-name", "cpus-per-task"})
    if "account" not in options:
        resources.append("##SBATCH --account=YOUR_ACCOUNT")
    jobs = [
        ("prepare", args.workers, argv),
        ("verify", 1, ["-o", str(output), "--finalize"]),
    ]
    root.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root.parent) as temp:
        staging = Path(temp) / "jobs"
        staging.mkdir()
        for name, cpus, arguments in jobs:
            lines = [
                "#!/usr/bin/env bash",
                *resources,
                f"#SBATCH --job-name=twig-{name}",
                f"#SBATCH --cpus-per-task={cpus}",
                "#SBATCH --nodes=1",
                "#SBATCH --ntasks=1",
                f'#SBATCH --chdir="{cwd}"',
                "#SBATCH --export=ALL",
                "set -euo pipefail",
                *_scratch_export(options),
                "cd -- " + shlex.quote(str(cwd)),
                "exec " + shlex.join(["twig", "prepare", *arguments]),
            ]
            (staging / f"{name}.sbatch").write_text("\n".join(lines) + "\n")
        staging.rename(root)
    print(
        f"[prepare] No jobs submitted. Review {root}/prepare.sbatch first. "
        f"After preparation, run {output}/reference-map/prepare.sbatch as an array, "
        f"then {root}/verify.sbatch.",
        file=sys.stderr,
    )
