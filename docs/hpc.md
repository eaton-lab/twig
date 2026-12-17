# Running Twig on HPC

Use this guide to run the [orthology workflow](protein-families.md) on Slurm.
The workflow guide shows direct commands so you can see what each stage reads
and writes. Switching to Slurm changes how work is scheduled. The search,
prepared-family, alignment, and tree directories still serve as the handoffs.

Twig can generate Slurm arrays for `diamond-pw`, reference mapping in `prepare`, `align` and `tree-infer`
with `--slurm-init`. Run `families` and `prepare` as individual jobs in compute
allocations. For references, see the [three-stage submission example](reference-map.md#prepare-on-a-compute-node). Review the alignments before submitting tree inference.
Run initialization with Twig and its tools available, using a new output
directory on a filesystem shared by the compute nodes. Use a compute allocation
for initialization if your cluster restricts work on login nodes. Activate the
Twig environment before submitting so the generated script inherits it.

Initialization writes `batches.tsv`, an `.sbatch` template, and a `logs/`
directory. When `sbatch` is available, Twig checks the template with
`sbatch --test-only`. Inspect the template and submit it with `sbatch` when
ready. The last successful batch publishes the project-wide results.

## From search to rooted trees

| Stage | How to run it on Slurm | Check before continuing |
| --- | --- | --- |
| `diamond-pw` | Initialize and submit the search array. | `search/search.json` is present. |
| `families` → `prepare` | Run each command in a compute allocation, or put both commands in an `sbatch` script with `set -euo pipefail`. | `families/memberships.tsv` and the prepared eligible work list are present. |
| `align` | Initialize and submit an array from the prepared work list. | Inspect `alignments/families.tsv`, `copies.tsv`, and any families that lost coverage. |
| `review` | Review the worksheet or publish from an interactive session. | `reviewed/gene-trees/input-manifest.tsv` contains the alignments selected for inference. |
| `tree-infer` | Initialize an array from the published review handoff. | Inspect `gene-trees/trees.tsv` for failed and held families. |
| `tree-root` | Run in a compute allocation with the rooted species tree. | Inspect the per-family rooting results and tied optima. |

Use `sbatch --dependency=afterok:ARRAY_JOB_ID next.sbatch` for a follow-on
job whose prerequisites are fully automatic. Include a check for the expected
Twig handoff in that script so it stops if the output is missing. Keep review
as a decision point before tree inference. For a failed array, inspect the
per-task logs and accounting, resubmit the failed indices against the same
plan, and run the command's `--finalize` option if publication is still
pending.

## Choose batches and resources

Many modest tasks can fit into more scheduling gaps than one large job. Use
enough batches to keep the heaviest task comfortably within the local
partition's walltime. Account for memory per task and any limits on concurrently
running jobs when setting the array cap.

| Setting | What it controls |
| --- | --- |
| Batch count | How Twig divides the work. The array indices must cover every planned batch exactly once. If you omit `array=`, Twig writes the indices for you. |
| `cpus-per-task` | CPUs requested by each array task. For `diamond-pw`, match this to `--jobs × --threads`. |
| `mem` | Memory requested for the task, shared by its processes. Twig's generated arrays request one node per task. |
| `time` | Walltime limit for each task. Choose a limit that gives heavier batches headroom and qualifies for the target partition. |
| `array=0-31%8` | Run batches 0 through 31 with at most eight active tasks. The cap is independent of CPUs per task. At four CPUs per task this array can request up to 32 CPUs at once. |

Check elapsed time and peak memory for a few heavier batches before sizing
repeated runs. On clusters with Slurm accounting, `sacct` can report `Elapsed`,
`MaxRSS`, and `State`. Check the batch logs for timeouts or memory failures and
use the measured resource usage to adjust future requests.
[Slurm job arrays](https://slurm.schedmd.com/job_array.html) · [Slurm accounting](https://slurm.schedmd.com/sacct.html)

## Temporary files and scratch

Keep outputs on the shared project volume and temporary files on node-local
disk. DIAMOND, MAFFT, MACSE and IQ-TREE can write gigabytes of short-lived
files. When many array tasks write them over NFS, GPFS or Lustre, every task
can slow down or stall. `diamond-pw`, `diamond-bl`, `prepare`, `align` and
`tree-infer` choose one directory per run, in this order:

| Order | Source | If unsuitable |
| --- | --- | --- |
| 1 | `--tmpdir DIR` | Error if missing or unwritable. Warning if on shared storage. |
| 2 | `TWIG_TMPDIR` environment variable | Same as `--tmpdir`. |
| 3 | `SLURM_TMPDIR`, then `TMPDIR`, then `/tmp` | Skipped if on shared storage or unwritable. If none is local, Twig uses the first writable one and warns. |

Each run creates a private `twig-<command>-*` folder there and removes it when
the run ends, including when Slurm stops a task with `SIGTERM` at its time
limit. The log names the folder, its filesystem, its free space and which
source chose it. A warning appears below 10 GB free. Invocation receipts record
the same fields under `scratch`. The location is never part of a search or
alignment key, so moving it does not invalidate a resume.

Twig sets `TMPDIR`, `TMP`, `TEMP` and the Java temporary directory for the
tools it starts, and passes `--tmpdir` to DIAMOND, which otherwise writes its
scratch files beside its output.

Clusters differ in where node-local scratch lives, and Twig does not guess
site-specific paths. Name it once in the generated array script with the
`tmpdir=` key of `--slurm-init`. `%j` expands to the job ID and `%u` to the
user when the task starts:

```bash
twig align -i prepared/ -o aligned/ \
  --slurm-init account=eaton partition=short,burst tmpdir=/local/slurm-job-%j
```

The template then exports `TWIG_TMPDIR="/local/slurm-job-${SLURM_JOB_ID}"`
before running Twig. For your own scripts, export `TWIG_TMPDIR` yourself.

## diamond-pw on Slurm

Twig keeps all queries for a target proteome in the same batch so they can
reuse its database. It balances batches using an estimate based on residue
counts. Increasing `--batches` spreads targets across more tasks, up to one
task per target. A single slow target still has to finish within its task's
walltime.

Start with one DIAMOND process and four threads per task. Use `--jobs 1`,
`--threads 4`, and `cpus-per-task=4`. If individual searches dominate the
runtime, benchmark more threads per process. If batches contain many short
searches, try two concurrent processes and request enough CPUs and memory for
both. Scaling depends on the inputs and search settings.

For transcriptome-scale searches, `mem=32G` is a conservative initial request.
Measure memory before choosing a smaller request or adding concurrent
processes. DIAMOND memory use depends on the input sizes, sensitivity mode,
and block size.
[DIAMOND memory and performance options](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options#memory--performance-options)

### Portable example

This example uses 30 batches for the [30-genome panel](examples/reference-genome-panel.md)
and lets up to eight tasks run at once. The reference-panel walkthrough uses
direct execution on brain. This is the Slurm submission example for the same
manifest. Replace `YOUR_ACCOUNT` and `YOUR_PARTITION`
with the values for your cluster, and adjust the 12-hour limit for that
partition. For a smaller manifest, set the explicit array range to match the
planned batch count, or omit the `array=` line and let Twig generate it.

```bash
twig diamond-pw \
  -i samples.tsv \
  -o search/ \
  --batches 30 \
  --jobs 1 \
  --threads 4 \
  --slurm-init \
    account=YOUR_ACCOUNT \
    partition=YOUR_PARTITION \
    cpus-per-task=4 \
    mem=32G \
    time=12:00:00 \
    array=0-29%8

sbatch search/diamond-pw.sbatch
```

### Production example on Columbia Ginsburg (Burg)

The full 90-sample `samples.tsv` yields 8,100 directed comparisons, including
within-sample searches. Use the `dsi` account and the shared `short` partition
with its 12-hour limit. This example uses 64 batches and allows up to 16 tasks
to run at once. Each task requests 32 GB and runs up to two DIAMOND searches
with four threads each. Those are starting requests for the full dataset.
[Columbia HPC queue policy](https://columbiauniversity.atlassian.net/wiki/spaces/rcs/pages/1169162241/New%2BQueue%2BSystem)

```bash
cd /burg/dsi/users/de2356/Pedicularis-twig/
conda activate twig-dev

twig diamond-pw \
  -i samples.tsv \
  -o HITS-FULL/ \
  --batches 64 \
  --jobs 2 \
  --threads 4 \
  --slurm-init \
    account=dsi \
    partition=short \
    cpus-per-task=8 \
    mem=32G \
    time=12:00:00 \
    array=0-63%16
```

Initialization produces `HITS-FULL/diamond-pw.sbatch`. When the array
finishes, use `HITS-FULL/` as input to [`twig families`](families.md).
See [`twig diamond-pw`](diamond-pw.md) for the search outputs and resume
behavior.

## Align on Slurm

`twig align --slurm-init` uses the nonempty batch assignments produced by
[`twig prepare`](prepare.md). Choose the number of batches at prepare time and
choose the alignment worker count for each array task. For example, use
`--workers 4` with four CPUs per task. Choose memory and walltime using
representative large families, including families that take the MACSE fallback
route. The alignment workload differs from the pairwise search, so use its
own memory and runtime measurements. See [`twig align`](align.md) for its
inputs and output tables.


```bash
twig align \
  --prepared prepared/ \
  --workers 4 \
  -o alignments/ \
  --slurm-init \
    account=YOUR_ACCOUNT \
    partition=YOUR_PARTITION \
    cpus-per-task=4 \
    mem=32G \
    time=12:00:00

sbatch alignments/align.sbatch
```

Twig sets the array bounds from the eligible prepared batches. Check the
generated template and adjust the resource requests for your cluster before
submission.

## Infer trees on Slurm

After publishing the reviewed alignments, budget CPUs per array task as
`--workers` × `--threads`. Tree inference verifies the selected FASTAs and
copy identities. Its output is the same input used by
[`twig tree-root`](tree-root.md) in the direct workflow.

```bash
twig tree-infer \
  -i reviewed/ \
  --workers 2 \
  --threads 2 \
  -o gene-trees/ \
  --slurm-init \
    account=YOUR_ACCOUNT \
    partition=YOUR_PARTITION \
    cpus-per-task=4 \
    mem=32G \
    time=12:00:00

sbatch gene-trees/tree-infer.sbatch
```
