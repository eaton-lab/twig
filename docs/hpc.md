# Running Twig on HPC

Twig 0.0.7a1 and later can generate a Slurm array template with `--slurm-init`.
Run initialization with Twig and its tools available, using a new output
directory on a filesystem shared by the compute nodes. Use a compute allocation
for initialization if your cluster restricts work on login nodes. Activate the
Twig environment before submitting so the generated script inherits it.

Initialization writes `batches.tsv`, an `.sbatch` template, and a `logs/`
directory. When `sbatch` is available, Twig checks the template with
`sbatch --test-only`. Inspect the template and submit it with `sbatch` when
ready. The last successful batch publishes the project-wide results.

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

This example uses 32 batches for a manifest with at least 32 samples and lets
up to eight tasks run at once. Replace `YOUR_ACCOUNT` and `YOUR_PARTITION`
with the values for your cluster, and adjust the 12-hour limit for that
partition. For a smaller manifest, set the explicit array range to match the
planned batch count, or omit the `array=` line and let Twig generate it.

```bash
twig diamond-pw \
  -i samples.tsv \
  -o search/ \
  --batches 32 \
  --jobs 1 \
  --threads 4 \
  --slurm-init \
    account=YOUR_ACCOUNT \
    partition=YOUR_PARTITION \
    cpus-per-task=4 \
    mem=32G \
    time=12:00:00 \
    array=0-31%8

sbatch search/diamond-pw.sbatch
```

### Pedicularis on Columbia Ginsburg (Burg)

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
