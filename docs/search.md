# twig search

`twig search` runs DIAMOND BLASTP for every ordered pair of samples in a
`samples.tsv` written by [`twig ingest`](ingest.md). It reads the `taxon` and
`pep` columns. A complete search includes queries in both directions and
searches within each sample, for a total of **n² directed searches**. Keep
within-sample searches enabled when passing the result to
[`twig families`](families.md).

For Slurm arrays, see [Running Twig on HPC](hpc.md#search-on-slurm) for
resource settings, a portable example, and the 90-sample Burg command.

## Protein identities

Search accepts only a sheet that `twig ingest` wrote and that has not changed
since. It compares the SHA-256 of the sheet and every file it names with
`ingest.json` and stops with a pointer to `twig ingest` if anything differs.
Ingest has already checked the protein IDs described below. The
[30-genome panel](examples/reference-genome-panel.md) preflight verified
**1,358,423 proteins** across the 30 samples.
[Per-sample preflight results](examples/reference-panel/preflight.tsv)

`twig search --check-only` still prints each taxon, its protein count and its
sequence-inventory SHA-256 for a raw sheet, but it is deprecated in favor of
`twig ingest` and will be removed in a later release.

Twig scopes the first token of each FASTA header by sample. For example,
`>g1.t1 kinase` in sample `SampleA` becomes `SampleA__g1.t1`. Twig escapes
punctuation reversibly and recognizes IDs already scoped to their own sample.
Duplicate IDs within a sample stop the search and report both headers and
record numbers. Reconcile duplicates against the CDS and annotation before
renaming. If relabeling is intentional, `twig format-fasta --map` records
the original header and chosen label. Link PEP and CDS records by identity,
since independent numbering by FASTA order can pair different genes.

## Run and resume the search

```bash
twig search \
  --samples samples.tsv \
  --jobs 6 \
  --threads 4 \
  -o search/
```

Put `diamond` on your PATH or pass its executable path with `--binary`.
`--jobs` controls concurrent searches and `--threads` controls threads per
search, so this example requests up to 24 search threads. Twig starts with
the largest pairs by the product of total residues in the two samples.

Twig uses DIAMOND's `--more-sensitive` mode and an E-value cutoff of 0.001 by
default. Set `--evalue` to change the cutoff, `--min-bitscore` to use a bit
score cutoff in its place, or `--max-target-seqs` to override DIAMOND's target
limit. `--dbdir` sets a separate database cache directory.

Repeat the same command with the same output directory after an interruption.
Twig checks pair receipts and cached database checksums and reruns missing or
invalid work. Use a fresh directory when replacing an existing protein set or
changing search settings or the DIAMOND version.

| Output | Contents |
| --- | --- |
| `search.json` | Completion receipt with search settings, inventories, hit checksums, and the publishing invocation. |
| `attempts/<attempt-id>.json` | Start record and observed outcome for one direct search invocation. |
| `inventory.tsv` | Sample and record indexes, scoped protein IDs, source headers, sequence digests, and isoform suffixes. The sequence digests use uppercase residues and include any supplied terminal stop marker. |
| `hits-I-J.tsv.gz` | Query index, subject index, and bit score for the directed pair. `I` and `J` are sample indexes. The numeric protein IDs are zero-based FASTA record indexes within the corresponding sample. |

Keep the receipt, inventory, and all hit files together for clustering. This
command uses the manifest from the [reference-genome panel](examples/reference-genome-panel.md).

## Preview a run

Use `--check-only` to validate the sample manifest and protein IDs and
print each sample's protein count and inventory digest. It does not
need DIAMOND or check previously saved search results.

Use `--plan` with the options for the run you intend to submit. It
queries the DIAMOND version, checks the search settings and any saved
pair receipts, and reports how many pairs are verified in the output
directory, reusable from `--extend-from`, or still pending. It also
reports the requested job and thread counts. It runs no BLASTP
searches and writes no search outputs or attempt records.

## Run on one Slurm node

Submit one job with one task. Twig runs concurrent DIAMOND searches inside
that task. Keep jobs times threads at or below the CPUs allocated to the
task. Choose memory and wall time from a pilot, since concurrent searches
share the node's memory and disk bandwidth.

Save this user-written example as `search.sbatch`. Adjust the resource
requests for your cluster and make the pinned Twig and DIAMOND executables
available on the compute node.

```bash
#!/usr/bin/env bash
#SBATCH --job-name=twig-search
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --output=search-%j.log
#SBATCH --open-mode=append

set -euo pipefail

manifest="$1"
search_dir="$2"

exec twig search \
  -i "$manifest" \
  -o "$search_dir" \
  --jobs 4 \
  --threads 8
```

Submit from a shared project directory. Change the example memory and
wall-time requests to suit the study and partition.

```bash
sbatch \
  --mem=64G \
  --time=12:00:00 \
  search.sbatch \
  "$PWD/samples.tsv" \
  "$PWD/search/"
```

Use the same submission after a timeout or interruption. A new submission
gets a new log named by its Slurm job ID. Keep those logs outside the search
directory. Match the original inputs, search settings, and DIAMOND version.
You can adjust jobs and threads for the new allocation. Wait for the previous
writer to stop before resubmitting to the same directory.
[Slurm batch options](https://slurm.schedmd.com/sbatch.html)

## Review the receipt and attempt history

The completed `search.json` records the publishing invocation's command
as an argument list, its UTC start time as `started_at`, and its elapsed
seconds as `elapsed_seconds`. Timing covers the invocation through
verification of its results, just before writing the completion receipt.
The receipt identifies the publishing attempt by `attempt_id`.

Search invocations that acquire the destination writer lock and start work
write `attempts/<attempt-id>.json`. The record captures the command, UTC
start time, jobs, and threads. After an orderly exit it records a status,
finish time, elapsed seconds, and pair counts when available. The statuses
are `completed`, `verified` for a check of a previously completed search,
`failed`, and `interrupted`. An abrupt stop can leave a record marked
`running` with null finish time and elapsed seconds. The next search that
acquires the writer lock marks that record `interrupted` and leaves the
unknown timing fields null.

A verification-only rerun adds an attempt and preserves the bytes of the
existing completion receipt. Older completed receipts remain valid and may
have no command or timing fields. `--plan` and `--check-only` do not
write attempt records.

## Extend a completed search

Add rows to a copy of the full manifest and give the expanded search a new
directory. Preview reuse before submitting the searches.

```bash
twig search \
  --samples expanded.tsv \
  --extend-from search/ \
  --plan \
  -o search-v2/

twig search \
  --samples expanded.tsv \
  --extend-from search/ \
  --jobs 2 \
  --threads 4 \
  -o search-v2/
```

The plan checks inventories and reusable hit checksums, queries the DIAMOND
version, and reports the pair and thread counts without writing files.
Existing sample rows can move within the manifest. Each existing sample's
protein IDs, sequences, and FASTA record order must match the parent. Use
the same DIAMOND version and effective search settings. Job and thread
counts can change.

Adding a third sample to a complete two-sample search reuses four pairs and
adds five. Reused hits take up space in the child as independent
checksum-verified copies. Resume an interrupted extension with the same
parent and destination. After it completes, cluster the full new search with
`twig families`, since new proteins can change existing memberships.

## Run the search as a Slurm array

Use the [HPC guide](hpc.md#search-on-slurm) to freeze the inventory,
generate the array template, and submit it on shared storage. The last
successful batch verifies the pair files and publishes `search.json`.

Retry a batch using the existing search directory.

```bash
twig search \
  -o search/ \
  --batch ID
```

Twig writes `batches.tsv`, a template, and `logs/` under the output directory.
If Slurm is available, it validates the template with `sbatch --test-only`.
The last successful batch verifies all pair files and publishes `search.json`
for `twig families`. Retry a batch with
`twig search -o search/ --batch ID`. Run
`twig search -o search/ --finalize` to recover a publication interrupted
after the last batch finished.


### Hung searches

DIAMOND 2.1 can occasionally stop partway through a search while using no CPU
([diamond#732](https://github.com/bbuchfink/diamond/issues/732)). Twig checks
each search's CPU time every minute. A search with no CPU progress for
`--stall-minutes` (default 30) is stopped, logged with its query and target,
and retried up to twice. A pair that stalls on all three attempts fails its
batch with an explicit message, and the batch can be resubmitted. Use
`--stall-minutes 0` to disable the check. For Slurm searches the value is set at
`--slurm-init`.

### Check array progress

```bash
twig search \
  -o search/ \
  --status
```

Status uses batch receipts for completed batches and pair receipts and hit
file presence for unfinished batches. It reports the number of recorded and
remaining directed pairs and whether `search.json` has been published.

Manual finalization reports progress from all pair receipts and lists any
batches with missing results. Twig requires a success receipt for every
batch and verifies hit checksums before publishing. If `search.json` is
missing after finalization, rerun `--finalize` to verify and restore it.
