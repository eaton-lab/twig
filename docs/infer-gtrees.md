# Infer reviewed gene trees

`twig infer-gtrees` reads finished per-locus receipts from a `twig align` project and infers one unrooted tree per eligible locus. You can start it while alignment is still running. It applies `exclusions.tsv` from the alignment directory when present. A published review handoff remains supported for explicit exports and alternative alignments.

```bash
twig infer-gtrees \
  -i project/aligned/ \
  --threads 2 \
  --workers 2 \
  -o project/gene-trees/
```

Tree inference records the receipts it saw at startup and saves a copy of the exclusion manifest as `input-exclusions.tsv`. Loci and review edits that arrive during inference are picked up on a subsequent invocation with a new output directory. Held families remain listed in `trees.tsv`.

For independent alignment jobs, pass the disjoint output directories to one
`infer-gtrees` call. A batch can be included while it is still running. Twig
checks that the planned locus IDs do not overlap, including those still
waiting for alignment.

```bash
twig infer-gtrees \
  -i project/align-batches/batch-*/ \
  -o project/gene-trees/
```

For several inputs, `run.json` tracks the receipts and the exclusion snapshot
for each source directory. Tree inference applies review exclusions from the
alignment directory that owns each locus.

Use an existing IQ-TREE executable. The genome pilot used IQ-TREE 2.4.0 and ToyTree 4.0.0.dev1 (cf7ea9b6). The default executable is `iqtree2` on PATH. `--threads` sets threads per family, `--workers` sets the number of simultaneous families, and both default to one. `--seed` defaults to 91357. Each invocation requires a new output directory.

## Worked example — 200 public plant families

Start in the project directory from the [alignment tutorial](align.md). The [review session](align-review.md) used the profile-05 alignments from 50 public plant genomes. In the browser, **Publish tree inputs** freezes the current decisions and displays the input directory. Use the path printed by your session. The directory name below identifies this example's publication.

All 200 families passed alignment coverage. The reviewer subsequently held OG0011855 after inspecting its amino-acid alignment and rooted CDS tree. The published input manifest therefore contains 199 alignments. Passing the original alignment project directly would submit all 200.

```bash
twig infer-gtrees \
  -i review-profile-05/published/r1-4b0b4f0e1428/reviewed/ \
  --iqtree ./iqtree3_intel \
  --workers 32 \
  --threads 1 \
  -o gene-trees-profile-05/ \
  > tree-infer-profile-05.log 2>&1
```

The example ran on brain with the Linux x86-64 executable from IQ-TREE 3.1.4. Substitute the name or path of your own executable. The command fits a separate unpartitioned GTR+G4 nucleotide tree for each family, using seed 91357. Each worker fits one family. Budget the product of workers and threads against your CPU allocation.

### Follow a running fit

Twig writes the executable version and settings to `run.json` at launch. The top-level redirected log can be empty during a successful run. Open a family's `stdout.log` for IQ-TREE's progress. For OG0010156 the log included

```text
Computing log-likelihood of 98 initial trees ... 0.825 seconds
Current best score: -9836.446
```

These are search updates for one family. Use its `inference.json` receipt to identify a completed, tip-verified tree. Families finish in parallel, while Twig writes the top-level `trees.tsv` in input order. A slow early family can delay rows for other completed trees.

### Results

**199 trees completed, one family was held, and zero fits failed.** The run took approximately 8 minutes 20 seconds on brain using 32 workers. Of the 7,842 copies retained by alignment, 43 belonged to the held family. The remaining 7,799 appear as tips in the verified trees.

The [per-family audit](examples/public-200/tree-infer-audit.tsv) lists the tip and sample counts, IQ-TREE runtime, bootstrap count, and input and tree SHA-256 digests. We checked each Newick tip set against the reviewed copy ledger, verified the alignment and tree checksums, and counted 1,000 bootstrap trees per completed fit (199,000 total). A completed fit establishes that IQ-TREE returned the expected copies. Use branch support, alignment quality and reference evidence to evaluate the resulting topology.

### Read one tree alongside its alignment

The alignment tutorial followed OG0010936 from 52 submitted copies to 49 aligned copies. The inferred tree has 49 tips across 39 samples. Open the [OG0010936 Newick](examples/public-200/OG0010936.nwk) in ToyTree or select the family in Twig review after attaching the inference directory. The two *Trifolium repens* tips (WJX69139.1 and WJX73920.1) occur together with support `97.6/99`. These numbers are the SH-aLRT and ultrafast bootstrap percentages for the edge joining that pair to the rest of the tree. Their shared sample label explains why a tip count can exceed a sample count. Establishing whether these are distinct loci requires the copy and annotation evidence.

OG0011855 illustrates the other outcome. Look up its row in `trees.tsv` for the reviewer's reason and its rows in `copies.tsv` for the aligned copies withheld from inference. The original alignment remains available in `aligned-profile-05/twig-post/OG0011855/`.

## Test tree sensitivity to divergent blocks

Use the [alignment project with block review](align.md#review-uncertain-blocks-without-applying-cuts)
directly. A project created with
[`--homology-preview`](align.md#preview-insertions-divergent-blocks-and-individual-copy-masks)
also works here. Use its alignment directory as the input to compare
restored insertions, copy masks or block exclusions. This example skips
bootstrapping for a quick topology comparison.

```bash
twig infer-gtrees \
  -i aligned-review/ \
  --block-sensitivity \
  --bootstrap 0 \
  -o trees-review/
```

Twig fits the primary alignment and any eligible preview with identical tips
using the same inference settings. The normal tree handoff keeps the primary
tree. See `block-sensitivity.tsv` for each family's status and unrooted
Robinson–Foulds distance (`rf`). A value of 2 means two splits differ in total,
typically one lost and one gained. See `families/<family>/block-sensitivity.json`
for the changed sides and tested codons.

Only `changed` and `unchanged` indicate two fitted trees. For example,
`no_preview` means there was no alternative to test, `different_tips` prevents
an unmatched comparison, and `review_edited` protects a saved edit. Tree
changes identify sensitive relationships without ranking the two trees.
For Slurm, initialize a fresh project for this comparison.

## Distribute tree inference on Slurm

Initialize from the completed loci you want to include. Twig freezes their
alignments, copy memberships, and review exclusions. Loci retain their
prepared batch IDs when available. Twig groups loci without a recorded batch
into blocks of up to 250.

```bash
twig infer-gtrees \
  -i project/aligned/ \
  -o project/gene-trees/ \
  --codon-partitions 12+3 \
  --slurm-init account=eaton partition=eaton cpus-per-task=4

sbatch project/gene-trees/tree-infer.sbatch
```

Twig creates `batches.tsv`, `tree-infer.sbatch`, and `logs/` and checks the
template with `sbatch --test-only` when Slurm is available. For each
array task, `--threads` times `--workers` must fit within `cpus-per-task`.
With one worker and the default thread count, Twig uses the requested CPUs
for that worker. The last successful batch publishes `trees.tsv` and
`copies.tsv`. Run `twig infer-gtrees -o project/gene-trees/ --finalize` to recover
publication after interruption.

## Extend a Slurm snapshot

Initialize a first tree run as soon as usable family receipts exist.
An `afterok` dependency on the entire alignment array will prevent this.
Initialize a second snapshot when additional families finish.

```bash
twig infer-gtrees \
  -i aligned/ retries/ \
  --extend trees-first/ \
  --threads 2 \
  --workers 2 \
  -o trees-next/ \
  --slurm-init \
    cpus-per-task=4

sbatch trees-next/tree-infer.sbatch
```

Omit `retries/` if new results arrived in the original alignment project.
Only a linked retry of missing or failed families may overlap the parent
plan. Supply the parent first. A completed or manually reviewed family
cannot be silently replaced.

Use the same inference settings, IQ-TREE binary and threads as before.
Twig copies verified prior fits into a new, independent directory and records
their tree hashes in `run.json` under `reused`. Only new, changed or
unverified eligible fits enter the array. The final tables include reused
trees and held families. If no fits are needed, Twig reports that condition
without creating another run. The command takes a snapshot, so wait for
active tree tasks to finish before extending to avoid duplicating work.

## Tree and support model

The command fits GTR+G4 to the reviewed nucleotide columns, with 1,000 SH-aLRT replicates and 1,000 ultrafast bootstrap replicates using bootstrap NNI optimization. Internal Newick labels give SH-aLRT / UFBoot percentages. All retained copies enter together, including identical sequences. A tree requires at least four tips. A MACSE frameshift marker (`!`) becomes one unknown nucleotide (`N`) for inference. The original alignment, length and marker count are preserved. Temporary tip names protect copy IDs from IQ-TREE's label normalization. ToyTree restores the original IDs and checks the published Newick against the alignment.

## Inspect the results

- `trees.tsv` has one row per family with its review reason, inference status, and the alignment and tree SHA-256 digests. Tree paths start at the output directory.
- `copies.tsv` retains every reviewed copy and its original assessments. `tree_included` records the alignment review decision. `in_inferred_tree` records actual membership in the verified output tree. Consult `inference_status` to distinguish a held family from an execution failure.
- `families/<orthogroup>/gene-tree.nwk` contains original copy IDs, branch lengths and support. Each family directory retains the exact reviewed FASTA, IQ-TREE input, tip map, command, log, native tree and bootstrap replicates. Use `tip-map.json` to decode the native output.
- `run.json` records the invoked command, UTC start and elapsed seconds, executable version and checksum, seed, resource settings, input checksums and overall status. Individual failures return a nonzero command status and preserve diagnostics and successful families.

For a sensitivity comparison, make a second review selecting the baseline alignments and run the same command with the same seed and resources in a separate directory. Compare unrooted splits after restricting both trees and bootstrap replicates to the shared tips. This avoids counting the addition of a rescued tip as a change in the original relationships.

## Evaluate roots against a species tree

Continue with [species-tree inference](infer-sptree.md) and
[reconciliation-based gene-tree rooting](root-gtrees.md). You can also supply
an existing rooted species tree to `twig root-gtrees`.

## Compare codon-position models

Use `--codon-partitions 12+3` to group positions one and two and estimate a separate rate and substitution parameters for position three. Use `--codon-partitions 1+2+3` to fit all three positions separately. The default is `none`. Both alternatives use IQ-TREE's edge-proportional model, preserving the topology and proportional branch lengths across partitions. The per-family directory includes the exact partition file and its checksum in `command.json`. `twig partition-cds` uses the same position ranges and validates full FASTA records, including wrapped alignments. [IQ-TREE partition models](https://iqtree.github.io/doc/Complex-Models)

Compare BIC across fits of the same exact alignment. Use bootstrap splits and the recurrence of a rescued copy’s unrooted attachment to assess placement across models. The preferred model can still yield an uncertain placement.
