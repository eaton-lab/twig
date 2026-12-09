# Infer reviewed gene trees

`twig tree-infer` reads finished per-locus receipts from a `twig align` project and infers one unrooted tree per eligible locus. You can start it while alignment is still running. It applies `exclusions.tsv` from the alignment directory when present. A published review handoff remains supported for explicit exports and alternative alignments.

```bash
twig tree-infer \
  -i project/aligned/ \
  --threads 2 \
  --workers 2 \
  -o project/gene-trees/
```

Tree inference records the receipts it saw at startup and saves a copy of the exclusion manifest as `input-exclusions.tsv`. Loci and review edits that arrive during inference are picked up on a subsequent invocation with a new output directory. Held families remain listed in `trees.tsv`.

For independent alignment jobs, pass the disjoint output directories to one
`tree-infer` call. A batch can be included while it is still running. Twig
checks that the planned locus IDs do not overlap, including those still
waiting for alignment.

```bash
twig tree-infer \
  -i project/align-batches/batch-*/ \
  -o project/gene-trees/
```

For several inputs, `run.json` tracks the receipts and the exclusion snapshot
for each source directory. Tree inference applies review exclusions from the
alignment directory that owns each locus.

Use an existing IQ-TREE executable. The genome pilot used IQ-TREE 2.4.0 and ToyTree 4.0.0.dev1 (cf7ea9b6). The default executable is `iqtree2` on PATH. `--threads` sets threads per family, `--workers` sets the number of simultaneous families, and both default to one. `--seed` defaults to 91357. Each invocation requires a new output directory.

## Distribute tree inference on Slurm

Initialize from the completed loci you want to include. Twig freezes their
alignments, copy memberships, and review exclusions. Loci retain their
prepared batch IDs when available. Twig groups loci without a recorded batch
into blocks of up to 250.

```bash
twig tree-infer \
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
`copies.tsv`. Run `twig tree-infer -o project/gene-trees/ --finalize` to recover
publication after interruption.

## Tree and support model

The command fits GTR+G4 to the reviewed nucleotide columns, with 1,000 SH-aLRT replicates and 1,000 ultrafast bootstrap replicates using bootstrap NNI optimization. Internal Newick labels give SH-aLRT / UFBoot percentages. All retained copies enter together, including identical sequences. A tree requires at least four tips. A MACSE frameshift marker (`!`) becomes one unknown nucleotide (`N`) for inference. The original alignment, length and marker count are preserved. Temporary tip names protect copy IDs from IQ-TREE's label normalization. ToyTree restores the original IDs and checks the published Newick against the alignment.

## Inspect the results

- `trees.tsv` has one row per family with its review reason, inference status, and the alignment and tree SHA-256 digests. Tree paths start at the output directory.
- `copies.tsv` retains every reviewed copy and its original assessments. `tree_included` records the alignment review decision. `in_inferred_tree` records actual membership in the verified output tree. Consult `inference_status` to distinguish a held family from an execution failure.
- `families/<orthogroup>/gene-tree.nwk` contains original copy IDs, branch lengths and support. Each family directory retains the exact reviewed FASTA, IQ-TREE input, tip map, command, log, native tree and bootstrap replicates. Use `tip-map.json` to decode the native output.
- `run.json` records the invoked command, UTC start and elapsed seconds, executable version and checksum, seed, resource settings, input checksums and overall status. Individual failures return a nonzero command status and preserve diagnostics and successful families.

For a sensitivity comparison, make a second review selecting the baseline alignments and run the same command with the same seed and resources in a separate directory. Compare unrooted splits after restricting both trees and bootstrap replicates to the shared tips. This avoids counting the addition of a rescued tip as a change in the original relationships.

## Evaluate roots against a species tree

Use an independently inferred, explicitly rooted species Newick whose tip labels match the `taxon` column in the gene-tree copy table. Multiple copies can map to one taxon. The pilot used ToyTree v4 at commit `cf7ea9b6`.

```bash
twig tree-root --inferred project/gene-trees --species-tree project/species/rooted.nwk \
  --weights 3 1 0 -o project/gene-roots/primary
twig tree-root --inferred project/gene-trees --species-tree project/species/rooted.nwk \
  --weights 3 1 1 -o project/gene-roots/extra-lineages
```

For each family, `edges.json` records every possible root as one side of a split of the listed tips. Each edge has a duplication count, loss count, extra-lineage count, weighted cost and optimality flag. The default weights are 3, 1 and 0, respectively. Costs come from deterministic LCA reconciliation. The next-cost gap is empty when every root has the same cost. Each `rooted.nwk` displays one optimum using ToyTree’s root-to-tip branch-length tie-breaker. Inspect every edge marked `optimal` before interpreting placement. The command preserves the input Newick, validates the unrooted splits and support strings after serialization, and carries the original copy decisions into `copies.tsv`.

When comparing alternative alignments, project **both** winning root splits onto the copies shared by the two trees. A root on the terminal branch of a newly added copy disappears under projection. Record it separately. Estimate unrooted attachment recurrence from the bootstrap trees. Reconciliation cost, bootstrap recurrence, genomic locus identity and eligibility for a codon-selection analysis answer different questions.

### Compare codon-position models

Use `--codon-partitions 12+3` to group positions one and two and estimate a separate rate and substitution parameters for position three. Use `--codon-partitions 1+2+3` to fit all three positions separately. The default is `none`. Both alternatives use IQ-TREE's edge-proportional model, preserving the topology and proportional branch lengths across partitions. The per-family directory includes the exact partition file and its checksum in `command.json`. `twig partition-cds` uses the same position ranges and validates full FASTA records, including wrapped alignments. [IQ-TREE partition models](https://iqtree.github.io/doc/Complex-Models)

Compare BIC across fits of the same exact alignment. Use bootstrap splits and the recurrence of a rescued copy’s unrooted attachment to assess placement across models. The preferred model can still yield an uncertain placement.
