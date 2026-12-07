# Orthofamily inference and analysis

Twig takes paired protein and coding sequence files through family inference,
codon alignment, review, and gene-tree rooting. Start with a
[reference genome](reference-genome-data.md) or [transcriptome](transcriptome-data.md)
manifest. The examples below use one project directory and keep each stage's
outputs alongside its inputs.

You need DIAMOND and MCL for family inference, MACSE and trimAl for alignment,
and IQ-TREE for gene-tree inference. Add MAFFT for the alternative alignment
engines or the shared-core warning. [Install Twig](installation.md)

## Search proteins, infer families, and export CDS

The December 2026 eight-voucher *Pedicularis* pilot on brain used the search,
clustering, and preparation settings below. Its study manifest contains paired
ORF exports and a Corset parent map for each voucher. Run the preflight before
starting the search.

```bash
twig diamond-pw --samples samples.tsv --check-only
twig diamond-pw --samples samples.tsv -o search --jobs 4 --threads 8
twig families --search search -o families --scoring pair-fit --inflation 1.2 --threads 12
twig prepare --samples samples.tsv --groups families/memberships.tsv \
  --min-taxa 6 --workers 4 -o prepared
```

1. [`twig diamond-pw`](diamond-pw.md) writes the completed `search/`
   directory with directed hits, the protein inventory, and the search receipt.
2. [`twig families`](families.md) consumes that directory and writes
   `families/memberships.tsv` and its companion receipt.
3. [`twig prepare`](prepare.md) combines the native memberships with the CDS
   and parent information from the manifest. The pilot's
   `prepared/orthogroups/selection/eligible.tsv` lists **15,410 families**
   that passed the six-voucher rule before alignment.

Check the translation audit and the coverage work list in `prepared/` before
starting alignments. For a study with focal-taxon and outgroup requirements,
use a [coverage map](prepare.md#require-coverage-in-particular-taxon-sets).

## Calibrate and align

Optionally try alternative pretrim settings on a reproducible subset of
eligible families. The pilot compared six- and five-amino-acid anchors
through pretrim, MACSE codon alignment, and post-filtering.

```bash
twig align-calibrate --prepared prepared --sample-size 24 --seed 2026 \
  --mem-lengths 6 5 --workers 4 -o calibration-24-verified
```

The pilot completed all 48 trials. All 24 sampled families retained every
input voucher under both anchor lengths, and five final alignments differed.
Use `trials.tsv`, `copies.tsv`, and `comparison.tsv` to compare retained
taxa, retained copies, and callable codons. Inspect the changed alignments.
These observations apply to the sampled families.

To compare settings across stages, repeat `--vary STAGE.OPTION=VALUE1,VALUE2`
for each parameter to test. Twig writes reusable JSON profiles under
`settings/` and records its coverage-based ranking in `recommendation.json`.
Read the comparisons before choosing a profile. Pass the chosen file to
`twig align --settings` to apply it. Without a profile, `twig align` uses the
standard settings, including a six-amino-acid pretrim anchor and joint MACSE.
[Fragment trimming](macse-prep.md#compare-fragment-trimmers) ·
[Codon alignment engines](macse-align.md#comparing-an-intact-protein-alignment-with-joint-macse)

To compare settings from several stages together, repeat `--vary`. The first
value on each axis defines the comparison profile. This example tests eight
combinations on the same families. A family reuses its pretrim and raw codon
alignment whenever the corresponding upstream settings match.

```bash
twig align-calibrate --prepared prepared --sample-size 24 --seed 2026 \
  --vary align-pre.mem-length=6,5 \
  --vary align-cds.max-refine-iter=-1,10 \
  --vary align-post.trimal-algorithm=automated1,gappyout \
  --workers 4 -o calibration
```

Read `comparison.tsv` for outcomes, copy changes relative to the first profile,
and final alignment checksums. `executed_seconds` excludes reused stages.
`trial.json` points to each stage's evidence, including the originating
execution for a reused alignment. `settings/` contains one replayable JSON per
combination. Each saves the effective scientific values from all three stages.
Prepared inputs supply the same isoform parents and coverage rule in both commands.

`recommendation.json` ranks the tested settings. A profile must finish every
family, with a filtering rejection counted as a completed observation. The
primary criterion is how many families pass the study's taxon-coverage rule.
Among profiles tied on that count, each family gets the same weight. An
eligible family's score averages two quantities by default.

- **Shared codons** count aligned codons callable in at least half the input
  taxa, rounded up, with a minimum of two. The count is divided by the best
  eligible count for that family across the evaluated profiles.
- **Occupancy** is the fraction of input-taxon by aligned-codon cells with at
  least one retained copy containing three A/C/G/T bases. A missing taxon
  contributes empty cells. Multiple transcripts from one taxon count once.

An ineligible family contributes zero. `--shared-codon-weight` controls the
first quantity's weight on a scale of 0 to 1 (default 0.5). A value of 0 gives
all secondary weight to occupancy. A value of 1 gives it all to shared codons.
Tied settings are listed together, with the current default first when present.
The ranking describes the selected panel. Inspect changed representatives and
independent homolog evidence before adopting a profile for a larger dataset.
Higher occupancy can result from trimming genuine extensions, and extra callable
codons can come from a poor isoform alignment.

To change the weighting after the run, read the saved table again. The command
prints a new ranking and leaves the original recommendation in place.

```bash
twig align-calibrate --rank-only calibration --shared-codon-weight 0.75
```

Choose a profile explicitly. For example, to use the first tested combination
throughout the prepared dataset, run

```bash
twig align --prepared prepared --settings calibration/settings/profile-01.json \
  --workers 4 -o alignments
```

Omit `--settings` to use the stage defaults. `--resume` checks the effective
settings, the prepared inputs and the software fingerprint. Use a separate
output directory to compare a different profile.

Twig pretrims the CDS, chooses eligible isoform representatives within each
sample and family, aligns with MACSE, and trims and filters the result. It
rechecks taxon coverage after filtering. Inspect `alignments/families.tsv`
for family outcomes and `alignments/copies.tsv` for retained and excluded
copies.

Use `--shared-core-warning` to flag families whose copies cover different
regions in a quick protein alignment. The flag is advisory. To compare
joint MACSE with the opt-in hybrid engine, run the same families in separate
directories and inspect copy membership and supported tree splits. Both
engines retained the same copies in the 14 natural families of the December
alignment-engine pilot, and nine of the paired trees differed in topology.
[Shared-core review](align-review.md#check-for-a-shared-region-before-codon-alignment) ·
[Resume an interrupted family](align-review.md#resume-an-interrupted-family)

## Review the alignments and infer gene trees

For interactive review, start the browser session once `twig align` has
created its output directory.

```bash
twig review --align alignments -o review --ssh-host brain
```

Open the private URL using the printed SSH forwarding command. Families
appear as their alignment receipts are published. Inspect flagged copies,
record holds or membership decisions, then publish a snapshot and run the
`twig tree-infer` command shown in the browser. The session can watch the
resulting trees. [Interactive review and evidence](align-review.md)

For batch review, create a worksheet from the completed alignments. Review
its exceptions and record decisions and reasons before applying it.

```bash
twig review worksheet --align alignments -o worksheet
# Review and edit worksheet/exceptions.tsv before applying it.
twig review apply --align alignments --worksheet worksheet/exceptions.tsv -o reviewed
twig tree-infer --reviewed reviewed --threads 2 --workers 2 -o gene-trees
```

The review lists the selected FASTA paths and checksums in
`reviewed/gene-trees/input-manifest.tsv` and records held families in the
review ledger. Tree inference consumes `reviewed/` and uses IQ-TREE to infer
one supported unrooted nucleotide tree per selected family. Inspect
`gene-trees/trees.tsv` and the corresponding copy ledger.
[Batch review decisions](align-review.md#batch-review-with-an-editable-worksheet) ·
[Tree inference and outputs](tree-infer.md)

## Root the gene trees

Supply an independently inferred, explicitly rooted species tree in Newick
format. Species tree tip labels must match the taxon labels in the copy
ledger, including voucher labels if the study uses them.

```bash
twig tree-root --inferred gene-trees --species-tree species-rooted.nwk -o gene-roots
```

For a live review, use the output directory of the published tree-inference
command as `--inferred`.

The command scores possible root edges by reconciliation against the species
tree and reports the optimal placements. Inspect tied optima before
interpreting the history of a family.
[Root scoring and outputs](tree-infer.md#evaluate-roots-against-a-species-tree)
