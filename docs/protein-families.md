# Orthofamily inference and analysis

Twig takes paired protein and coding sequence files through family inference,
codon alignment, review, and gene-tree rooting. Start with a
[reference genome](reference-genome-data.md) or [transcriptome](transcriptome-data.md)
manifest. For the reference-genome run, see the
[worked guide](examples/reference-genome-panel.md). The examples below use one project directory and keep each stage's
outputs alongside its inputs.

You need DIAMOND and MCL for family inference, DIAMOND, MAFFT, MACSE and trimAl
for default alignment, and IQ-TREE for gene-tree inference. [Install Twig](installation.md)

For a production run, start with the same sample manifest and use Slurm arrays
for the search, alignment, and tree inference stages. The directory handoffs
below apply to both execution modes. [Running Twig on HPC](hpc.md)

| Command | Output passed to the next stage |
| --- | --- |
| [`search`](search.md) | Completed search directory with directed hits, inventory, and receipt. |
| [`families`](families.md) | Native `memberships.tsv`. |
| [`graft`](graft.md) | Prepared CDS, isoform parents, and eligible-family work list. |
| [`align-calibrate`](align-calibrate.md), optional | A selected profile under `settings/` to use with `align --settings`. |
| [`align`](align.md) | Filtered codon alignments and per-family and per-copy ledgers. |
| [`review`](align-review.md) | Published `gene-trees/input-manifest.tsv` and the selected FASTAs. |
| [`infer-gtrees`](infer-gtrees.md) | Unrooted gene trees and the copy-to-sample ledger. |
| [`root-gtrees`](root-gtrees.md) | Rooted trees and root-edge scores, using a supplied rooted species tree. |

## Search proteins, infer families, and export CDS

The December 2026 eight-voucher *Pedicularis* pilot on brain used the search,
clustering, and preparation settings below. Its study manifest contains paired
ORF exports and a Corset parent map for each voucher. Run the preflight before
starting the search.

```bash
twig search --samples samples.tsv --check-only
twig search --samples samples.tsv -o search --jobs 4 --threads 8
twig families --search search -o families --scoring pair-fit --inflation 1.2 --threads 12
twig graft \
  --samples samples.tsv \
  --groups families/memberships.tsv \
  --min-samples 6 \
  --workers 4 \
  -o prepared/
```

1. [`twig search`](search.md) writes the completed `search/`
   directory with directed hits, the protein inventory, and the search receipt.
2. [`twig families`](families.md) consumes that directory and writes
   `families/memberships.tsv` and its companion receipt.
3. [`twig graft`](graft.md) combines the native memberships with the CDS
   and parent information from the manifest. The pilot's
   `prepared/orthogroups/selection/eligible.tsv` lists **15,410 families**
   that passed the six-voucher rule before alignment.

Check the translation audit and the coverage work list in `prepared/` before
starting alignments. For a study with focal-sample and outgroup requirements,
use a [coverage map](graft.md#require-coverage-in-particular-assembly-sets).

## Calibrate and align

For a complete run on 50 public plant genomes, see the [graft example](graft.md#worked-example-200-families-from-50-plant-genomes), the [200-family hybrid calibration](align-calibrate.md#replaying-the-original-12-profile-comparison-on-200-families), and the [alignment run using the selected profile](align.md).

By default, `twig align` uses reviewed homolog-blocks for pretrimming, hybrid
codon alignment, and trimAl for post-filtering. Hybrid aligns clean CDSs by
translating them, aligning the proteins with MAFFT, and projecting the original
codons back into that alignment. MACSE places uncertain copies or aligns the
whole family when a suitable backbone or valid placement is unavailable.

The default calibration tests 12 hybrid profiles varying trimming quorum, shared backbone length and post-filtering. To compare the two alignment engines instead, select them explicitly. Both profiles below use the same homolog-blocks pretrim.

```bash
twig align-calibrate \
  --prepared prepared/ \
  --sample-size 24 \
  --seed 2026 \
  --workers 4 \
  --vary align-cds.engine=hybrid,macse \
  -o engine-calibration/
```

Open `engine-calibration/recommendation.json` and read `preferred_profile`, a path relative to that directory. In `setting-usage.tsv`, check how many families exercised each setting. For example, if the recommendation names `settings/profile-01.json`, replay it with

```bash
twig align \
  --prepared prepared/ \
  --settings engine-calibration/settings/profile-01.json \
  --workers 4 \
  -o alignments/
```

If `preferred_profile` is null, inspect `comparison.tsv` and the trial
logs before choosing a profile. The files passed to `--settings` live
under `settings/`. `calibration.json` records the run configuration,
and `recommendation.json` records the ranking.

The earlier pilot on brain compared six- and five-amino-acid MACSE anchors
with joint MACSE codon alignment:

```bash
twig align-calibrate \
  --prepared prepared/ \
  --sample-size 24 \
  --seed 2026 \
  --mem-lengths 6 5 \
  --workers 4 \
  -o calibration-24-verified/
```

The pilot completed all 48 trials. All 24 sampled families retained every
input voucher under both anchor lengths, and five final alignments differed.
Use `trials.tsv`, `copies.tsv`, and `comparison.tsv` to compare retained
samples, retained copies, and callable codons. Inspect the changed alignments.
These observations apply to the sampled families.

To compare settings across stages, repeat `--vary STAGE.OPTION=VALUE1,VALUE2`
for each parameter to test. Twig writes reusable JSON profiles under
`settings/` and records its coverage-based ranking in `recommendation.json`.
Read the comparisons before choosing a profile. Pass the chosen file to
`twig align --settings` to apply it. Use `twig align --preset macse` to run
MACSE pretrim and joint MACSE together. Omitted keys in hand-written schema 1
JSON profiles still use the original MACSE defaults. Calibrated profiles save
the complete settings.
[Fragment trimming](macse-prep.md#compare-fragment-trimmers) ·
[Codon alignment engines](macse-align.md#comparing-an-intact-protein-alignment-with-joint-macse)

### Alignment profiles

Use `--preset hybrid` for reviewed homolog-blocks, hybrid codon alignment,
and trimAl. Use `--preset macse` for MACSE pretrim with a six-amino-acid
anchor and joint MACSE. Both presets use the prepared isoform parents and
recheck sample coverage after post-filtering.

For finer control, pass one JSON file with `twig align --settings FILE`.
Use the long flag names without `--` under the relevant stage. For example,
save this as `profile.json` to compare joint MACSE with a hybrid run while
keeping reviewed homolog-blocks pretrim.

```json
{
  "schema_version": 1,
  "stages": {
    "align-pre": {
      "trim-method": "homolog-blocks",
      "fragment-policy": "reviewed"
    },
    "align-cds": {
      "engine": "macse"
    }
  }
}
```

Schema 1 fills omitted keys from the original MACSE preset. Calibration saves
all effective settings in each JSON file, so replaying a saved profile also
replays its settings for unchanged stages.

| Stage | Profile options |
| --- | --- |
| `align-pre` | `trim-method`, `fragment-policy`, `reuse-identical-cds`, `skip-macse-trim`, `mem-length`, `min-homology-full`, `min-homology-internal`, `min-homology-coverage`, `min-trim-length-homology-internal`, `min-trim-length-homology-external`, `min-retained-seqs`, `min-retained-nt-length` |
| `align-cds` | `engine`, `backbone-min-samples`, `backbone-min-sites`, `fallback-max-refine-iter`, `max-refine-iter` |
| `align-post` | `edge-min-coverage`, `edge-window-size`, `trimal-algorithm`, `trimal-res-overlap`, `trimal-seq-overlap`, `skip-trimal`, `min-pair-overlap`, `min-retained-seqs`, `min-retained-nt-length` |

The same option names work in a calibration grid as `STAGE.OPTION=VALUE`.
Use `true` or `false` for switches. Vary `mem-length` with MACSE
pretrimming and `max-refine-iter` with the joint MACSE engine.

To compare settings from several stages together, repeat `--vary`. The first
value on each axis defines the comparison profile. This example tests eight
combinations on the same families. A family reuses its pretrim and raw codon
alignment whenever the corresponding upstream settings match.

```bash
twig align-calibrate \
  --prepared prepared/ \
  --sample-size 24 \
  --seed 2026 \
  --preset macse \
  --vary align-pre.mem-length=6,5 \
  --vary align-cds.max-refine-iter=-1,10 \
  --vary align-post.trimal-algorithm=automated1,gappyout \
  --workers 4 \
  -o calibration/
```

Read `comparison.tsv` for outcomes, copy changes relative to the first profile,
and final alignment checksums. `executed_seconds` excludes reused stages.
`trial.json` points to each stage's evidence, including the originating
execution for a reused alignment. `settings/` contains one replayable JSON per
combination. Each saves the effective scientific values from all three stages.
Prepared inputs supply the same isoform parents and coverage rule in both commands.

`recommendation.json` ranks the tested settings. A profile must finish every
family, with a filtering rejection counted as a completed observation. The
primary criterion is how many families pass the study's sample-coverage rule.
Among profiles tied on that count, each family gets the same weight. An
eligible family's score averages two quantities by default.

- **Shared codons** count aligned codons callable in at least half the input
  samples, rounded up, with a minimum of two. The count is divided by the best
  eligible count for that family across the evaluated profiles.
- **Occupancy** is the fraction of input-sample by aligned-codon cells with at
  least one retained copy containing three A/C/G/T bases. A missing sample
  contributes empty cells. Multiple transcripts from one sample count once.

An ineligible family contributes zero. `--shared-codon-weight` controls the
first quantity's weight on a scale of 0 to 1 (default 0.5). A value of 0 gives
all secondary weight to occupancy. A value of 1 gives it all to shared codons.
Tied settings are listed together, with the selected preset's defaults first
when present.
The ranking describes the selected panel. Inspect changed representatives and
independent homolog evidence before adopting a profile for a larger dataset.
Higher occupancy can result from trimming genuine extensions, and extra callable
codons can come from a poor isoform alignment.

To change the weighting after the run, read the saved table again. The command
prints a new ranking and leaves the original recommendation in place.

```bash
twig align-calibrate \
  --rank-only calibration/ \
  --shared-codon-weight 0.75
```

To tune the hybrid workflow, vary options while keeping its engine fixed.
For example, compare two trimAl algorithms using the default hybrid preset.

```bash
twig align-calibrate \
  --prepared prepared/ \
  -o hybrid-trim-calibration/ \
  --preset hybrid \
  --vary align-post.trimal-algorithm=automated1,gappyout
```

Omit `--settings` and `--preset` to use the hybrid preset. `--resume` checks the
effective settings, the prepared inputs and the software fingerprint. Use a
separate output directory to compare a different profile.

Twig selects eligible isoform representatives within each sample and family
and rechecks sample coverage after filtering. Inspect `alignments/families.tsv`
for family outcomes and `alignments/copies.tsv` for retained and excluded
copies.

Use `--shared-core-warning` to flag families whose copies cover different
regions in a quick protein alignment. The flag is advisory. To compare
hybrid with joint MACSE, run the same families in separate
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
`twig infer-gtrees` command shown in the browser. The session can watch the
resulting trees. [Interactive review and evidence](align-review.md)

For batch review, create a worksheet from the completed alignments. Review
its exceptions and record decisions and reasons before applying it.

```bash
twig review worksheet --align alignments -o worksheet
# Review and edit worksheet/exceptions.tsv before applying it.
twig review apply --align alignments --worksheet worksheet/exceptions.tsv -o reviewed
twig infer-gtrees \
  -i reviewed/ \
  --threads 2 \
  --workers 2 \
  -o gene-trees/
```

The review lists the selected FASTA paths and checksums in
`reviewed/gene-trees/input-manifest.tsv` and records held families in the
review ledger. Tree inference consumes `reviewed/` and uses IQ-TREE to infer
one supported unrooted nucleotide tree per selected family. Inspect
`gene-trees/trees.tsv` and the corresponding copy ledger.
[Batch review decisions](align-review.md#batch-review-with-an-editable-worksheet) ·
[Tree inference and outputs](infer-gtrees.md)

## Root the gene trees

Supply an independently inferred, explicitly rooted species tree in Newick
format. Species tree tip labels must match the sample labels in the copy
ledger, including voucher labels if the study uses them.

```bash
twig root-gtrees --inferred gene-trees --species-tree species-rooted.nwk -o gene-roots
```

For a live review, use the output directory of the published tree-inference
command as `--inferred`.

The command scores possible root edges by reconciliation against the species
tree and reports the optimal placements. Inspect tied optima before
interpreting the history of a family.
[Root scoring and outputs](root-gtrees.md)
