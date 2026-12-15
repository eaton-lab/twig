# twig align

Use `twig align` to turn each eligible family's CDS into a filtered nucleotide alignment and its corresponding amino-acid alignment. Twig trims poorly supported sequence and selects isoform representatives where it has parent evidence, aligns the retained CDS, and filters alignment columns. It then reapplies the taxon coverage rule from `prepare` to the surviving copies. Each submitted copy has a row in the final decision table.

See [Running Twig on HPC](hpc.md#align-on-slurm) for guidance on choosing
prepared batches and requesting resources for an alignment array.

## Worked example — 200 public plant families

Start in the project directory from the [prepare example](prepare.md#worked-example-200-families-from-50-plant-genomes). A plain `twig align` uses reviewed homolog-blocks trimming with three peer taxa, hybrid codon alignment with a three-taxon, 25-site backbone minimum, and trimAl's `automated1`. MACSE pretrimming is opt-in.

The [12-profile calibration](align-calibrate.md#default-hybrid-grid-on-200-families) selected profile 05 for these families. It raises the minimum shared backbone length to 40 amino acids and uses `gappyout` for post-filtering. Pass the calibration directory with `--settings` to use its saved recommendation. Twig verifies the selected profile against the calibration and records its path and checksum in `run.json`. Pass a profile JSON to choose a specific profile. Twig reads the coverage rule and isoform parent maps from the prepared project.

```bash
twig align \
  -i prepared/ \
  --settings calibration-hybrid-grid/ \
  --workers 12 \
  -o aligned-profile-05/ \
  > align-profile-05.stdout.log 2> align-profile-05.log
```

`-i` and `--prepared` accept the same prepared project. Omitting `--groups` selects every eligible family. By default, four workers each process one family at a time. Omitting both `--settings` and `--preset` selects the default hybrid profile. Hybrid uses MAFFT on intact translated copies and MACSE for uncertain copies or when the family lacks an adequate backbone.

### How hybrid selects an alignment route

At the start of codon alignment, Twig screens the submitted CDS and reads the matching homolog-blocks evidence, when supplied. An internal stop, ambiguous nucleotide, incomplete terminal codon, or explicit less-reliable designation routes a copy away from the backbone. Evidence from trimming can do this even for an intact ORF, for example an alternative-frame hit, an uncertain terminal extension, weak independent homology, an internal interval below peer quorum, or a protected disputed fragment. A single ordinary terminal stop is allowed. Outgroup status alone has no effect.

With clean copies from at least three identified taxa by default, hybrid aligns their proteins with MAFFT. Under the default profile, each backbone row needs at least 25 occupied amino-acid positions shared by three or more taxa; these positions need not be consecutive. Twig projects the amino-acid alignment onto the original codons. If uncertain copies remain, MACSE adds them under less-reliable scoring while Twig checks backbone integrity. If the clean taxa are too few, the projected backbone lacks shared coverage, or enrichment rearranges backbone columns or omits a copy, Twig tries joint MACSE on all submitted CDS. A nucleotide-integrity failure stops the family.

To change routing, set `align-cds.backbone-min-taxa` or `align-cds.backbone-min-sites` in the calibration grid. Set `align-cds.fallback-max-refine-iter` to limit refinement on the joint fallback route. Replay the saved JSON with `twig align --settings`. [Settings and usage counts](align-calibrate.md#compare-engines-or-tune-settings-within-an-engine)

Read `twig-align/<family>/aligned.nt.fa.engine.json` for the engine actually used, any fallback reason, and each copy's flags. The receipt distinguishes protein projection alone, MACSE addition to the projected backbone, and joint fallback.

`--shared-core-warning` adds a MAFFT overlap check for families that finish pretrimming. It writes `twig-pre/<family>/pre.nt.fa.shared-core.json` with the assessment and reasons. The advisory runs before codon alignment with either engine. Hybrid routing and filtering are unchanged.

### Results

The command ran independently on brain with a fresh output directory. Its final log was

```text
[align] 200 families, 12 workers, engine=hybrid.
[align] 200/200 families eligible for tree inference; 0 failed or timed out. See families.tsv.
```

All 200 final nucleotide FASTAs and all 200 corresponding amino-acid FASTAs matched the calibration byte for byte by SHA-256. The [example checksum audit](examples/public-200/profile-05-replay.tsv) lists the two independently computed hashes for each file. All 200 tree-input manifest entries also matched the nucleotide FASTAs.

Across 8,503 submitted copies, the run retained 7,842 and excluded 661. Six families used protein projection alone, 193 used MACSE addition, and OG0011855 used joint fallback. That family retained 43 of 45 copies across 17 taxa, including the ten required additional taxa. The earlier 25-site profile retained only nine additional taxa. OG0011451 retained 40 of 53 copies and passed coverage.

### Inspect a family

In OG0010936, `families.tsv` reports 52 submitted copies and 49 retained. All three excluded copies already have `pretrim_status=excluded` in `copies.tsv`. The other 49 passed both pretrimming and post-filtering and still met the three taxon minimums. To inspect the three exclusions, start with the pretrim evidence in `twig-pre/OG0010936/`. To inspect the sequence used for tree inference, open `twig-post/OG0010936/filtered.nt.fa`.

| File under `aligned-profile-05/` | How to use it |
| --- | --- |
| `families.tsv` | Read execution status and coverage separately. A completed alignment can fall below the required coverage. The selected alignment path and checksum identify the tree input. |
| `copies.tsv` | Compare each protein's pretrim and final status. An unassessed copy came from an unfinished assessment. Sequence exclusion by itself does not establish gene loss. |
| `twig-pre/<family>/pre.nt.fa` and `twig-align/<family>/aligned.nt.fa` | Compare the sequences entering codon alignment with its output before column filtering. |
| `twig-post/<family>/filtered.nt.fa` and `filtered.aa.fa` | Inspect the final codons and corresponding residues together. Read `stages.json` and `execution.log` from the attempt for diagnostics. |
| `gene-trees/input-manifest.tsv` | Lists alignments passing the coverage rule with their SHA-256 digests. The family and copy tables also retain excluded and incomplete cases. |

## Test individual codons near gaps and sequence ends

Use this experimental option to ask whether a selection result depends
on a few uncertain placements. The same option works with the default
post-filter, `--adaptive-post` or `--local-post`.

```bash
twig align \
  -i prepared/ \
  --adaptive-post \
  --selection-copy-mask \
  -o aligned-copy-check/
```

Twig reverses the translated sequences and their record order, runs a
second, fast MAFFT alignment and restores the orientation. It tracks each
residue by its position in the ungapped copy. Two matching amino acids
at different positions remain distinguishable. For each primary column,
each biological taxon votes for one placement in the second alignment.
A taxon with disagreeing copies abstains. At least three voting taxa
and a strict majority are required.

Twig masks dissenting codons within four positions of an internal gap
in the family or among the first or last four alignment positions of
that copy's callable span. A proposed run longer than 11 codons is left
alone. Twig also abstains for a copy if more than a quarter of its callable
codons would be masked. Ambiguities, stops and frameshift markers do not vote
and remain unchanged. Disagreement indicates sensitivity to the alignment
method. It cannot establish the true reading frame, endpoint or homology.

In `twig-post/<family>/`, compare `phylogeny.nt.fa` with `selection.nt.fa`.
They have identical membership and column numbering. Only affected cells
change to `NNN` and to `X` in `selection.aa.fa`. The tree handoff still uses
the primary alignment. In `selection.copy-mask.json`, look for the copy ID,
one-based primary codon, alternate placement, majority placement, vote counts
and proximity to a gap or end. An `unassessed` result leaves the selection
sequences unchanged. This happens with fewer than three callable taxa,
more than 256 copies or more than four million codon cells.

Repeat the same selection test with the same tree, branches and model on
both alignments. Inspect discordant calls and report the sensitivity check.
Choosing the alignment with the smaller p-value biases inference. For a
separate comparison that realigns blocks and removes entire columns, use
`--homology-preview selection-mask` in a different output directory.

## Select groups or split a run across jobs

Use `--groups` followed by exact eligible IDs. Use `--group-range 1:100` to
select eligible OG labels by their numeric suffix, including both endpoints.
Both `OG100` and older labels such as `OG0000100` are read as ID 100 for
selection. Twig preserves the labels written by `prepare`.

For independent jobs, prefer the zero-based `batch` assignments in
`orthogroups/selection/eligible.tsv`. Prepare distributes groups by size
across its export batches. Consecutive ID ranges can put most of the largest
families in the first job. Read the eligible table to see which batch IDs
contain work. A Slurm array task can select its batch as follows.

```bash
twig align \
  -i prepared/ \
  --batch "$SLURM_ARRAY_TASK_ID" \
  -o "align-batches/batch-$SLURM_ARRAY_TASK_ID/"
```

Give each batch its own output directory. After any batch has completed a locus,
[tree-infer](tree-infer.md) can read the disjoint batch outputs in one run.
Live review can likewise share a session across disjoint alignment outputs
with the same coverage rules.

## Use calibrated subgroups as alignment guides

For a large family, compare the standard hybrid run with a second run using [twig families-refine](families-refine.md). Both runs use the same prepared CDS and the original family boundaries. For example, from the 15-taxon plant pilot,

```bash
twig align \
  -i prepared/ \
  -o standard/ \
  --groups OG539 OG762

twig align \
  -i prepared/ \
  -o guided/ \
  --groups OG539 OG762 \
  --family-calibration calibrated/
```

The two calibration options serve different purposes. `--settings` reads a profile from `align-calibrate` to set alignment parameters. `--family-calibration` reads clustering suggestions from `families-refine`. You can use both when the profile uses the hybrid engine. Supply the calibration directory containing `results.json`, `alignment-groups.tsv` and `alignment-members.tsv`. Twig verifies their checksums, the baseline family inventory, the prepared annotation receipt when used for calibration, and the members of each selected split.

1. Twig trims sequences and selects isoforms across the original family. The same filtering and coverage rules apply to both runs.
2. For a `candidate` or `size_only` split, Twig separately aligns the intact proteins of each eligible subgroup with at least two intact copies. MAFFT merges these profiles and includes the remaining intact proteins as individual sequences. Twig verifies that the merge preserves every residue and each subgroup alignment. With fewer than two usable profiles it uses the standard backbone.
3. Twig projects the merged alignment onto CDS and adds uncertain copies with the configured hybrid method. The usual joint MACSE fallback is still available. A completed family produces one filtered alignment for tree inference. No gene tree is inferred here.

Inspect `family_calibration` in `twig-align/<family>/aligned.nt.fa.engine.json`. Check `used` before attributing a change to the guide. A successful merge can still trigger a joint realignment. The receipt records the profile sizes, unconstrained count, inflation and any comparisons that would have been separated by independent subgroup trees. Families without a suggested split use the standard workflow and have no guide entry.

The option is experimental. A subgroup can lock in an incorrect local alignment. Compare retained IDs, shared coverage and codon placement before adopting a guide. A smaller largest subgroup alone does not guarantee a faster run because trimming and uncertain-copy placement still operate on the full family.

## Initialize a shared Slurm project

Run initialization on a Slurm login node with the study and Twig environment on
shared storage. Options after `--slurm-init` set the template's Slurm headers.
Twig uses all nonempty prepared batches by default. An explicit `array` must
include every selected batch, and can add a Slurm concurrency cap.

```bash
twig align \
  -i prepared/ \
  -o aligned/ \
  --settings calibration/ \
  --slurm-init account=eaton partition=eaton cpus-per-task=4 mem=24G time=12:00:00

sbatch aligned/align.sbatch
```

Initialization writes `batches.tsv`, `align.sbatch`, and the `logs/` directory.
With Slurm available, Twig validates the template using `sbatch --test-only`.
The generated script uses the active Twig environment and passes the Slurm
array index to `twig align --batch`. Workers in the same array task share a
DIAMOND hit cache on node-local scratch when available. Twig can recompute
hits if scratch or the cache is unavailable. Checkpoints live in the
alignment project, where a retry can reuse them. The last successful batch publishes the project-wide
tables. To recover publication after interruption, run
`twig align -o aligned/ --finalize`.

### Check array progress

```bash
twig align \
  -o aligned/ \
  --status
```

Twig reports individual family outcomes separately from whole batches. A
successful family in a failed batch still counts toward coverage. On shared
storage a full receipt scan can take several minutes. `eligible` is the
alignment coverage result. Tree inference also checks exclusions and tip count.

### Plan and isolate retries

```bash
twig align \
  -o aligned/ \
  --retry-plan > retry.tsv
```

Each row identifies an unresolved family, its batch, the failed stage when
known, the reason and a suggested action. This read-only check uses the most
recent logged array for each batch. Check Slurm accounting before retrying
missing receipts. A batch wall limit does not prove that every unfinished
family started. For active or pending batches, wait. A rejected family or
one below study coverage is a scientific outcome, not a failed job.

Select IDs explicitly. This example retries two families after a parser fix.

```bash
twig align \
  --retry-from aligned/ \
  --groups OG1 OG2 \
  --workers 1 \
  --families-per-task 1 \
  -o retries/ \
  --slurm-init \
    cpus-per-task=1 \
    mem=16G \
    time=24:00:00

sbatch retries/align.sbatch
```

The new project records the parent run checksum and inherits its prepared
inputs, coverage, settings and family deadline unless overridden. Use
`--timeout` for the per-family limit and Slurm `time` for the task limit.
Retries default to one family per task. For shorter families,
`--families-per-task` spreads the largest CDS files across tasks. File size
is only a scheduling heuristic. The original plan stays immutable.

For ordinary interrupted tasks with unchanged code, resubmit their original
array indices to resume verified stages in place. A new retry project starts
from prepared CDS unless one of these explicit strategies is selected.

- For a Java heap failure during hybrid enrichment, try a larger heap
  with the same method first. `--enrichment-heap-gb` imports the verified
  pretrim checkpoint on retry. It also works on a fresh hybrid run.
  This is the Java heap per worker during enrichment only. Budget extra
  Slurm memory for the JVM, Twig and other processes. The Conda MACSE
  launcher accepts JVM options. Other launchers may differ.
- `--retry-fallback joint` imports the verified pretrim checkpoint and runs
  joint MACSE on all retained copies with the saved refinement limit. It
  bypasses enrichment. Try small cases first.
- `--retry-fallback edges` imports verified pretrim and alignment checkpoints.
  If MACSE edge trimming raises a Java string index exception, Twig keeps the
  interval between the outermost occupied codons whose centered windows
  meet the coverage threshold. Only complete A/C/G/T triplets contribute
  coverage. The interval preserves interior gaps and markers. Inspect the
  recorded one-based inclusive bounds before using the result. If no window
  qualifies, this opt-in strategy records a rejection with the maximum
  observed window coverage and preserves the original alignment.

For example, request a 12 GiB heap for one worker in a 16 GiB allocation.
Use a separate retry directory and leave the parent run unchanged.

```bash
twig align \
  --retry-from aligned/ \
  --groups OG4248 \
  --enrichment-heap-gb 12 \
  --workers 1 \
  -o retry-enrichment/ \
  --slurm-init \
    cpus-per-task=1 \
    mem=16G \
    time=24:00:00

sbatch retry-enrichment/align.sbatch
```

In a new profile, the
optional settings `align-cds.fallback-on-enrichment-error` and
`align-post.edge-index-fallback` enable recovery at the point of backend
failure. Identity and sequence validation errors still stop processing.
See [incremental tree inference](tree-infer.md#extend-a-slurm-snapshot).

### Inspect an end in a multicopy family

```bash
twig align \
  -i prepared/ \
  --groups OG31 \
  --homology-preview paralog-terminals \
  -o aligned-multicopy/
```

This experimental preview tests each boundary independently. Both post-filter
exports must pass coverage. Twig uses shared copies to locate the ends, so
a repeated interior codon need not block both ends. A boundary with more
than one possible position stays unresolved. A taxon whose copy list differs
between exports cannot vote.

Twig compares up to 32 retained amino acids at the end before examining
any omitted codons. Reciprocal best matches must agree at 65% of all
anchor positions and beat the next copy in the same taxon by at least
two matches. A group needs at least four taxa whose copies all match one
another and have the same set of reciprocal matches including themselves.
Only gaps shared by the entire group are skipped. Each restored position
requires support from at least four taxa and 60% of the group. If two
groups support extensions on the same end, Twig leaves that end alone.

Read `local_homology.roster` for voting exclusions, then check
`terminals.left.cohorts` and `terminals.right.cohorts` under
`local_homology`. Each group lists its copies and exact one-based
`supported_columns` in the skip-trimAl export. A preview can restore
sites for just a few copies. Other residues at those sites are masked.
All configured internal columns stay unchanged. If the adaptive winner
already skipped trimAl, Twig records `already_present` and leaves it intact.

The comparison allows up to 1,024 copies and 30,000 codons per export,
with at most four million codon cells across the two exports. Larger
comparisons report `terminal_resource_limit`. These limits affect only
the optional preview. A retained endpoint by itself gives no guarantee
that a column is homologous across paralogs.

## Continue to review or resume

Find the most recent alignment command and its timing in `align.json`. Each accepted attempt also has a separate receipt in `invocations/`.

Open a review while alignment is running or after it finishes. Inspect flagged families and publish a reviewed set of tree inputs from the browser. [Review workflow](align-review.md)

```bash
twig review \
  --align aligned-profile-05/ \
  -o review/ \
  --ssh-host brain
```

To recover from an interruption, repeat the alignment command with the same inputs, profile and output directory, adding `--resume`. Twig checks the saved inputs, effective settings, alignment code, tool checksums and stage outputs before reusing work. Edits to other commands do not invalidate the run. For a run created before scoped code checks, add `--resume-source /path/to/original/src/twig/` once. Twig verifies that source against the old package-wide checksums and saves a compatibility record while preserving the identity of existing stage checkpoints. To compare a different profile, use a new output directory. Use `--groups` followed by family IDs to restrict a separate run to particular cases.

When running `align-pre`, `align-cds` or `align-post` directly, keep the
`.complete.json` receipt beside the output. Twig checks the input files,
settings, implementation, tools and products before skipping a completed
step. Both the NT and AA files must match for `align-post`. For older
results without a receipt or when a checksum differs, choose a fresh
output path. Use `--force` only if you intend to replace those products.
Managed `twig align` runs continue to use their own checkpoints.

## Defer unusually expensive families

By default, every eligible family proceeds through the usual alignment stages.
To reserve expensive families for a separate run, set one or more limits.
These example thresholds illustrate scheduling choices. Choose limits for
your own data and resource budget.

```bash
twig align \
    -i prepared/ \
    -o aligned/ \
    --defer-over-copies 1000 \
    --defer-over-nt 2000000 \
    --defer-over-additions 75
```

Twig checks **after pretrimming**, including when it restores a checkpoint.
It defers a family if any count strictly exceeds the specified limit. Total
nucleotides are summed over the retained CDSs. Predicted additions count
uncertain copies only when there are enough intact taxa for a hybrid
backbone. Insufficient shared sites can still trigger joint MACSE later.
A small predicted count does not guarantee a fast alignment.

Inspect `twig-pre/OG1/pre.nt.fa.complexity.json` for the counts, limits,
input checksums and reasons. A deferred family keeps its pretrimmed FASTA
and copy ledger. It receives no tree input until alignment succeeds. In
a Slurm run, use `twig align -o aligned/ --retry-plan` to find the deferred
IDs and create a separate run with the original settings and no limits.

```bash
twig align \
    --retry-from aligned/ \
    --groups OG1 \
    -o retries/ \
    --slurm-init
```

### Inspect an exploratory subdivision

```bash
twig align-resolve \
    -i aligned/twig-pre/OG1/pre.nt.fa \
    -o previews/OG1/ \
    --target 100 \
    --landmarks 64 \
    --align-blocks
```

Twig selects diverse intact proteins, builds a ToyTree neighbor-joining
guide using amino acid four-letter word distances, and partitions the
guide into blocks. The target size is approximate. MAFFT aligns the
assigned proteins when requested and Twig projects the original codons.
Every input copy appears in `members.tsv`, including uncertain copies
and weak or ambiguous placements. With too few distinct proteins Twig
writes the ledger and the reason in `preview.json` without a guide.

Check how many copies the preview covers. Compare gaps on the **same
copies** within each block, dropping columns that are all gaps for that
subset. A smaller gap fraction alone cannot establish a better tree.
The guide has no species-tree constraint. Keep the full family for HGT
review because a split could separate a transferred copy from its relatives.
Preview files are never published as tree inputs.

### Use species context for deferred families

After estimating a preliminary species tree from other families, you can
test whether it changes the proposed subdivisions. Use Newick tip labels
matching biological taxa in the pretrim evidence. Without that evidence,
Twig reads the prefix before `__` in each copy ID.

```bash
twig align-resolve \
    -i aligned/ \
    --deferred \
    --species-tree species/guide.nwk \
    -o guided-previews/ \
    --align-blocks
```

`--deferred` reads the project's checksummed pretrim inputs for families
whose latest receipt says `deferred`. Completed, failed and pending
families are skipped. For one family, supply its `pre.nt.fa` and omit
`--deferred`. Omit `--align-blocks` to inspect assignments without running
MAFFT. Always choose a new output directory outside the alignment project.

The species guide is optional. Twig evaluates cuts of the protein guide
using unrooted species splits. It ignores branch lengths. A split earns
credit if both proposed blocks contain at least two distinct taxa on
**each** side of that species split. Each biological taxon counts once
per block. Twig minimizes the absolute difference in estimated block sizes
divided by the total, minus 0.2 times the fraction of represented internal
splits that recur in both blocks. The weight is experimental. When the tree
provides no informative split, the original balance criterion decides.

A shared split can be consistent with an ancestral duplication. It cannot
establish orthology or rule out transfer. The species tree never chooses
a particular copy's nearest protein landmark. A new block boundary can
still make two assignments nearly tied, leaving that copy unplaced.

* Start with `previews.json` for a project run. Each family has its own directory.
* Check `preview.json` under `species_context` for unmatched taxa, the guide
  checksum, the alternatives at each cut and the overall impact.
* Inspect `comparison.tsv` for the sequence-only and guided block for each
  copy. Compare lost and gained partners, since a block number can change
  without changing its membership. A blank block means unplaced.
* Inspect `members.tsv` for the placement reason. Check lost relationships
  against the full-family alignment or gene tree before using a subdivision.
  The audit counts partners and does not score tree support.

These previews leave the source family, review decisions and tree inputs
unchanged. Measure runtime on identical copies before adopting a subdivision.
Several small MAFFT runs can take longer than one joint alignment.

## Compare addition methods (experimental)

The default hybrid engine builds a protein backbone and adds uncertain
copies with MACSE. When the backbone lacks enough independent taxa or
shared sites, Twig aligns the family jointly with MACSE. This fallback
applies to all three methods.

| Hybrid enrichment | Placement of uncertain copies |
|---|---|
| `macse` (default) | Add all uncertain copies with MACSE. |
| `guarded` | Try protein addition for intact copies with continuous local support. Keep short fragments, coding defects, explicit uncertainty and unresolved cases on MACSE. |
| `independent-local` | Place each supported copy against a fixed anchor and align similar insertions locally. Use MACSE for queries that lack adequate anchors or exceed the traceback limit. |

To test guarded placement on a completed pretrim, use a fresh output
path and the evidence file for that exact CDS FASTA.

```bash
twig align-cds \
  -i pre.nt.fa \
  --pre-evidence pre.nt.fa.homolog-blocks.json \
  --engine hybrid \
  --enrichment-method guarded \
  -o trial/guarded.nt.fa
```

To reproduce an older profile requesting `adaptive`, `adaptive-evidence`,
`local-frame` or `independent`, use the Twig revision recorded for that run.
Twig rejects these retired settings before launching workers. Select a
current method explicitly for new runs and compare the results before
changing a production profile.

### Test local reading frames and short fragments

Guarded placement checks competing frame hits against three independent
peers. A shifted hit must score at most one fifth of the third strongest
in-frame peer score to qualify for the local test. A weak shifted hit
alone cannot clear the copy. Fragments shorter than 60% of the median
intact backbone CDS length stay on MACSE.

Twig chooses the original backbone sequence sharing the most distinct
four-residue words with the three forward translations of each query.
It requires three shared words. It then aligns the full query against
that anchor with free overhangs on the anchor. A partial codon can change
the reading frame and a later change can restore it. Guarded protein placement
requires at least 25 paired positions, 70% identity across the query and
50% identity in every 18-position query window. The thresholds are
experimental. A locally similar anchor could still be a paralog.

For `independent-local`, Twig projects each placement onto the original
anchor columns. Insertions at a common boundary can add many columns
when the anchors cover only part of long queries. Twig warns when the
merge more than doubles alignment width. Inspect that alignment before
tree inference. A warning does not exclude a copy or a family.

With `independent-local`, Twig considers distinct inserts at the same boundary
if they contain at least eight complete codons, no ambiguous bases and no
stops. It groups similar peptides by shared four-residue words, aligns the
peptides with MAFFT when needed and projects the original codons back.
Every member must align across at least 80% of its length with at least
70% identity at paired sites against the longest member. If any member
fails, the group keeps separate columns. The original anchor placements
and partial codons are fixed during this step.

Look for `insertion_blocks` in the output's `.engine.json` file. Each attempted
group reports the contributing copies, the zero-based nucleotide boundary in
the backbone before inserting blocks, the outcome and the separate and
aligned widths. An empty list means no group reached this test. Check the
resulting codon pairings between copies. A narrower alignment alone does
not establish homology. Use [paired calibration](align-calibrate.md#compare-standard-and-guarded-placement)
to evaluate the more conservative guarded method.

Each comparison uses at most 32 MB for the traceback matrix by default.
Use `--traceback-mb 64` to test a larger matrix. This is a per-pair limit
in decimal megabytes. It does not limit total process memory. Twig records
an explicit override in the settings and checks it on resume.

Compare `placements` in the engine receipts. Look at `anchor`, `local_reason`,
`local_frame.partial_codons`, `local_frame.minimum_window_identity` and
`placed_by`. A partial codon in the local comparison is evidence for review.
The marker count in the final alignment can differ when MACSE places that
copy in a different context. Compare ungapped source positions before
treating two markers as evidence of the same disruption.

### Check for missing frameshift evidence

A single anchor may cover the middle of a copy well and miss a change of
reading frame near one end. If your pretrim used `homolog-blocks`, you can
ask the hybrid engine to recheck the intervals flagged for alternate-frame
hits. For example, from a family's pretrim directory, run

```bash
twig align-cds \
  -i pre.nt.fa \
  --pre-evidence pre.nt.fa.homolog-blocks.json \
  --engine hybrid \
  --enrichment-method independent-local \
  --audit-frames \
  -o audited.nt.fa
```

Open `audited.nt.fa.engine.json` and look under `frame_audit.copies`.
Start with `paired_intervals` where `both_marked` is false. Three or more
other taxa support the shifted translation near both ends, and the
alignment lacks at least one corresponding marker. At the end of a CDS,
the second marker can simply complete a partial codon. It does not prove
that the original frame resumed. Inspect the peer IDs at both ends for
possible paralogs. A pair describes one candidate interval.
It cannot establish whether the cause was a biological change, an assembly
error or an incomplete transcript.

* `aligned_markers` records partial codons already present in the alignment.
* `supported_events` records placements supported by at least two other
  taxa. A match requires the same number of missing bases within three
  nucleotides of the proposed offset.
* Offsets count from zero in the ungapped **pretrimmed CDS**. Intervals
  include the start and exclude the end. Use the retained intervals in
  the pretrim evidence to relate these positions to the original CDS.

The check is opt-in and leaves the sequences, alignment and filters
unchanged. It only examines copies with alternate-frame pretrim evidence.
An empty result does not rule out disruption.

When you use a saved profile with `"audit-frames": true` in `align-cds`,
the family workflow also writes `twig-post/<family>/filtered.frames.tsv`.
The table keeps one row per copy that entered codon alignment, including
copies later excluded. Each event in the `events` JSON field has **one-based**
source and pretrimmed nucleotide positions and raw and filtered codon
numbers. The underlying `paired_intervals` field keeps the engine's
zero-based offsets. A missing filtered position means the copy or column
was removed, its placement was ambiguous, or no filtered alignment was
available. Check `projection` before interpreting that site.

Open [Twig review](align-review.md#reading-frame-evidence) to inspect the
events. Targeted rescue and transcript reference review preserve the
original observations in `baseline-frames.tsv`. Use those coordinates
only with the baseline alignment.

### Compare short-interval trimming

The default `reviewed` policy leaves terminal proposals for inspection.
To test the experimental `reviewed-short` policy on the same family, run

```bash
twig align-pre \
  -i family.cds.fa \
  --trim-method homolog-blocks \
  --fragment-policy reviewed-short \
  -o short.nt.fa
```

In a prepared study, compare `--vary align-pre.fragment-policy=reviewed,reviewed-short`
during calibration. This also passes along the sample metadata. A FASTA
alone cannot identify a genome-backed sample. Use the prepared workflow
when genomic evidence is available.

The experimental policy adds a check for short, whole-codon intervals
within the configured review thresholds and 24–120 nt. Internal candidates
need a stop and concordant skips across the same interval. Terminal
candidates need evidence of a coding boundary, such as a start after an
upstream stop. The check requires at least three independent taxon labels
and honors higher coverage requirements. At least seven of ten residues
on each available flank must match per supporting hit. A competing
reference match, alternate frame, partial CDS or native genome evidence
prevents the additional trim.

Inspect `fragment_review[].short_review` under each sequence in
`short.nt.fa.homolog-blocks.json`. Coordinates are zero-based and
half-open. Check `applied`, the original call, stop positions, supporting
taxa and `retained_intervals`. The input remains intact. A trimmed stop
can reflect a real disruption, so compare the original sequence before
interpreting an apparent recovery. Existing uncertainty flags remain
available to the alignment engine.
