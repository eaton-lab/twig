# twig align

Use `twig align` to turn each eligible family's CDS into a filtered nucleotide alignment and its corresponding amino-acid alignment. Twig trims poorly supported sequence and selects isoform representatives where it has parent evidence, aligns the retained CDS, and filters alignment columns. It then reapplies the sample coverage rule from `graft` to the surviving copies. Each submitted copy has a row in the final decision table.

Twig automatically uses [reference placements from graft](reference-map.md) to protect distinct projected loci during isoform selection. Use `--split-copies` in a separate output project for supported candidate copies from native neighborhoods or reference placements. To align high-confidence copies before screening held samples, see [core-first copy alignment](reference-map.md#core-first-copy-alignment). In that workflow, [`core-audit.tsv`](reference-map.md#reviewing-core-placements-and-coverage) tracks placements, frame reassessments and short sequences through post-filtering.

With copy evidence, Twig screens assembled transcripts for **switches between copies** before splitting a family or choosing isoforms. Check `locus-inputs/copy-switches.tsv` for the proposed action and the two supported intervals in original CDS coordinates (one-based, inclusive). This screen also runs without `--core-first` or `--split-copies`. Families without at least two sufficiently supported copy labels skip the screen. Genome models can contribute evidence but are never withheld by this screen.

- **hold** means Twig withholds the transcript if it wins representative selection. Other isoforms stay available for [RNA revision](revise.md#checking-transcript-switches-with-rna-reads). Twig does not promote an unchecked runner-up. The pre-alignment event journal records actual exclusions under `copy_switch`.
- **review** leaves ordinary selection intact. Inspect the candidate before inferring a biological event. All input isoforms appear in `copy-assignments.tsv`, so the number of flags can exceed the number of withheld representatives.

Each informative 21-mer needs votes from at least three other samples and at least five times as many votes as all competing copies combined. A strong flag requires just two supported blocks, each spanning at least 90 bases with at least 20 informative words including three non-overlapping words. The foreign block must also contain a 90-base exact match to a competing copy in the same sample. These are screening heuristics. A flag alone cannot distinguish an assembly error from genuine sequence sharing.

See [Running Twig on HPC](hpc.md#align-on-slurm) for guidance on choosing
prepared batches and requesting resources for an alignment array.

## Worked example — 200 public plant families

Start in the project directory from the [graft example](graft.md#worked-example-200-families-from-50-plant-genomes). A plain `twig align` uses reviewed homolog-blocks trimming with three peer samples, hybrid codon alignment with a three-sample, 25-site backbone minimum, and trimAl's `automated1`. MACSE pretrimming is opt-in.

The [12-profile calibration](align-calibrate.md#replaying-the-original-12-profile-comparison-on-200-families) selected profile 05 for these families. It raises the minimum shared backbone length to 40 amino acids and uses `gappyout` for post-filtering. Pass the calibration directory with `--settings` to use its saved recommendation. Twig verifies the selected profile against the calibration and records its path and checksum in `run.json`. Pass a profile JSON to choose a specific profile. Twig reads the coverage rule and isoform parent maps from the prepared project.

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

At the start of codon alignment, Twig screens the submitted CDS and reads the matching homolog-blocks evidence, when supplied. An internal stop, ambiguous nucleotide, incomplete terminal codon, or explicit less-reliable designation routes a copy away from the backbone. Evidence from trimming can do this even for an intact ORF, for example an alternative-frame hit, an uncertain terminal extension, weak independent homology, an internal interval below peer quorum, or a protected disputed fragment. A single ordinary terminal stop is allowed. Outgroup status alone has no effect. With `--core-first`, Twig [reassesses competing frames](reference-map.md#how-the-fixed-core-handles-competing-reading-frames) after representative selection.

With clean copies from at least three identified samples by default, hybrid aligns their proteins with MAFFT. Under the default profile, each backbone row needs at least 25 occupied amino-acid positions shared by three or more samples; these positions need not be consecutive. Twig projects the amino-acid alignment onto the original codons. If uncertain copies remain, MACSE adds them under less-reliable scoring while Twig checks backbone integrity. If the clean samples are too few, the projected backbone lacks shared coverage, or enrichment rearranges backbone columns or omits a copy, Twig tries joint MACSE on all submitted CDS. A nucleotide-integrity failure stops the family.

To change routing, set `align-cds.backbone-min-samples` or `align-cds.backbone-min-sites` in the calibration grid. Set `align-cds.fallback-max-refine-iter` to limit refinement on the joint fallback route. Replay the saved JSON with `twig align --settings`. [Settings and usage counts](align-calibrate.md#compare-engines-or-tune-settings-within-an-engine)

Read `twig-align/<family>/aligned.nt.fa.engine.json` for the engine actually used, any fallback reason, and each copy's flags. The receipt distinguishes protein projection alone, MACSE addition to the projected backbone, and joint fallback.

`--shared-core-warning` adds a MAFFT overlap check for families that finish pretrimming. It writes `twig-pre/<family>/pre.nt.fa.shared-core.json` with the assessment and reasons. The advisory runs before codon alignment with either engine. Hybrid routing and filtering are unchanged.

### Results

The command ran independently on brain with a fresh output directory. Its final log was

```text
[align] 200 families, 12 workers, engine=hybrid.
[align] 200/200 families eligible for tree inference; 0 failed or timed out. See families.tsv.
```

All 200 final nucleotide FASTAs and all 200 corresponding amino-acid FASTAs matched the calibration byte for byte by SHA-256. The [example checksum audit](examples/public-200/profile-05-replay.tsv) lists the two independently computed hashes for each file. All 200 tree-input manifest entries also matched the nucleotide FASTAs.

Across 8,503 submitted copies, the run retained 7,842 and excluded 661. Six families used protein projection alone, 193 used MACSE addition, and OG0011855 used joint fallback. That family retained 43 of 45 copies across 17 samples, including the ten required additional samples. The earlier 25-site profile retained only nine additional samples. OG0011451 retained 40 of 53 copies and passed coverage.

### Inspect a family

In OG0010936, `families.tsv` reports 52 submitted copies and 49 retained. All three excluded copies already have `pretrim_status=excluded` in `copies.tsv`. The other 49 passed both pretrimming and post-filtering and still met the three sample minimums. To inspect the three exclusions, start with the pretrim evidence in `twig-pre/OG0010936/`. To inspect the sequence used for tree inference, open `twig-post/OG0010936/filtered.nt.fa`.

| File under `aligned-profile-05/` | How to use it |
| --- | --- |
| `families.tsv` | Read execution status and coverage separately. A completed alignment can fall below the required coverage. The selected alignment path and checksum identify the tree input. |
| `copies.tsv` | Compare each protein's pretrim and final status. An unassessed copy came from an unfinished assessment. Sequence exclusion by itself does not establish gene loss. |
| `twig-pre/<family>/pre.nt.fa` and `twig-align/<family>/aligned.nt.fa` | Compare the sequences entering codon alignment with its output before column filtering. |
| `twig-post/<family>/phylogeny.nt.fa` and `phylogeny.aa.fa` | Inspect the primary codons and corresponding residues together. These relative links point to the original `filtered.*.fa` files, which also work for older runs. |
| `twig-post/<family>/selection.nt.fa` and `selection.aa.fa` | Inspect the optional selection alignment. For copy masking, read `selection.copy-mask.json`. For the column preview, read `filtered.adaptive.json`. |
| `gene-trees/input-manifest.tsv` | Lists alignments passing the coverage rule with their SHA-256 digests. The family and copy tables also retain excluded and incomplete cases. |

## Test a local post-filter

Use the experimental `--local-post` option to replace trimAl with a check of
local amino-acid conservation. Start with a few families that you can inspect.
The default workflow still uses trimAl.

```bash
twig align \
  -i prepared/ \
  --groups OG00001 OG00011 OG00021 \
  --local-post \
  --workers 3 \
  -o aligned-local/
```

For an existing codon alignment, run just the post-filter.

```bash
twig align-post \
  -i aligned/twig-align/OG00011/aligned.nt.fa \
  --local-post \
  -o comparisons/OG00011/filtered
```

After MACSE trims the edges, Twig screens windows of 12 codon columns with
callable residues from at least three samples. Each sample has one vote even
when it has multiple copies. A weak window has little amino-acid agreement
above that expected from the samples' amino-acid frequencies. For each weak
region, Twig matches copies between samples using the surrounding alignment.
A supported pair within a lineage can protect the region. A cut requires
evidence from at least two pairs with no samples in common.

The filter removes whole codon columns. It preserves sparsely occupied sites
and columns with explicit stop or frameshift markers during this step. The
usual overlap, length, coverage and final export rules still apply. The
original alignment retains the markers for review. Standalone inputs should
use `Sample__copy` identifiers so copies of a sample count together. A
prepared run also uses its sample map.

Check `twig-post/<family>/filtered.local-post.json` for the input checksums,
the sample assigned to each row and the evidence for each block. The
`intervals` field gives the exact cuts in **one-based, inclusive codons of
the edge-trimmed alignment**. A block can span protected positions. If a
scan exceeds its size budget or would remove more than one quarter of
assessable columns, Twig leaves the edge alignment intact and records
`unassessed` and a reason. An unchanged alignment can still contain short
misalignments, isolated extensions or unsupported copies.

Use `--vary align-post.local-post=false,true` with `twig align-calibrate`
to compare both settings. Use separate runs for `--adaptive-post` and
terminal previews. The local option cannot be combined with those modes or
with `--skip-trimal`. Use the same setting when resuming. Calibration ranks
coverage and occupancy. A higher score does not establish that a family is
suitable for codon selection tests.

## Compare post filters within each family

Use `--adaptive-post` to test whether trimAl discards useful shared sequence.
Twig runs pretrimming and codon alignment once per family. It then runs two
post-filter passes on the same alignment. One applies the configured trimAl
method and one skips trimAl. Both apply edge trimming, minimum length, sequence
overlap, final masking and the prepared project's coverage requirements.

```bash
twig align \
  -i prepared/ \
  --settings calibration-hybrid-grid/ \
  --adaptive-post \
  --workers 12 \
  -o aligned-adaptive/
```

This experiment is optional. Choose a profile with trimAl enabled. For a Slurm
run, set the flag at initialization. Use the same flag for a local resume.

Twig prefers exports that pass the coverage rule. Among those it uses the
[calibration score](align-calibrate.md) with equal weights.

- **Shared codons** count columns with a complete A/C/G/T codon in at least
  half the original family samples, with a minimum of two. Divide by the largest
  shared count among eligible alternatives, using one as the minimum divisor.
- **Occupancy** is the fraction of sample-by-codon cells with a complete codon.
  A sample counts once per column regardless of copy number. The denominator
  includes the original samples even if all their copies were filtered out.

The configured method wins ties. If neither export qualifies, the family
stays out of tree inference. A tool failure requires a retry.

Open `post-filter.tsv` and compare the `final_export` rows for each family.
The `selected` column marks the chosen pass. Inspect `coverage` before using
that export. The `lost_*` columns measure losses from the preceding recorded
step. The half-loss flag compares final callable bases with the edge-trimmed
alignment, including loss of entire copies. Families that stopped before
post-filtering appear in `families.tsv`.

For an eligible family, follow `selected_alignment` in `families.tsv`. Beside
that FASTA, `filtered.adaptive.json` records the scores, timings, and hashes.
`filtered.candidates/` retains both sets of exports and provenance.
Budget for a second post-filter pass and the extra disk space.

**Inspect unusually large gains.** Many samples can share an occupied column
even when their residues have unrelated origins. The score measures coverage
and cannot establish positional homology. Check the added blocks in
[Twig review](align-review.md) before interpreting a changed tree.

### Check the blocks recovered by adaptive filtering

Add `--check-recovered-blocks` to inspect the extra codons before accepting a
skip-trimAl result. Both flags are opt-in.

```bash
twig align \
  -i prepared/ \
  --adaptive-post \
  --check-recovered-blocks \
  -o aligned-checked/
```

When both exports pass coverage and skipping trimAl wins, Twig compares the
columns on shared copies. For each contiguous stretch found only in the
expanded alignment, Twig measures amino-acid identity between samples. Multiple
copies divide their sample's vote. The background match probability uses each
sample's amino-acid frequencies in that block and the samples observed in each
column.

A block needs at least 12 columns with standard amino acids in at least
three samples per column. Twig calls a block weak when identity exceeds the
background by less than five percentage points. Ambiguous column mappings,
insufficient data and backgrounds of 95% or higher remain unassessed.
Unassessed blocks alone never change the choice. The check cannot detect
errors shared by both exports or establish orthology.

When a weak block is found, a third pass removes just the weak intervals
from the edge-trimmed alignment. It rechecks length, overlap, sequence count
and sample coverage and repeats final masking. A rejected or ineligible
local pass falls back to the eligible configured export. A tool failure
requires a retry.

Look for `local_check` and the block counts in `post-filter.tsv`. In
`filtered.adaptive.json`, `local_homology.blocks` gives one-based inclusive
codon coordinates in the **skip-trimAl** alignment, before any local cuts.
`trimmed` means the local export passed, and `veto` means Twig fell back to
configured filtering. The third pass has no separate ranking score.
All candidate alignments remain in `filtered.candidates/` for comparison.

### Scan the entire selected alignment

Use this experimental mode when an unrelated segment might survive **both**
post filters. Choose either `--check-alignment-blocks` or
`--check-recovered-blocks`. Both require `--adaptive-post`.

```bash
twig align \
  -i prepared/ \
  --adaptive-post \
  --check-alignment-blocks \
  -o aligned-whole-check/
```

Twig scans the eligible winner with 12-codon windows every three codons,
including a window ending at the last codon. It merges touching weak
windows and scores the merged intervals again using the identity test above.

**Rapidly evolving homologs can look unrelated.** To check for shared
signal among close relatives, Twig pairs single-copy samples by similarity
outside each suspect interval. It considers up to 96 flanking amino acids
on each side, requires at least 30 comparable residues and 50% identity,
and greedily pairs the most similar samples without reusing a sample. Each pair
needs at least 12 comparable codons inside the interval. At least three
pairs must qualify. A mean identity advantage of five percentage points
over the composition background for either amino acids or nucleotides
protects the interval. The nucleotide comparison controls for codon position.

Twig leaves intervals unassessed when pair evidence is insufficient, when
there are more than 128 single-copy samples, or when proposed cuts would
remove more than a quarter of the alignment. Weak intervals that pass
these safeguards are removed from a new candidate. Twig repeats the
remaining post checks, keeps previously excluded copies out and falls back
to the original winner if the new candidate fails eligibility.

Use `check_scope` and `protected_blocks` in `post-filter.tsv` to find
families for inspection. In `filtered.adaptive.json`, look under
`local_homology` for the initial winner, window counts and merged blocks.
Inspect `flank_pairs.comparisons` for the pairs and scores behind each
decision. Coordinates are one-based inclusive codons in the initial
winner, before local trimming. Compare that candidate with `local/` under
`filtered.candidates/`. For deeply divergent genes, compare tree sensitivity
to both alignments before accepting a cut. Weak local identity alone cannot
establish unrelated ancestry.

### Review uncertain blocks without applying cuts

Use this experimental option to investigate weak similarity across the whole
adaptive alignment while keeping the primary NT and AA files unchanged.

```bash
twig align \
  -i prepared/ \
  --adaptive-post \
  --review-alignment-blocks \
  -o aligned-review/
```

Choose one block check per run. The review mode starts from the whole-alignment
scan above. It can shorten or withdraw an interval that would have been cut.
It looks for two adjacent low-identity codons at each edge and rechecks the
shortened interval for support from close relatives. Protected intervals stay
protected. If weak intervals cover more than a quarter of the alignment,
Twig leaves them unassessed.

Inspect `twig-post/<family>/filtered.adaptive.json` for one-based inclusive
codon coordinates in the primary alignment, scores and reasons. When eligible,
`filtered.candidates/local/` contains a separate preview omitting all proposed
intervals together. [Inspect the highlights](align-review.md#inspect-divergent-blocks)
or [test tree sensitivity](infer-gtrees.md#test-tree-sensitivity-to-divergent-blocks).

### Preview insertions, divergent blocks and individual copy masks

Use a preview when a sparse interval may be a shared insertion or a bad
segment may be confined to one sequence. Start with `insertions` for a
conservative comparison. The primary NT and AA files and the list of
sequences sent to tree inference stay unchanged.

```bash
twig align \
  -i prepared/ \
  --adaptive-post \
  --homology-preview insertions \
  -o aligned-preview/
```

Choose one experimental mode per project. This option takes the place of
the other block checks. Both terminal modes also work without `--adaptive-post`.

| Mode | Change tested in the alternative alignment |
| --- | --- |
| `insertions` | Restore internal columns omitted by trimAl when the two exports have identical tips, unambiguous coordinates and matching sequence on both flanks. At least two single-copy samples must support the insertion. |
| `terminals` | Test restoring supported ends of the configured alignment. Check each copy against other samples and mask unsupported residues in the alternative. |
| `paralog-terminals` | Check each end within a group of mutually matching copies. Preserve the configured interior and all primary copies. |
| `blocks` | Test omitting weak blocks after checking short intervals for replicated similarity among close pairs. |
| `paralog-insertions` | Extend insertion recovery to carriers from at least two multicopy samples when competing copies can be distinguished on both flanks. |
| `connected-insertions` | Apply the paralog checks and require similarity inside the insertion to connect all carriers. Skip intervals supported by separate pairs with no link between them. |
| `codon-confidence` | Compare local placements with pairwise codon alignments. Preview a mask of individual unsupported codons as `NNN` and `X`. |
| `local-realign` | Reposition codons between conserved anchors if a new alignment reduces pairwise disagreement. Keep all ungapped sequences identical. |
| `selection-mask` | Try local realignment first, then omit entire codon columns with residual placement conflicts. |
| `paralog-blocks` | Protect a proposed block cut if a pair matched across competing copies retains strong local similarity. This can only reduce the set of cuts. |
| `copies` | Mask local outliers with `NNN` and `X` in individual sequences. Rapid evolution can trigger false positives. |
| `combined` | Combine the original `insertions`, `blocks` and `copies` previews. The paralog modes remain separate. |

The paralog modes use the alignment and sample assignments. They do not
require an inferred tree or genome coordinates. Twig compares candidate
copies against alternatives using up to 48 codons on each side of the
interval. Each side requires at least 12 jointly callable codons. Ties and
insufficient coverage provide no positive evidence. The insertion preview
allows only one carrier per sample in each restored interval. Inspect the
recorded `flank_matches` or `paralog_pair` in the family report.

With `connected-insertions`, two carriers are linked when they share at
least 65% amino acid identity and 72% nucleotide identity within the
insertion. A single codon requires an exact match. A chain of such links
can connect more divergent carriers. Check `disconnected` in the preview
report for intervals left out by this extra check.

For selection analyses, check whether the restored codons are homologous
across all carriers. Matching flanks can surround independent insertions.
The similarity requirements can also favor conserved sites. A stable tree
alone cannot establish that a preview is suitable for codon models.

Previews require at least four samples. The usual limit is 128 sequences.
The multicopy terminal mode has separate limits described below. Twig checks
length and overlap again. A family with no eligible edit has no alternative
FASTA. In the family's post-filter output, inspect `filtered.adaptive.json`
under `local_homology` for the reason, evidence and source of each output
column. Coordinates start at 1 and include both endpoints. Mask and cut
coordinates refer to the primary alignment. For insertions, `after` refers
to a primary codon and `start` and `end` refer to the skip-trimAl export.

### Check whether trimAl dropped a supported end

Use this optional comparison to investigate possible overtrimming. The
following command keeps the configured result for tree inference and runs a
second post-filter pass without trimAl on the same raw alignment.

```bash
twig align \
  -i prepared/ \
  --homology-preview terminals \
  --workers 2 \
  -o aligned-ends/
```

For `terminals`, both exports must pass coverage and contain the same copies. Twig locates
the configured codons unambiguously in the second export. It can only
recover codons still present after edge trimming. It cannot recover bases
lost during pretrimming, or extend an input transcript.

1. Check up to 12 retained codons at each boundary. Require at least eight
   codons in both the anchor and the omitted stretch.
2. Compare each copy with other samples in outward windows. Each other sample
   has at most one vote per site. Conflicting copies abstain. The most common
   residue needs two independent votes and a unique lead.
3. Require agreement above the background expected from the local amino-acid
   frequencies and matches at three or more distinct residues. Stop at a
   weak window or a four-codon stretch with mean between-sample identity
   below 15%. Each added column needs supported copies from at least three
   samples and at least 60% of the retained samples.

Start with `post-filter.tsv`. Open
`twig-post/<family>/filtered.adaptive.json` and look under
`local_homology.terminals.left` and `.right`. Compare `omitted` and
`restored`, then read the reason and the per-copy window evidence.
`unassessed` means a prerequisite failed. For example, different tip sets
prevent a direct comparison. `unchanged` can mean no terminal loss, weak
support, or an identical result.

When the preview differs, inspect the paired files in
`filtered.candidates/local/` next to the report. Existing gaps stay gaps.
Unsupported residues in a supported extension become `NNN` and `X` in these
files only. `terminal_masks` uses one-based skip-trimAl positions.
`columns` identifies the source export and codon of every preview column.

With `--adaptive-post`, Twig still chooses the primary export by the usual
score. A winning skip-trimAl export may already include the supported ends.
The preview then checks for unsupported cells while preserving its internal
columns. The `restored` count always measures support relative to the
configured boundaries. It is not necessarily a gain over the adaptive winner.

In a six-family simulated CLI check, each family included nine complete
copies and one fragment. Twig proposed 28 codons at the left and 32 at
the right in each family. Adaptive filtering already retained those ends.
Highly divergent and repetitive homologs can fail these checks. Inspect
the evidence before using a preview for a biological inference.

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
than one possible position stays unresolved. A sample whose copy list differs
between exports cannot vote.

Twig compares up to 32 retained amino acids at the end before examining
any omitted codons. Reciprocal best matches must agree at 65% of all
anchor positions and beat the next copy in the same sample by at least
two matches. A group needs at least four samples whose copies all match one
another and have the same set of reciprocal matches including themselves.
Only gaps shared by the entire group are skipped. Each restored position
requires support from at least four samples and 60% of the group. If two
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

### Test sensitivity to codon placement

```bash
twig align \
  -i prepared/ \
  --adaptive-post \
  --homology-preview local-realign \
  -o align-realignment-test/
```

The three codon placement previews above assess up to 72 sequences
from at least four samples. They examine internal runs of 2–36 codons
between columns where at least 70% of all copies share an amino acid.
They leave unanchored ends, intervals with disrupted or ambiguous codons,
and intervals missing a participating copy's anchors unchanged.

Each copy gets at most one placement vote from each of five other samples,
starting with its closest matches by protein identity. A weak placement
requires at least three votes and fewer than half supporting the aligned
position. The per-copy mask leaves a column unchanged when every callable
copy would be masked. Realignment uses a local codon profile and requires
at least three fewer pairwise disagreements and a reduction of at least
10%. The selection mask omits a column if any weak placement remains.

To request both products in a new run, use

```bash
twig align \
  -i prepared/ \
  --adaptive-post \
  --homology-preview selection-mask \
  -o aligned/
```

Use `phylogeny.nt.fa` for tree inference. For selection analyses, inspect
`selection.nt.fa` alongside it. When the check leaves the alignment
unchanged, both names point to the same file. If Twig cannot assess the
family or the candidate fails coverage, the selection links are absent.
When copying individual files out of the project, follow the links so
the destination contains the sequences.

Compare the primary alignment with `filtered.candidates/local/filtered.nt.fa`
and its paired protein file when an alternative passes coverage checks.
In `filtered.adaptive.json`, inspect `local_homology.windows` for moved
intervals and weak positions. `primary_by_copy` maps each output codon to
its one-based primary column for that copy, with null for a gap. Within
each window, risk offsets start at one before omitting columns. The
support counts describe agreement with pairwise alignments. They are
not calibrated probabilities of homology. Compare selection results
across plausible alignments before interpreting sensitive calls.

In `twig review`, choose **Homology previews** to find available alternatives.
Look for a consistent reading frame and homologous flanks before interpreting
a difference. The preview files are in `filtered.candidates/local/`. Use
[tree sensitivity](infer-gtrees.md#test-tree-sensitivity-to-divergent-blocks)
to compare topologies. A different topology alone cannot validate an edit.

## Check whether an insertion aligns across lineages

Two lineages can acquire different insertions between the same flanking
codons. A multiple alignment may then pair residues that have no shared
ancestral position. To test how this affects a selection analysis, run

```bash
twig align \
  -i prepared/ \
  --local-post \
  --selection-insertions \
  -o aligned-insertions/
```

This experimental option writes `selection.insertions.nt.fa`,
`selection.insertions.aa.fa` and `selection.insertions.json` beside the
primary alignment in `twig-post/<family>/`. The tree handoff still uses
`phylogeny.nt.fa`. If you also specify `--selection-copy-mask indels`,
Twig evaluates insertions on the original codons and applies the column
changes to the masked selection pair.

The separation modes look for the same internal gap of 4–24 codons
in at least two samples. With the bare flag, each of 4–32 carriers must represent a distinct
sample and span the entire interval with callable codons. Twig compares up to 32 codons
on either side, requiring at least 10 comparable codons on each side for
every carrier pair. It proposes two groups of at least two carriers each
using only the flanks. Both flanks must favor that grouping. These groups
are local hypotheses inferred from sequence similarity.

When the insertion is conserved within groups but shows little agreement
between them, Twig gives each group its own adjacent set of columns. Gaps
occupy the other group's columns. All residues stay in their original order.
For example, a four-codon interval shared by two groups becomes eight columns,
with four occupied by each group. Downstream coordinates shift. Use
`start`, `end` and `output_intervals` in the JSON for the one-based codon
coordinates. `groups` lists the corresponding copies in output order.

### Protect neighboring codons

Use `boundaries` when insertions differ in length or a deletion may
extend the gap into a conserved flank.

```bash
twig align \
  -i prepared/ \
  --local-post \
  --selection-insertions boundaries \
  -o aligned-boundaries/
```

Twig first finds a single continuous span shared by all carriers. It
infers the two groups outside the original gap and checks the whole
overlap for contrast. It then scores each codon for agreement within
groups and disagreement between them. Conserved edge codons can stay
aligned across all copies. Twig separates only a uniquely supported
interval of at least four codons that also passes the contrast check.
Ties, discontinuous overlaps and competing overlapping proposals leave
the original columns together.

In `selection.insertions.json`, `gap_start` and `gap_end` mark the
original gap. When present, `overlap` gives the common span and
`scores` lists its codons in order. A score of 1 favors separation,
0 is neutral and −1 counts against it. Only entries with `split: true`
change the output. For example, if two groups share the first codon of
a five-codon interval, only the last four may need separate columns.
An `uncertain_boundary` entry means the flanks and overlap passed the
first checks while the codons gave insufficient evidence for a split.

### Check interrupted insertions

A gap in one carrier can break an insertion into two or more runs.
To test each run separately while keeping the tree alignment intact, use

```bash
twig align \
  -i prepared/ \
  --local-post \
  --selection-copy-mask indels \
  --selection-insertions discontinuous \
  -o aligned-discontinuous/
```

The mask is optional. Twig keeps the carrier set fixed across the
original gap. Each run must have callable codons in every carrier
and satisfy the same length, contrast and boundary checks on its own.
Grouping always uses the flanks outside the original gap. Twig keeps
the intervening columns intact. A stop, partial codon or ambiguous
base in the block prevents separation of the entire block.

For example, one simulated gap spanned codons 87–98. In
`selection.insertions.json`, the two entries share `gap_start` and
`gap_end`. The fields `piece` and `pieces` identify the run and the
number of runs. All input positions are one-based inclusive codons.

| Piece | Common span | Decision |
| --- | --- | --- |
| 1 of 2 | 87–92 | Separate 88–91. Columns 87 and 92 remain shared. |
| 2 of 2 | 97–98 | Keep together. Two codons fall below the four-codon minimum. |

Two short runs cannot pool their lengths. With no common codon, the
reason is `no_common_overlap`. Even continuous, well-supported splits
can separate rapidly diverging homologs. Use this as a sensitivity
analysis and inspect the original codons before interpreting a change
in the selection result.

An `unchanged` result means the check found no interval meeting all criteria.
It cannot establish shared ancestry. A size limit of 256 rows or four
million codon cells yields `unassessed`. Compare selection results on
the original and alternative alignments using the same tree, branches
and model. Report discordant calls as sensitive to alignment.

### Test an alternative gap placement

An insertion can be real even when its alignment displaces a conserved
codon at one end. To test short gap placements in a separate pair of
selection FASTAs, run

```bash
twig align \
  -i prepared/ \
  --local-post \
  --selection-insertions shift \
  -o aligned-shift/
```

This experimental mode slides an internal gap of **1–7 codons** by up
to three codons in either direction. It keeps the alignment width,
the ungapped sequence of every copy and the tree inputs unchanged.
It runs independently of the insertion separation modes. Adding
`--selection-copy-mask indels` moves existing masks with their codons.
The placement test always reads the unmasked primary alignment.

Twig requires at least two samples sharing the gap and two spanning it.
A sample in both groups, an overlapping partial gap or an uncertain
residue in the move prevents it. Copies of a sample share one vote.
Twig averages nucleotide and amino-acid identity with equal weights
and compares the same residues before and after each possible slide.
It requires a total gain of at least 0.24 and a lead of 0.12 over the
next alternative. At least 75% of the weight on each side must favor
the move. No copy may lose more than 0.10. On each flank, at least
four of the nearest ten columns must be callable across all copies,
with a mean score of at least 0.52. Competing overlapping moves are skipped.

In `selection.insertions.json`, look for `status: shifted`. A positive
`shift` moves the gap right in the listed `copies`. For example, a shift
of +1 at `gap_start` 57 and `gap_end` 59 moves the gap to 58–60 and the
codon at 60 to 57. Coordinates are one-based and inclusive. Each tested
interval records the reason for its disposition. In `candidates`, the
`gain` sums changes over moved codons, `identity` gives the new mean
score and `support` gives the smaller supporting fraction across groups.

Use `selection.insertions.nt.fa` as a sensitivity check alongside the
original. A better local match can still pair unrelated residues. Keep
the same model and tree for both fits and report differences without
choosing a placement based on the resulting p-value.

### Allow a local alignment to grow

When one lineage has an insertion beside a deletion, sliding a gap
can still leave unrelated codons paired. To allow extra columns in
a separate selection alignment, use

```bash
twig align \
  -i prepared/ \
  --local-post \
  --selection-insertions realign \
  -o aligned-realign/
```

The `realign` mode tests **only expansions**. It does not run the
fixed-width `shift` check. It also differs from the older
`--homology-preview local-realign` comparison. It allows adjacent
gaps in opposite rows and requires support under both scoring rules.
The optional `--selection-copy-mask indels` moves existing masks with
the codons. The primary alignment and tree handoff stay unchanged.

Twig searches between two conserved, gap-free anchors. At least four
samples must be present and at least 85% of the sample weight must agree
on the amino acid at each anchor. Each copy must span both anchors or
be absent across the entire window. An internal gap must have at least
two samples on each side of the presence/absence comparison. Twig skips
windows with ambiguous bases, stops or frameshift markers.

The experimental realignment uses similarity in the flanks to group
copies, then aligns their codon profiles. Each proposed column needs
support from at least two samples. Twig compares original and proposed
residue pairs against separate pairwise alignments, with and without
the cheaper transition between opposite gaps. For each scoring rule,
at least three sample pairs must favor the change, with at least three
votes in favor for every vote against. Disagreements must decrease by
at least eight after averaging copy pairs within each sample pair.

Look in `twig-post/<family>/selection.insertions.json` for
`status: realigned`. Each changed interval records the primary
`start` and `end`, the new `output_start` and `output_end`, and the
two vote summaries. Its `source_columns` lists the original one-based
codon position for each output column by copy. A null entry means a
gap. Positions outside these intervals retain their order and shift
by the cumulative number of added columns.

This check supports up to 32 copies, windows up to 28 codons and at
most 12 extra columns per window. If the family exceeds the copy or
computation limit, the result is `unassessed` and no edits are applied.
Use `selection.insertions.nt.fa` and `selection.insertions.aa.fa` to
inspect gains and losses. A wider alignment can also separate genuine
homologs. Use the same tree and model when comparing selection results.

### Check conserved edges and windows without gaps

Two optional comparisons help diagnose why a local realignment changes
an inference. Both write the separate selection files described above.
The tree input, primary NT and AA alignments and filtering defaults stay
unchanged. Use a different output directory for each comparison.

```bash
twig align \
  -i prepared/ \
  --local-post \
  --selection-insertions guarded \
  -o aligned-guarded/

twig align \
  -i prepared/ \
  --local-post \
  --selection-insertions scan \
  -o aligned-scan/
```

**Guarded.** The first or last column inside a window may contain a
conserved match even when it falls short of the anchor threshold. Twig
checks fully occupied edge columns among the copies spanning the window.
If an expansion breaks a cross-sample pair supported by both pairwise
alignments and at least three samples share its amino acid, Twig pins that
column and retries the interior once. The retry must pass the original
tests and preserve the other edge's supported pairs. Check `protected`,
`unconstrained` and `reason` in `selection.insertions.json` to see what
happened. Only `realigned: true` indicates an applied change.

**Scan.** This extends the guarded check to all eligible windows
between consecutive anchors, including windows with sparse gaps or
no gaps. It can expand a window even if there was no gap to start with.
The same size, flank and support limits apply. `unbounded` lists terminal
spans outside the anchors. Skipped windows report their reason.

For assessed windows, `suspects` lists copies and **one-based primary
codon columns** whose partners are disputed by both pairwise scoring
rules. At least three other samples and at least two thirds of the other
samples represented in that column must disagree. Multiple copies from
one sample must agree to count against the placement. An empty list
means no flags passed the threshold. A missing list means the window
was unassessed. These flags alone never trigger masking or removal.
Use `source_columns` to follow a flag into an expanded window.

In a 192-family simulation, both modes gave the same BUSTED calls as
`realign` at the 0.05 threshold. The guard sometimes blocked a useful
correction. Treat the flags as locations to inspect before drawing a
selection conclusion. A flag anywhere in a family is a poor reason to
discard the family.

## Test individual codons near gaps and sequence ends

Use this experimental option to ask whether a selection result depends
on a few uncertain placements. The same option works with the default
post-filter, `--adaptive-post` or `--local-post`.

To restrict masking to placements within four codon columns of an internal
gap in any copy, run

```bash
twig align \
  -i prepared/ \
  --local-post \
  --selection-copy-mask indels \
  -o aligned-indel-check/
```

Leading and trailing gaps from partial sequences do not count as internal
gaps. A codon near a sequence end can still qualify if an internal gap is
nearby. Only copies that disagree with the majority can be masked. The
audit records `indels_only: true` and the positions of all affected codons.

The bare flag also tests placements near sequence ends. This example
combines it with adaptive post-filtering.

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
each sample votes for one placement in the second alignment.
A sample with disagreeing copies abstains. At least three voting samples
and a strict majority are required.

The bare flag adds the first and last four positions of each copy's
callable span to the gap neighborhoods. In either mode, Twig checks
the eligible codons before applying two safeguards. A proposed run
longer than 11 codons is left alone. Twig also abstains for a copy if more
than a quarter of its callable codons would be masked. Ambiguities,
stops and frameshift markers do not vote
and remain unchanged. Disagreement indicates sensitivity to the alignment
method. It cannot establish the true reading frame, endpoint or homology.

In `twig-post/<family>/`, compare `phylogeny.nt.fa` with `selection.nt.fa`.
They have identical membership and column numbering. Only affected cells
change to `NNN` and to `X` in `selection.aa.fa`. The tree handoff still uses
the primary alignment. In `selection.copy-mask.json`, look for the copy ID,
one-based primary codon, alternate placement, majority placement, vote counts
and proximity to a gap or end. An `unassessed` result leaves the selection
sequences unchanged. This happens with fewer than three callable samples,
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
selection. Twig preserves the labels written by `graft`.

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
[infer-gtrees](infer-gtrees.md) can read the disjoint batch outputs in one run.
Live review can likewise share a session across disjoint alignment outputs
with the same coverage rules.

## Use calibrated subgroups as alignment guides

For a large family, compare the standard hybrid run with a second run using [twig families-refine](families-refine.md). Both runs use the same prepared CDS and the original family boundaries. For example, from the 15-sample plant pilot,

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
See [incremental tree inference](infer-gtrees.md#extend-a-slurm-snapshot).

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
uncertain copies only when there are enough intact samples for a hybrid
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
matching samples in the pretrim evidence. Without that evidence,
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
credit if both proposed blocks contain at least two distinct samples on
**each** side of that species split. Each sample counts once
per block. Twig minimizes the absolute difference in estimated block sizes
divided by the total, minus 0.2 times the fraction of represented internal
splits that recur in both blocks. The weight is experimental. When the tree
provides no informative split, the original balance criterion decides.

A shared split can be consistent with an ancestral duplication. It cannot
establish orthology or rule out transfer. The species tree never chooses
a particular copy's nearest protein landmark. A new block boundary can
still make two assignments nearly tied, leaving that copy unplaced.

* Start with `previews.json` for a project run. Each family has its own directory.
* Check `preview.json` under `species_context` for unmatched samples, the guide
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
copies with MACSE. When the backbone lacks enough independent samples or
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

### Place uncertain copies in parallel (experimental)

MACSE adds uncertain copies one after another in a single Java process. In
families with many long uncertain copies this one step can take most of the
run. `--enrichment-workers N` instead places each copy on the same fixed
backbone in its own MACSE call, with up to N calls at once per family. Families
with fewer than eight uncertain copies keep the single call.

```bash
twig align -i prepared/ -o aligned/ --workers 4 --enrichment-workers 6
```

Each placement passes the usual checks: every backbone column is unchanged
and every input base is retained. Placements do not depend on copy order.
Insertions relative to the backbone stay in their own columns for each copy,
so two uncertain copies with an insertion at the same position are not aligned
to each other there. Budget cores as `--workers` times `--enrichment-workers`.
The engine receipt records `enrichment_workers` under `profile_alignment`.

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
other samples support the shifted translation near both ends, and the
alignment lacks at least one corresponding marker. At the end of a CDS,
the second marker can simply complete a partial codon. It does not prove
that the original frame resumed. Inspect the peer IDs at both ends for
possible paralogs. A pair describes one candidate interval.
It cannot establish whether the cause was a biological change, an assembly
error or an incomplete transcript.

* `aligned_markers` records partial codons already present in the alignment.
* `supported_events` records placements supported by at least two other
  samples. A match requires the same number of missing bases within three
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
upstream stop. The check requires at least three independent sample labels
and honors higher coverage requirements. At least seven of ten residues
on each available flank must match per supporting hit. A competing
reference match, alternate frame, partial CDS or native genome evidence
prevents the additional trim.

Inspect `fragment_review[].short_review` under each sequence in
`short.nt.fa.homolog-blocks.json`. Coordinates are zero-based and
half-open. Check `applied`, the original call, stop positions, supporting
samples and `retained_intervals`. The input remains intact. A trimmed stop
can reflect a real disruption, so compare the original sequence before
interpreting an apparent recovery. Existing uncertainty flags remain
available to the alignment engine.
