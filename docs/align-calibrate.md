# twig align-calibrate

Use `align-calibrate` after `graft` to decide which settings to carry into a larger alignment run. It runs pretrimming, codon alignment and post-filtering on the **same families** under each profile. Each trial reports which copies survived, whether the retained samples satisfy the study's coverage rule, and how many aligned codons are callable across samples.

Twig uses [reference placements](reference-map.md) from the prepared directory automatically. If using a separate map, pass the same `--reference-map EXTRA/` to calibration and alignment. The calibration receipt pins the evidence separately from the settings.

## Compare engines or tune settings within an engine

Without `--vary`, Twig evaluates **20 profiles**. Two homology quorums and two hybrid backbone settings yield four raw alignments per family when every stage completes. Each raw alignment is reused for five post-filter comparisons. `twig align` without a profile still uses trimAl `automated1`.

| Setting | Default calibration grid | What changes |
| --- | --- | --- |
| `align-pre.min-homology-coverage` | 3, 2 | Distinct peer samples required to support an interval during trimming |
| `align-cds.backbone-min-sites` | 25, 40 | Shared amino-acid positions required in every clean backbone row |
| `align-post.trimal-algorithm` | `automated1`, `gappyout`, `strict` | Column filtering on the same raw codon alignment |
| `align-post.adaptive-post` | profiles 13–16 | Compare automated1 with skipping trimAl per family, favoring the configured filter on a tie |
| `align-post.local-post` | profiles 17–20 | Check local homology after edge trimming |

`recommendation.json` lists the overall winner and `by_filter` winners, including ties. Each winner has a replayable settings path. `comparison.tsv` records the filter, adaptive choice, reused stages, gains and losses of IDs, residual frame markers and NT/AA checksums. `setting-usage.tsv` shows which settings were active. Adaptive trials can reuse verified automated1 outputs. A higher score means better coverage and occupancy under the selected weights. It does **not** establish correct homology, gene trees or selection inference. Validate biological accuracy independently.

For a comparison with joint MACSE **alignment**, include `--vary align-cds.engine=hybrid,macse`. For MACSE **pretrimming**, select `--preset macse` or explicitly vary `align-pre.trim-method`. The two choices act at different stages.

To **calibrate each engine**, vary `align-cds.engine` and at least one scientific setting. Twig tests every requested combination on the same families. You can vary pretrimming, codon alignment or post-filtering. A value applies only where the selected method uses it. The best-tested profile for each engine and the overall recommendation are saved in `recommendation.json`. When several profiles tie, Twig records all of them and chooses one for replay. An engine must have at least one profile assessable across the panel to receive a recommendation. Its selected settings file can be passed directly to `twig align --settings`.

### Tune homolog-blocks with hybrid fixed

With the default preset, supplying explicit `--vary` axes replaces the default grid. Any stage setting omitted from the grid keeps its preset value. For example, this grid tests how many independent peer samples must support homology during trimming and which trimAl algorithm to use after alignment. All four profiles use hybrid. The peer quorum concerns support for a sequence interval; the family still has to meet the study's separate sample-coverage rule.

```bash
twig align-calibrate \
  -i prepared/ \
  --sample-size 24 \
  --max-members 80 \
  --seed 2026 \
  --vary align-pre.min-homology-coverage=2,3 \
  --vary align-post.trimal-algorithm=automated1,gappyout \
  -o calibration-hybrid/
```

Other homolog-blocks axes include `align-pre.mem-length` (anchor length) and `align-pre.min-trim-length-homology-internal` (minimum internal interval length). Inspect changed masks and isoform choices before accepting a gain in coverage. The hybrid controls below can be varied independently. Each is also a flag on `twig align-cds` and is saved for replay by `twig align --settings`.

| Hybrid setting | Default | When it is used |
| --- | ---: | --- |
| `align-cds.backbone-strategy` | `auto` | MAFFT chooses its protein alignment strategy. Use `fast` to test one guide tree with no iterative refinement. |
| `align-cds.backbone-min-samples` | 3 | Once at least two clean CDS are available, count distinct identified samples. The same threshold also defines occupancy at a shared position. Minimum 2. |
| `align-cds.backbone-min-sites` | 25 | After MAFFT, count shared positions in each backbone row. Minimum 1. |
| `align-cds.fallback-max-refine-iter` | −1 | Passed to MACSE only if hybrid realigns the **whole family**. −1 uses the MACSE default. MACSE addition to a successful backbone does not use this setting. |

Use `--vary align-cds.backbone-strategy=auto,fast` to isolate the cost of building the protein backbone. Check `setting-usage.tsv` for how many trials built a backbone. Compare total time, retained copies and aligned sites. A faster MAFFT run can leave more work for MACSE. A supplied backbone or guided profile merge requires `auto`.

To compare refinement budgets on difficult families, use `--groups` with families that previously needed fallback and add `--vary align-cds.fallback-max-refine-iter=-1,0`. For the separate joint MACSE engine, use `align-cds.max-refine-iter`. [Hybrid routing and diagnostics](align.md#how-hybrid-selects-an-alignment-route)

### Compare standard and guarded placement

Use `--compare-guarded` to test whether uncertain copies can be added faster
without sacrificing useful sequence. Twig pairs each hybrid profile with a
second profile that uses [guarded placement](align.md#test-local-reading-frames-and-short-fragments).
The standard profile sends uncertain copies to MACSE. Guarded placement
first checks which of those copies have enough continuous support for
protein alignment. Short fragments and suspected frame changes stay with MACSE.

This example pairs two post-filters on the same 48 families, giving four
profiles and 192 trials.

```bash
twig align-calibrate \
  -i prepared/ \
  --sample-size 48 \
  --max-members 250 \
  --max-cds-bases 6000 \
  --seed 2026 \
  --workers 16 \
  --compare-guarded \
  --vary align-pre.min-homology-coverage=2 \
  --vary align-post.trimal-algorithm=gappyout,automated1 \
  -o calibration-paired/
```

Without explicit axes the flag doubles the 20-profile grid to 40. It
requires the hybrid engine and supplies the enrichment axis itself. To test
other methods, omit the flag and use an explicit axis such as
`--vary align-cds.enrichment-method=macse,guarded,independent-local`.

Compare the `macse` and `guarded` entries under `by_enrichment` in
`recommendation.json`. Each gives a profile path relative to the calibration
directory. Here `macse` refers to adding copies to the hybrid backbone.
The separate `by_engine` section compares alignment engines.
Check `comparison.tsv` for changes in retained copies and estimated serial
time. The ranking measures coverage, shared codons and occupancy. Before
replaying a winner, compare the positions of partial codons in uncertain
copies. A profile can win on coverage while losing frameshift evidence.

### Test private insertions without changing the input copies

With independent placement, a long insertion in one copy can add thousands
of gaps to the other rows. Compare how Twig represents those insertions
on the same families. Keep the original pretrimmed CDSs for all comparisons.

```bash
twig align-calibrate \
  -i prepared/ \
  --groups OG10 OG11 \
  --vary align-cds.enrichment-method=independent-local \
  --vary align-cds.insertion-policy=all,shared,checked \
  --vary align-cds.audit-frames=true \
  -o calibration-insertions/
```

| Policy | Which codons reach post-filtering? |
| --- | --- |
| `all` | Keep all independently placed insertion columns. This is the default for independent placement. |
| `shared` | Keep blocks with multiple carriers intact. Store complete, unambiguous sense codons in single-copy insertions in the engine JSON. Keep partial codons, ambiguous bases and stops in the alignment. |
| `checked` | First send uncertain placements with conflicting frame evidence, protected copies or weak anchor support to MACSE. Apply the same storage rule to the remaining independent placements. |

Use `independent-local` as the only enrichment method in this comparison.
Standard hybrid still uses MACSE for additions. A private insertion may be
genuine. Here “private” means that only one copy occupied that insertion
block after local comparison. Two insertions at the same boundary may
remain separate if the comparison failed to establish homology.

**Keep `aligned.nt.fa.engine.json` with `aligned.nt.fa`.** Under `shared`
and `checked`, the FASTA alone can omit bases. In `private_insertions.copies`,
each entry contains the omitted sequence and its zero-based, half-open
`[start_nt, end_nt)` interval on the pretrimmed CDS. The fields `compact_nt`
and `expanded_nt` identify boundaries on the two nucleotide alignments.
Twig reconstructs every CDS before accepting the result. Frame reports use
the original offsets, including omitted bases.

For copies sent back to MACSE by `checked`, compare
`placements[copy].local_frame.proposed_markers` in the engine JSON with
the observed events in `filtered.frames.tsv`. Each proposal gives a
zero-based `offset` on the pretrimmed CDS and a `missing` base count.
Add one to the offset to compare with the table's `pretrim_nt`. An empty
list means the independent path had no partial codons. A disagreement
is evidence for review and does not establish a real frameshift.

Check `setting-usage.tsv` to see which profiles actually used the policy.
Compare `omitted_columns_nt` in the engine JSON with the length and membership
of `filtered.nt.fa`. A narrower raw alignment can change the columns that
trimAl selects. Inspect shared insertions and frame evidence before using
the result for tree inference or selection tests.

With `--compare-guarded`, open `frame-changes.tsv` for differences in the
raw alignments before post-filtering. Each marker is a pair of numbers
giving the zero-based offset in the ungapped pretrimmed CDS and the number
of missing bases. The report preserves both profiles' coordinates.
`standard_only` and `guarded_only` identify copies with markers in just one
alignment. `different` means both carry markers but their lists differ.
`unassessed` means an alignment was unavailable. Identical lists are
omitted, and profiles that reuse the same pair of alignments count once.

To check alternate-frame hits against other samples, add
`--vary align-cds.audit-frames=true` to the example above. Inspect the
[frame audit](align.md#check-for-missing-frameshift-evidence) in each
engine receipt. Both reports are advisory and leave profile ranking rules
unchanged.

## Replaying the original 12-profile comparison on 200 families

This archived run tested the three fixed trimAl algorithms. Use these explicit axes to repeat it. Omit the three `--vary` lines for the expanded grid with 4,000 trials on the same 200 families. The archived scores do not include adaptive or local filtering.

The [prepared example](graft.md#worked-example-200-families-from-50-plant-genomes) contains 50 samples. Every eligible family must include at least three parasites, three named outgroups and ten additional samples. To evaluate the default grid across the entire panel, run

```bash
twig align-calibrate \
  -i prepared/ \
  --sample-size 200 \
  --max-members 80 \
  --seed 2026 \
  --workers 24 \
  --vary align-pre.min-homology-coverage=3,2 \
  --vary align-cds.backbone-min-sites=25,40 \
  --vary align-post.trimal-algorithm=automated1,gappyout,strict \
  -o calibration-hybrid-grid/ \
  > calibration-hybrid-grid.stdout.log 2> calibration-hybrid-grid.log
```

All **2,400 trials completed** in 24 minutes 10 seconds with 24 workers on brain. The winner was **`settings/profile-05.json`**. It required three peer samples during trimming, used a three-sample backbone with at least 40 shared residues per row, and applied `gappyout`. All 200 families met the original coverage rule. The median post-filter time within each profile was 3.6–3.8 seconds, and varying trimAl reused the same raw alignment.

| Profile | Peer samples | Backbone sites | trimAl | Families eligible | Mean utility |
| --- | ---: | ---: | --- | ---: | ---: |
| 02 | 3 | 25 | gappyout | 199/200 | 0.9591 |
| 04 | 3 | 40 | automated1 | 200/200 | 0.8211 |
| **05** | **3** | **40** | **gappyout** | **200/200** | **0.9637** |
| 06 | 3 | 40 | strict | 200/200 | 0.7976 |
| 08 and 11 | 2 | 25 or 40 | gappyout | 199/200 | 0.9578 |

**Which settings mattered?** Profile 05 checked both backbone thresholds in 200 families. Six used protein alignment and codon projection alone, 193 added uncertain copies to the backbone with MACSE, and one used joint MACSE. Comparing profiles 02 and 05 isolates the backbone length threshold: only OG0011855 changed. With the two-peer trimming quorum, changing the backbone threshold produced identical final nucleotide alignments for all 200 families at each trimAl setting. At three peers and 40 sites, switching from `automated1` to `gappyout` changed the final nucleotide alignment for 161 families. All 200 nucleotide and amino-acid checksums from profile 02 reproduced the earlier standalone run. [All 12 profiles and per-stage times](examples/public-200/hybrid-profiles.tsv) · [Family counts for every setting](examples/public-200/hybrid-setting-usage.tsv)

**OG0011855 explains the coverage gain.** With three peers, 25 backbone sites and `gappyout`, hybrid enrichment retained 36 copies from 16 samples and only nine of the ten required additional samples. Requiring 40 sites triggered joint fallback. With normal refinement, it kept 43 copies from 17 samples, met the ten-sample requirement and retained 110 shared codons. A matched follow-up on the identical pretrimmed CDS tested zero refinement. The codon alignment stage took 35.6 seconds versus 548.5 seconds with normal refinement. It retained the same counts of copies and samples, but only 67 shared codons after `gappyout`. Keep normal fallback refinement for this panel. One naturally affected family gives limited evidence for other datasets.

To replay the coverage-ranked profile in your own run directory, use

```bash
twig align \
  -i prepared/ \
  --settings calibration-hybrid-grid/ \
  --workers 12 \
  -o aligned-hybrid-grid/
```

A separate control used OG0010936 to check the fallback controls. Requiring 100 backbone samples deliberately exceeds the 50-sample roster. With `align-cds.fallback-max-refine-iter=0`, the engine receipt records a joint fallback with a refinement limit of zero. The usage table counts one family for the sample check and fallback, and zero for the site check. The control retained 49 copies from 39 samples and passed coverage. Control results are excluded from the ranking.

## Worked example — 200 families

**Earlier hybrid versus joint-MACSE benchmark.** This explicit grid is useful for comparing alignment engines. The [current default calibration](#replaying-the-original-12-profile-comparison-on-200-families) tunes the hybrid workflow.

The [public plant panel](graft.md#worked-example-200-families-from-50-plant-genomes) contains 200 families from 50 genome-backed samples. The project requires at least three parasite samples, three named outgroups and ten other samples in each family, both before and after alignment. The command below tests two engines and two trimAl settings within each. This gives four profiles and **800 family trials**. The lookup order is the order of the two `--vary` axes and the values within them.

```bash
twig align-calibrate \
  -i prepared/ \
  --sample-size 200 \
  --max-members 80 \
  --seed 2026 \
  --vary align-cds.engine=hybrid,macse \
  --vary align-post.trimal-algorithm=automated1,gappyout \
  --workers 24 \
  -o calibration/ \
  > calibration.stdout.log 2> calibration.log
```

`-i` points at the completed `graft` directory. Twig verifies the CDS and parent-map checksums, then samples the eligible families in seeded order. Automatic sampling defaults to eight families, at most 32 members and at most 3,000 bases in the longest CDS. Here the size limits admit the whole example panel. For a larger project, sample a panel that includes the family sizes and sequence problems you expect in production.

The log shows the panel size at startup and confirms all trials were accounted for. Twig returned a nonzero exit status because two families had incomplete hybrid alignments. It still wrote the trial records and ranking.

```text
YYYY-MM-DD HH:mm:ss | INFO | Calibration grid (families × profiles): 200 × 4. Trials: 800. Preset: hybrid. Workers: 24.
YYYY-MM-DD HH:mm:ss | INFO | Trials recorded: 800/800
```

Every completed alignment retained at least three parasites, three named outgroups and ten other samples. Both hybrid settings stopped on the same two families. The coverage column uses the full 200-family panel. To compare utility and time fairly across engines, the last two columns use the 198 families for which every trial completed and every unfiltered alignment preserved the submitted bases.

| Profile | Engine | trimAl setting | Retained coverage | Mean utility on 198 | Estimated serial time on 198 |
| --- | --- | --- | ---: | ---: | ---: |
| `profile-01` | Hybrid | `automated1` | 198/200 | 0.8202 | 1.05 h |
| `profile-02` | Hybrid | `gappyout` | 198/200 | **0.9629** | **1.05 h** |
| `profile-03` | Joint MACSE | `automated1` | 200/200 | 0.8095 | 13.67 h |
| `profile-04` | Joint MACSE | `gappyout` | 200/200 | **0.9616** | 13.67 h |

**Choosing settings.** Switching trimAl to `gappyout` improved measured utility within both engines without costing any family its required coverage. On the matched 198 families, hybrid's `profile-02` scored slightly higher than joint MACSE's `profile-04` and used about one-thirteenth the summed stage time. I would use hybrid with `gappyout` for similar families and review alignment failures individually. On the full 200, Twig recommends `profile-04` and leaves the hybrid recommendation empty because neither hybrid setting completed the panel. [Full-panel ranking](examples/public-200/recommendation.json) · [Matched-panel ranking](examples/public-200/matched-ranking.json)

**What happened in the two exceptions?** This calibration predates the IUPAC-preserving MACSE handoff. The [standalone hybrid replay](align.md#results) shows the outcomes of those same families after the fix.  The hybrid alignment step detected a change to a submitted nucleotide and stopped. Joint MACSE completed both alignments, but checking the unfiltered nucleotide alignments against `pre.nt.fa` found one ambiguity change in each. The original inputs remain available. [Coverage, timing, copy IDs and nucleotide checks for every trial](examples/public-200/outcomes.tsv)

| Family | Affected CDS | Input base | Joint MACSE output |
| --- | --- | --- | --- |
| OG0011451 | *Phtheirospermum japonicum*, GFP95763.1 | `S` (G or C) | `N` |
| OG0011855 | *Hordeum vulgare*, HORVU0Hr1G025120.2 | `K` (G or T) | `N` |

## Read the ranking

| File in `calibration/` | Question it answers |
| --- | --- |
| `calibration.json` | Which families, profiles, seed and coverage policy were tested? Records the command, UTC start and finish times, elapsed seconds, status, and trial counts. |
| `setting-usage.tsv` | How many families in each profile reached a step using this setting? `exercised` includes reuse of a verified upstream result; it does not imply that changing the value changed the alignment. `inactive` means the route skipped this setting. `unassessed` means the stage or its evidence was incomplete. Each row sums to the panel size. A zero exercised count supplies no evidence for choosing that value. |
| `comparison.tsv` | Which families retained adequate sample coverage? How did shared codons, occupancy, informative sites, retained copies and execution time change? |
| `copies.tsv` and `trials.tsv` | Which copies were lost or gained, and at which stage did a trial finish? |
| `<family>/<profile>/` | What do the filtered NT and AA alignments look like? Read `stages.log` for tool messages and `trial.json` for execution status and errors. |
| `recommendation.json` and `settings/` | Which settings ranked first overall and within each engine? Which ties, scores and estimated times support that choice? |

The progress log goes to stderr. Individual alignment stages write to their
trial's `stages.log`. The `calibration.json` receipt starts with
`status=running` and null finish time and runtime. On an orderly exit,
it records `completed`, `failed`, or `interrupted`. A hard stop
can leave the receipt marked `running` with unknown runtime.
`--rank-only` reads an existing run and prints the ranking JSON to stdout.

The ranking first considers profiles whose trials finished or reached a documented filter rejection. Within those profiles it maximizes the number of eligible families, then mean family utility. A codon is shared when it is callable in at least half the input samples, rounded up, with a minimum of two. Utility averages two quantities by default. The first is the fraction of the best shared-codon count for that family across eligible profiles. The second is the fraction of sample-by-codon cells with callable sequence. An ineligible family contributes zero. Multiple copies from one sample count once per codon.

### Which calculations were reused?

Within a family and pretrim, profiles can share a MAFFT backbone, a local
frame comparison, a MACSE enrichment or a joint MACSE fallback when the
ordered inputs and relevant options match. Twig still evaluates the
placement rules for each different alignment profile. Identical NT
alignments with identical post-filter settings can share the filtered
NT and AA products. Each trial retains its own `trial.json`.

Read `operation-reuse.tsv` for individual operations, their source
profiles, input fingerprints and estimated seconds saved. Whole-stage
reuse appears under `reused_from` in `trial.json` and is counted separately.
An empty table with a header means no partial operations were shared.
The cache lasts only for that family and pretrim in one calibration run.

Check the alignments where the profiles disagree, especially if extra sites fall in gappy ends or a focal sample disappears. The ranking measures callable coverage. It provides no independent test of homology or correctness of a gene tree. For a speed comparison, use `estimated_serial_seconds` in each row of `ranking`. It sums the elapsed stage times across families and includes the measured source time for each reused stage. `executed_seconds` instead counts only work newly executed for that profile. The serial estimate describes the tested panel on that machine. Worker scheduling, cache state and family size affect the wall time of a production run.

## Replay or vary settings

Pass the calibration directory to `twig align --settings` to use its saved `preferred_profile`. Pass a specific profile JSON when you want to choose a different profile. Here the strict full-panel choice is `settings/profile-04.json`. The earlier standalone replay used that benchmark’s hybrid `settings/profile-02.json`. The [current alignment example](align.md) uses the winner of the subsequent hybrid grid, `calibration-hybrid-grid/settings/profile-05.json`. Profile names are local to each calibration directory. A null value means the panel provides no eligible recommendation. Examine `stage_status` and `coverage` in `comparison.tsv` to distinguish tool failure, filter rejection and insufficient retained samples.

```bash
# Replay the selected hybrid settings from the matched comparison.
twig align \
  --prepared prepared/ \
  --settings calibration/settings/profile-02.json \
  --workers 12 \
  -o aligned/

# Reweight the completed comparison without rerunning the aligners.
twig align-calibrate \
  --rank-only calibration/ \
  --shared-codon-weight 0.75

# Test a specific post-filter while holding the other stages fixed.
twig align-calibrate \
  -i prepared/ \
  --sample-size 24 \
  --seed 2026 \
  --vary align-post.trimal-algorithm=automated1,gappyout \
  -o calibration-trimming/
```

Repeat `--vary` for multiple settings. Each combination becomes a profile, so two options with three values each require nine trials per family. The [workflow guide](protein-families.md#alignment-profiles) describes presets and supported settings.

[Run the selected profile on all eligible families](align.md)
