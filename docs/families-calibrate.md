# twig families-calibrate

Use this optional step after [twig families](families.md) to answer two questions.

1. Which inflation value keeps similarity-selected comparisons together in families with enough taxa to infer a tree?
2. For each large family, can we align smaller groups while retaining most proteins and conserved genomic relationships?

Keep the original families for HGT inference. A transfer and a native homolog may fall into different subgroups. The command writes a separate report directory. It never edits family memberships or starts alignments.

## Compare the global graph

Use the completed [DIAMOND search](diamond-pw.md) and the baseline family directory from the same run. The baseline inflation is included automatically. For a first pass without annotations, run

```bash
twig families-calibrate \
  -i search/ \
  -f families/ \
  -o size-trial/ \
  --min-taxa 6 \
  --inflation 1.1 1.4 1.6 1.8 2.0 2.5 \
  --threads 4
```

Twig verifies the search inventory and memberships. It rebuilds the baseline graph once using the original scoring method and checks its SHA-256. Each new inflation runs sequentially using the same MCL version and up to the specified number of threads. The baseline assignments come from the existing family directory. No DIAMOND search is repeated.

Without supporting evidence the cross-clade and neighborhood recommendations are **unassessed**. Size-based suggestions still appear in `alignment-groups.tsv` as `size_only`. Treat them as exploratory.

## Add evidence

Add the matching [twig prepare](prepare.md) directory for native GFFs and parent maps. Reuse saved partitions to avoid repeating MCL. Supply exact taxon labels from your sample manifest. This example uses the comparison groups in a 15-taxon plant pilot.

```bash
twig families-calibrate \
  -i search/ \
  -f families/ \
  -p prepared/ \
  -o calibrated/ \
  --reuse size-trial/ \
  --min-taxa 6 \
  --hgt-group Orobanche_alba,Melampyrum_pratense,Pedicularis_kansuensis,Striga_hermonthica=Lindenbergia_luchunensis \
  --hgt-group Cuscuta_campestris=Ipomoea_triloba,Solanum_lycopersicum
```

Each taxon left of `=` is evaluated in turn. Its relatives are the other taxa on the left and all taxa on the right. Every remaining taxon is a distant comparison. Choose these sets carefully. Related species placed in the distant set can produce misleading controls.

Twig uses the strongest unique DIAMOND hits to identify four proteins to track together.

- A focal protein and its reciprocal distant hit. The distant score must exceed the best relative score by at least 10%.
- The best relative hit, scoring at least half as much as the distant hit.
- A different native locus in the focal taxon that matches the relative hit reciprocally. The score from the relative to that second locus must exceed the score from the focal protein to the relative by at least 5%.

Both focal loci need native positions. Twig counts one control per focal locus. A control passes when all four proteins remain together and the group meets `--min-taxa` (default 2). The rule counts biological taxa, pooling haplotypes. It applies a single minimum independently of any group-specific coverage rules used in prepare.

Alternatively, replace the `--hgt-group` lines with `--hgt-cases controls.tsv`. Provide four tab-separated columns named `query`, `distant`, `native` and `relative`. Use the exact protein IDs from `memberships.tsv`. Each query must be unique. Query and native must be distinct proteins from one taxon, with distant and relative from two other taxa. This lets you supply curated controls without GFFs or with multiple assemblies per taxon.

## Interpret the recommendations

Open `recommendations.tsv` first. Twig assigns each baseline family to a training or test set by hashing its ID. It selects each setting on training families and reports held-out results. Ties favor the baseline or the closest tested inflation. The size bins use original protein counts including isoforms. An inflation value applies to the whole graph, so the size-specific recommendations are diagnostics.

- **Cross-clade comparison retention** measures the fraction of controls retained with sufficient taxa. Compare gains and losses against the baseline in `signal.tsv` and inspect individual copy IDs in `case-history.tsv`. Related copies can also arise from paralogy, different evolutionary rates or missing relatives. These tests measure the opportunity to assess HGT in a gene tree. They cannot establish transfer.
- **Neighborhood balance** gives equal weight to keeping conserved pairs together and separating pairs from different duplicated regions. Each informative family has equal weight within each measure. Twig uses unique flanking families within ten annotated genes on either side, permits inversions and requires matching anchors on both sides. It uses the longest protein per native parent within the family. Reciprocal best matches count toward retention. Crossed pairs of two such matches without compatible brackets count toward separation. The labels come from within baseline families, so this score cannot establish whether merging different families was correct.

Check the numbers of informative test families and controls. A high score on very few families may be unstable. In `global.tsv`, look for increases in the largest group, mixed families or losses below the taxon minimum.

## Plan alignment trials

For parents with at least `--large` proteins (default 101), Twig intersects each higher-inflation partition with the original parent. This prevents unrelated families from contributing taxa to a child. A suggestion needs at least two children meeting the taxon minimum, at least 80% of the parent's proteins in eligible children and, where assessed, at least 80% of conserved pairs still together. Set both fractions with `--min-retained`. These are advisory limits for this command only.

Among qualifying splits, Twig minimizes the size of the largest child, then favors higher coverage and lower inflation. `keep_parent` means that no tested split met those criteria. Check the alternatives in `split-options.tsv` before deciding. Small changes in maximum size may have little practical benefit.

`alignment-members.tsv` lists **all** proteins for suggested splits, including rows marked ineligible. The pair of columns `family` and `child` identifies a working group. The optional [alignment guide](align.md#use-calibrated-subgroups-as-alignment-guides) reads this table with its calibration receipt. Continue using the original `memberships.tsv` for prepare and full-family reconciliation. Actual speed and alignment quality require separate alignment trials.

## Reuse and auditing

Keep `results.json`, the per-inflation logs and the partition arrays together. Use `--reuse` with that directory and a fresh output path. Only matching graph, membership, inventory size and MCL version are accepted. Cached assignments are checked against their hashes. New inflation values require the original search files and MCL. Numerical failures reported by MCL can invalidate a partition even with exit status zero. Inspect `rejected` in `results.json`. Exclude failed settings from subsequent grids.

## Worked example from the 15-taxon panel

**What is known here?** We used the observed proteins. We inserted no transfers and assigned no tree discordance a true HGT label. The same DIAMOND search contributes both the graph and the choice of comparisons. Holding out families tests the clustering recommendation on different families, but it provides no independent measure of HGT sensitivity or specificity. A single giant cluster could score perfectly on retention alone. The field names `hgt_retention`, `hgt_tested` and `hgt_at_risk` refer to opportunities for comparison.

The seven settings from 1.1 through 2.5 were evaluated on the same 757,760 proteins. Twig chose 1.1 on the training controls for cross-clade comparison retention. The held-out comparison shows why we keep the baseline available.

| Inflation | Eligible families | Proteins in eligible families | Largest group | Held-out comparisons retained |
|---:|---:|---:|---:|---:|
| 1.1 | 8,804 | 604,965 | 7,197 | 68/75 |
| 1.2 | 11,016 | 553,567 | 3,765 | 60/75 |
| 2.5 | 14,382 | 420,743 | 1,046 | 30/75 |

The lower inflation kept 21 additional comparisons together and lost one across the full set of 158. For this study we would use 1.2 for the main run and inspect those 21 gains at 1.1. The neighborhood score favored 2.5 overall, but applying 2.5 globally would break up many cross-clade comparisons.

Of 901 eligible families with at least 101 proteins, 500 had an alignment split meeting the advisory thresholds. The median reduction in the largest group per proposed split was 53.6%. This measures group size. It does not predict a specific reduction in alignment time.

**Check for conflicting objectives.** In `alignment-groups.tsv`, look at `hgt_tested` and `hgt_at_risk`. Blank means there were no eligible baseline controls to test in a proposed split. Of 17 baseline controls in these 500 families, four would be lost if only the smaller alignments were used. Look up the copy IDs in `case-history.tsv`. The `alignment_check` column distinguishes controls divided between children (`split_across_children`) from those still together in a child that lacks enough taxa (`below_coverage`). These labels are added after the split is chosen. They do not change the ranking.
