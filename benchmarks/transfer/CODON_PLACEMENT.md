# Codon placement and selection tests

**Recommendation.** Use `local-realign` to inspect disputed placements and
`selection-mask` to check the sensitivity of a selection claim. A high
overall alignment score still allows local misplacements that influence
branch-site tests. The primary alignment and scientific defaults are unchanged.

## Design

We reused the [64-family holdout](SELECTION_HOLDOUT.md) without replacing
any alignments and independently generated 64 families with seed 756214103.
The second panel has weaker relaxation (K = 0.65 instead of 0.2) and a
weaker positive class (ω = 2 instead of 5 on 20% of foreground branch-sites).
Each panel contains 32 unchanged, 16 relaxed and 16 positive families.
Both have inherited duplications, indels, independent insertions at shared
breakpoints and truncated transcripts. The same ten tips and true gene
topology enter every comparison. All decisions use alignment evidence alone.
Only the benchmark evaluator and the matched controls can see site ancestry.

[Three optional previews](../../docs/align.md#test-sensitivity-to-codon-placement)
start from the same adaptive post-filtered matrix. Confidence masks individual
codons when a majority of three to five other taxa disagree on their placement.
Realignment progressively merges local codon profiles using whole-family
protein similarity and retains changes only when they agree better with
pairwise codon alignments. Selection masking applies the same realignment,
then omits columns with residual conflicts. All comparisons include unchanged
families. If two methods produce identical labeled matrices, they use one fit.

## Alignment results

F1 averages each family's harmonic mean of precision and recall for ancestral
codon pairs. Masked codons are missing. Incorrect pairs count placements of
codons with different ancestral positions in the same column. Each panel's
64 families are the units of replication.

| Panel | Preview | Precision | Recall | F1 | Incorrect pairs | Improved / worse / tied |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Original | Adaptive | 95.47% | 95.16% | 95.30% | 15,666 | baseline |
| Original | Confidence | 95.86% | 94.97% | 95.40% | 14,103 | 17 / 7 / 40 |
| Original | Realign | 95.70% | 95.20% | 95.44% | 14,783 | 14 / 1 / 49 |
| Original | Selection mask | 96.01% | 94.71% | 95.34% | 13,520 | 15 / 10 / 39 |
| Weaker | Adaptive | 95.74% | 95.53% | 95.62% | 14,785 | baseline |
| Weaker | Confidence | 96.09% | 95.40% | 95.73% | 13,425 | 19 / 5 / 40 |
| Weaker | Realign | 96.08% | 95.63% | 95.84% | 13,534 | 17 / 1 / 46 |
| Weaker | Selection mask | 96.37% | 95.21% | 95.78% | 12,400 | 17 / 7 / 40 |

Realignment preserved every ungapped sequence and gained 0.135 and 0.221
percentage points of F1 respectively. Paired family bootstrap intervals
(5,000 resamples) were 0.054–0.231 and 0.106–0.354 percentage points.
On the weaker panel, masking removed 2,385 incorrect pairings at a net
cost of 1,125 true pairs. Realignment recovered 323 true pairs while
removing 1,251 incorrect ones.

## HyPhy results

The threshold is p < 0.05 per family. BUSTED tests for episodic positive
selection. Its false positives include relaxed families, which have no
positive class. RELAX counts relaxation only when K < 1. The final column
also counts significant changes toward intensification under the null.

| Panel | Method | BUSTED false positives | BUSTED power | RELAX false relaxation | RELAX power | RELAX either direction under null |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Original | True | 0/48 | 16/16 | 2/32 | 16/16 | 3/32 |
| Original | Adaptive | 10/48 | 16/16 | 0/32 | 16/16 | 2/32 |
| Original | Confidence | 10/48 | 16/16 | 0/32 | 16/16 | 3/32 |
| Original | Realign | 10/48 | 16/16 | 0/32 | 16/16 | 3/32 |
| Original | Selection mask | 9/48 | 16/16 | 0/32 | 16/16 | 3/32 |
| Weaker | True | 1/48 | 2/16 | 1/32 | 8/16 | 2/32 |
| Weaker | Adaptive | 13/48 | 9/16 | 3/32 | 8/16 | 5/32 |
| Weaker | Confidence | 9/48 | 9/16 | 2/32 | 7/16 | 4/32 |
| Weaker | Realign | 7/48 | 8/16 | 2/32 | 6/16 | 4/32 |
| Weaker | Selection mask | 6/48 | 8/16 | 2/32 | 7/16 | 4/32 |

On the original panel only S001 lost a BUSTED false positive with selection
masking. On the independent panel selection masking prevented seven false
positives without adding any. It also lost one detection each for genuine
positive selection (S003) and relaxation (S025). The 95% Wilson intervals
for 6/48 and 8/16 are 5.9–24.7% and 28.0–72.0%. These are small, paired
panels with one topology. The weaker panel also has different indels and
substitutions, so the difference between panels cannot be attributed solely
to selection strength.

### Why higher apparent power can mislead

In an additional diagnostic, we returned precisely the retained codons to
their true positions without changing any ungapped sequence. On the weaker
panel both the adaptive and selection-mask controls gave 1/48 false positives
and 2/16 detections. Only S039 and S043 remained positive in the selection-mask
control. The other six positives were simulated with genuine selection, but
their significance depended on the estimated placement. The matched control
does not prove that these genes lack selection. It shows why raw detection
rate at different false-positive rates is a poor basis for choosing a filter.

## Audit trail

The run folder is `analysis/selection-local-20261214/`. Each of
`original/` and `independent/` has alignment and HyPhy tables with
`-summary.tsv` and `-families.tsv` suffixes. Positive changes in the
`adaptive_change` column mean a newly significant directional call.
`matched-comparison.tsv` links the weak-panel control results to the
original calls. The replay directories contain the review-compatible
mask intervals and the primary coordinate of every output codon per copy.
The replay reproduced all submitted matrices and deduplication assignments.

HyPhy 2.5.93 ran on brain with one CPU per fit, two rate classes, a grid
of 25, minimal RELAX and BUSTED without synonymous rate variation. The
original control fits were reused. The two panels account for 1,120
evaluations, 677 distinct main fits, and 84 additional matched BUSTED
fits. Of 453 new main fits, 15 RELAX fits needed the same
[ancestral reporting workaround](SELECTION_HOLDOUT.md#execution-and-numerical-limitations)
as before. Each has a retry log and digest. Numerical variation near a
threshold remains possible. No new software was installed.

The simulation and scoring entry points are `selection_panel` (with
`--weak` for the second panel), `selection_align`, `selection_results`,
`selection_trials` (use `--controls` for the weak baseline) and
`selection_comparison` (use `--hyphy` after fitting). The control entry
points are `selection_control` and `selection_rematch`. Batch manifests
are in `tasks.tsv` and `ledger.json`. The archived `run.sh` uses the previous
benchmark's verified HyPhy installation and isolated reporting fallback.
