# Can insertion recovery distort selection tests?

The [previous paralog trial](PARALOG_PREVIEW.md) found errors in restored
codons even when the tree stayed the same. Here we fix the tree topology
and compare selection tests across five alignments of the same sequences.
The true alignment controls for statistical errors that would occur even
with perfect positional homology. No simulation labels enter Twig.

## Independent panel

Seed 484329171 generated 64 independent families. Each starts with 132
sense codons and has ten copies in eight taxa. Two species inherit both
copies of an ancestral duplication. The seven test branches comprise the
four-tip foreground clade and its stem. The duplication is in the
background. Branch durations vary uniformly from 0.31 to 0.58 in simulator
units. The codon process proposes single-base changes with a twofold
transition bias and excludes stops. Each branch and site draws its own
rate class with probabilities 0.8 and 0.2.

| Regime | Families | Background ω | Test ω | Interpretation |
| --- | ---: | --- | --- | --- |
| Unchanged | 32 | 0.08, 1 | 0.08, 1 | Both null strata share these parameters |
| Relaxed | 16 | 0.08, 1 | 0.08 raised to 0.2, 1 | K = 0.2 without positive selection |
| Positive | 16 | 0.08, 1 | 0.08, 5 | Episodic positive selection |

Every family contains inherited insertions and can experience deletions.
Half have three truncated tips. Half have two independent four-codon
insertions at the same breakpoint on different foreground branches.
These challenges are balanced and crossed within each regime. Distinct
site labels distinguish unrelated insertions even if their codons match.

## How to read the comparison

All four estimated alignments start from the same Twig MAFFT protein
alignment, codon projection and adaptive post-filter with a six-taxon
requirement. Each preview reverts to its primary alignment if no edit
qualifies. All ten tips were retained in every arm. We did not tune
cutoffs on this panel. The new [connected insertion preview](../../docs/align.md#preview-insertions-divergent-blocks-and-individual-copy-masks)
requires a path of within-insertion sequence matches linking all carriers
in addition to the previous flank and paralog checks.

For each family, precision measures the fraction of aligned codon pairs
that share the same ancestral site. Recall measures the fraction of all
true pairs recovered. We average the harmonic mean of precision and
recall over families. Counts below pool pairs across families. Several
pairs can come from one column, so these counts are neither substitution
counts nor independent replicates.

| Alignment | Pair F1 | True insertion pairs / 3,045 | All false pairs | False pairs with different amino acids |
| --- | ---: | ---: | ---: | ---: |
| Known alignment | 100.000% | 3,045 | 0 | 0 |
| Adaptive | 95.301% | 1,071 | 15,666 | 13,167 |
| Insertions | 95.375% | 1,744 | 15,974 | 13,447 |
| Paralog insertions | 95.409% | 1,963 | 15,990 | 13,455 |
| Connected insertions | 95.427% | 1,815 | 15,666 | 13,167 |

Compared with paralog insertions, the connectivity check improved 20
families, worsened two and left 42 unchanged. The mean F1 gain was
0.0178 percentage points (95% paired family bootstrap interval 0.0105 to
0.0258, 5,000 resamples). It avoided 324 false pairs at the cost of 180
true pairs. Of these, 288 and 15 respectively showed amino acid differences.
Compared with adaptive filtering it added 830 true pairs and no false
pairs in this panel. Requiring similarity can preferentially remove
genuine divergent sites. The remaining errors in the common alignment
are much more numerous than the errors fixed by this check.

## HyPhy design

HyPhy 2.5.93 refits branch lengths on a fixed true topology. Every fit
uses one thread, two rate categories and a grid size of 25. The
[RELAX](https://hyphy.org/methods/relax/) Minimal test compares Test and
Reference. A relaxation call requires p < 0.05 and K < 1. The result table
also reports significance in either direction. We omit the positive regime
from RELAX because its generating distribution does not follow a common
K transformation. [BUSTED](https://hyphy.org/methods/busted/) tests the
foreground with synonymous rate variation disabled. Its false positives
include both unchanged and relaxed genes, neither of which has ω > 1.
These are per-family tests without correction for multiple comparisons.
Identical labeled matrices in a family share a fit. Results across arms
are paired. Wilson intervals in the summary describe each rate separately.

## Results

| Alignment | BUSTED false positives | BUSTED power | RELAX false relaxation | RELAX power | RELAX any null rejection |
| --- | ---: | ---: | ---: | ---: | ---: |
| Known alignment | 0/48 | 16/16 | 2/32 | 16/16 | 3/32 |
| Adaptive | 10/48 | 16/16 | 0/32 | 16/16 | 2/32 |
| Insertions | 11/48 | 16/16 | 0/32 | 16/16 | 1/32 |
| Paralog insertions | 11/48 | 16/16 | 0/32 | 16/16 | 0/32 |
| Connected insertions | 10/48 | 16/16 | 0/32 | 16/16 | 1/32 |
| Adaptive codons at true positions | 0/48 | 16/16 | — | — | — |

The adaptive and connected arms had the same ten BUSTED false positives.
Six occurred among the 32 unchanged families and four among the 16
relaxed families. The other two previews also called S062. Its BUSTED
p-value went from 0.159 with adaptive filtering to 0.036 with either
original insertion preview and 0.160 with connected insertions. S062
lost a small amount of overall F1 with the extra check. Whole-family
accuracy can miss a small region that affects selection inference.

After observing the excess calls, we ran a diagnostic on all 64 families.
We took every codon retained in each adaptive sequence and put it back
in its true ancestral column. Every ungapped sequence was identical
before and after this operation. Changing placement alone eliminated all
ten false positives and retained all 16 positive calls. This control
requires simulation truth. The next priority is identifying bad regions
already present in the common alignment, including regions near indels
and fragment ends. The new insertion preview cannot repair such regions.

| Generating parameter | Truth | Known alignment | Adaptive | Insertions | Paralog | Connected |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RELAX K, unchanged | 1 | 0.988 | 1.048 | 1.051 | 1.021 | 1.022 |
| RELAX K, relaxation | 0.2 | 0.181 | 0.191 | 0.201 | 0.217 | 0.213 |
| BUSTED mean test ω, unchanged | 0.264 | 0.269 | 0.355 | 0.339 | 0.339 | 0.336 |
| BUSTED mean test ω, relaxation | 0.683 | 0.776 | 1.055 | 1.037 | 1.038 | 0.992 |
| BUSTED mean test ω, positive | 1.064 | 0.972 | 1.106 | 1.111 | 1.111 | 1.111 |

Entries are family medians of fitted K or the probability-weighted mean
of the fitted test ω classes. Inference uses the likelihood ratio test.
The BUSTED weighted mean alone is not a test of selection.

Power saturated with these large effects. For 16/16 the 95% Wilson
interval is 80.6–100%. For 10/48 it is 11.7–34.3%, and for 0/48 it is
0–7.4%. This design cannot establish equivalence or provide a false
positive rate for a real study. It tests one tree, short genes, and a
known foreground. The next validation should include weaker effects and
larger null panels with independently inferred topologies.

## Execution and numerical limitations

The main comparison comprised 560 paired evaluations from 425 distinct
fits. Sixteen ran locally and the remaining 409 ran on brain. The Burg
array was withdrawn while pending. An additional 64 fits on brain
tested placement with retention fixed. Twig defaults stayed unchanged.

In 11 RELAX fits across five families, stock HyPhy failed at ancestral
substitution reporting after fitting the alternative. The isolated
retry omitted only the loop calling `ancestral.build` in RELAX.bf
(2.5.93, lines 1243–1247). The likelihood models, test, categories and
grid stayed unchanged. No installed analysis file was edited. All ten
successful control fits repeated with that change retained the same
significance and directional decisions. Estimates varied between runs.
For example, the S020 paralog preview p-value changed from 0.135 to
0.506. We kept stock fits whenever available. For the estimated
alignments, excluding every family that needed a retry leaves 12/12
relaxed cases detected and 0/31 false relaxation calls in each arm.

In the archived run, `retry/change.diff` records the five omitted lines,
`retry-checks.tsv` compares the ten controls, and `brain/results/`
preserves failed logs alongside the successful stock fits. The original
batch exited nonzero. The remaining 66 jobs ran under `brain/unstarted/`
and the 11 retries plus ten checks under `brain/retry/`. Inspect
`host` in the per-family table for the actual source. Use
`selection_calls "$out" --remote "$out/brain"` with the archived
batch layout. A fresh stock run may encounter the same HyPhy error.

## Reproduction

Use an empty output path, the editable Twig Conda installation, MAFFT,
trimAl and HyPhy 2.5.93. This example runs the fits locally.

```bash
out=analysis/selection-replication
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m benchmarks.transfer.selection_panel "$out" \
  --seed 484329171
python -m benchmarks.transfer.selection_align "$out" \
  --workers 5
python -m benchmarks.transfer.selection_results "$out"
python -m benchmarks.transfer.selection_hyphy "$out" oracle \
  --workers 6
python -m benchmarks.transfer.selection_hyphy "$out" estimates \
  --workers 6
python -m benchmarks.transfer.selection_calls "$out"
python -m benchmarks.transfer.selection_control "$out" \
  --inputs
python -m benchmarks.transfer.selection_control "$out" \
  --workers 6
```

Read `alignment-families.tsv` for ancestral pair counts and
`alignment-summary.tsv` for estimates by challenge and regime.
Each family directory contains the simulated history, retained
sequences, per-mode audit and `arms.json` ledger. The HyPhy table
`hyphy-families.tsv` links each result to its matrix, input family,
method and result digest. A change of +1 means a call made only in the
candidate arm, −1 a call lost relative to the named comparator.
`hyphy-summary.tsv` reports rates, Wilson intervals, median estimates,
absolute errors and paired changes. The supplementary BUSTED control
has its own `matched-control.tsv` and `matched-summary.tsv`.
