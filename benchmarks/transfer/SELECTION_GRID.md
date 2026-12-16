# Can a selection model distinguish alignment error from selection?

This development benchmark uses 384 simulated gene families in two independent batches. Each family has ten gene copies from eight taxa. Two pairs of copies are close paralogs. The simulated histories include sequence fragments, shared and independent insertions and lineage-specific divergence. No call in this experiment is evidence of horizontal transfer in an empirical sample.

## Compare models on frozen inputs

Each family contributes three nucleotide matrices. The oracle pairs codons by simulated ancestry. The primary matrix is the locally filtered alignment. The third matrix combines local expansion of disputed blocks with the existing indel mask. Two families each have two identical matrices. Their identical inputs share a fit within the family. All analyses use the same ten tips and known topology, seven foreground branches and ten background branches. HyPhy estimates branch lengths in each fit.

| Model key | Synonymous rate variation | Error component |
|---|---|---|
| baseline | Off | Off |
| srv | Three site classes | Off |
| error | Off | On |
| both | Three site classes | On |

We reuse 1,150 archived fits and run 3,450 additional fits with HyPhy 2.5.93. Each fit retains two biological rate classes, a 25-point starting grid and zero-length branches. The error component adds a class with a minimum omega of 100 and a maximum mixture weight of 0.01. It is excluded from the biological test of positive selection. Site rate variation here uses ordinary site classes. Branch-site variation is a separate model.

The trial folder is `analysis/selection-model-grid-20261215/`. Its `plan.py` checks the original matrix, tree and baseline paths in `../selection-evidence-review/model-inputs.tsv`. The table `assignments.tsv` maps opaque input tags to their source paths and hashes. The lists `smoke.tsv`, `brain.tsv` and `burg.tsv` assign each new fit once. The latter two lists come from `split.py`. The two compute directories use the same folder name under brain's project analyses and Burg's project runs. On each machine, `fit.sh` records the exact HyPhy invocation and a result checksum for each fit. Burg's `fit.sbatch` invokes the same worker. The development job uses one CPU per fit.

From the editable Twig environment, after retrieving the fit receipts under `fits/`, check progress without calculating statistics from faster-finishing families. Omit `--progress` to run the complete, paired report. An incomplete grid cannot produce the final report.

```bash
trial=analysis/selection-model-grid-20261215
python -m benchmarks.transfer.selection_grid "$trial" --progress
python -m benchmarks.transfer.selection_grid "$trial"
```

* `ledger.tsv` records each validated fit. The audit verifies the output hash, runtime version, topology, tip and site counts, tested branches, fitted distributions and the reported likelihood-ratio statistic against the p-value. A biological class on the boundary can give a zero statistic even when HyPhy retains an earlier constrained fit. These cases are marked separately.
* `family-models.tsv` restores every arm and retains the independent batch name with the family identifier. `summary.tsv` reports nominal calls at p < 0.05, true-alignment overlap, alignment accuracy and ranking of weak positives within matched challenges. The strict controls include the neutral and purifying regimes. Relaxation has its own denominator.
* `transitions.tsv` records gains, losses and paired 95% bootstrap intervals on changes in call fraction. The unit is the family. `by-seed.tsv` reports results by batch. Each held-out cutoff is the fifth-highest negative statistic in the other batch. Strict exceedance permits at most four of 96 training negatives. Always report the observed held-out false calls alongside weak detections. With only two batches this is an exploratory comparison.
* The development target for the masked, expanded input is at most 25 false calls among 192 negatives and retention of at least 23 of the 26 weak positives detected with true homology by the baseline. Inspect the same model's power on the oracle as a separate check.

## Model results on the two development panels

**No method met both screening targets.** The error component sharply reduced false positives. It also suppressed weak positives even when every codon was aligned correctly. Adding site rate variation to the error component left exactly the same false-positive families on each estimated alignment and took about three times as long.

At nominal p < 0.05, all twelve cells below detected all 96 strong positives. Each row contains 128 strict negatives, 64 relaxed negatives and 96 weak positives. Shared weak counts refer to the same 26 families called by baseline BUSTED on true homology. Ranking is the probability that a weak positive has a higher likelihood-ratio statistic than a matched negative, with half credit for ties.

| Alignment | Model | Strict /128 | Relaxed /64 | All false /192 | Weak /96 | Shared weak /26 | Ranking |
|---|---|---:|---:|---:|---:|---:|---:|
| True ancestry | BUSTED | 4 | 2 | 6 | 26 | 26 | 83.2% |
| True ancestry | BUSTED + SRV | 4 | 2 | 6 | 22 | 22 | 81.1% |
| True ancestry | BUSTED-E | 0 | 0 | 0 | 13 | 12 | 83.5% |
| True ancestry | BUSTED-E + SRV | 0 | 0 | 0 | 9 | 9 | 78.8% |
| Primary | BUSTED | 50 | 27 | 77 | 67 | 25 | 69.7% |
| Primary | BUSTED + SRV | 43 | 16 | 59 | 59 | 25 | 68.2% |
| Primary | BUSTED-E | 7 | 1 | 8 | 31 | 17 | 73.2% |
| Primary | BUSTED-E + SRV | 7 | 1 | 8 | 24 | 15 | 72.6% |
| Mask plus expansion | BUSTED | 32 | 19 | 51 | 56 | 23 | 69.7% |
| Mask plus expansion | BUSTED + SRV | 28 | 13 | 41 | 46 | 21 | 70.4% |
| Mask plus expansion | BUSTED-E | 3 | 0 | 3 | 20 | 12 | 75.2% |
| Mask plus expansion | BUSTED-E + SRV | 3 | 0 | 3 | 19 | 12 | 74.0% |

On masked, expanded inputs BUSTED-E eliminated 48 false calls and introduced none. The paired change in false-positive rate was −25.0 percentage points (95% bootstrap interval −31.3 to −19.3). It also lost 36 weak calls, a change of −37.5 points (−46.9 to −28.1). On true homology the reduction from 26 weak positives to 13 confirms a sensitivity cost independent of alignment error. Extra detections on estimated alignments can include artifacts.

### Does the ranking remain useful?

With a cutoff learned only from the other batch, the primary BUSTED-E test called 9/192 negatives and 29/96 weak positives. On the masked, expanded input, standard BUSTED called 9 negatives and 18 weak positives, BUSTED-E called 15 and 32, and BUSTED-E with SRV called 9 and 25. For masked BUSTED-E the negative counts were 4/96 and 11/96. These are realized rates in two batches with the same topology. The cutoffs are too variable to recommend for empirical data.

For prospective testing, prioritize BUSTED-E on the primary matrix with the masked, expanded matrix as a prespecified sensitivity check. Compare weak power at matched specificity. Preserve the baseline comparator and all original alignments. Do not choose a result or a cutoff after seeing a family's p-value.

### Fit audit and cost

All 1,150 archived fits and 3,450 new fits passed final checks. Reusing two identical treatment pairs restored 4,608 family-by-alignment-by-model rows. In the new grid, 360 fits triggered an automatic HyPhy retry after a negative likelihood-ratio statistic. Two required a second retry. Another 14 fits retried in the 384-family column-splitting trial. None of the retried fits produced a significant call. The final audit found no unresolved numerical warnings.

| Host | Matrices per new model | BUSTED + SRV | BUSTED-E | BUSTED-E + SRV |
|---|---:|---:|---:|---:|
| Brain | 638 | 198 s | 116 s | 359 s |
| Burg | 512 | 69 s | 44 s | 127 s |

Times are median wall seconds per single-worker fit, excluding queue time. The same three model variants ran on each matrix on its assigned host. The two hosts had different workloads. The new fits and column trial used 192.52 summed worker-hours. `runtime.tsv` and `optimizer-audit.tsv` record the timing and log checks for this run.

## Inspect homology without using selection results

Run joint codon alignment with `twig align-cds --engine macse`. For a second view, rebuild the remaining protein backbone with MAFFT and add a withheld clade back in one operation. Repeat separately for each of the four clades per family. The placement software sees the supplied CDSs and clade membership. Only the scorer reads simulated site identities. Neither uses HyPhy outcomes.

```bash
bash "$trial/codon.sh" > "$trial/codon.sha256"
python -m benchmarks.transfer.selection_partners "$trial" --place --jobs 2
python -m benchmarks.transfer.selection_partners "$trial"
```

A residue is identified by its input copy and ungapped codon ordinal. A disagreement means two previously paired residues no longer share a column. The add-back score is the fraction of relevant clade experiments with disagreement. The combined ranking weights this fraction and the MACSE indicator equally. A zero score abstains from challenging a pair. The random control matches the original mask's density within family, column occupancy, amino-acid identity and same-clade status.

`budget.tsv` compares error detection at the number of correct pairs lost by the indel mask. Tied scores contribute fractionally at the limit. This is an expected performance comparison using simulated truth, not a deployable threshold. `categories.tsv` separates focal and other insertions, root-site mismatches, inserted-to-ancestral mismatches, internally consistent clades paired to the wrong background, gapless columns and conserved residues. Categories can overlap. The edge category counts the outer five observed codons, which may be fragment ends. `pair-status.tsv` records per-family coverage, errors, and any abstentions. No selection FASTA is modified.

## What disagreement identified

All 384 MACSE comparisons and 1,536 clade placements completed. Four MACSE jobs needed fresh completion receipts after the workflow signature changed during development. A repeat in a separate path reproduced each of those nucleotide alignments byte for byte. All 384 records used the same alignment engine source and executable digests. See `codon-receipts.tsv`.

| Detector | Incorrect pairs found, batch 1 | Correct pairs challenged, batch 1 | Incorrect pairs found, batch 2 | Correct pairs challenged, batch 2 |
|---|---:|---:|---:|---:|
| Indel mask | 29.5% | 14,719 | 27.0% | 14,101 |
| MACSE disagreement | **47.2%** | **10,925** | **44.9%** | **10,438** |
| Withhold and add back one clade | 28.0% | 14,512 | 24.5% | 14,101 |
| Combined ranking | 50.4% | 14,719 | 48.0% | 14,101 |
| Context-matched random control | 3.2% | 14,719 | 3.2% | 14,101 |

Across both batches MACSE challenged 46.5% of the errors where one clade was internally consistent but misplaced, compared with 29.2% for the mask. It also challenged fewer correct pairs between the two paralog lineages (0.74% versus 1.24%). At the outer five observed codons it did worse, challenging 0.61% of correct pairs versus 0.41%. Fragment ends may differ from true gene boundaries. The panels cannot establish performance on missing taxa or experimentally verified transcript ends.

## Can column splitting fix the selection test?

The [development plan](../../docs/plans/selection-alignment-validation.md) requires an observable check before taking action. We recorded a conditional rule in `action-spec.md` after scoring the first batch and before scoring the second. MACSE flagged more wrong pairs while challenging fewer correct ones in both batches. The combined ranking depends on a fractional choice among tied pairs, so we tested only MACSE disagreement as a discrete action.

In each original column, connect codons from the same predefined lineage and codons that MACSE also aligns together. Preserve chains of these connections. Give each disconnected group a separate column. Never join different original columns. The audit checks original codon identity, order and preservation of protected pairs. Known ancestry is used for evaluation only. These tests used four known lineages and one topology.

Run the first command once to produce `separation/inputs/` and `separation/tasks.tsv`. Run the baseline HyPhy worker for every task before using the second command. The Burg run used `separate.sbatch` and `worker.sh`. The `--report` command reads the fit receipts under `separation/fits/`.

```bash
python -m benchmarks.transfer.selection_components "$trial"
python -m benchmarks.transfer.selection_components "$trial" --report
```

The experiment split 3,310 columns across 370 families. This removed 32,268 incorrect and 8,768 correct pairs. All 14 unchanged matrices reproduced their original binary calls when independently refitted. The results below use standard BUSTED at nominal p < 0.05 per family.

| Matrix | Mean codon-pair F1 | False calls /192 | Weak detected /96 | Shared with the 26 baseline weak calls on true alignments |
|---|---:|---:|---:|---:|
| Primary | 95.62% | 77 | 67 | 25 |
| Mask plus expansion | 96.06% | 51 | 56 | 23 |
| Split disconnected groups | 96.14% | 69 | 64 | 25 |

The split improved F1 in 313 families relative to the primary matrix, lowered it in 57 and left 14 unchanged. It eliminated 11 false positives and introduced three. Six of the eight net improvements were in relaxed controls. Strict-null calls fell from 50 to 48 out of 128. Against masking plus expansion, the F1 difference was +0.07 percentage points (paired 95% interval −0.03 to +0.17) and the false-positive rate rose 9.38 points (+3.13 to +15.64). All three matrices detected all 96 strong positives.

Keep this operation experimental. The benefit of identifying disputed homology is larger than the benefit of splitting those columns. See `separation/changes.tsv` for original columns and groups, `cases.tsv` for homology scores, `fits.tsv` for individual tests, and `transitions.tsv` for paired differences.

## Release criteria

These panels share one topology. Use the [prospective validation plan](../../docs/plans/selection-alignment-validation.md) before changing a default. At 500 independent strict nulls, 25 false calls give a Wilson upper 95% limit of 7.28%. At 26 it reaches 7.51% and misses the planned 7.5% ceiling. Keep relaxed and weak-positive panels separate. Measure recipient and native branches independently and check acquisition inference separately from retention. Never tune an alignment by picking the result of a selection test.
