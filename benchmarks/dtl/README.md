# Does fitting more families help identify individual transfers?

The benchmark uses anonymous gene trees with known histories. It tests AleRax v1.5.0 independently of Twig's search, clustering and alignment steps. No empirical discordant trees are treated as known transfers. The [AleRax paper](https://academic.oup.com/bioinformatics/article/40/4/btae162/7633408) describes the underlying reconciliation model.

## Design

Use 16 tips on a balanced species tree. Every family begins at its root. On a branch, draw duplication, loss, transfer or speciation with weights D, L, T and 1 divided by their sum. On a terminal branch the last outcome emits a tip. Duplication continues both copies on the same branch. Transfer continues one there and the other on a uniformly chosen branch outside the donor and its ancestors (PARENTS). Descendant destinations are allowed. These weights apply to undated branches and have no units of millions of years.

| Panel | Background D, L | R clade D, L | Shared T | Held-out families |
|---|---|---|---|---:|
| U · uniform | .025, .065 | .025, .065 | .015 | 400 |
| H · heterogeneous | .025, .065 | .075, .16 | .015 | 400 |
| L · rare | .025, .065 | .075, .16 | .0015 | 800 |

Generate three independent 5,000-family streams per panel. Each fit uses the first 100, 250, 500, 1,000, 2,500 or 5,000 retained families of its stream. Reject histories spanning fewer than three species. This conditioning can bias rates. Strip the root and lengths and randomize tip identifiers and child order. Fit GLOBAL (three parameters) and a prespecified shift at Anc18 (R clade, five parameters, shared T). The R grouping is known in advance. Under H and L, a pooled D or L has no single true value, so only its T error is reported. We use a descriptive accuracy target of at most 10% relative error in every estimable rate across the three fits and larger sizes. Three repeats bound the evidence for any cutoff.

Score every fit on the same independent panel for that scenario. Use 100 draws per tree, common seed 123 and four MPI ranks. Also score the true generating rates under two seeds (123 and 321). During evaluation, the v1.5.0 fixed-rate checkpoint adapter copies only the held-out topology summaries, sets the frozen rate vector, and validates the resulting rates on all named branches. No held-out optimization is permitted. It requires this specific checkpoint format. Temporary per-draw XML is checked and condensed into counts. The fits, compact JSON, inputs, logs and seeds allow replay.

A true event must have at least one surviving transferred descendant. Match the recipient branch **and** full set of surviving descendant aliases, regardless of donor identity or survival. One vote per unique event in each sampled reconciliation. A mismatched branch is a false call and a missed true event, even if the copy is correct. Negative families have no surviving transfers. Cutoffs of 50, 80 and 95 votes measure review tradeoffs. These frequencies describe conditional support from sampled reconciliations. They cannot independently validate a historical acquisition.

The stress panel reuses the H histories with one random nearest-neighbor interchange per unrooted gene tree, verified by symmetric split distance two. Another 300 trees have only incomplete lineage sorting, from the independent coalescent generator in the first benchmark (150 each at scales .14 and .4). Evaluate these with known H rates and the first H training stream at 100 and 5,000 families. These are deliberate model violations. Their frequency and severity do not estimate an empirical error rate. The experiment omits gene tree distributions, family discovery errors, uncertainty in species trees and dates, and genome evidence.

## Reproduce

Run the generators from the repository with editable Twig and ToyTree v4 in the active Conda environment. The truth records stay outside inputs. Use a fresh path. Only generated input files and the standalone AleRax runners are needed on the compute host.

```bash
D=analysis/new-dtl-run
python -m benchmarks.dtl.simulate "$D"
python -m benchmarks.dtl.simulate "$D" --rare-only
python -m benchmarks.dtl.controls "$D"
```

From the generated inputs directory with fit.sh, grid.sh, evaluate.py, score-grid.sh and rare.sh on that host, run the following. Adjust concurrency to local resources and set SCRATCH to a writable directory with space for temporary reconciliations.

```bash
export ALERAX=/absolute/path/to/alerax
export SCRATCH=/dev/shm
PARALLEL=6 NP=6 bash grid.sh
PARALLEL=10 bash score-grid.sh
python3 evaluate.py Z0-700 init
for rate in H-oracle H1-100-C H1-100-G H1-5000-C H1-5000-G
do
    python3 evaluate.py Z0-700 "$rate"
done
PARALLEL=12 bash rare.sh
```

Collect scores/*.json and fit/*/model_parameters/per_species_rates.tsv under the corresponding subdirectories of $D. Then run from the repo.

```bash
python -m benchmarks.dtl.report "$D"
python -m benchmarks.dtl.dashboard "$D"
```

Open index.html. The tables include per-fit estimates in rates.tsv, conditional support thresholds and likelihood sums in heldout.tsv, paired first-repeat intersections in stability.tsv, and mean held-out performance and worst observed rate errors in summary.tsv. In candidates.tsv each row is a true or nominated recipient and copy set at 80 votes. G and C columns list vote counts in repeat order. The JSON files also retain votes below the cutoff. The same held-out families are reused, so do not pool repeats as independent observations.
