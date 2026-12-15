# A simulation benchmark for family recovery and codon alignment

Use this benchmark to ask three separate questions.

1. Did clustering keep the acquired gene with useful comparison copies?
2. Did the alignment put homologous codons together, and which known sites were lost?
3. When would a similarity screen or a donor-like tree split be misleading?

The answer key comes from explicit simulated events and site histories. The inputs contain no empirical plant sequences. No candidate from an empirical study counts as a known transfer.

For the paired test of codon homology and downstream selection errors, see the [BUSTED model and alignment comparison](SELECTION_GRID.md).

## Reproduce the benchmark

Run from the repository root in the editable Twig Conda environment. The full run needs the usual Twig tools including DIAMOND, MCL, MACSE, MAFFT, trimAl and ToyTree v4. No new Python packages are required. Use a fresh project path.

```bash
conda activate twig
unset PYTHONPATH
python -c "import twig; print(twig.__file__)"
command -v twig
out=analysis/transfer-pilot

bash benchmarks/transfer/run.sh "$out"
WORKERS=4 bash benchmarks/transfer/align.sh "$out" standard
WORKERS=4 bash benchmarks/transfer/align.sh "$out" guided
bash benchmarks/transfer/evaluate.sh "$out"
```

Open `$out/report.html` locally. The report embeds its tables and styles. Machine-readable results are under `$out/scores/`. The scripts check the editable install. The two alignment arms can run independently. After an interrupted alignment repeat the same arm command to resume. After an interrupted pair search rerun the first script with the same output directory. The generator refuses to overwrite data. Check the error and preserve logs if an external tool fails.

The pilot used seed 348721 and 12 independent histories per scenario and rate. For a new seed or a generator-only run, use the following commands in a fresh directory. The full workflow can use those existing data via `run.sh`.

```bash
python -m benchmarks.transfer \
    --output analysis/independent/data \
    --seed 83491 \
    --repeats 12
python -m benchmarks.transfer.check analysis/independent/data
python -m pytest -q tests/test_transfer_benchmark.py
```

Use a positive even repeat count of at least two. Small simulations are useful smoke tests. The full report needs at least one guided family with complete subgroup coverage for the experimental comparison.

## Inputs and answer key

Only `data/inputs/samples.tsv` and the referenced genome, GFF3, CDS and protein files enter Twig. The simulation assigns opaque gene names. `data/dataset.json` pins every file by SHA-256. The checker reconstructs annotated CDS from the mock chromosomes, checks translations and parent assignments, and reconciles histories with surviving tips.

| File under data/truth | Meaning |
|---|---|
| species.nwk | Sixteen tips in four clades, with root age 1 in relative units |
| families.tsv | Per-history seed components, fold, event list, sampled nodes, tree, focal taxon, sister, donor proxy and recipient branch |
| copies.tsv | Lookup by canonical protein ID, including gene, locus, isoform and observation defect |
| sites.jsonl.gz | One protein ID and ordered list of ancestral codon IDs per line. Each ID is local to a history. −1 denotes unrelated inserted material |

Locus A is the ancestral copy, B–H are duplicates and X marks a transferred lineage. The event list is authoritative for transfer timing, losses and unsampled donors. Gene tree lengths measure elapsed time. Sites evolve with rate heterogeneity, so those lengths are unsuitable as expected substitution distances.

Even-numbered replicates form the development half. Odd-numbered replicates form the held-out half. The two halves share a species tree and a global unlabeled search graph. No event labels guide clustering, alignment or tip selection. The scorer selects held-out groups only after calibration. Test histories with one MCL family split into several groups contribute one event to the transfer counts. No fold mixing occurred in this run. Use a fresh seed for confirmation after tuning a method to these results.

## Generating model

The species tree is ((R,S),(D,O)), each letter representing four taxa with two sister pairs. R is the focal clade, S a comparison clade, D the donor clade and O a distant comparison. The simulation rotates focal tips and donor pairs. Root lengths are 110, 165, 240 or 315 codons.

| Histories | Design |
|---|---|
| Vertical, accelerated | Straight inheritance with ordinary evolution or a sixfold terminal rate |
| Sister duplicate | A recent duplication in one focal lineage |
| Hidden paralogy | Ancient duplication with losses retaining the second copy only in one R and one D tip |
| Expansion | Eight old paralogs with scattered losses |
| Terminal, ancestral, ancestral loss | A gain on a terminal branch, a shared gain in a sister pair, or that same gain with one descendant lost |
| Replacement | The focal native copy disappears after a terminal gain |
| Ghost | An unsampled donor diverges before transfer. A close sampled relative provides the comparison |
| Expansion transfer | A terminal gain amid eight old paralogs |

Three rate regimes propose 0.50, 1.15 or 2.15 point mutations per codon per root time unit before rate variation and selection. Transitions receive twice the weight of each transversion. Sites inherit a rate multiplier and an acceptance probability for nonsynonymous changes. Stop-generating changes are rejected. Codon indels occur in branch-specific blocks with new ancestry labels for insertions. Independently, observations can lose the first third, contain an ambiguous codon, or gain unrelated internal or terminal sequence. Some loci have a shorter alternative transcript.

The artificial chromosomes provide consistent coordinates for testing parent linkage. Gene order is simplified and homologs often share neighbors. Do not use it to validate synteny-based HGT inference. The model omits incomplete lineage sorting, recombination, frameshift errors and realistic exon structure. Independent random family ancestors make cross-family merges unusually rare. The high proportion of simulated transfers is deliberate. Predictive values and runtime are specific to this stress test.

## Scoring

- **Search and family assignment.** `search-audit.tsv` records all directed blocks. Checks cover compressed file digests, index ranges and complete self-hits. `by-history.tsv` and `by-inflation.tsv` score each inflation on primary copies with a six-taxon minimum. The context metric requires an acquired copy, sampled donor or proxy, focal native and its sister's native copy, all in one eligible group. The denominator excludes replacements. The similarity screen uses the same precomputed queries across inflation values.
- **Codon placement.** `panel.tsv` links parent groups to histories. `placements.tsv` scores raw and post-filtered alignments. For each group the denominator includes callable homologous pairs across the original CDS of the representatives entering alignment. This penalizes trimming away real sites. Unselected isoforms and lost copies are tracked separately in `retention.tsv`. The scorer verifies pretrim hashes and source coordinates. It projects filtered columns jointly across retained rows and counts ambiguous mappings separately. Precision conditions on mapped pairs. Recall gives no credit for unresolved sites.
- **Where errors arise.** `strata.tsv` divides raw pairs into within-child, between-child and residual comparisons. `group-deltas.tsv` ranks accuracy changes. `paired-deltas.tsv` averages paired differences per independent history and bootstraps histories. Timing sums successful engine elapsed times under concurrent load. It excludes queued time, retries, trimming and filtering.
- **Child-first trial.** `child-first.tsv` tests adding uncertain copies inside subgroups before profile merging. It uses the first 12 fully covered proposals in lexicographic group order and verifies exact preservation of input CDS and internal child columns. This research arm ends at raw alignment. It does not publish a production alignment, tree or default.
- **Tree diagnostics.** `bionj.tsv` stores ToyTree trees, `tree-accuracy.tsv` counts unrooted splits against sampled truth on matching tips, and `tree-screen.tsv` records per-history results. The detector looks for an edge with one or two R tips and D tips alone on one side, with R, S and O on the other. A positive history scores a hit only when an acquired tip is flagged. All negative histories count as controls. The full guided workflow uses ordinary alignments outside proposed groups. BioNJ uses callable nucleotide p-distances with pairwise deletion. Only topology is scored. Some estimated edges have negative lengths. The true-column comparator restores all observable homologous sites, so differences also reflect filtering. This diagnostic says nothing about AleRax accuracy or the identity of real donors.

## Independent repeat

To compare a second clean search under identical settings, use a separate output path. The comparator checks the score and multiplicity of every hit, ignoring row order and gzip metadata. It compares partition member sets independently of group names.

```bash
(
    cd "$out"
    twig diamond-pw \
        -i data/inputs/samples.tsv \
        -o repeated-search/ \
        -j 4 \
        -t 1
    twig families \
        -i repeated-search/ \
        -o repeated-families/ \
        --threads 4
)
python -m benchmarks.transfer.repeat "$out"
```

## Refinement trial

This follow-up separates profile merging from the effects of trimming, representative choice, MACSE enrichment and site filtering. Set `original` to a complete first benchmark including its training inputs and scored BioNJ trees. Use fresh output directories.

```bash
original=analysis/transfer-benchmark-20261213
trial=analysis/refinement
fresh=$trial/fresh

python -m benchmarks.transfer \
    --output "$fresh/data" \
    --seed 83491 \
    --repeats 8
bash benchmarks/transfer/run.sh "$fresh"

python -m benchmarks.transfer.mergers "$original" train --workers 5
python -m benchmarks.transfer.routing "$original" "$trial/policy.json" --fit
python -m benchmarks.transfer.routing "$original" "$trial/within.json" --feature within --fit

python -m benchmarks.transfer.mergers "$fresh" test --workers 3
python -m benchmarks.transfer.routing "$fresh" "$trial/policy.json"
python -m benchmarks.transfer.routing "$fresh" "$trial/within.json" --feature within
bash benchmarks/transfer/confirm.sh "$fresh" standard
bash benchmarks/transfer/confirm.sh "$fresh" guided
python -m benchmarks.transfer.placement "$fresh" --confirm
```

Use `merges-train/` under the original project and `merges-test/` under the fresh project. The protein-only comparison uses the generator's first transcript per locus and exact codon ancestry. All merges must preserve each child alignment. Standard aligns all proteins jointly with MAFFT auto. Current uses the existing MAFFT merge. Global and local request global and local pairwise scoring during the merge. Consensus aligns one consensus per child and restores the original columns. All alternatives retain the complete parent. Runtime includes the cost of forming child alignments. Results are means over groups, with paired differences bootstrapped over independent histories.

The router is experimental and outside the Twig CLI. The first feature counts distinct four-residue words shared between subgroups. The second pools within-subgroup word-set intersections using twice their sum divided by summed pair sizes. Unknown residues are skipped. Each threshold is fitted on development data only. It needs eight independent histories, mean loss at most 0.25 percentage points, a one-sided bootstrap upper bound of 0.5 points, worst group loss of at most one point and a positive time saving. The selected threshold maximizes aggregate time saved among passing thresholds. The prediction is a replay of measured arms plus feature cost. The two `confirm.sh` calls run the selected groups through the real hybrid workflow. Inspect `scores/placements-confirmation.tsv` and `scores/retention-confirmation.tsv` separately from the isolated test.

### Reconciliation controls

```bash
python -m benchmarks.transfer.stress "$trial/stress"
python -m benchmarks.transfer.reconcile "$original" "$fresh" "$trial/rec"
python -m benchmarks.transfer.reconcile "$original" "$fresh" "$trial/controls" \
    --stress "$trial/stress"
```

The two generated `inputs/` directories are portable. Run `bash /path/to/benchmarks/transfer/alerax.sh /absolute/path/to/alerax` from the first input directory on a host with MPI and AleRax. From the second input directory, supply a second argument pointing to the first run's `fit/model_parameters/per_species_rates.tsv`. Keep each run's `test/reconciliations/all/` under that exact relative path in `results.tar.gz` beside its corresponding local `key.tsv`. For example, when running locally from either input directory use `tar -czf ../results.tar.gz test/reconciliations/all test/model_parameters/per_species_rates.tsv test/per_fam_likelihoods.tsv`.

```bash
python -m benchmarks.transfer.events "$original" "$fresh" "$trial/rec"
python -m benchmarks.transfer.events "$original" "$fresh" "$trial/controls" \
    --stress "$trial/stress"
```

The fit uses the original development genealogies. Each test supplies a single unrooted topology, with branch lengths reset to one, and 50 reconciliation draws. There is no bootstrap distribution. We fixed the species tree, used uniform root weighting, GLOBAL parameters and the PARENTS constraint. Trees containing multifurcations are reported in `omitted.tsv`. These tables distinguish branch and descendant-set recovery. An event gets at most one vote per draw for each combination of recipient branch and surviving descendants. Each score is the largest count for a single combination. Controls count any qualifying combination in the focal R clade. The `copy` score permits a different R branch, while `exact` requires the true recipient branch. Neither requires the exact donor. Support fractions are conditional on this model and topology.

The extra negative-control panel uses one sampled lineage per species. Waiting times within each ancestral population follow a constant-size coalescent in relative tree-time units. Half the loci switch to an independent genealogy at the second block, a stylized recombination control. Both genealogies and the resulting BioNJ tree using true site ancestry are archived. Reconciliation compares the first true block tree with the inferred combined tree. The mock chromosomes have shuffled and reversed gene blocks and three coding exons on either strand. The separate single-base-deletion challenge has exact coordinates and does not enter these trees. These controls do not represent calibrated plant population sizes or real domain architectures.

### Domain-order challenge

Run `python -m benchmarks.transfer.order "$trial/stress" "$trial/order"` on the negative controls. This selects the 24 loci with matching block genealogies and swaps the two blocks in one rotating R tip. The two blocks model domains by their order only. The paired control retains the original order. Each run saves the DNA, site paths and MAFFT protein alignment. The score uses only pairs involving the altered tip. With unique site IDs per sequence, the length of the longest increasing path through shared sites gives an upper bound on homologous pairs recoverable in one collinear alignment. The aggregate bound is pairwise and may be unattainable for a multiple alignment. This test does not simulate folding, domain function or rearrangement frequencies.
