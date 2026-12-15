# Testing Twig's post-alignment choices with known gene trees

This experiment uses the existing synthetic transfer benchmark's standard run. It tests 225 eligible groups from 198 previously simulated test histories, with 108 retained transfer lineages. The original histories have been examined before. This is exploratory development evidence. An independent seed is needed to validate a policy chosen here.

## Comparison

Use the same retained transcripts in the same order for three nucleotide alignments per group.

- **Standard** uses the completed Twig post-filter receipt.
- **Before post** uses the archived align-cds rows before edge or internal filtering.
- **Known ancestry** places the original observed codons by their simulated site IDs and omits unrelated inserts. This reference also restores homologous material removed in pre-trimming. It cannot guarantee a correct ML estimate on finite sequences.

Score each pair of aligned callable codons against the known origins. Count a true pair only when the two site IDs match in the same simulated history. Gaps, ambiguous bases and frame markers do not supply callable codons. Check the acquired lineage's local attachment by requiring all identifiable unrooted splits incident on its attachment point, including the descendant grouping for multiple transferred tips. This is a local topology check. No AleRax call, transfer direction or branch timing is implied.

We compared the final number of A/C/G/T bases to the number on the same rows immediately after edge trimming. Where at most half remained, we also inferred a matched edge-only tree. We reran align-post with --skip-trimal, including overlap checks and final masking. For three groups with extra copies, we fitted the expanded trees, then scored the tree induced on the baseline tips. We applied the existing calibration score with a shared-codon weight of 0.5 globally and separately by group. We required six represented taxa and scored placement and occupancy on the original input taxon roster. We inferred trees for the additional seven skip-trimAl exports preferred by that score. Selection never reads the simulated genealogy or site IDs.

The report compares two retrospective policies. Targeted retry considers the alternative only for the groups losing at least half the callable bases. Per-group score compares the two post-filter settings for every group. The extra calls cost one additional post-filter pass per attempted group. Neither approach repeats the alignment itself. Differences are equally weighted per MCL group with paired 95% intervals from 5,000 bootstrap resamples of the original histories, keeping groups split from one history together.

## Reproduce

Run from an editable Twig Conda checkout with the original standard benchmark results available. The test used IQ-TREE 2.4.0 with a checked binary digest on both hosts, GTR+G4, one thread, seed 91357 and bootstrap disabled. The run distributed comparison and expanded tree jobs to brain. These instructions also work locally with fewer workers. The synthetic comparison handoffs are isolated from all production review decisions.

```bash
A=analysis/transfer-benchmark-20261213
D=analysis/new-ml-trial
mkdir "$D"
IQ="$HOME/miniconda3/envs/csubst/bin/iqtree2"
infer() {
    twig tree-infer \
        -i "$1" \
        -o "$2" \
        --iqtree "$IQ" \
        --bootstrap 0 \
        --threads 1 \
        --workers 4 \
        --seed 91357
}
infer "$A/standard/" "$D/post/"
python -m benchmarks.transfer.ml_trial "$A" "$D"
python -m benchmarks.transfer.ml_score columns "$A" "$D"
infer "$D/comparisons/" "$D/ml/"
python -m benchmarks.transfer.ml_replay "$A" "$D"
python -m benchmarks.transfer.ml_trial "$A" "$D" --extras
infer "$D/additional/" "$D/extended/"
python -m benchmarks.transfer.ml_trial "$A" "$D" --ranked
infer "$D/selected/" "$D/ranked/"
python -m benchmarks.transfer.ml_score trees "$A" "$D"
python -m benchmarks.transfer.ml_report "$D"
```

Use index.html for a paired plot, alignments.tsv for codon scores, ranks.tsv for actual profile choices, trees-comparison.tsv for all fitted trees and policies.tsv for the per-group replay. The handoff IDs are local to each folder. Resolve them with design.tsv, extra.tsv and ranked.tsv. The fixed panel and its six-taxon rule are benchmark assumptions.

## Next validation

Freeze these policies before generating new histories. Vary indel rates, unrelated inserts, fragments, frameshift errors, missing taxa, paralog counts and divergence independently. Include multi-domain and rearranged families where retaining additional material may amplify alignment error. Evaluate errors per affected tip, false grouping of paralogs, incorrect highly supported splits and HGT placement under bootstrap uncertainty. Report failed groups and copy loss before comparing topology on matched tips.
