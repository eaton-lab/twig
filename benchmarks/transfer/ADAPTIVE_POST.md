# Family-specific post-filtering on unseen simulated histories

## Question and decision rule

Can a second post-filter pass improve alignments and trees when ordinary
filtering removes most of the useful sequence? We fixed the 50/50 score
from the [exploratory trial](ML_TRIAL.md) before evaluating a fresh seed.
Every eligible group gets both passes. The configured pass uses automated1.
The other skips trimAl and retains edge, overlap and masking checks.
Taxon coverage takes priority. Each remaining score averages the fraction of
the maximum supported codons and the occupied fraction of original taxon
cells. The configured pass wins ties. No genealogy or site labels enter this
choice. The half-loss warning has no effect on eligibility or scoring.

## Results

Seed 5092381 generated 132 histories and 5,051 proteins across 16 simulated
taxa. The benchmark used 75 MCL groups from the 66 held-out histories across
11 scenarios and three divergence/indel regimes. This is a new draw from the
same simulator. Generalization to real assemblies remains open.

| Measure | Configured | Adaptive |
| --- | ---: | ---: |
| Mean codon pair precision | 96.54% | 96.34% |
| Mean codon pair recall | 85.41% | 94.34% |
| Mean codon pair F1 | 88.72% | 95.30% |
| Mean true unrooted splits recovered | 97.24% | 98.59% |
| Exact topologies | 54/75 | 57/75 |
| Split recovery in 13 groups with over 40 shared tips | 90.35% | 98.18% |
| Split recovery in eight groups losing at least half of callable bases | 86.09% | 98.49% |
| Correct attachment of simulated acquired lineage | 31/36 | 32/36 |

Both policies retained 2,335 copies including 42 acquired copies. All 15
groups switching to skip-trimAl improved codon F1. Nine recovered more true
splits and none recovered fewer. The mean gain was 1.36 percentage points
(paired 95% bootstrap interval 0.39–2.69, resampling 66 histories 5,000 times).
Eight of the nine improvements came from groups with the half-loss warning.
In OG12, retaining 1,860 nucleotide columns instead of 69 recovered 113 of
115 true splits, up from 69. In OG22 the local placement of the acquired
lineage became correct. The comparison scores undirected attachment on
shared tips. It cannot establish transfer direction, event counts or rates.

The codon denominator includes the original callable ancestral pairs from
copies entering post-filtering. Each group's metrics receive equal weight.
We checked matching alignment and tree hashes. Changed exports received
fresh IQ-TREE 2.4.0 fits with GTR+G4, one thread, seed 91357 and bootstrap
disabled. Unchanged exports reused the corresponding tree. The tree score
uses ToyTree on identical tip sets.

## Stress test and recommendation

A separate 18-case test starts at known aligned columns, removes four of
16 taxa, shortens three rows, marks a disrupted codon with a MACSE frame
marker, and inserts 18 unrelated codons in the same columns in 3, 6 or 9
of the remaining 12 rows. This isolates post-filter behavior. The marker
tests masking and retention of its row, without testing frame discovery.

| Unrelated rows | True pairs, configured → adaptive | False pairs, configured → adaptive |
| --- | ---: | ---: |
| 3/12 | 63,142 → 63,142 | 0 → 0 |
| 6/12 | 64,812 → 65,240 | 810 → 1,620 |
| 9/12 | 63,384 → 63,790 | 3,888 → 3,888 |

Both passes retained the marked row in all 18 cases. No scored pairs had
uncertain projections. When half the taxa share a spurious block, the
occupancy rule can reward a false alignment. In the main panel the count
of retained codons of unrelated origin also increased from 26 to 466.
Keep the option experimental. Next test a targeted second pass after
severe loss and an independent local protein similarity check for rescued
blocks. Validate on another seed before choosing a threshold.

## Reproduction

Run from an editable Conda checkout with PYTHONPATH unset. The commands
below consolidate the tree batches into a single handoff for changed inputs.
Use a fresh output directory. Check for failures before proceeding.

```bash
X=analysis/new-adaptive-benchmark
IQ="$HOME/miniconda3/envs/csubst/bin/iqtree2"
python -m benchmarks.transfer \
    -o "$X/data" \
    --seed 5092381 \
    --repeats 4
bash benchmarks/transfer/run.sh "$X"
WORKERS=7 bash benchmarks/transfer/align.sh "$X" standard
mapfile -t groups < <(tail -n +2 "$X/scores/panel.tsv" | cut -f1)
twig align \
    -i "$X/prepared/" \
    -o "$X/adaptive/" \
    --groups "${groups[@]}" \
    --adaptive-post \
    --workers 7

infer() {
    twig tree-infer \
        -i "$1" \
        -o "$2" \
        --iqtree "$IQ" \
        --bootstrap 0 \
        --threads 1 \
        --workers 5 \
        --seed 91357
}
infer "$X/standard/" "$X/post/"
python -m benchmarks.transfer.adaptive prepare "$X"
if test -s "$X/changes.tsv"; then
    infer "$X/changes/" "$X/changes-trees/"
fi
python -m benchmarks.transfer.adaptive trees "$X"
python -m benchmarks.transfer.post_stress "$X/challenge"
```

## Execution record

The local run is in `analysis/adaptive-post-20261213/`. See `paired.tsv`,
`summary.tsv`, `summary/post-filter.tsv` and `challenge/stress.tsv`. In
`paired.tsv`, post denotes configured filtering and family_score denotes
the adaptive choice. We generated the combined stage table from the
completed receipts and checked automatic publication and resume separately
on OG94, OG100 and OG104. We ran two early batches of completed changes
while alignments were still finishing. Runtime overlapped other jobs,
so the two wall times do not measure the marginal cost of post-filtering.

DIAMOND reported vector::reserve on OG57 in the baseline and on OG100,
OG101, OG26 and OG92 in the adaptive run. A separate default run for OG57
and a two-worker adaptive resume recovered all five. Of 75 raw alignments,
74 matched across independent runs. In OG94, one run found zero peers for
D2__gd7717deeafb13c7.1 and omitted it before alignment. We used the configured
and selected passes from that same 16-copy run and inferred the matching tree.
The single-worker repeat independently reproduced the original 17-copy raw
and filtered hashes. Both runs chose configured filtering. The upstream cause
of the missing hits is unresolved.
