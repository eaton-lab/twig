# Testing the divergent-block preview on an independent panel

## Question

Does omitting all proposed intervals improve codon placement and unrooted
gene-tree recovery? The primary contrast pairs each adaptive alignment with its
refined preview. The comparison with broad cuts isolates edge refinement.
Default filtering, an untrimmed input and the known site alignment give context.
A family without an eligible preview keeps its adaptive output in the analysis.

## Primary trial

The frozen rule saw 96 new simulations (seed 823107905). Sixteen tips per
family evolved along one resolved topology with jittered internal ages.
Every CDS started from 175–260 ancestral sense codons. Rates vary among sites,
branches and regions. Three divergence regimes, two indel rates, localized
acceleration in one or three clades, and presence or absence of unrelated
sequence each had four independent replicates per combination. Across 48
challenge families, 10, 13 or 16 sequences contain independent nonhomologous
tracts of varying length near a common breakpoint. The other 48 are controls.

Indel events occur at 0.012 or 0.048 per codon per unit of branch time, with
root height 1. Lengths follow a mixture of short and longer tracts capped at
22 codons. Both insertions and deletions pass to descendants. New site labels
allow two insertions at the same breakpoint to have different ancestries. A
26–48 codon domain evolves rapidly on selected clades, including indels inside
the domain. These settings are stress tests. They were not fitted to empirical
rate estimates. The panel has intact reading frames, single-copy genes and no
transfers. It cannot establish sensitivity to HGT or frameshift rescue.

Twig's intact-protein route aligns unaligned translated CDSs with MAFFT 7.526
and projects codons. All filtering comparisons start from this common input.
The configured arm uses ordinary post settings. Adaptive chooses between that
and skipping trimAl. The local checks both use that same adaptive winner.
The untrimmed tree control was added after examining alignment results.

Each pair of observed codons earns credit only when both descend from the same
simulated site and occupy the same alignment column. Recall counts lost true
pairs against the method. Fast-region recall includes the domain in all tips,
including lineages where the domain evolved slowly. Every panel member kept
all 16 tips. The truth control uses only homologous sites and separates
independent insertions. With an independent-sites model, oracle column order
has no biological interpretation.

| Method | Mean F1 | Fast-region recall | Correct splits | Exact trees |
| --- | ---: | ---: | ---: | ---: |
| Untrimmed | 93.24% | 84.44% | 98.56% | 80/96 |
| Default post | 92.56% | 80.58% | 98.72% | 81/96 |
| Adaptive | 92.93% | 83.10% | 98.64% | 80/96 |
| Broad cuts | 93.01% | 83.10% | 98.64% | 80/96 |
| Refined preview | 93.01% | 83.10% | 98.64% | 80/96 |
| Known homology | 100% | 100% | 98.96% | 83/96 |

- Against adaptive, F1 gained 0.080 percentage points on average (paired
  family bootstrap 95% interval +0.008 to +0.172). Four cases changed,
  SIM004, SIM007, SIM014 and SIM052. Each had a planted tract and improved
  in F1. None of the 96 topologies changed. The two block checks made
  identical cuts, so this panel cannot establish an edge-refinement benefit.
- Of 93,602 unrelated pairs surviving adaptive filtering, 3,796 were removed,
  68,418 occurred in protected blocks, 18,717 outside identified blocks,
  1,530 in unassessed blocks and 1,141 in rescored supported blocks.
  Protected blocks also contained 8,882 true pairs. Test whether the
  protection signal spans the whole interval before changing that safeguard.
- True pairs in inherited insertions fell from 34,066 of 35,269 before
  filtering to 22,925 after adaptive filtering. The local check caused no
  further losses. Overall refined F1 was 95.99% with light indels and 90.03%
  with heavy indels. The heavy-indel, three-clade subgroup had 65.38%
  fast-region recall.
- SIM082 explains the one-tree advantage of the configured default. Its
  adaptive decision changed one correct split before block checking. In 12
  of the 16 incorrect refined trees even the known homology control failed
  to recover the complete tree.

## Separate boundary stress test

After observing that both checks made identical cuts, we ran a second
diagnostic panel (seed 96124378). This is an exploratory test of boundary
specificity under favorable placement conditions. Do not pool it with the
primary trial. It used 48 new families with inherited indels, acceleration
and known positions. A topological ordering of inherited site IDs preserves
every sequence's site order. A contiguous unrelated block of 18, 25, 32 or
39 codons was superimposed in 10 or 16 tips. MAFFT was bypassed.

Broad cuts removed 1,381 genuine pairs beyond adaptive filtering. The refined
preview preserved all 1,381 and left 45 extra unrelated pairs. Mean F1 was
94.99% for adaptive, 98.41% for broad cuts and 98.47% for the refined
preview. Against broad cuts this was 10 gains, one loss and 37 ties.

Exact trees numbered 40/48 for the default, 41 for adaptive, 42 for broad
cuts and 43 for refined previews. Against adaptive, the preview gained three
exact trees and lost one. The paired 95% interval for the difference spans
−4.17 to +12.50 percentage points. This controlled result does not demonstrate
a consistent topology advantage. Keep the check advisory.

## Reproduce

Run from the editable Twig environment with MAFFT, MACSE, trimAl and IQ-TREE
on the appropriate paths. The benchmark uses the same alignment and post
functions as the CLI. The IQ-TREE handoffs are explicit synthetic fixtures.
The primary job used 7 workers, the untrimmed comparison 6, and the boundary
comparison 3. All unique ML fits used IQ-TREE 2.4.0 with one thread, GTR+G4,
seed 418067 and no support replicates. Within each family identical inputs
share one fit. ToyTree 4.0.0.dev1 scored unrooted bipartitions. Paired
uncertainty intervals resample whole families 5,000 times. One topology
and one ML search seed limit generalization.

```bash
U=analysis/indel-replication
IQ=$(command -v iqtree2)
export JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1 -Xmx1g"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

python -m benchmarks.transfer.indel_panel "$U" --seed 823107905 --workers 7
python -m benchmarks.transfer.indel_score "$U"
python -m benchmarks.transfer.indel_raw "$U"
python -m benchmarks.transfer.indel_boundary "$U/boundary" --seed 96124378 --workers 3
python -m benchmarks.transfer.indel_score "$U/boundary"

for panel in "$U" "$U/raw" "$U/boundary"
do
    workers=7
    if [ "$panel" = "$U/raw" ]; then workers=6; fi
    if [ "$panel" = "$U/boundary" ]; then workers=3; fi
    twig tree-infer \
        -i "$panel/inputs/" \
        --iqtree "$IQ" \
        --bootstrap 0 \
        --threads 1 \
        --workers "$workers" \
        --seed 418067 \
        -o "$panel/trees/"
done

python -m benchmarks.transfer.indel_results "$U" --trees --with-raw
python -m benchmarks.transfer.indel_results "$U/boundary" --trees
python -m benchmarks.transfer.indel_diagnostics "$U"
python -m benchmarks.transfer.indel_diagnostics "$U/boundary"
```

In either directory, see **summary.tsv** for strata, **results.tsv** for paired
scores, **paired-effects.tsv** for changes and 95% intervals, and
**block-attribution.tsv** for residual errors. **design.tsv** maps benchmark
IDs to tree directories. SIM numbers are local to each panel.
