# Divergent blocks and tree sensitivity

## Decision

Keep this check advisory. A weak block can be rapidly evolving or unrelated.
Removing the proposed blocks improved average alignment F1 in this panel, while
the number of exactly recovered gene trees dropped by one. The trial gives
little evidence for a consistent change in topology accuracy.

## Design

Seed 61384946 generated 72 simulated 12-tip families with known column
ancestry. Each family has an inherited fast block of 18–36 codons in eight
or twelve tips. In 45 families, independently sampled codons form a second
block of the same length and occupancy. The other 27 are negative controls.
The three flank regimes and three fast-block rates have eight replicates per
combination. Rates 6, 14 and 28 describe simulated substitution proposals per
codon on a root-to-tip path. They are stress levels, not empirical estimates.

The simulations supply aligned columns directly to the real post filters.
The benchmark creates a minimal alignment receipt for the tree CLI. These
results isolate filtering and tree fitting. They do not measure de novo
alignment accuracy. The panel was fresh for this development cycle and was
reused during boundary refinement. Evaluate the fixed rule on an independent
panel before considering any change to defaults.

## Observations

Precision, recall, F1 and fast-block recall are means across families.
The count of pairs lost in flanks is pooled relative to adaptive filtering.
An exact tree has every correct unrooted split and no additional splits.

| Post policy | Precision | Recall | F1 | Fast-block recall | Flank pairs lost | Exact trees |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Configured default | 95.41% | 94.71% | 94.85% | 76.39% | 31,851 | 68/72 |
| Adaptive and advisory primary | 94.56% | 99.86% | 97.07% | 100% | 0 | 69/72 |
| Check recovered blocks only | 95.49% | 98.64% | 96.91% | 80.56% | 0 | 69/72 |
| Whole alignment, broad cuts | 98.98% | 98.26% | 98.57% | 86.06% | 866 | 68/72 |
| Apply guarded previews where available | 98.97% | 98.36% | 98.62% | 86.21% | 160 | 68/72 |

- Primary NT and AA files matched the adaptive winner byte for byte in all
  72 cases. The proposed cuts were subsets of the original broad cuts in
  all families and were shorter in 13. Total proposed width fell from 1,263
  to 1,246 codons.
- Review surfaces 48 families. Forty-seven received an eligible preview.
  One had only unassessed intervals. The preview policy carries forward the
  primary input and tree unchanged for all 25 cases without a preview.
- Preview cuts reduced unrelated pairs from 51,504 to 8,686 across the panel.
  They removed at least some unrelated pairs in 39/45 planted cases. They
  removed genuine fast-block pairs in 11 families, including 6/27 controls.
  Mean fast-block recall was 100%, 100% and 58.63% at rates 6, 14 and 28.
- Of 47 paired ML fits, 46 agreed in topology. In near-28-5, omitting codons
  154–189 eliminated all 1,008 unrelated pairs and preserved every true
  pair. IQ-TREE then grouped O1 with O3, replacing the true O3–O4 split
  (eight shared splits, RF 2). A correct result with noise can be fortuitous.
  We did not estimate bootstrap support or test multiple inference seeds.

## Reproduce locally

Run from the editable Twig checkout with trimAl and MACSE available. Point
IQ at IQ-TREE 2.4.0. Use a new directory for each run. The comparison uses
GTR+G4 and ToyTree 4.0.0.dev1. Identical within-family inputs in the baseline
comparison share a fit. The advisory comparison reruns the primary fits.

```bash
U=analysis/guarded-post-replication
IQ=$(command -v iqtree2)
python -m benchmarks.transfer.whole_panel "$U/paired" --seed 61384946 --workers 5
python -m benchmarks.transfer.whole_panel "$U/scan" --seed 61384946 --workers 5 --whole
python -m benchmarks.transfer.whole_panel "$U/guarded/twig-post" --seed 61384946 --workers 5 --review
python -m benchmarks.transfer.whole_score "$U"
twig tree-infer \
  -i "$U/inputs/" \
  -o "$U/trees/" \
  --iqtree "$IQ" \
  --bootstrap 0 \
  --threads 1 \
  --workers 5 \
  --seed 91357
python -m benchmarks.transfer.whole_score "$U" --score
python -m benchmarks.transfer.guarded_score "$U"
twig tree-infer \
  -i "$U/guarded/" \
  -o "$U/guarded-trees/" \
  --block-sensitivity \
  --iqtree "$IQ" \
  --bootstrap 0 \
  --threads 1 \
  --workers 5 \
  --seed 91357
python -m benchmarks.transfer.guarded_score "$U" --score
```

Read **comparison.tsv** for the final comparison, **guarded-pairs.tsv** for
per-family truth scores, and **guarded-trees/block-sensitivity.tsv** for
the production CLI output. The original development directory also retains
an earlier exploratory run in review/ under the label refined in paired.tsv.
It rescored protected intervals and is excluded from comparison.tsv.
