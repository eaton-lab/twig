# Does screening a whole alignment improve the gene tree?

December 13, 2026. The editable local Twig environment produced the results
in `analysis/whole-post-20261213/`. All filtering defaults remain unchanged.

**Recommendation.** Use `--check-alignment-blocks` for sensitivity analyses.
The whole scan removed many spurious pairs, but cutting weak segments cost
three exact trees. Review proposed cuts in highly divergent regions before
using the new candidate for inference.

## Design

We generated 72 independent simulated post-filter inputs with seed 61384833.
Each case used 12 randomly chosen taxa from a 16-tip tree. We varied flank
divergence across three regimes. In each case, we evolved a genuinely
homologous 18, 24, 30 or 36 codon interval down the same tree with multiple
substitutions and no indels. Relative branch times sum to one from root to
tip. The accelerated sites used 6, 14 or 28 single-nucleotide mutation
proposals per codon per unit time, rejecting stops. These are stress levels,
not estimates of plant evolutionary rates.

In 45 cases, we inserted an additional stretch of independent codons with the
same length and same eight or twelve taxa as the accelerated interval.
The other 27 had no unrelated block. The two positions were randomized.
Flanks retained ancestral sites with inherited deletions and some partial
rows. The post filters received only the aligned sequences. This test isolates
column retention and trimming on known alignments. It does not measure
upstream realignment, HGT detection or resolution of paralogs.

We checked identical inputs and both candidate hashes across runs. The first
attempt exposed two all-gap columns dropped during MACSE export in
`medium-28-5`. After adding coordinate projection we reran every case in
`paired/` and `scan/`. The incomplete `panel/` was excluded. A final
`replay/` matched all 144 selected nucleotide and protein hashes and all
72 local evidence records. The four-family CLI smoke test is in `cli/`.
The whole scan also proposed zero cuts in the earlier panel of 71 held-out
families, recorded in `previous-panel-check.json`.

## Results

| Method | Precision | Recall | Codon F1 | Divergent recall | False pairs | Correct splits | Exact trees |
|---|---:|---:|---:|---:|---:|---:|---:|
| Configured | 95.59% | 95.34% | 95.27% | 79.17% | 40,044 | 99.69% | 70/72 |
| Adaptive | 94.69% | 99.70% | 97.07% | 100% | 48,780 | 99.69% | 70/72 |
| Recovered only | 95.67% | 98.64% | 97.03% | 84.72% | 40,044 | 99.69% | 70/72 |
| Whole alignment | 98.35% | 98.49% | 98.38% | 87.04% | 14,580 | 99.07% | 67/72 |

Percentages are means over families. Counts pool pairs or trees. True pairs
share an ancestral site. Each false pair is a pair of independent codons
retained in a common column. We mapped every callable pair to the input.
The whole scan cut 43 intervals in 38 families and protected 62 intervals
with close-pair evidence. Eight edited families had selected configured
filtering, the others had selected skip-trimAl.

| Accelerated rate | Whole scan divergent recall | Families losing divergent sites | Exact whole trees | Exact adaptive trees |
|---|---:|---:|---:|---:|
| 6 | 100% | 0/24 | 22/24 | 24/24 |
| 14 | 95.83% | 1/24 | 23/24 | 23/24 |
| 28 | 65.28% | 9/24 | 22/24 | 23/24 |

We inferred 178 distinct trees with IQ-TREE 2.4.0, GTR+G4, one thread,
seed 91357, bootstrap off. Byte-identical inputs within a family shared a tree.
ToyTree compared the same 12 tips and nine unrooted splits in every case.
Against adaptive alone, the paired mean F1 change was +1.31 percentage
points (95% family bootstrap interval +0.67 to +1.94). The exact-tree
change was −4.17 points (−9.72 to 0). The panel has limited power to
resolve tree effects because baseline performance is already high.

- In `near-28-3`, a clean control, the scan retained 84 of 672 true
  accelerated pairs. Two correct splits were lost.
- In `near-6-1` and `deep-6-2`, it retained all accelerated pairs, but
  also removed 66 true flank pairs in each family while discarding
  812 and 1,518 false pairs respectively. Each lost one split. These
  paired comparisons do not isolate which columns caused each change.

All three losses recurred with seeds 23751, 85031 and 62439. These seed
repeats diagnose search variability and are not additional families.
The next test should compare conservative boundary handling and review-only
warnings on new simulations with a wider range of tree difficulty.

## Reproduce from the repository root

Choose a fresh directory and set IQ to the IQ-TREE executable. Use
`--check-alignment-blocks` with `--adaptive-post` in ordinary Twig projects.
The benchmark calls the same post stage directly so every policy sees the
same known alignment.

```bash
out=analysis/whole-post-repeat
python -m benchmarks.transfer.whole_panel "$out/paired" --seed 61384833 --workers 5
python -m benchmarks.transfer.whole_panel "$out/scan" --seed 61384833 --workers 5 --whole
python -m benchmarks.transfer.whole_score "$out"
twig tree-infer \
  -i "$out/inputs/" \
  -o "$out/trees/" \
  --iqtree "$IQ" \
  --bootstrap 0 \
  --threads 1 \
  --workers 5 \
  --seed 91357
python -m benchmarks.transfer.whole_score "$out" --score
python -m benchmarks.transfer.whole_recheck "$out"
for seed in 23751 85031 62439
do
  twig tree-infer \
    -i "$out/repeat/" \
    -o "$out/repeat-$seed/" \
    --iqtree "$IQ" \
    --bootstrap 0 \
    --threads 1 \
    --workers 4 \
    --seed "$seed"
done
python -m benchmarks.transfer.whole_recheck "$out" --seeds 23751 85031 62439
```

See `summary.tsv`, `paired.tsv`, `design.tsv`, `seed-sensitivity.tsv` and
`scan/<group>/filtered.adaptive.json`. The JSON records coordinates in the
selected candidate before local trimming. Input truth uses the original
simulation axis. Use column projection before comparing these coordinates.
