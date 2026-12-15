# Testing local homology previews on independent simulated families

The most promising individual change was restoring supported insertions. Keep
all previews optional while testing them on more diverse families. In particular,
rapid evolution in one copy can look like an assembly error.

## Design

We simulated 72 independent families with a fresh seed (735200149), 16 tips
per family and a shared underlying tree topology. Each family started with
175–260 codons. Descendants inherited indels and site labels. The design
crossed three divergence regimes, two indel intensities, acceleration of a
domain in one or three clades, three sequence conditions and two replicates.
There were 24 controls, 24 families with unrelated sequence in many tips and
24 with a local replacement in one or three tips.

The input to Twig was unaligned CDS. Each family used one protein-guided
MAFFT alignment. We ran both post filters once and compared previews on
the same retained sequences. We used the existing adaptive winner as the
paired comparator. The configured row below represents the ordinary post
filter applied to this fixed backbone. This isolates post-filter effects.
It does not measure de novo family assignment, pre-trimming or frameshifts.

True pairs share the same inherited site ID. Each callable aligned pair with
different origins or a replaced base is an error. F1 combines the fraction
of aligned pairs correct with the fraction of true pairs recovered. F1 and
fast-domain recall are averaged across families. Insertion recall pools
24,209 true pairs descended from newly inserted sites. We verified the
source codons in order against both exports using the saved preview column
map, including a repeated codon in H020. No scored pairs were ambiguous.

IQ-TREE 2.4.0 used GTR+G4, one thread per fit, seed 418067 and no bootstrap.
Identical matrices within a family shared a fit. We evaluated 504 outcomes
from 188 distinct fits. ToyTree compared all 13 nontrivial unrooted splits
to truth. Exact means all 13 matched.

| Post filter or preview | Mean F1 | Fast-domain recall | True insertion pairs | Exact trees | F1 up / down vs adaptive |
| --- | ---: | ---: | ---: | ---: | ---: |
| Configured | 92.34% | 79.87% | 13,113 | 56 | 1 / 4 |
| Adaptive | 92.42% | 81.03% | 14,696 | 58 | — |
| Previous refined preview | 92.42% | 81.03% | 14,696 | 58 | 0 / 0 |
| Insertions | 92.66% | 81.31% | 19,161 | 59 | 62 / 0 |
| Blocks | 92.68% | 81.03% | 14,696 | 58 | 5 / 0 |
| Copies | 92.58% | 80.97% | 14,685 | 58 | 20 / 1 |
| Combined | 93.07% | 81.26% | 19,150 | 59 | 64 / 1 |

## What changed

- Insertions recovered another 4,465 inherited insertion pairs. In total,
  they added 7,713 correct and 252 incorrect pairs. H037 recovered one
  missing split. No other tree changed relative to adaptive filtering.
- Block removal eliminated 9,141 erroneous pairs across five families with
  no lost correct pairs. Five cases offer limited evidence about safety.
- Copy masks improved 19 of 24 minority-replacement families. They lost
  128 genuine pairs in H021 and 55 in H061 outside that stratum. H021
  lost F1 overall. H061 gained slightly despite losing genuine pairs.
- Combining all three recovered 7,530 additional correct pairs and eliminated
  14,485 errors on balance. The mean paired improvement was 0.64 percentage
  points (95% family bootstrap interval 0.41–0.94, 5,000 resamples). Split
  recovery rose from 98.40% to 98.50%. One corrected split provides little
  evidence for a general improvement in phylogenetic accuracy.

The simulations use one copy per taxon, codon-sized indels and synthetic
replacement tracts. Test duplications, sparse occupancy and real assembly
errors before changing defaults. A separate four-family hybrid CLI check
confirmed that all eight primary NT and AA outputs matched their selected
post-filter candidates. OG101 had a preview with unchanged topology. An
earlier run retained 17 copies in this family and this run retained 15,
already at pre-alignment. OG108 required a single-worker resume after a
DIAMOND failure. Upstream reproducibility remains an open issue.

## Reproduce the comparison

Use a fresh output path, the editable Twig environment with ToyTree v4,
and the same MAFFT, trimAl and IQ-TREE executables. Run from the project
root. The two scoring stages create checksummed inputs for tree inference.

```bash
out=analysis/homology-preview-replication
python -m benchmarks.transfer.homology_panel "$out" \
  --seed 735200149 \
  --workers 7

for stage in baseline trial
do
  python -m benchmarks.transfer.homology_score "$out" "$stage"
  twig tree-infer \
    -i "$out/$stage/inputs/" \
    -o "$out/$stage/trees/" \
    --iqtree "$(command -v iqtree2)" \
    --bootstrap 0 \
    --threads 1 \
    --workers 7 \
    --seed 418067
done

python -m benchmarks.transfer.homology_results "$out" --trees
```

Read `final-summary.tsv` for strata and paired changes, `final-families.tsv`
for individual outcomes, and `trial/evidence/H037/insertions/evidence.json`
for an example of source coordinates and carriers. Reused trees are indexed
by `arms.tsv` in each stage. The production CLI example is in
[the alignment guide](../../docs/align.md#preview-insertions-divergent-blocks-and-individual-copy-masks).
