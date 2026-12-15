# Insertion recovery and block trimming in duplicated gene families

## Experiment

We tested the frozen Twig previews separately against the same adaptive
post-filter result. Each family used one protein-guided MAFFT alignment of
unaligned CDS. No copy masks, candidate ranking, family clustering or
pre-alignment trimming were tested. No filtering defaults changed.

The new seed was 913076424. We crossed three divergence regimes, two indel
intensities, two duplication depths, complete or incomplete sampling, intact
or fragmented transcripts and presence or absence of a planted artifact.
This gives 96 histories, one per design cell. Every family had a duplication
before either four or eight species diverged. Both daughter loci inherited
the sequence and site IDs at the duplication, then evolved independently.
The species topology was fixed. The duplicated clade, branch lengths, rate
variation, indels, missing taxa and transcript endpoints varied.

In 48 families we removed four of 16 taxa, including every copy from each
missing taxon. At least two duplicated taxa remained. In 48 families we
retained 35–70% of the codons of about one third of transcripts, varying
which ends were missing. The 24 families with both challenges are a subset
of each of those groups. Fragments are in frame. This experiment does not
measure frameshift or splice errors. In 48 families we also introduced
unrelated tracts in 10, 13 or 16 copies before sampling. All families include
a fast-evolving homologous region as a control against overtrimming.

## Scoring

Each true pair shares an inherited site ID. A pair involving unrelated
sequence is incorrect. We report average per-family F1 on the primary
alignment's retained tips. The second measure, input F1, also penalizes
lost copies. Neither denominator counts sequence absent from the simulated
inputs. Pooled insertion recall counts true aligned pairs descended from
insertions after the root. Preview columns were verified against the
source codons, with no ambiguous scored pairs.

The adaptive step retained 1,790 of 1,849 supplied copies, including
236 of 295 partial transcripts and every intact transcript. Across 33
families, 59 fragments were lost before either preview, leaving 26
family–taxon combinations with no retained copy. Neither preview changes
membership. Thus both methods face exactly the same tree comparison.

For each family, we induced the true unrooted gene splits on the retained
tips and verified that this gave the expected number of splits. We tested
whether both daughter clades defined by the duplication each have a
corresponding split. This is evidence for paralog separation, not an
estimate of the root or the date of duplication. We used ToyTree v4 and
IQ-TREE 2.4.0 under GTR+G4 with one thread per fit and no bootstrap.
Identical matrices shared a fit within a family, yielding 144 distinct
inputs for 288 comparisons. Reported intervals use 5,000 paired resamples
of families. They describe variation across this panel only.

## Alignment effects

| Method | Mean F1 | Input F1 | Insertion recall | Fast-region recall | F1 better / worse |
| --- | ---: | ---: | ---: | ---: | ---: |
| Adaptive | 92.288% | 90.924% | 67.92% | 78.89% | — |
| Insertion preview | 92.344% | 90.980% | 72.06% | 78.89% | 44 / 0 |
| Block preview | 92.350% | 90.986% | 67.90% | 78.65% | 3 / 1 |

- Insertion recovery added 2,980 correct and 44 incorrect aligned pairs.
  Mean F1 gained 0.056 percentage points (95% interval 0.035 to 0.084).
  Of the 53 families that selected trimAl, 44 gained sites and nine had no
  qualifying edit. In the other 43, Twig had already selected the expanded
  alignment.
- The multicopy safeguard limits the benefit. Among the 53 families, the
  expanded alignment had 7,821 additional correct inherited insertion pairs
  involving a multicopy taxon across 47 families. None was recovered.
  Among pairs with single-copy carriers, Twig recovered 1,735 of 3,388.
  These are net differences from the primary alignment on known simulated
  sites. The expanded alignment may also contain errors. A taxon counts as
  multicopy if multiple rows survived filtering in that family.
- Block trimming gained 0.062 percentage points on average (95% interval
  −0.010 to 0.173). In D013, D017 and D033 it removed 4,995 incorrect
  pairs at planted errors without losing correct pairs. D095 had deep
  divergence, heavy indels, missing taxa and partial transcripts. Cutting
  primary codons 109–123 removed 963 true fast-region pairs and 762
  incorrect pairs. None of those incorrect pairs involved the planted
  unrelated tract. F1 fell by 0.99 points.

## Gene-tree effects

| Method | Exact trees | Mean true splits recovered | Both daughter clades | Both daughters and their common stem |
| --- | ---: | ---: | ---: | ---: |
| Adaptive | 68/96 | 97.39% | 90/96 | 83/96 |
| Insertion preview | 67/96 | 97.33% | 90/96 | 82/96 |
| Block preview | 68/96 | 97.39% | 90/96 | 83/96 |

For the stricter duplication check, both daughter clades and their union
must each be separated by a true split. All 96 families were assessable.
The 24 families combining missing taxa with fragments were hardest in
this panel. All methods obtained 13 exact trees and 94.77% split recall
there. The corresponding primary results were 18/24 exact with intact
sampling, 18/24 with missing taxa alone and 19/24 with fragments alone.
Each comparison between methods is paired within family. Differences
between sampling strata also reflect different histories.

Only D048 changed topology. It had full sampling and no planted artifact.
Restoring 33 columns added 294 correct and seven incorrect pairs and raised
F1 from 93.38% to 93.80%. Both four-tip daughter clades stayed intact, but
the split grouping all eight O-lineage copies was lost. The inferred split
instead paired the first O clade with the four D copies. D048 went from
17 to 16 correct splits. Three additional paired searches with seeds
31751, 42253 and 54839 reproduced the respective topologies on identical
inputs. These repeats test search variability within a family. They do not
increase the number of independent families. No block cut changed a tree,
including the damaging D095 cut.

Keep both previews optional. In a fresh test, consider independent flanking
support within each candidate paralog lineage before admitting multicopy
carriers. Record effects on the common stem as well as the two daughter
clades. For trimming, use D095 as a regression case for preserving genuine
fast-evolving sequence. A small increase in average F1 alone cannot
justify adopting either edit automatically.

## Reproduction

Use a fresh path in the editable Twig Conda environment and set IQ to
the IQ-TREE 2.4.0 executable. Run from the repository root.

```bash
out=analysis/duplication-replication
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m benchmarks.transfer.duplication_panel "$out" \
  --seed 913076424 \
  --workers 7
twig tree-infer \
  -i "$out/inputs/" \
  -o "$out/trees/" \
  --iqtree "$IQ" \
  --bootstrap 0 \
  --threads 1 \
  --workers 7 \
  --seed 418067
python -m benchmarks.transfer.duplication_results "$out" --trees
```

See `final-summary.tsv` for stratified metrics, `final-families.tsv` for
individual outcomes and `final-opportunities.tsv` for insertion recovery.
Fragment pairs can overlap either copy category. Follow `arms.tsv` and
`design.tsv` to the tree receipts. Each `families/D*/` holds `truth.json`,
the input and primary alignment, and separate preview audit records.
