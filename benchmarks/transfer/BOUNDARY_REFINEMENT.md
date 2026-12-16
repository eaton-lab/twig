# Insertion boundaries before post-filtering

Use this experimental comparison on a **pre-filter nucleotide alignment** from
`twig align-cds`. It does not change the `twig align` workflow. To review
proposals first, omit `--realign` and choose a fresh output directory.

```bash
twig align-refine \
    -i aligned.nt.fa \
    -o trial/ \
    --realign

twig align-post \
    -i trial/refined.nt.fa \
    -o trial/filtered
```

Use the same post-filter settings on the original and the candidate.
`intervals.tsv` lists the candidate spans and their evidence.
`audit.json` includes the input checksum, conserved anchors, and a per-copy
map from proposed columns to input columns. Positions are one-based codons,
inclusive. A null entry in a map means a gap. Intervals marked
`supported` are proposals. Even a proposal that separates two blocks does
not establish whether they originated from independent insertions.

## What can change

Twig locks a column when the copies present across the interval have callable
codons there and at least 85% of taxon-weighted support favors one amino acid.
The anchor requires four taxa. Each sample prefix before `__` contributes one
vote, divided among its copies. This experimental command assumes one sample
per taxon. Use of phased samples as independent taxa would overstate support.

Within a bounded window, protein similarity in both flanks guides progressive
profile alignment. The score retains synonymous evidence. A switch in gap
direction allows two similar-length blocks to occupy separate columns. Each
proposal must improve agreement with local pairwise paths across taxa under
two gap costs. These checks share sequence evidence and should not be
interpreted as statistically independent tests.

Skip windows with uncertain sequence, internal stops, inadequate flanks,
missing anchors or more than 48 codons. Termini outside the outer anchors stay
unchanged. The pilot is limited to 32 copies and a bounded computation budget.
`unassessed` conveys that a comparison was unavailable. Check the status
before interpreting an unchanged file. Neither the source rows nor their order
are edited. Only complete codons can move, by changing the gap pattern.

## Measuring the two effects

1. Freeze each original pre-filter alignment. Run refinement without exposing
   the simulator's histories, branch labels or outcomes. Verify all IDs, the
   ungapped sequence of every copy and its original order.
2. In a separate evaluator, thread each copy's site IDs through non-gap
   triplets. Replay trimAl's numbered column map on the archived safe amino
   acid input, check the edge mask, and reconstruct the actual post-filter
   nucleotide FASTA. Reject any mismatch. Repeated triplets make matching
   the filtered sequence as a substring unreliable.
3. Use `boundary_accuracy.score_boundaries` on the four resulting coordinate
   matrices. Classify mismatches by ancestral offset, ancestral versus inserted
   site, offset within an insertion, and separate insertion events. Two
   insertions can occur at the same breakpoint. Classify them by event ID.
4. Report accuracy before and after filtering. For a region, pair recall
   uses all true pairs in the source and precision counts aligned endpoints
   in the region. Flanks span four ancestral codons on either side of every
   simulated breakpoint, counted once even when flanks overlap. Distinguish
   realignment errors from correct flank pairs discarded by filtering.
5. For the paired BUSTED-E test, retain the same previously inferred tree,
   branch designations and tip order. Reuse the original fit only for
   identical matrices. Check each HyPhy receipt, tree, fit and error-sink
   configuration. Report nominal calls first. Resample paired simulation
   blocks and refit any empirical cutoffs in each draw.

The benchmark uses 1,152 families in two seeds of 64 blocks. Each block
contains four strict nulls, one relaxed family, three weak positives and
one strong positive. Trees have either 16 or 24 taxa plus two additional
copies. This experiment isolates local placement and its interaction with
filtering. It does not measure re-estimating trees or changing family membership.
