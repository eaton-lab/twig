# Checking recovered codon blocks against simulated truth

December 13, 2026 · Local editable Twig environment · Results in
`analysis/local-post-20261213/`. The original comparison lives in
`analysis/adaptive-post-20261213/`. Group IDs are local to each simulation.

**Recommendation.** Keep both options experimental. Adaptive post-filtering
improved recall and topology on the fresh panel. The local check helped in a
deliberately difficult control. Its sensitivity on biologically realistic
errors remains uncertain. Neither option changes the default run.

## Held-out gene families

Seed 61384729 generated 5,054 proteins in 132 histories across 16 artificial
taxa, 11 scenarios and three divergence regimes. The held-out half yielded
71 groups from 66 histories. Both post passes used the same pretrim and
alignment. We applied the new check directly to the paired, checksummed
exports. No group needed a third pass. A separate full CLI replay on
OG101, OG108, OG125 and OG136 reproduced all eight NT and AA file hashes.

| Measure | Configured | Adaptive | Adaptive with check |
|---|---:|---:|---:|
| Mean codon-pair precision | 96.55% | 96.35% | 96.35% |
| Mean codon-pair recall | 86.10% | 94.01% | 94.01% |
| Mean codon-pair F1 | 89.01% | 95.14% | 95.14% |
| Mean unrooted split recall | 96.96% | 98.51% | 98.51% |
| Exact induced gene tree | 51/71 | 57/71 | 57/71 |
| Correct acquired-lineage attachment | 33/36 | 34/36 | 34/36 |
| Retained copies | 2,304 | 2,310 | 2,310 |

True pairs share an ancestral codon. Metrics are averaged over groups.
For each tree comparison we restricted inferred and true splits to the same
copies. Different exports were inferred separately with IQ-TREE 2.4.0,
GTR+G4, seed 91357, one thread and zero bootstraps. Unchanged alignments
reuse one tree. ToyTree 4.0.0.dev1 scored the 82 distinct results. Two
interrupted batches required 27 replacement jobs in `retry-1-trees/`.
The scorer verifies the alignment, tree and tip identities before use.

Adaptive filtering changed 11 groups. Nine gained correct splits, two tied
and none lost split recall. Six gained an exact topology. The paired 95%
intervals from 5,000 resamples of whole histories were +2.50 to +10.26
percentage points for codon F1, +0.46 to +2.99 for split recall and
−0.51 to +0.13 for precision. The intervals reflect sampling of simulated
histories under these assumptions.

Of 147 newly recovered intervals, 64 had support and 83 were unassessed.
Nine groups had at least one supported interval. The two others, OG108
and OG125, had at most 10 and 8 assessable columns per interval. The local
check preserved both. OG125 accounts for the single improved placement
of a simulated transferred lineage. The attachment score tests the incident
branches of that lineage on the unrooted tree. It does not measure transfer
detection, direction or donor identification. All arms retained 42 simulated
acquired copies.

See `paired.tsv`, `summary.tsv`, `local-checks.json`, `adaptive/post-filter.tsv`
and the per-group `filtered.adaptive.json` files.

## Stress test and independent confirmation

Each seed produced 27 alignments of 12 taxa with three partial sequences,
one disrupted codon and a planted 18-codon unrelated segment in 3, 6 or 9
rows. We began from known alignments to isolate post-filter performance.
This design deliberately models a localized error, with no other alignment
errors on the true sites. It also allows trimAl to retain some planted errors.

| Seed and method | True pairs retained | False pairs retained | Exact trees |
|---|---:|---:|---:|
| 61384730 configured | 286,351 | 6,912 | 23/27 |
| 61384730 adaptive | 292,723 | 8,316 | 23/27 |
| 61384730 local | 292,723 | 6,912 | 24/27 |
| 61384731 configured | 287,073 | 7,722 | 26/27 |
| 61384731 adaptive | 289,236 | 7,992 | 26/27 |
| 61384731 local | 289,236 | 7,722 | 26/27 |

On the first seed, reverting entire families to trimAl avoided 1,404 false
pairs at a cost of 4,943 true pairs. That result motivated the local removal
policy. The second seed is the independent confirmation. Six families in
the first panel and one in the second triggered local removal. All seven
cuts coincided exactly with the planted interval. The local pass retained
all 54 marker-bearing rows. The first panel's near-4 tree regained one
correct split. No topology score changed on the second panel.

Across panels, 14,634 false pairs remained, including every planted pair in
the nine-row condition. These columns survived configured filtering and were
outside the check's scope. A useful next control would challenge the same
test with genuine but highly divergent insertions and short unrelated blocks.

See `stress/stress.tsv` for the initial fallback, and `local-stress/` and
`confirm/` for `stress.tsv`, `tree-scores.tsv` and case-level `blocks.json`.

## DIAMOND replay

The original OG57 failed with `Error: vector::reserve`. Original OG94
returned 206 hits in one pass and 186 in another, missing queries 1_0 and
2_0. We reconstructed the family database and translated queries, checked
the executable digest, then replayed blastp directly without Twig's cache.
Original hit files were verified against their provenance records.
Standalone runs reproduced the crash and whole-query omissions. The exact
20-hit loss in OG94 did not recur. All IDs in this section refer to the
earlier simulation.

| DIAMOND 2.1.16, one thread per search | Runs | Nonzero exit | Silent missing frame-zero queries |
|---|---:|---:|---:|
| Serial | 110 | 2 | 0 |
| Concurrent | 110 | 2 | 2 |
| One index chunk | 110 | 2 | 3 |
| Private temporary directory | 70 | 3 | 5 |
| Query indexing | 110 | 4 | 2 |

A separate interleaved comparison used the same database and inputs for
each binary on both families, 50 runs per binary per family. With the
original flags, the 2.1.16 build failed four times and silently returned
179 of 206 rows once. The 2.1.9 build completed 100/100 with matching
hashes across full results. Adding explicit no-hit output in another 100
runs per build yielded four crashes on 2.1.16 and none on 2.1.9. This does
not establish that explicit no-hit output prevents silent loss.

The failure can occur outside Twig. These tests cannot isolate the underlying
library, build, platform or version effect. The installed binaries were left
unchanged. On the fresh panel, an independent replay with 2.1.9 reproduced
the archived per-query hit multisets for all 7,555 unique queries counted
within 71 families. This audit covers the within-family searches during
pretrimming. For consequential runs, compare normalized hit records against
an independent replay before reusing a suspect cache. A successful exit
alone is insufficient. A missing hit on its own is also inconclusive.

The raw diagnostics are in `diamond94/`, `diamond94b/`, `diamond57/`,
`legacy-peer-check.tsv` and `peer-audit.tsv`. Each experiment records
commands and input digests. The matched and controls logs identify both
executables by SHA-256.

## Reproduction

Run from the checkout in the editable environment. Use new output paths
and set IQ and OTHER to the IQ-TREE and comparison DIAMOND executables.
This example runs the new check directly on the full panel and uses a
single tree batch. The original experiment scored the existing paired
exports and started tree batches as alignments became ready.

```bash
out=analysis/local-check-replay
python -m benchmarks.transfer -o "$out/data" --seed 61384729 --repeats 4
bash benchmarks/transfer/run.sh "$out"
mapfile -t panel < <(tail -n +2 "$out/scores/panel.tsv" | cut -f1)
twig align \
  -i "$out/prepared/" \
  --groups "${panel[@]}" \
  --adaptive-post \
  --check-recovered-blocks \
  --workers 6 \
  -o "$out/adaptive/"
python -m benchmarks.transfer.local_post "$out" batch-1
twig tree-infer \
  -i "$out/batch-1/" \
  --iqtree "$IQ" \
  --bootstrap 0 \
  --threads 1 \
  --workers 4 \
  --seed 91357 \
  -o "$out/batch-1-trees/"
python -m benchmarks.transfer.local_score "$out" --trees
python -m benchmarks.transfer.peer_audit "$out" "$OTHER"

for seed in 61384730 61384731
do
  d="$out/stress-$seed"
  python -m benchmarks.transfer.post_stress "$d" --seed "$seed" --repeats 9
  python -m benchmarks.transfer.stress_trees "$d"
  twig tree-infer \
    -i "$d/inputs/" \
    --iqtree "$IQ" \
    --bootstrap 0 \
    --threads 1 \
    --workers 3 \
    --seed 91357 \
    -o "$d/trees/"
  python -m benchmarks.transfer.stress_trees "$d" --score
done

prior=analysis/adaptive-post-20261213
for id in 57 94
do
  python -m benchmarks.transfer.diamond_replay "$prior" "$out/diamond$id" "OG$id" -n 35
  python -m benchmarks.transfer.diamond_controls "$out/diamond$id" "$OTHER" -n 50
  python -m benchmarks.transfer.diamond_controls "$out/diamond$id" "$OTHER" -n 50 --explicit
done
```

The first 160 historical replays used 40 repeats across four modes before
the private-directory test was added. The reproduction loop uses all five
modes. Failure counts are stochastic.
