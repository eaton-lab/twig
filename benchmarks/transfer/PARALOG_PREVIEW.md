# Paralog-aware previews and codon accuracy

This trial compares two opt-in previews against the original insertion and
block previews on a fresh panel. The main result is a warning for selection
analyses. The new insertion rule aligned more true codons, yet 20 of the 57
additional pairwise amino-acid differences came from nonhomologous sites.
No inferred topology changed.

## Rules fixed before inspecting the new previews

- `--homology-preview paralog-insertions` preserves all original insertion
  proposals. Additional intervals require one carrier per taxon and carriers
  from at least two multicopy taxa. Each multicopy carrier must win against
  all alternatives of its taxon with every other multicopy carrier on each
  flank. A single-copy carrier must match at least one multicopy carrier.
  All carriers must also meet the original local sequence support rules.
- Comparisons exclude the dropped run. Each flank contributes up to 48
  codons. The two candidates and their rivals need at least 12 jointly
  callable codons per side and the candidates need at least 50% amino-acid
  identity. Their mean protein and nucleotide identity must exceed the best
  competing pair by at least 0.04 on each side. Ties provide no support.
- `--homology-preview paralog-blocks` can only veto proposed cuts. A
  flank-matched pair with at least one multicopy taxon needs at least 12
  callable codons and excess identity above composition of at least 0.20
  for amino acids or 0.15 for nucleotides within the proposed cut.
- Neither mode sees simulated truth, a species tree, reference placements
  or synteny. The benchmark has no independent genome neighborhoods.
  All primary files and filtering defaults remain unchanged.

## Independent trial

We repeated the [duplicated family design](DUPLICATION_HOLDOUT.md) with
a new seed, 137246938. Every family includes an inherited duplication.
Variation includes missing taxa, transcript truncation, indel intensity,
lineage-specific rate changes and unrelated sequence. The 96 primary
alignments retained 1,819 of 1,864 input copies including 251 of 296 partial
transcripts. All comparisons held membership fixed. Generation of D093
stopped when source files changed during execution. Its preserved first
input and the replayed CDS agreed byte for byte. We replayed and verified
all 192 original preview decisions and their proposed NT and AA files.

| Preview | Mean codon-pair F1 | Inherited insertion pairs recovered out of 42,519 | Exact trees |
| --- | ---: | ---: | ---: |
| Adaptive primary | 93.079% | 26,050 | 67/96 |
| Original insertions | 93.156% | 29,274 | 67/96 |
| Paralog-aware insertions | 93.163% | 29,621 | 67/96 |
| Original blocks | 93.205% | 26,050 | 67/96 |
| Paralog-aware blocks | 93.205% | 26,050 | 67/96 |

Compared with original insertion recovery, 30 families gained F1, none
lost F1 and 66 were unchanged. The mean gain was 0.0064 percentage points
(95% interval 0.0035–0.0102 from 5,000 paired family resamples). Of 8,905
additional correct inherited insertion pairs involving a retained multicopy
taxon in the untrimmed alternative, this rule recovered 343. Another four
came from pairs of single-copy taxa in mixed intervals. This is a modest
gain. Most potential recovery remains outside the rule.

For both block modes, the same six cuts removed 7,704 false pairs and no
true pairs. A separate regression on the previous panel protected the
fast region in D095 and retained the three correct cuts in D013, D017 and
D033. This is a known regression case. The fresh panel provides no new
example of the veto changing a result.

IQ-TREE 2.4.0 under GTR+G4 and ToyTree v4 evaluated 181 distinct inputs
across 480 outcomes. All within-family comparisons had RF distance zero.
Mean true split recovery was 97.10%. Both daughter clades were correct in
88/95 assessable families and their union was also correct in 85/95.
D007 lacked sufficient retained tips for that test. Among families with
both fragments and missing taxa, 11/24 trees were exact.

## What the added codons contribute

The 245 extra columns beyond the original insertion preview generated
442 pairwise codon comparisons. Their classifications use inherited site
identifiers and the translated residues of the observed codons.

| Pair type | Homologous | Misaligned |
| --- | ---: | ---: |
| Identical codons | 362 | 0 |
| Different codons encoding the same residue | 23 | 0 |
| Different amino acids | 37 | 20 |

All 20 mismatches involved five columns in two families. D016 gained four
spurious amino-acid differences at raw codon 172. D028 gained sixteen at
237–240. In each, two internally matching pairs occupied the same column,
but the pairs represented independent sites. None of the 417 comparisons
within duplicated clades incorrectly joined opposite daughter lineages.
Correct assignment of the gene copy does not establish site homology.

### Exploratory check after unblinding

Using the original within-interval identity thresholds, connect carriers
when they support one another. Requiring the whole carrier set to be
connected would discard all 20 false comparisons and ten genuine ones
(nine identical, one differing in amino acid) among the new additions.
In the original insertion additions it would also discard 338 genuine
pairs, including 88 amino-acid differences. This diagnostic is recorded in
`added-pairs.tsv` and is not a production filter. Validate it independently,
especially its potential to favor highly conserved sites.

These are correlated pair comparisons, not counts of independent
substitutions. No HyPhy analyses were run. The experiment does not estimate
bias in dN/dS or false-positive rates of selection tests. The next step is a
separate simulation with specified selection regimes and a true-alignment
control, evaluating false positives and power at matched branch lengths.

## Reproduce

From the repository root, set IQ to IQ-TREE 2.4.0 and choose a fresh output
directory. The second stage reuses fits only for identical labeled matrices.

```bash
out=analysis/paralog-replication
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m benchmarks.transfer.duplication_panel "$out" \
  --seed 137246938 \
  --workers 7
twig tree-infer \
  -i "$out/inputs/" \
  -o "$out/trees/" \
  --iqtree "$IQ" \
  --threads 1 \
  --workers 7 \
  --bootstrap 0 \
  --seed 418067
python -m benchmarks.transfer.paralog_panel "$out"
twig tree-infer \
  -i "$out/paralog/inputs/" \
  -o "$out/paralog/trees/" \
  --iqtree "$IQ" \
  --threads 1 \
  --workers 2 \
  --bootstrap 0 \
  --seed 418067
python -m benchmarks.transfer.duplication_results "$out" \
  --paralogs \
  --trees
python -m benchmarks.transfer.paralog_codons "$out" \
  --trees
```

Read `paralog/final-summary.tsv` for absolute results against adaptive
filtering. Use `paralog/final-changes.tsv` for differences relative to the
corresponding original method and `paralog/added-pairs.tsv` for individual
codons. Positions in that table are one-based in the raw codon alignment.
See `families/D028/paralog-insertions/audit.json` for the competing flank
scores. The CLI interface is described in the [alignment guide](../../docs/align.md#preview-insertions-divergent-blocks-and-individual-copy-masks).
