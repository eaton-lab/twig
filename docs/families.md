# twig families

`twig families` builds a protein similarity graph from a completed
[`twig diamond-pw`](diamond-pw.md) search and clusters it with Markov
clustering (MCL). Provide the whole search directory, including its
`search.json`, `inventory.tsv`, and all directed hits. Put `mcl` on your PATH
or pass its executable path with `--mcl`.

```bash
twig families \
  --search search/ \
  --threads 8 \
  -o families/
```

This command clusters the [reference-genome panel](examples/reference-genome-panel.md)
with the default pair-fit scoring and inflation of 1.2. Choose a new output
directory for each run. `--threads` sets the MCL thread
count and controls concurrency during score normalization, with up to four
sample-pair score blocks processed at once. Lower it when the largest pairs
use too much memory.

To compare inflation values on this same graph, run
[twig families-calibrate](families-calibrate.md). It keeps this directory intact
and suggests smaller alignment groups separately from the full HGT families.

## Choose scoring and inflation

- **`pair-fit`** (default) fits a length correction for each ordered sample
  pair and estimates the minimum connection score for each protein from
  reciprocal best hits.
- **`geometric-rbh`** divides each bit score by the geometric mean of the
  protein lengths. It uses ratios from unique reciprocal best hits to adjust
  thresholds across samples.

Both scoring modes follow [OrthoFinder 3.2 score normalization](https://github.com/OrthoFinder/OrthoFinder/blob/v3.2/src/orthofinder/mcl_orthogroups/score_normalisation.py).
MCL inflation defaults to 1.2. Higher values generally give smaller clusters.
To compare settings, reuse the same searches and choose a new destination.

```bash
twig families --search search -o families-geometric \
  --scoring geometric-rbh --inflation 1.2 --threads 12
```

Compare sets of `(taxon, protein_id)` pairs across runs. Rank-based family
numbers can change when family sizes or the order of tied families change.
Compare unassigned proteins as well. Each multi-protein cluster is a family.
Singleton proteins are unassigned. The graph can group paralogs and isoforms
in the same family. The reviewed alignments and gene trees carry the evidence
for assessing relationships among those copies.

In the 16-genome benchmark, both modes used the same archived DIAMOND hits on
Moto at inflation 1.2. `pair-fit` reproduced all 28,626 archived OrthoFinder
MCL families by membership. `geometric-rbh` produced 17,790 families, of which
10,093 matched an archived family exactly. These counts measure agreement
with the archived partition. The [CDS handoff and coverage example](prepare.md#require-coverage-in-particular-taxon-sets)
shows how the `pair-fit` families were used on brain.

## Inspect outputs and export CDS

| Output | Contents |
| --- | --- |
| `memberships.tsv` | One row per searched protein, with `orthogroup`, `taxon`, and `protein_id`. A blank orthogroup marks an unassigned protein. |
| `unassigned.tsv` | The unassigned subset, with taxon and protein IDs. |
| `twig-families.json` | Search and inventory checksums, per-taxon protein digests, scoring and MCL settings, and output checksums and counts. |
| `mcl.log` | MCL process output. |

Keep `memberships.tsv` beside `twig-families.json`. Give only the membership
table to [`twig prepare`](prepare.md#export-cds-for-a-native-family-run) using
`--groups`. Preparation exports CDS and applies the study's taxon coverage
rules. Alignment handles isoform selection.
