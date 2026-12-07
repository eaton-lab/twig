# twig diamond-pw

`twig diamond-pw` runs DIAMOND BLASTP for every ordered pair of samples in a
[manifest](data-guide.md#the-sample-manifest). It reads the `taxon` and `pep`
columns. A complete search includes queries in both directions and searches
within each sample, for a total of **n² directed searches**. Keep within-sample
searches enabled when passing the result to [`twig families`](families.md).

## Check protein identities

```bash
twig diamond-pw --samples samples.tsv --check-only
```

This prints each taxon, its protein count, and its sequence-inventory SHA-256.
It checks the inputs without invoking DIAMOND or writing a search directory.

Twig scopes the first token of each FASTA header by sample. For example,
`>g1.t1 kinase` in sample `SampleA` becomes `SampleA__g1.t1`. Twig escapes
punctuation reversibly and recognizes IDs already scoped to their own sample.
Duplicate IDs within a sample stop the search and report both headers and
record numbers. Reconcile duplicates against the CDS and annotation before
renaming. If relabeling is intentional, `twig format-fasta --map` records
the original header and chosen label. Link PEP and CDS records by identity,
since independent numbering by FASTA order can pair different genes.

## Run and resume the search

```bash
twig diamond-pw --samples samples.tsv -o search --jobs 4 --threads 8
```

Put `diamond` on your PATH or pass its executable path with `--binary`.
`--jobs` controls concurrent searches and `--threads` controls threads per
search, so this example requests up to 32 search threads. Twig starts with
the largest pairs by the product of total residues in the two samples.

Twig uses DIAMOND's `--more-sensitive` mode and an E-value cutoff of 0.001 by
default. Set `--evalue` to change the cutoff, `--min-bitscore` to use a bit
score cutoff in its place, or `--max-target-seqs` to override DIAMOND's target
limit. `--dbdir` sets a separate database cache directory.

Repeat the same command with the same output directory after an interruption.
Twig checks pair receipts and cached database checksums and reruns missing or
invalid work. Use a fresh directory when replacing an existing protein set or
changing search settings or the DIAMOND version.

| Output | Contents |
| --- | --- |
| `search.json` | Completion receipt with search settings, inventories, and hit checksums. Published after all pairs finish. |
| `inventory.tsv` | Sample and record indexes, scoped protein IDs, source headers, sequence digests, and isoform suffixes. The sequence digests use uppercase residues and include any supplied terminal stop marker. |
| `hits-I-J.tsv.gz` | Query index, subject index, and bit score for the directed pair. `I` and `J` are sample indexes. The numeric protein IDs are zero-based FASTA record indexes within the corresponding sample. |

Keep the receipt, inventory, and all hit files together for clustering.

## Extend a completed search

Add rows to a copy of the full manifest and give the expanded search a new
directory. Preview reuse before submitting the searches.

```bash
twig diamond-pw --samples expanded.tsv --extend-from search -o search-v2 --plan
twig diamond-pw --samples expanded.tsv --extend-from search -o search-v2 \
  --jobs 4 --threads 8
```

The plan checks inventories and reusable hit checksums, queries the DIAMOND
version, and reports the pair and thread counts without writing files.
Existing sample rows can move within the manifest. Each existing sample's
protein IDs, sequences, and FASTA record order must match the parent. Use
the same DIAMOND version and effective search settings. Job and thread
counts can change.

Adding a third sample to a complete two-sample search reuses four pairs and
adds five. Reused hits take up space in the child as independent
checksum-verified copies. Resume an interrupted extension with the same
parent and destination. After it completes, cluster the full new search with
`twig families`, since new proteins can change existing memberships.
