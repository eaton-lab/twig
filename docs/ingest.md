# twig ingest

`twig ingest` is the first step of every Twig analysis. It checks every column
and input file named in `samples.tsv` (see the [sample sheet reference](sample-sheet.md)), derives CDS and protein FASTAs where a genome row lacks
them, removes organelle genes, and writes a checked `samples.tsv` with an
`ingest.json` receipt. [`twig search`](search.md) and [`twig graft`](graft.md)
accept only a sheet written by ingest, and only while every file it names is
unchanged.

```bash
twig ingest \
  -i samples.tsv \
  -o ingested/ \
  --workers 8
```

On a cluster, give ingest a whole node and pass the core count, for example
`--workers "$SLURM_CPUS_PER_TASK"`. Samples are processed in parallel.

## What ingest does to each sample

| Row supplies | Ingest |
| --- | --- |
| `genome` and `gff`, no `cds` or `pep` | Rebuilds every CDS model from the genome and translates it. See [reference genome data](reference-genome-data.md#derive-missing-cds-and-protein-fastas). |
| `cds` and `pep` (and usually `gff` and `genome`) | Checks the files and passes them through. If the genome has organelle contigs, writes filtered copies to `derived/`. |
| `source_kind=transcriptome` | Checks the files and passes them through. |

`--derive all` rebuilds every genome row and compares the result with any
supplied files, recorded in `provided_cds` and `provided_pep`.

Every sample then gets the same checks:

- **Protein IDs.** Each protein FASTA must have unique, non-empty IDs that
  Twig can scope to its sample.
- **Protein-to-CDS links.** Each protein must link to exactly one CDS through
  its ID or the GFF. Unresolved links are listed in
  `review/id-link-review.tsv`, and translation checks in
  `review/translation-qc.tsv`.

If any link is unresolved, ingest still writes its output so you can review it,
then exits with an error. `ingest.json` records the failure, and search and
graft refuse the sheet until a new ingest run passes.

## Organelle genes

Chloroplast and mitochondrial genes form large, conserved, high-copy families,
and circular-genome GFFs often repeat gene IDs. Ingest removes them by default.
A contig counts as an organelle when any of these hold:

- its GFF `region` row has `genome=chloroplast`, `mitochondrion` or `plastid`
  (NCBI RefSeq and GenBank exports);
- its genome FASTA description names the organelle, as in
  `>NC_000932.1 Arabidopsis thaliana chloroplast, complete genome`;
- its name is a standard organelle name such as `ChrC`, `ChrM`, `Pt`, `Mt` or
  `chloroplast`.

Derived samples simply skip models on those contigs. For samples that supply
their own CDS and protein files, ingest filters those files rather than
rebuilding them: each record is matched to its GFF model, and records on
organelle contigs are dropped. The GFF is also rewritten without the organelle
contigs, so later steps never see them.

| File | Contents |
| --- | --- |
| `review/organelles.tsv` | Each organelle contig: sample, seqid, kind, evidence, action and model count. |
| `review/organelle-records.tsv` | Supplied records that were removed, that matched both organelle and nuclear models (kept), or that matched no GFF model and could not be checked (kept). |

A sample whose assembly contains only organelle contigs is kept whole as an
organelle genome (action `organelle_genome`). A sheet that mixes organelle
genomes with nuclear samples stops unless you add `--keep-organelles`, for
example to study organelle-to-nucleus transfers.

Use `--keep-organelles` to keep the genes. The contigs are still listed, with
the action `kept`.

## Transcriptome isoform parents

Twig needs to know which proteins in a transcriptome are alternative isoforms
of one gene. Give each transcriptome row one of:

- `corset_clusters`: Corset's `clusters.txt` (transcript, cluster; no header).
  Ingest joins each protein to its source transcript (through the
  transcript-coordinate GFF, or by dropping an ORF suffix such as `.p1`) and
  writes `derived/<sample>.parents.tsv`. The checked sheet points
  `assembler_parent_map` at it and keeps the original in
  `provided_corset_clusters`.
- `assembler_parent_map`: a TSV with `protein_id` and `parent_id`.

Ingest stops on a transcript or protein listed twice, a blank cluster, IDs
that are not this sample's (most source transcripts missing from the clusters
file, or Corset transcripts missing from the `transcripts` FASTA), or a
malformed file. Proteins without a cluster are expected, because Corset drops
transcripts with few reads; they are counted, not refused.

When a transcriptome has no map, ingest checks whether it keeps isoforms and
warns if so. It recognizes Trinity, rnaSPAdes, Oases and EvidentialGene
transcript names; add an `isoform_pattern` column with a regex containing a
`(?P<gene>...)` group for other assemblers. If no naming rule fits, it counts
proteins that are identical to, or share a full 30-residue start or end with,
another protein in the sample. More than 5% of genes with several isoforms, or
of proteins that are near-copies, triggers the warning. Set `isoforms=collapsed`
for assemblies already reduced to one transcript per gene.

`review/parent-maps.tsv` lists, per sample, the map source, proteins with and
without a parent, the naming rule found, genes with several isoforms, genes
that the map splits into several parents, and the outcome.

## Outputs

| Path | Contents |
| --- | --- |
| `samples.tsv` | The checked sheet. Pass it to `twig search` and `twig graft`. |
| `derived/` | Derived or filtered CDS, protein and GFF files, and per-model tables for derived samples. |
| `review/` | Link, translation, organelle and parent-map review tables. |
| `ingest.json` | SHA-256 of the sheet and every file it names, per-sample counts, organelle contigs and check results. |

Search and graft compare these SHA-256 digests before they start. If you edit
an input, rerun ingest into a new directory.
