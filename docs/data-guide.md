# Prepare inputs for orthofamily analysis

Twig starts with protein sequences (PEP) for family inference and their
corresponding coding nucleotide sequences (CDS) for codon alignment. A
tab-separated sample table (`samples.tsv`) connects the sequence files and
any available annotations to the samples in your study.

## Choose your dataset

| Dataset | Inputs to prepare | Guide |
| --- | --- | --- |
| Annotated reference genomes | Protein and CDS exports, GFF3/GTF, and optionally the matching genome and release metadata. | [Reference genome datasets](reference-genome-data.md) |
| Assembled transcriptomes | Predicted ORF proteins and CDS, optionally transcript-coordinate annotation, source transcripts, and within-sample parent maps. | [Transcriptome datasets](transcriptome-data.md) |

A study can include both dataset types in the same sample table. Use distinct
sample labels for separate assemblies or vouchers, even within the same species.

## The sample sheet

Describe every assembly in one tab-separated `samples.tsv`, one row per
assembly. Each row needs an `id` plus either `genome` and `gff` or `cds` and
`pep`. The [sample sheet reference](sample-sheet.md) lists every column.
Genome and transcriptome rows can share one sheet:

```tsv
id	pep	cds	gff	source_kind	genome	transcripts	corset_clusters
SampleA	inputs/A.pep.fa.gz	inputs/A.cds.fa.gz	inputs/A.gff3.gz	genome	inputs/A.genome.fa.gz		
VoucherB	inputs/B.pep.fa	inputs/B.cds.fa	inputs/B.orfs.gff3	transcriptome		inputs/B.transcripts.fa	inputs/B.clusters.txt
```

The genome and transcriptome guides explain how to prepare these files.
An annotated relative used only for external placements belongs in a
[separate reference sheet](graft.md#register-a-reference-for-later-review).

## Check the inputs

Run [`twig ingest`](ingest.md) on the sheet before anything else. It checks
protein IDs, protein-to-CDS links and translations, derives missing CDS and
proteins, removes organelle genes, and checks transcriptome parent maps.

```bash
twig ingest \
  -i samples.tsv \
  -o ingested/
```

Review the tables in `ingested/review/` using the relevant dataset guide, then
pass `ingested/samples.tsv` to `twig search` and `twig graft`.

Continue with the [orthofamily inference and analysis workflow](protein-families.md).
