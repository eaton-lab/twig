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

## The sample manifest

- Include a header row using Twig's exact column names.
- Use tabs between cells and one row per sample. A spreadsheet can be exported
  as tab-separated text.
- Use absolute paths or paths relative to the directory containing
  `samples.tsv`. Sequence and annotation files can be plain text or gzip-compressed.
- Leave optional cells empty or omit the entire optional column. Include a cell
  for every header column on each row.

The following columns are useful for both datasets. The individual guides
describe additional input paths, release metadata, and evidence columns.

| Column | Requirement or default | Value |
| --- | --- | --- |
| `taxon` | Required | Unique sample label. Begin with an ASCII letter or digit and use letters, digits, periods, underscores, or hyphens. Reserve `__` for Twig. |
| `pep` | Required for DIAMOND | Protein FASTA. |
| `cds` | Required for family CDS export | Matching coding nucleotide FASTA. |
| `source_kind` | Defaults to genome input | Set to `genome` or `transcriptome` according to the sample. |
| `gff` | Recommended | Annotation in genomic coordinates for genomes or transcript coordinates for transcriptomes. The alias `annotation` is also accepted. |
| `proteins` | Optional | Expected number of submitted protein records for family export checks. |
| `specimen_id` | Optional | Voucher, individual, or specimen identifier. |
| `genetic_code` | Translation audit defaults to 1 | Positive integer genetic code. Translation checks currently assess code 1. |

### Mixed genome and transcriptome example

Use one header and leave the sample-specific optional cells empty when a file
does not apply. In this illustrative table, the genome sample has a genome
FASTA and the transcriptome sample has an assembled transcript FASTA and
a curated parent map.

```tsv
taxon	pep	cds	gff	source_kind	genome	transcripts	assembler_parent_map
SampleA	inputs/A.pep.fa.gz	inputs/A.cds.fa.gz	inputs/A.gff3.gz	genome	inputs/A.genome.fa.gz	""	""
VoucherB	inputs/B.pep.fa	inputs/B.cds.fa	inputs/B.orfs.gff3	transcriptome		inputs/B.transcripts.fa	inputs/B.parents.tsv
```

The genome and transcriptome guides explain how to prepare these optional
files. An `assembler_parent_map` applies to a transcriptome sample, and a
`transcripts` file requires a transcript-coordinate annotation and CDS.
An annotated relative used for external placements alone belongs in a
[separate reference manifest](prepare.md#register-a-reference-for-later-review).

## Check the inputs

Twig uses the first whitespace-delimited token in each FASTA header. Keep that
token unique within each sample FASTA and keep the source identifiers and full
headers available for review. Use the same taxon labels, PEP records, and PEP
order through search and preparation.

```bash
twig diamond-pw \
  --samples samples.tsv \
  --check-only
```

```bash
twig prepare \
  --samples samples.tsv \
  -o input-review/
```

The preparation audit identifies missing or ambiguous CDS links, checks
translation agreement, and records parent assignments. Review the tables in
`input-review/` using the relevant dataset guide before committing to an
all-pairs search.

Continue with the [orthofamily inference and analysis workflow](protein-families.md).
