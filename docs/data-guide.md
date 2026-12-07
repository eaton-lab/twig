# Prepare inputs for orthofamily analysis

Start with one row per study sample and a protein FASTA (PEP) for each row.
For the alignment workflow, supply the corresponding coding sequences (CDS).
Each protein and its CDS should describe the same coding model. Twig uses the
`taxon` label as the sample identifier throughout the workflow. For voucher-based
studies, distinct vouchers can have distinct labels within the same species.

- [Reference genomes](reference-genome-data.md) covers annotated genome releases,
  gene parents, and genomic validation.
- [Transcriptomes](transcriptome-data.md) covers ORF prediction, transcript
  coordinates, and within-voucher parent maps.

## The sample manifest

Create a tab-separated file named `samples.tsv`. Use one header row and leave
optional cells empty when a field is unavailable. Use absolute paths or paths
relative to the manifest. The sequence and annotation inputs can be plain text
or gzip-compressed. A project can include both genome and transcriptome rows.

| Column | What to supply |
| --- | --- |
| `taxon` | A unique sample label. Start with an ASCII letter or digit. After that, use only ASCII letters, digits, periods, underscores, and hyphens. Twig reserves `__` for scoping IDs. |
| `pep` | Protein FASTA. Required by `twig diamond-pw`. |
| `cds` | Matching coding nucleotide FASTA for family CDS export. |
| `source_kind` | `genome` for reference annotations or `transcriptome` for expressed transcript assemblies. An empty cell is treated as genome input. |
| `gff` | Annotation for the coding models. Use genome coordinates for genome rows and transcript coordinates for transcriptome rows. `annotation` is an accepted alias. |
| `genome` | Genome assembly FASTA for coordinate-based locus checks on genome rows. |
| `transcripts` | Assembled transcript FASTA for optional CDS extraction checks. Requires a transcriptome row with both `cds` and `gff`. |
| `assembler_parent_map` | Optional protein-to-parent TSV for a transcriptome row. |
| `genetic_code` | Optional translation table number. The translation audit assesses code 1 by default and records other codes as unassessed. |

Twig uses the first whitespace-delimited token in each FASTA header. Keep that
token unique within each sample FASTA. Preserve the full original header and
the source release so you can trace the exported IDs. Keep the same taxon labels,
PEP records, and PEP order through search and preparation.

Run the [protein identity preflight](diamond-pw.md#check-protein-identities) and
[CDS input audit](prepare.md#audit-inputs-before-exporting-families) before
committing to an all-pairs search. Continue with the
[orthofamily workflow](protein-families.md).
