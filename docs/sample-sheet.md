# Sample sheet reference

Every Twig analysis starts from one tab-separated `samples.tsv` with a header
row and one row per assembly. Pass it to [`twig ingest`](ingest.md), which
checks every column listed here and writes the sheet that `twig search` and
`twig graft` use. Paths may be absolute or relative to the sheet's folder.

## What each row needs

Every row needs an `id` and one of these:

- `genome` and `gff`: ingest derives `cds` and `pep` when they are missing;
- `cds` and `pep`: the authors' files, checked and passed through;
- `source_kind=transcriptome` with `cds` and `pep`.

## Identity

| Column | Required | Meaning |
| --- | --- | --- |
| `id` | Yes | One sample: one organism. It is the tip label in every species tree and, for an unphased sample, the prefix of every protein ID. Start with a letter or digit; use letters, digits, periods, underscores or hyphens, and no `__`. |
| `haplotype` | No | Haplotype label when one `id` has several phased assemblies. Rows that share an `id` must each have a different haplotype. |

Each row is one **assembly**. Twig labels it `<id>_h<haplotype>` (or
`<id>_<haplotype>` when the haplotype already starts with a letter, such as
`hap1`), or just `<id>` when unphased. Protein IDs and per-assembly files use
that label. The haplotypes of one `id` count as one **sample** in
`--min-samples` and in species trees. Different `id`s are never merged.

```text
id	haplotype	genome	gff
s1	1	s1.hap1.fa	s1.hap1.gff3
s1	2	s1.hap2.fa	s1.hap2.gff3
s2		s2.fa	s2.gff3
```

## Files

| Column | Use |
| --- | --- |
| `genome` | Genome FASTA. Needed to derive CDS and proteins, to find organelle contigs, and for locus checks. |
| `gff` | GFF3 for the genome, or the transcript-coordinate ORF annotation for a transcriptome. |
| `cds` | CDS FASTA. Derived by ingest when missing. |
| `pep` | Protein FASTA. Derived by ingest when missing. |
| `transcripts` | Assembled transcripts, for transcriptomes. Lets ingest check each CDS against its transcript and lets reference review place whole transcripts. |
| `seqid_map` | Two-column TSV (`gff_seqid`, `fasta_seqid`) when GFF contig names differ from the genome. |
| `corset_clusters` | Corset `clusters.txt`, for transcriptomes. Ingest turns it into `assembler_parent_map`. |
| `assembler_parent_map` | TSV of `protein_id` and `parent_id`, for transcriptomes. |
| `id_map` | Explicit annotation, CDS and protein IDs, for locus validation. |
| `phase_review` | Reviewed phase-convention JSON, for locus validation. |
| `validation_manifest` | `manifest.json` of a completed locus-validation run for this genome and GFF. |

## Settings

| Column | Values | Default |
| --- | --- | --- |
| `source_kind` | `genome` or `transcriptome` | `genome` |
| `genetic_code` | `1` or `11` | `1` |
| `cds_phase` | `gff` uses the GFF phase column; `infer` infers frames from the sequence | `gff` |
| `isoforms` | `collapsed` for transcriptomes already reduced to one transcript per gene | blank |
| `isoform_pattern` | Regex with a `(?P<gene>...)` group, for transcript names Twig does not recognize | blank |
| `reference_role` | `anchor` or `supplemental`, for [reference review in graft](graft.md) | `anchor` |
| `assembly_release` | Assembly accession or version label, for locus validation | blank |
| `annotation_release` | Annotation release or version label, for locus validation | blank |

Code 11 (plastids) uses the same amino acids as code 1, so Twig translates
both the same way. Codes that reassign codons, as in many animal and fungal
mitochondria, are not supported yet.

## Organelle genomes

Ingest removes organelle contigs from nuclear assemblies (see
[twig ingest](ingest.md#organelle-genes)). A row whose assembly contains only
organelle contigs is kept whole as an organelle genome. Analyze organelle
genomes in their own sheet. To analyze them together with nuclear samples, for
example to study organelle-to-nucleus transfers, run ingest with
`--keep-organelles`.

## Columns written by ingest

The checked sheet adds these columns. You do not fill them in.

| Column | Contents |
| --- | --- |
| `assembly` | The assembly label: the `id`, or `<id>_h<haplotype>` for a phased sample. |
| `provided_cds`, `provided_pep` | The original files when ingest derived or filtered new ones. |
| `provided_corset_clusters` | The original Corset file behind `assembler_parent_map`. |

## Older column names

These still work until a later release. Ingest prints a warning for each one.

| Old column | Now |
| --- | --- |
| `taxon` | `id` |
| `sample`, `individual` | `id` and `haplotype` |
| `specimen_id` | `id` |
| `annotation` | `gff` |
| `proteins` | Ignored. Graft checks the protein counts that ingest recorded. |
| `compartment` | Ignored. Organelle genomes are detected. |
| `sex` | Ignored. |

Ingest keeps any other column unchanged and warns about it. When a column name
is close to a known one, the warning suggests it.
