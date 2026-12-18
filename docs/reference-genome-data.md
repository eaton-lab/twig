# Prepare reference genome datasets

Create a tab-separated sample table (`samples.tsv`) describing the annotated
genomes in your study. Twig uses this table to connect the protein sequences
used for family inference to their coding sequences, gene models, and, when
available, genomic coordinates.

## Choose input files

Obtain the files for each sample from the same assembly and annotation release.
Keep all annotated coding isoforms you intend to include in family inference,
with their corresponding CDS records.

| File | Format | Purpose |
| --- | --- | --- |
| Protein sequences (PEP) | Amino-acid FASTA | Family inference using DIAMOND and MCL. |
| Coding sequences (CDS) | Nucleotide FASTA | Codon alignment and comparison of CDS with proteins. |
| Annotation | GFF3 or GTF | Links coding models to transcripts, parent genes, and genomic coordinates. |
| Genome assembly | Nucleotide FASTA | Genomic extraction and locus review. Contig IDs must match the annotation. |

Choose coding sequences from the CDS export rather than the full transcript
FASTA, which can contain untranslated regions. The protein and CDS FASTAs
can use different IDs if Twig can link them through annotation evidence.

### Derive missing CDS and protein FASTAs

If a release provides only a genome and GFF, `twig ingest` rebuilds each
CDS model from the genome using the GFF coordinates and phases and
translates it with the standard genetic code. It writes the FASTAs under
`derived/` in a new output directory together with a completed
`samples.tsv` that points to them. Use that manifest for `search` and
`graft`.

```bash
twig ingest -i samples.tsv -o ingested/
```

Rows that already supply both `cds` and `pep` are checked and passed through
(filtered of organelle genes, see [twig ingest](ingest.md)). Use
`--derive all` to rebuild every genome row; any provided files are then
compared by sequence and recorded in `provided_cds` and `provided_pep`.
`derived/<sample>.models.tsv` lists every model with its status: models on
missing contigs or with out-of-bounds or overlapping CDS are excluded, and
partial models, internal stops and special-translation annotations are
kept and flagged. When the GFF names contigs differently from the genome
FASTA, add a `seqid_map` column pointing to a two-column TSV
(`gff_seqid`, `fasta_seqid`); Twig writes a renamed GFF to `derived/` and
uses it in the completed manifest. Some repository exports, such as CoGe
GFFs, list CDS rows without a `Parent` (often with no gene or mRNA row) and
without phases. Twig groups such rows by their `Alias`, links them to a
transcript with that alias or adds a gene and mRNA marked
`twig_inferred_parent=true`, and infers the first-codon frame: frame 0 is
kept unless it has internal stops and exactly one other frame has none.
The normalized GFF in `derived/` records the inferred phases, and each
model's flags say whether its phase was inferred or unresolved.
Organelle contigs are found and removed automatically (see
[twig ingest](ingest.md#organelle-genes)). Use `--exclude-seqids` (names as in
the genome FASTA) to keep other contigs out of the protein set; their models
are listed as `excluded_seqid` and the genome is left unchanged.

**Wrong phase column.** Some GFF exports give a nonzero phase to CDS that
start at ATG, which shifts every protein by one or two bases. `twig ingest`
checks each sample: models whose stated phase leaves internal stops but whose
sequence alone gives a clean frame are flagged `gff_phase_suspect`. When that
covers at least 20 models and 1% of the sample, it logs a warning naming the
sample. Nothing changes until you opt in by adding a `cds_phase` column to
`samples.tsv` with `infer` for that sample (`gff`, the default, uses the GFF).
Inferred frames are logged, flagged `phase_inferred_N`, counted as
`phase_changed` in `ingest.json`, and written into the sample's normalized GFF.
Confirm against the authors' CDS when one is available.
`ingest.json` records checksums of every input and output and per-sample counts.

## Format the sample table

- Include a header row with the exact column names shown below.
- Separate columns with tabs, and put each sample on its own row. A spreadsheet
  can be exported as tab-separated text.
- Use a unique `taxon` label for every sample. Begin with an ASCII letter or
  digit and use letters, digits, periods, underscores, or hyphens. Reserve
  `__` for Twig's sample-scoped protein IDs.
- Paths may be absolute or relative to the directory containing `samples.tsv`.
  FASTA and annotation files can be plain text or gzip-compressed.
- Omit unused optional columns or leave their cells empty. Each row should
  contain the same number of tab-separated cells as the header.

For a protein search, only `taxon` and `pep` are required. Include `cds` to
export coding sequences for alignment, and add `gff` to resolve gene parents.
The following is an illustrative table for two annotated samples.

```tsv
taxon	pep	cds	gff
SampleA	inputs/A.pep.fa.gz	inputs/A.cds.fa.gz	inputs/A.gff3.gz
SampleB	inputs/B.pep.fa.gz	inputs/B.cds.fa.gz	inputs/B.gff3.gz
```

For a larger study, simply add more rows. To combine genome and transcriptome
samples, include `source_kind` and set it to `genome` or `transcriptome` on
each row. [Transcriptome input options](transcriptome-data.md)

## Supported columns

### Sequence and annotation inputs

| Column | Requirement or default | Value |
| --- | --- | --- |
| `taxon` | Required | Unique sample label used throughout the workflow. |
| `pep` | Required for DIAMOND | Path to the protein FASTA. |
| `cds` | Required for family CDS export | Path to the matching coding nucleotide FASTA. |
| `gff` | Recommended | Path to the annotation. The column name `annotation` is also accepted. If both are populated, their paths must agree. |
| `genome` | Optional for family inference | Path to the source genome assembly. Supply it with the annotation for genomic locus validation. |
| `source_kind` | Defaults to genome input | Use `genome` for an annotated reference assembly. |
| `proteins` | Optional | Expected number of submitted protein records used to check family export counts. |

### Metadata and locus evidence

These columns allow Twig to record the release of each sample and prepare
inputs for the locus-validation workflow.

| Column | Requirement or default | Value |
| --- | --- | --- |
| `specimen_id` | Optional | Voucher, individual, or specimen identifier. |
| `assembly_release` | Required for a generated locus-validation manifest | Assembly accession or version label. |
| `annotation_release` | Required for a generated locus-validation manifest | Annotation release or version label. |
| `compartment` | Required for a generated locus-validation manifest | `nuclear`, `plastid`, or `mitochondrial`. |
| `genetic_code` | Translation audit defaults to 1 | Positive integer genetic code. Specify it explicitly for locus validation. Translation checks currently assess code 1. |
| `id_map` | Optional | TSV of explicit annotation, CDS, and protein identities for locus validation. |
| `phase_review` | Optional | JSON documenting an explicitly reviewed annotation phase convention for locus validation. |
| `validation_manifest` | Optional | Path to the `manifest.json` of a completed locus-validation run for this genome and annotation. |

For example, a genome study with release metadata could use the following
table (the release labels and locations are illustrative).

```tsv
taxon	pep	cds	gff	genome	source_kind	specimen_id	assembly_release	annotation_release	compartment	genetic_code
SampleA	inputs/A.pep.fa.gz	inputs/A.cds.fa.gz	inputs/A.gff3.gz	inputs/A.genome.fa.gz	genome	VoucherA	A-v1	A-ann-v1	nuclear	1
SampleB	inputs/B.pep.fa.gz	inputs/B.cds.fa.gz	inputs/B.gff3.gz	inputs/B.genome.fa.gz	genome	VoucherB	B-v2	B-ann-v1	nuclear	1
```

### Resolve identifiers and alternative isoforms

Twig uses the first whitespace-delimited token of a FASTA header as the source
identifier. For example, the header `>g12.t1 predicted protein` belongs to
`g12.t1`. The same identifier may occur in different samples, but it must be
unique within each FASTA. Twig scopes identifiers by sample and records the
source-to-exported ID links.

If the GFF identifies `g12.t1` and `g12.t2` as coding models of the same
parent gene, Twig can use this information during alignment. Keep original
FASTA identifiers and matching parent annotations so that the alternatives
can be compared.

When explicit model IDs are needed for locus validation, point the optional
`id_map` column to a TSV with these three columns. Use the original identifiers
in the annotation and FASTA exports.

```tsv
transcript_id	cds_id	protein_id
g12.t1	cds-12.1	protein-12.1
g12.t2	cds-12.2	protein-12.2
```

See [locus validation](locus-validation.md) for the mapping rules and the
[reviewed phase conventions](locus-validation.md#explicit-review-of-mixed-phase-encodings).
Family preparation resolves CDS links from FASTA identity and supported
annotation aliases. Inspect its link audit to catch discrepancies before
clustering or alignment.

## Check the inputs

From the project directory, check the protein identifiers before submitting a
full search.

```bash
twig search \
  --samples samples.tsv \
  --check-only
```

Then audit the available CDS and annotation files without specifying family
memberships.

```bash
twig graft \
  --samples samples.tsv \
  -o input-review/
```

Inspect these outputs before moving on.

| Output | What to check |
| --- | --- |
| `input-review/id-link-review.tsv` | Missing or ambiguous CDS links. |
| `input-review/translation-qc.tsv` | CDS–protein agreement, partial terminal codons, and internal stops. |
| `input-review/isoform-parents/` | Resolved parent gene maps and unresolved assignments, when annotations are available. |
| `input-review/locus-references.tsv` | Availability of genome and annotation inputs and missing metadata for locus validation. |

Resolve ambiguous links against the original files and annotation release.
A translation discrepancy warrants inspection alongside the genomic evidence.
Models without a resolved parent are handled independently during alignment.

## Optional genome-coordinate validation

If all four sequence and annotation inputs and the required release metadata
are supplied, `twig graft` writes `input-review/locus-validate.json`
for those genome samples. Use it to compare the CDS and protein exports with
the sequence reconstructed from the genome annotation.

```bash
twig locus-validate \
  --manifest input-review/locus-validate.json \
  --stage baseline \
  -o validation/
```

For later alignment review, the `validation_manifest` column can link each
sample to the resulting run's `manifest.json`. Twig verifies the source
checksums and can use the validated coordinate index to trace disputed CDS
intervals to their original exons. See [locus validation](locus-validation.md)
and [fragment review](macse-prep.md#review-proposed-fragment-boundaries).

Continue with the [orthofamily workflow](protein-families.md). For studies with
focal taxa and outgroups, see [family coverage rules](graft.md#require-coverage-in-particular-taxon-sets).
