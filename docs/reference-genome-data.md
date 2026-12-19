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

## Format the sample sheet

Each row needs an `id` and either `genome` and `gff` (ingest derives the CDS
and proteins) or the authors' `cds` and `pep`. Supplying all four lets ingest
compare and filter the authors' files. The
[sample sheet reference](sample-sheet.md) lists every column, including the
release labels and locus-validation files.

```tsv
id	genome	gff	cds	pep
SampleA	inputs/A.genome.fa.gz	inputs/A.gff3.gz	inputs/A.cds.fa.gz	inputs/A.pep.fa.gz
SampleB	inputs/B.genome.fa.gz	inputs/B.gff3.gz		
```

For phased assemblies, give each haplotype its own row with the same `id` and
a `haplotype` label. To combine genome and transcriptome samples, add
`source_kind` to each row. [Transcriptome input options](transcriptome-data.md)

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

Run [`twig ingest`](ingest.md) from the project directory before the search.

```bash
twig ingest \
  -i samples.tsv \
  -o ingested/
```

Inspect these outputs before moving on.

| Output | What to check |
| --- | --- |
| `ingested/review/id-link-review.tsv` | Missing or ambiguous CDS links. Ingest fails until these are resolved. |
| `ingested/review/translation-qc.tsv` | CDS–protein agreement, partial terminal codons and internal stops. |
| `ingested/review/organelles.tsv` | Organelle contigs found and removed. |
| `ingested/derived/<id>.models.tsv` | Status and flags of every derived model. |

Resolve ambiguous links against the original files and annotation release.
A translation discrepancy warrants inspection alongside the genomic evidence.
Graft resolves gene parents from the GFF; models without a resolved parent are
handled independently during alignment.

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
focal samples and outgroups, see [family coverage rules](graft.md#require-coverage-in-particular-assembly-sets).
