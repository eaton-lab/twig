# Prepare reference genome datasets

For each sample, obtain the protein FASTA, CDS FASTA, and GFF3 from the same
annotation release. Keep the assembly accession or release, annotation version,
and source file names together. When you plan to validate genomic loci, also
obtain the genome FASTA used to build that annotation. Its contig names must
match the GFF3 sequence IDs.

Keep the annotated coding isoforms you intend to search, with their matching
CDS records. The annotation lets Twig link coding models to parent genes so that
alignment can compare alternative isoforms within each family.

## Sample manifest

The core family workflow uses `pep`, `cds`, and `gff`. The `genome` column
adds the assembly for coordinate-based analyses such as locus validation and
revision. You can leave it blank when running the protein search, family
clustering, and CDS export.

```tsv
taxon	source_kind	pep	cds	gff	genome
Orobanche_alba	genome	inputs/oral.pep.fa.gz	inputs/oral.cds.fa.gz	inputs/oral.gff3.gz	inputs/oral.genome.fa.gz
Arabidopsis_thaliana	genome	inputs/arth.pep.fa.gz	inputs/arth.cds.fa.gz	inputs/arth.gff3.gz	inputs/arth.genome.fa.gz
```

## Audit the coding models

1. Run `twig diamond-pw --samples samples.tsv --check-only` to check the
   protein IDs. Twig can scope the same accession separately in two samples.
2. Follow the [input audit example](prepare.md#audit-inputs-before-exporting-families) to create `input-review/`. Inspect
   `input-review/id-link-review.tsv` for missing or ambiguous CDS links and
   `input-review/translation-qc.tsv` for CDS–protein disagreements, terminal
   partial codons, and internal stops. Resolve ambiguous pairs against the
   original release and its annotation before running family CDS export.
3. Inspect the per-sample maps and `unresolved.tsv` under
   `input-review/isoform-parents/`. Confirm that known isoforms point to the
   expected annotated gene. Models without a resolved parent can be handled
   independently during alignment.
4. For genomic discrepancies, use [`twig locus-validate`](locus-validation.md)
   with the matching genome, annotation, CDS, and PEP. It reconstructs CDS from
   genomic coordinates and records evidence such as phase conflicts and
   out-of-bounds features. A stop or mismatch is a finding to review alongside
   that evidence.

Once the sample inputs are ready, run the [orthofamily workflow](protein-families.md).
For studies that require a focal species and outgroups in every alignment, see
the [public-panel coverage example](prepare.md#require-coverage-in-particular-taxon-sets).
