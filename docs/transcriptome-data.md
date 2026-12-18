# Prepare transcriptome datasets

Create a tab-separated sample table (`samples.tsv`) describing the assembled
transcriptomes in your study. Twig uses it to link predicted proteins to their
coding sequences, source transcripts, and inferred parent groups.

**Twig's standard de novo transcriptome workflow uses Corset to group
assembled transcripts for isoform selection.** Prepare a Corset-derived
parent map and a transcript-coordinate ORF annotation for each sample.

## Choose input files

Predict open reading frames (ORFs) on the full set of chimera-screened
assembled transcripts before selecting a representative per Trinity gene or
Corset cluster. A shorter transcript can encode a more complete protein because
transcript length includes untranslated regions. Keep the candidate proteins,
their corresponding CDS records, and the source transcript ID of each ORF.

| File | Format | Purpose |
| --- | --- | --- |
| Protein sequences (PEP) | Amino-acid FASTA | Family inference using DIAMOND and MCL. |
| Coding sequences (CDS) | Nucleotide FASTA | Codon alignment and comparison of CDS with proteins. |
| ORF annotation | Transcript-coordinate GFF3 or GTF | Links predicted coding models to source transcripts and their coordinates. Important for resolving ORF identities and parent relationships. |
| Assembled transcripts | Nucleotide FASTA | Checks CDS extraction against the original assembly. |
| Corset-derived parent map | TSV | Supplies groups of candidate isoforms for Twig to select among within each family. |

Keep the PEP and CDS exports from the same ORF prediction run. Use the original
assembled transcript FASTA and matching transcript-coordinate annotation for
extraction checks. The CDS FASTA contains the coding sequence of each predicted
ORF, while the transcript FASTA can include untranslated regions.

**Keep the GFF and the Corset cluster assignments.** The GFF connects each
predicted ORF to its source transcript. Corset groups transcripts using
shared RNA-seq reads and expression patterns, providing evidence that
alternative transcripts may come from the same expressed locus. Together,
these inputs let you associate each predicted protein with a candidate
parent group. Twig uses those groups to select a representative based on
homology and alignment evidence within each family.

Provide both the GFF and a Corset-derived parent map for every transcriptome
sample in the standard workflow. Carry alternative transcripts into the workflow so
Twig can evaluate their coding sequences before choosing a representative.
PEP and CDS alone suffice for sequence comparisons, but provide limited
information about relationships among alternative transcripts.

??? note "Standard de novo transcriptome assembly workflow"

    1. **Assemble transcripts with Trinity.** Start with quality-controlled
       RNA-seq reads from each study sample. Retain the assembled transcript
       FASTA, original identifiers, and Trinity gene-to-transcript map.
       [Trinity documentation](https://github.com/trinityrnaseq/trinityrnaseq/wiki)

    2. **Check assembly quality.** Screen the assembled transcripts for
       contamination and chimeras before preparing the final input FASTA.
       Preserve the transcript IDs through filtering.

    3. **Predict ORFs with TransDecoder.** Retain the paired protein and
       CDS FASTAs and the transcript-coordinate GFF3 from the same prediction
       run. [TransDecoder documentation](https://github.com/TransDecoder/TransDecoder/wiki)

    4. **Cluster transcripts with Corset.** Map the sample's reads back to
       the retained transcript assembly, preserving multiple read placements,
       and use the alignments with Corset. Keep its transcript-to-cluster
       assignments in `clusters.txt`.
       [Corset documentation](https://github.com/Oshlack/Corset/wiki)

    5. **Give Twig the Corset clusters.** Add a `corset_clusters` column
       pointing to the sample's `clusters.txt`. `twig ingest` joins each
       predicted protein to its source transcript and its cluster, checks the
       file, and writes the protein-to-parent map. A hand-built
       `assembler_parent_map` (`protein_id`, `parent_id`) also works. See
       [transcriptome isoform parents](ingest.md#transcriptome-isoform-parents).

## Format the sample table

- Include a header row with the exact column names shown below.
- Separate columns with tabs and put each sample on its own row. A spreadsheet
  can be exported as tab-separated text.
- Use a unique `taxon` label for each sample or voucher. Begin with an ASCII
  letter or digit and use letters, digits, periods, underscores, or hyphens.
  Reserve `__` for Twig's sample-scoped protein IDs.
- Paths may be absolute or relative to the directory containing `samples.tsv`.
  FASTA, annotation, and parent-map files can be plain text or gzip-compressed.
- Omit unused optional columns or leave their cells empty. Each row should
  contain the same number of tab-separated cells as the header.

Start with this sample table, including the predicted ORF
annotation and a separate Corset-derived parent map for each voucher. Set `source_kind` to
`transcriptome` for both rows.

| `taxon` | `pep` | `cds` | `gff` | `assembler_parent_map` | `source_kind` |
| --- | --- | --- | --- | --- | --- |
| DE127 | inputs/DE127.pep.fa | inputs/DE127.cds.fa | inputs/DE127.orfs.gff3 | inputs/DE127.parents.tsv | transcriptome |
| KY15 | inputs/KY15.pep.fa | inputs/KY15.cds.fa | inputs/KY15.orfs.gff3 | inputs/KY15.parents.tsv | transcriptome |

??? note "Copy as TSV"

    ```tsv
    taxon	pep	cds	gff	assembler_parent_map	source_kind
    DE127	inputs/DE127.pep.fa	inputs/DE127.cds.fa	inputs/DE127.orfs.gff3	inputs/DE127.parents.tsv	transcriptome
    KY15	inputs/KY15.pep.fa	inputs/KY15.cds.fa	inputs/KY15.orfs.gff3	inputs/KY15.parents.tsv	transcriptome
    ```

Add `transcripts` if you also have the original assembled transcript FASTA
and want to check CDS extraction from its annotated coordinates.

## Supported columns

### Sequence and annotation inputs

| Column | Requirement or default | Value |
| --- | --- | --- |
| `taxon` | Required | Unique sample label used throughout the workflow. |
| `pep` | Required for DIAMOND | Path to the predicted protein FASTA. |
| `cds` | Required for family CDS export | Path to the matching predicted coding nucleotide FASTA. |
| `source_kind` | Specify for transcriptomes | Use `transcriptome`. An empty value is treated as genome input. |
| `gff` | Expected input | Path to the ORF annotation in transcript coordinates, used to link coding models to source transcripts and resolve parents. The alias `annotation` is also accepted. If both are populated, their paths must agree. |
| `transcripts` | Optional | Path to the assembled transcript FASTA. Requires `source_kind=transcriptome`, `cds`, and `gff`. |
| `corset_clusters` | Expected input for isoform selection | Path to the sample's Corset `clusters.txt`. Ingest builds the protein-to-parent map from it. |
| `assembler_parent_map` | Alternative to `corset_clusters` | Path to a sample-specific protein-to-parent TSV (`protein_id`, `parent_id`). Requires transcriptome protein identities. |
| `isoform_pattern` | Optional | Regex with a `(?P<gene>...)` group for transcript names from assemblers Twig does not recognize. |
| `isoforms` | Optional | `collapsed` for assemblies already reduced to one transcript per gene; silences the missing-parent-map warning. |
| `proteins` | Optional | Expected number of submitted protein records used to check family export counts. |

### Metadata and locus evidence

| Column | Requirement or default | Value |
| --- | --- | --- |
| `specimen_id` | Optional | Voucher, individual, or specimen identifier. |
| `genetic_code` | Translation audit defaults to 1 | Positive integer genetic code. Translation checks currently assess code 1. |

The following extends the standard table with source transcript FASTAs
and voucher metadata.

| `taxon` | `pep` | `cds` | `gff` | `transcripts` | `assembler_parent_map` | `source_kind` | `specimen_id` | `genetic_code` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DE127 | inputs/DE127.pep.fa | inputs/DE127.cds.fa | inputs/DE127.orfs.gff3 | inputs/DE127.transcripts.fa | inputs/DE127.parents.tsv | transcriptome | DE127 | 1 |
| KY15 | inputs/KY15.pep.fa | inputs/KY15.cds.fa | inputs/KY15.orfs.gff3 | inputs/KY15.transcripts.fa | inputs/KY15.parents.tsv | transcriptome | KY15 | 1 |

??? note "Copy as TSV"

    ```tsv
    taxon	pep	cds	gff	transcripts	assembler_parent_map	source_kind	specimen_id	genetic_code
    DE127	inputs/DE127.pep.fa	inputs/DE127.cds.fa	inputs/DE127.orfs.gff3	inputs/DE127.transcripts.fa	inputs/DE127.parents.tsv	transcriptome	DE127	1
    KY15	inputs/KY15.pep.fa	inputs/KY15.cds.fa	inputs/KY15.orfs.gff3	inputs/KY15.transcripts.fa	inputs/KY15.parents.tsv	transcriptome	KY15	1
    ```

### Resolve identifiers and alternative isoforms

Twig uses the first whitespace-delimited token of a FASTA header as the source
identifier. Keep the original Trinity transcript ID, Trinity gene ID, and any
Corset cluster associated with each predicted ORF. Protein IDs must be unique
within each sample, and Twig scopes them by sample for family inference.

#### Incorporate Corset clusters

Corset produces `clusters.txt`, a separate, headerless TSV containing
transcript IDs and cluster IDs, and a count table. It does not produce an
ORF GFF. The GFF comes from the ORF predictor (such as TransDecoder).
Keep the original FASTA headers so these files can be joined by identifier.

For example, a Corset cluster file might contain these entries.

| Transcript ID | Cluster ID |
| --- | --- |
| TRINITY_DN7902_c1_g1_i1 | Clusters-42.1 |
| TRINITY_DN7902_c1_g1_i2 | Clusters-42.1 |

??? note "Copy as TSV"

    ```tsv
    TRINITY_DN7902_c1_g1_i1	Clusters-42.1
    TRINITY_DN7902_c1_g1_i2	Clusters-42.1
    ```

Use the GFF to associate each predicted ORF with its source transcript,
then look up that transcript in `clusters.txt`. Write a separate two-column
TSV with a header for each voucher. This is the file you supply to Twig
under `assembler_parent_map`. Use the original first token from the PEP FASTA
as `protein_id`. List each protein at most once with a nonempty `parent_id`.
Keep ambiguous assignments in a separate review record. These example ORFs
were predicted on the two transcripts above.

| `protein_id` | `parent_id` |
| --- | --- |
| TRINITY_DN7902_c1_g1_i1.p1 | Clusters-42.1 |
| TRINITY_DN7902_c1_g1_i2.p1 | Clusters-42.1 |

??? note "Copy as TSV"

    ```tsv
    protein_id	parent_id
    TRINITY_DN7902_c1_g1_i1.p1	Clusters-42.1
    TRINITY_DN7902_c1_g1_i2.p1	Clusters-42.1
    ```

`twig graft` uses the supplied assembler map as the effective parent
assignment for that voucher. Each omitted protein remains a singleton, and
Twig retains any GFF-derived parent map for inspection. Parent identifiers are
scoped by sample. Without an assembler map, Twig can use resolved GFF parents,
but these may describe individual transcripts or ORFs rather than a shared
expressed locus across different assembled transcripts. Twig does not infer
Corset assignments from FASTA headers. Corset clusters are hypotheses about
expressed loci. [Corset method](https://doi.org/10.1186/s13059-014-0410-6)

`twig align` hands each family's `isoform-parents.tsv` to `align-pre`, which
selects one representative from the passing candidates for each sample and
parent within that family. For a direct `twig align-pre` invocation, supply
the family map with `--isoform-parent-map`. Keep the alignment provenance to
inspect the alternatives.

## Check the inputs

From the project directory, check the protein identifiers before submitting a
full search.

```bash
twig search \
  --samples samples.tsv \
  --check-only
```

Then audit the available CDS and transcript-coordinate annotation files without
specifying family memberships.

```bash
twig graft \
  --samples samples.tsv \
  -o input-review/
```

Inspect these outputs before moving on.

| Output | What to check |
| --- | --- |
| `input-review/id-link-review.tsv` | Missing or ambiguous CDS links. |
| `input-review/translation-qc.tsv` | CDS–protein agreement, partial terminal codons, internal stops, and transcript CDS extraction when input coordinates are available. |
| `input-review/isoform-parents/` | GFF-derived parent maps and unresolved assignments, when annotations are available. |
| `input-review/assembler-parents/` | Effective groups derived from supplied assembler parent maps. |

Resolve ambiguous CDS links against the original ORF exports and annotation.
An uncertain parent assignment can be handled independently during alignment.

## Optional reference-based review

When an annotated relative is available, register it with
[`twig graft --external-reference`](graft.md#register-a-reference-for-later-review).
Supply the reference's genome, GFF, CDS, and PEP in its own one-row manifest.
The study's transcriptome rows determine family membership and coverage.

After aligning, run `twig revise` with `--reference-baseline` and pass
its output to `twig review` with `--placements`. Compare coding coverage,
genomic and protein placements, and competing loci before saving copy decisions.
[Commands for pre-tree review](align-review.md#review-copies-over-ssh)

For a flagged locus, mapping RNA reads from the source voucher can help resolve
a splice junction, suspected assembly error, or alternative coding model.
Record uniquely informative and ambiguous reads separately.
[Review disputed coding ends with RNA evidence](align-review.md#inspect-disputed-coding-ends) ·
[Read evidence](locus-read-evidence.md) · [Locus revision](revise.md)

Continue with the [orthofamily workflow](protein-families.md), which includes
a transcriptome example with eight *Pedicularis* vouchers and Corset parent maps.
