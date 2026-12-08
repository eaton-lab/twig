# Prepare transcriptome datasets

Use one sample label per voucher. Predict open reading frames (ORFs) on the
full set of chimera-screened assembled transcripts before choosing a
representative per Trinity gene or Corset cluster. A shorter transcript can
encode a more complete protein because transcript length includes untranslated
sequence. Export every candidate protein you intend to search with its matching
CDS, and retain the transcript ID that produced each ORF.

## Sample manifest

Set `source_kind` to `transcriptome`. The `pep` and `cds` columns point to
the ORF-prediction exports. To check whether the CDS can be extracted from its
source transcript, supply the predictor's transcript-coordinate `gff` and the
matching transcript FASTA under `transcripts`. Use the same transcript IDs and
assembly versions in both files.

```tsv
taxon	source_kind	pep	cds	gff	transcripts	assembler_parent_map
DE127	transcriptome	inputs/DE127.pep.fa	inputs/DE127.cds.fa	inputs/DE127.orfs.gff3	inputs/DE127.transcripts.fa	inputs/DE127.parents.tsv
KY15	transcriptome	inputs/KY15.pep.fa	inputs/KY15.cds.fa	inputs/KY15.orfs.gff3	inputs/KY15.transcripts.fa	inputs/KY15.parents.tsv
```

## Preserve within-voucher parent groups

Keep the Trinity transcript ID, Trinity gene ID, and any Corset cluster for
each ORF. To use curated Trinity genes or Corset clusters when choosing isoforms
for alignment, make a separate two-column TSV for each voucher. Join each ORF
to its parent through the source transcript ID. Use the original first token
from the protein FASTA as `protein_id`. List each protein at most once. Keep
ambiguous and unassigned mappings in a separate review record.

```tsv
protein_id	parent_id
TRINITY_DN7902_c1_g1_i1.p1	Cluster-42
TRINITY_DN7902_c1_g1_i2.p1	Cluster-42
```

When supplied, the assembler map provides the effective parent assignments for
that voucher. Each omitted protein remains a singleton, and Twig retains any
GFF-derived parent map for inspection. Parent identifiers are scoped by sample.
Corset clusters are hypotheses about expressed loci. [Corset method](https://doi.org/10.1186/s13059-014-0410-6)

`twig align` hands each family's `isoform-parents.tsv` to `align-pre`, which
selects one representative from the passing candidates for each sample and
parent within that family. For a direct `twig align-pre` invocation, give it the
same file with `--isoform-parent-map`. Keep the alignment provenance to inspect
the alternatives.

## Audit inputs and review flagged copies

Follow the [input audit example](prepare.md#audit-inputs-before-exporting-families) to create `input-review/`. Check CDS links in
`id-link-review.tsv` and CDS–protein agreement and transcript extraction in
`translation-qc.tsv`. Then follow the [orthofamily workflow](protein-families.md),
which uses eight *Pedicularis* vouchers with Corset parent maps.

For pre-tree review with an annotated relative, register it during
[`twig prepare`](prepare.md#register-a-reference-for-later-review). After
aligning, run `twig locus-revise --reference-baseline` and pass the result to
`twig review serve --placements`. Compare coding coverage, genomic and protein
placements, and competing loci before saving copy decisions.
[Commands for pre-tree review](align-review.md#review-copies-over-ssh)

For a flagged locus, mapping RNA reads from the source voucher can help resolve
a splice junction, suspected assembly error, or alternative coding model.
Record uniquely informative and ambiguous reads separately.
[Review disputed coding ends with RNA evidence](align-review.md#inspect-disputed-coding-ends) ·
[Read evidence](locus-read-evidence.md) · [Locus revision](locus-revise.md)
