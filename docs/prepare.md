# twig prepare

`twig prepare` links proteins to their source CDS and records available
isoform parents. It can audit a [sample manifest](data-guide.md) on its own or
export per-family CDS FASTAs and an alignment work list. Use a new output
directory for each invocation.

## Audit inputs before exporting families

```bash
twig prepare --samples samples.tsv -o input-review
```

Read `input-review/id-link-review.tsv` for missing or ambiguous CDS links.
Twig uses source IDs and supported aliases from FASTA and annotations.
An unresolved protein-to-CDS link stops family export, so reconcile it
against the original data before adding `--groups`.

Read `input-review/translation-qc.tsv` for CDS–protein agreement, terminal
partial codons, and internal stops. For transcriptomes with a transcript
FASTA and transcript-coordinate GFF, this table also reports the CDS
extraction check. Translation QC assesses genetic code 1. Other codes are
recorded as unassessed. Use the audit to investigate discrepancies before
aligning the families.

## Export CDS for a native family run

```bash
twig prepare --samples samples.tsv --groups families/memberships.tsv \
  --min-taxa 6 --workers 4 -o prepared
```

The native table already includes unassigned proteins. Keep it with
`twig-families.json` so Twig can verify the membership checksum, the taxon
roster, and the submitted PEP inventory for each supplied PEP FASTA. CDS links
follow identity and annotation evidence, so CDS FASTA order can differ from
PEP order. You can add matching CDS or annotation paths to the existing
sample rows after the protein search. `--workers` controls preparation and
export processes.

New per-family CDS and parent tables use a consistent order by taxon and
canonical protein ID. Reordering sample rows, FASTA records or membership
rows therefore gives the aligner the same sequence order. If you repeat a
historical export, row order can differ from the original export.

`--min-taxa 6` requires six distinct `taxon` labels per eligible family. Several
copies from one sample count once. The default minimum is one. Twig exports
assigned families below the threshold as well and records their disposition.
Alignment rechecks the same coverage rule on the retained copies.

## Require coverage in particular taxon sets

Use `--min-taxa-map` in place of `--min-taxa` to require several coverage rules
at once. Each row gives a minimum for its comma-separated sample labels.
`@others` expands to the manifest labels omitted from all explicitly named
sets. Every row must pass.

The 16-genome example requires *Orobanche alba*, at least one of two outgroups,
and at least four of the remaining samples. Save the rules as `coverage.tsv`
in the genome project directory.

```tsv
group	min_taxa	taxa
focal	1	Orobanche_alba
outgroups	1	Amborella_trichopoda,Arabidopsis_thaliana
background	4	@others
```

```bash
twig prepare --samples samples.tsv --groups families/memberships.tsv \
  --min-taxa-map coverage.tsv --workers 4 -o prepared-genomes
```

For that benchmark, the `pair-fit` run used archived Moto DIAMOND hits and
the CDS handoff ran on brain. Preparation produced 28,626 family FASTAs
that matched the archived exports byte for byte, and 9,075 families met
the coverage rules. The counts and rule expansion are recorded in
`orthogroups/selection/receipt.json`.

## Use existing OrthoFinder memberships

Give `--groups` an OrthoFinder results directory containing the MCL
membership and unassigned tables under `Orthogroups/`. Twig recognizes the
`MCL_Orthogroups*.tsv` pair and the earlier `Orthogroups*.tsv` pair. You can
also supply the two tables explicitly.

```bash
twig prepare --samples samples.tsv \
  --groups Results/Orthogroups/MCL_Orthogroups.tsv \
  --unassigned Results/Orthogroups/MCL_Orthogroups_UnassignedGenes.tsv \
  -o prepared-orthofinder
```

If you have only the grouped MCL table, use `--infer-unassigned` and supply the
complete submitted PEP inventory for every sample.

## Inspect the alignment handoff

| Output under `prepared/` | Contents |
| --- | --- |
| `prepare.json` | Source paths and checksums, identity audit and parent-map metadata, and the family export receipt. |
| `protein-to-source.tsv.gz`, `protein-to-cds.tsv` | Links from the scoped IDs to source records and matched CDS IDs. |
| `isoform-parents/`, `assembler-parents/` | Per-sample parent maps when GFF or an assembler parent map is supplied. |
| `orthogroups/<orthogroup>/input.cds.fa` | Coding sequences named by scoped protein ID. The accompanying `isoform-parents.tsv`, when present, supplies parent evidence to alignment. |
| `orthogroups/manifest.tsv`, `members.tsv`, `unassigned.tsv` | The full family export manifest and its grouped and unassigned records, all under `orthogroups/`. |
| `orthogroups/selection/` | `eligible.tsv`, `below-min-taxa.tsv`, and `receipt.json` for the coverage decisions. |

Pass the whole output directory to `twig align-calibrate --prepared` or
`twig align --prepared`. [Continue the workflow](protein-families.md#calibrate-and-align)

## Register a reference for later review

For a reference used only for interpreting placements, put its files in a
separate one-row manifest with columns `taxon`, `genome`, `gff`, `cds`, and
`pep`. Use a nuclear genome under genetic code 1. Twig checks each protein's
FASTA ID against the coding models and aliases in the GFF and the IDs in the CDS
FASTA. Matching releases usually supply enough information for this check.
If the identifiers differ, add an `id_map` column to the reference manifest.
Its value is the path to a tab-separated file with `transcript_id`, `cds_id`
and `protein_id` columns. Each row links one GFF coding model to its exact CDS
and PEP FASTA IDs. You may supply just the exceptional links when the remaining
records match through their GFF attributes. [Reference ID map format](locus-validation.md)

```bash
twig prepare --samples samples.tsv --groups families/memberships.tsv \
  --min-taxa 6 --external-reference reference.tsv -o prepared-with-reference
```

The reference supplies protein and genomic placements for later locus review.
If no protein links uniquely, `prepare` stops and prints example IDs from all
three files. If some link, it warns about unresolved proteins and retains their
status in `reference-id-links.tsv`. A successful run records the counts and
the table's checksum in `prepare.json` under `external_reference.id_links`.
Genomic extraction, translation and placement are checked during locus review.
To display external placements, run `twig locus-revise --reference-baseline`
on the aligned families and pass its output directory to the viewer using
`twig review serve --placements`. You can review the alignment and inferred
tree before producing any placements.
Family membership and coverage come from the study's `samples.tsv`.
[Pre-tree review with reference placements](align-review.md#review-copies-over-ssh)

Genome-backed study rows can also supply `validation_manifest`, the
`manifest.json` of a completed `twig locus-validate` run for their genome
and GFF releases. Twig verifies the input and evidence checksums and writes
a coordinate index inside the prepared directory. Experimental fragment review
uses it to trace disputed CDS intervals to exons on the original strand.
[Fragment review and genome coordinates](macse-prep.md#review-proposed-fragment-boundaries)
