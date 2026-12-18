# twig graft

`twig graft` attaches the protein families from `twig families` back to
their CDS, genes and genomes. It exports per-family CDS FASTAs and the
alignment work list. Use a new output directory for each new project. Supply
`-o` alone with `--resume` or `--finalize` for mapping retries and checks.

Pass the `samples.tsv` written by [`twig ingest`](ingest.md). Graft refuses
any other sheet, or one whose files changed after ingest, because ingest has
already checked protein IDs, protein-to-CDS links and organelle contigs.
Twig builds `protein-to-cds.tsv` from FASTA identifiers and supported
annotation aliases. This map lets Twig export the correct nucleotide sequence
for each protein assigned to a family and records the link for review.

`-i` or `--samples` takes the ingested TSV. `-g` or `--groups` supplies family
assignments. `-o` names the new directory Twig will create. Progress goes to
standard error and the final JSON summary goes to standard output. Running
graft without `--groups` still audits a raw sheet, but it is deprecated in
favor of `twig ingest`.

## Reference-genome panel

Use the native membership table produced by `twig families` and the same
sample manifest used for the protein search. This 30-genome panel requires
at least four distinct taxa before alignment. Assess representation of focal lineages separately for each
downstream analysis.

```bash
twig graft \
  --samples samples.tsv \
  --groups families/memberships.tsv \
  --min-taxa 4 \
  --workers 4 \
  -o prepared/
```

[Reference-genome panel inputs and handoffs](examples/reference-genome-panel.md)

## Worked example — 200 families from 50 plant genomes

Start after `twig search` has searched the proteins in `ingested/samples.tsv` (written by `twig ingest` from `inputs/samples.tsv`) and `twig families` has clustered the hits into `families/memberships.tsv`. For `graft`, reuse that ingested sheet. In this example each of its 50 rows supplies `taxon`, `pep`, `cds`, `gff` and `genome`. The GFF lets Twig link alternative transcripts to the same parent gene. The genome path and checksum register the assembly for later locus checks. The membership table already accounts for unassigned proteins. [Run the protein search with `twig search`](search.md) · [Cluster the hits with `twig families`](families.md)

The example follows 8,503 protein–CDS pairs across 200 families from 50 public plant genomes, including *Orobanche*, *Cuscuta* and *Striga*. The families contain 16–50 taxa and 22–68 submitted proteins. Each selected family contains at least three parasitic taxa, three nonparasitic outgroups and ten other taxa. Each taxon counts once per family, however many copies it contributes. Run the command below from the project directory containing `inputs/` and `families/`. [Download the coverage map](examples/public-200/coverage.tsv)

??? info "Get the example inputs"

    If you have your own Twig family results, use those directly. To reproduce the counts on this page, save the release roster, record table, coverage map and builder in one directory. Obtain the matching CDS, PEP, GFF and genome files, then create a tab-separated `sources.tsv` with columns `taxon`, `cds`, `pep`, `gff` and `genome`. Paths may be absolute or relative to this TSV. Use the taxon labels from the roster. [50 releases and providers](examples/public-200/releases.tsv) · [Coverage map](examples/public-200/coverage.tsv) · [Record identifiers and checksums](examples/public-200/records.tsv.gz) · [Example builder](examples/public-200/rebuild.py)

    ```bash
    python rebuild.py \
      --sources sources.tsv \
      --records records.tsv.gz \
      -o example/

    cd example/
    twig ingest -i inputs/samples.tsv -o ingested/
    ```

    The builder verifies the selected sequences and the exact GFF and genome files by SHA-256. It creates the CDS and PEP subsets, `inputs/samples.tsv`, `families/memberships.tsv` and `coverage.tsv`. The sample rows point at your existing assemblies and GFFs. The table preserves the historical OrthoFinder assignments in Twig's three-column format so that family IDs match the calibration results. Rebuilding this fixed panel skips reclustering. In a fresh Twig run, keep the `twig-families.json` receipt beside the membership table so `graft` can also verify the searched protein inventory.

    Each selected protein matched its archived search record by source ID and amino-acid sequence, allowing a terminal stop. The record table lists the original CDS and protein identifiers for each pair. For a compact teaching panel we required proteins of at most 450 residues, represented all 50 taxa, then favored smaller qualifying families. Across the 50-taxon projection, 1,319 source families met the coverage rule and had at most 80 submitted proteins before the sequence-match and length checks. The 200 selected families illustrate this workflow on relatively short proteins.

### Run and interpret graft

```bash
twig graft \
  -i ingested/samples.tsv \
  -g families/memberships.tsv \
  --min-taxa-map coverage.tsv \
  --workers 12 \
  -o prepared/ \
  > prepare.stdout.json 2> prepare.log
```

The following lines summarize `prepare.log`. It also reports parent resolution for each sample.

```text
[prepare] Checking sequence identities for 50 samples.
[prepare] Matched 8503/8503 CDS links. Parent maps available for 50/50 samples.
[prepare] Exporting family CDS and checking taxon coverage.
[prepare] 200/200 families eligible. See orthogroups/selection/eligible.tsv.
```

Read `translation-qc.tsv` to check whether the linked proteins agree with their CDS translations. All 8,503 proteins agreed with their translations and resolved to 7,861 annotated parent loci. In 149 of 200 families, at least one taxon contributed multiple transcripts of the same gene. The GFF identifies those alternatives for isoform selection in alignment. A parent map can contain unresolved rows. Inspect `isoform-parents/unresolved.tsv` for their identifiers and reasons. `locus-references.tsv` lists the genome and GFF used for each sample. Supplying a genome and a GFF makes them available for locus review. A coordinate audit requires `twig locus-validate` and its validation receipt. [Genome and GFF validation](locus-validation.md)

All 200 families met the three coverage minimums on input. Calibration checks the same map on the copies surviving each profile. [Continue with align-calibrate](align-calibrate.md#worked-example-200-families)

## Audit inputs before exporting families

```bash
twig graft \
  --samples samples.tsv \
  -o input-review/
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
twig graft \
  --samples samples.tsv \
  --groups families/memberships.tsv \
  --min-taxa 6 \
  --workers 4 \
  -o prepared/
```

The native table already includes unassigned proteins. Keep it with
`twig-families.json` so Twig can verify the membership checksum, the taxon
roster, and the submitted PEP inventory for each supplied PEP FASTA. CDS links
follow identity and annotation evidence, so CDS FASTA order can differ from
PEP order. You can add matching CDS or annotation paths to the existing
sample rows after the protein search. `--workers` controls preparation and
export processes.

### Native gene neighborhoods

With verified Twig memberships, `graft` indexes gene order for samples that
have a genomic GFF, a resolved parent map and either a genome FASTA or
`source_kind=genome`. A transcript-coordinate GFF cannot supply genomic
neighbors. Samples without usable inputs still participate in CDS export.
An external reference is optional. Each annotated genome supplies its own
gene order.

Start with `prepared/neighborhoods/annotation-coverage.tsv`. Compare
`linked` with `assigned` to check coordinate coverage. `bracketable` counts
proteins with informative neighbors on both sides. A missing flank may
reflect a contig end. It provides no evidence for separating copies.

Twig looks up to ten genes in each direction. It uses the full assigned
inventory so families below the alignment threshold can still provide
anchors. The original memberships, isoforms and CDS exports are unchanged.

* `loci.tsv.gz` records the local family order at each parent.
* `conserved-pairs.tsv.gz` and `candidate-paralogs.tsv.gz` give pairs of
  one-based data row numbers in the locus table, excluding the header.
  These are comparisons for evaluating alternative partitions.
* `index.json` summarizes linkage by sample. `prepare.json` records the
  source paths and checksums for reuse.

Define recipient hypotheses later in [twig families-refine](families-refine.md).
Changing the comparisons does not require rebuilding the index. You can
also continue directly to [alignment calibration](align-calibrate.md).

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

The worked example uses three disjoint sets drawn from the 50-sample roster. The observed median counts distinct taxa in the submitted sequences of each of the 200 families.

| Group | Minimum per family | Observed median | Group membership |
| --- | ---: | ---: | --- |
| Parasites | 3 | 6 | The 11 named parasitic *Castilleja*, *Cuscuta*, *Orobanche*, *Phelipanche*, *Phtheirospermum* and *Striga* taxa. |
| Outgroups | 3 | 5 | Ten named nonparasitic comparison taxa outside Lamiales and Solanales, including *Amborella*, *Arabidopsis* and rice. |
| Background | 10 | 19 | `@others`, the other 29 roster taxa. |

The minimum is sixteen distinct taxa. For example, a family with twenty surviving taxa can still fail if only two are named parasites. Twig records the names of the failed groups in its coverage results. These groups define study sampling requirements and do not root any trees. [Exact labels and thresholds](examples/public-200/coverage.tsv)

## Use existing OrthoFinder memberships

Give `--groups` an OrthoFinder results directory containing the MCL
membership and unassigned tables under `Orthogroups/`. Twig recognizes the
`MCL_Orthogroups*.tsv` pair and the earlier `Orthogroups*.tsv` pair. You can
also supply the two tables explicitly.

```bash
twig graft \
  --samples samples.tsv \
  --groups Results/Orthogroups/MCL_Orthogroups.tsv \
  --unassigned Results/Orthogroups/MCL_Orthogroups_UnassignedGenes.tsv \
  -o prepared-orthofinder/
```

If you have only the grouped MCL table, use `--infer-unassigned` and supply the
complete submitted PEP inventory for every sample.

## Inspect the alignment handoff

| Output under `prepared/` | Contents |
| --- | --- |
| `prepare.json` | Invoked command, UTC start and elapsed seconds, source paths and checksums, identity audit, parent-map metadata, and the family export receipt. |
| `protein-to-source.tsv.gz`, `protein-to-cds.tsv` | Links from the scoped IDs to source records and matched CDS IDs. |
| `isoform-parents/`, `assembler-parents/` | Per-sample parent maps when GFF or an assembler parent map is supplied. |
| `orthogroups/<orthogroup>/input.cds.fa` | Coding sequences named by scoped protein ID. The accompanying `isoform-parents.tsv`, when present, supplies parent evidence to alignment. |
| `orthogroups/manifest.tsv`, `members.tsv`, `unassigned.tsv` | The full family export manifest and its grouped and unassigned records, all under `orthogroups/`. |
| `orthogroups/selection/` | `eligible.tsv`, `below-min-taxa.tsv`, and `receipt.json` for the coverage decisions. |

Pass the whole output directory to `twig align-calibrate --prepared` or
`twig align --prepared`. [Compare the alignment profiles](align-calibrate.md)

## Register a reference for later review

For [reference mapping before alignment](reference-map.md), put one or more
external genomes in a separate manifest with columns `taxon`, `genome`, `gff`, `cds`, and
`pep`. Use a nuclear genome under genetic code 1. Twig checks each protein's
FASTA ID against the coding models and aliases in the GFF and the IDs in the CDS
FASTA. Matching releases usually supply enough information for this check.
When a GFF transcript ID adds a prefix to a shared CDS and protein ID, Twig
can recover the link from unique identifiers, the genome-extracted CDS, and
the protein translation. Twig accepts terminal N padding only when distinct
exact matches support the same prefix. If IDs remain unresolved, add an
`id_map` column to the reference manifest.
Its value is the path to a tab-separated file with `transcript_id`, `cds_id`
and `protein_id` columns. Each row links one GFF coding model to its exact CDS
and PEP FASTA IDs. You may supply just the exceptional links when the remaining
records have automatic links. [Reference ID map format](locus-validation.md)

Keep the original GFF3 for ordered genes such as those in *Striga asiatica*
SGA v2.0. When several gene rows share an ID and each carries
`is_ordered=true`, Twig checks for compatible locus attributes, a common
contig and strand, and nonoverlapping segments. It counts the gene once in
neighborhoods and preserves the original CDS segments for translation.
The reference entry in `prepare.json` reports `id_links.multipart_genes`.
For conflicting reference gene IDs, check the reported annotation lines
before running preparation again. An ID map cannot repair conflicting gene
coordinates.

An ID match alone cannot establish a usable gene model. For each linked
reference protein, Twig checks CDS phases in transcript order on either strand.
It accounts for partial starts and retains bases that span codons across exon
boundaries. A phase conflict can prevent a copy assignment even when the
spliced CDS and peptide agree. This check runs for external references and
study genomes with a reference role. `search` checks the study proteins
and does not read the external reference annotations.

If some models fail, `graft` warns and records counts in
`id_links.phase_check` in `prepare.json`. If every linked model fails, it stops.
In the reference ID table, `status` describes the ID link and `phase_status`
describes phase continuity. The columns `phase_line`, `phase_observed` and
`phase_expected` locate the first conflict. Unlinked proteins have blank phase
fields. A `possible_codon_offset` result means exchanging 1 and 2 would explain
all phase conflicts in that model. It does not establish that the entire
release uses that convention. Check the original annotation, genome extraction
and translation before choosing a corrected release. Twig leaves phases unchanged.

```bash
twig graft \
  --samples samples.tsv \
  --groups families/memberships.tsv \
  --min-taxa 6 \
  -e reference.tsv \
  -o prepared-with-reference/
```

With memberships and declared targets, `graft` searches every eligible copy. Plan for `--workers` concurrent batches of `--threads` threads each. Open [reference mapping](reference-map.md) for expected outputs, subset mapping, restart and Slurm instructions. `--skip-mapping` postpones searches. Supplying a genome and GFF alone indexes native loci without activating genome-wide searches.

The optional `reference_role` column accepts `anchor` or `supplemental`. To use an annotated study genome as a target, set its role in the study manifest and leave it out of the external manifest. Each target has a checksummed ID table in `prepare.json` under `reference_targets`. Multiple targets use `reference-id-links.<taxon>.tsv`.

The single external reference workflow also supports later locus review.
If no protein links uniquely, `graft` stops and prints example IDs from all
three files. If some link, it warns about unresolved proteins and retains their
status in `reference-id-links.tsv`. A successful run records the counts and
the table's checksum in `prepare.json` under `external_reference.id_links`.
Locus review checks genomic extraction, translation, and placement for all links.
To display external placements, run `twig revise --reference-baseline`
on the aligned families and pass its output directory to `twig review` with
`--placements`. You can review the alignment and inferred
tree before producing any placements.
Family membership and coverage come from the study's `samples.tsv`.
[Pre-tree review with reference placements](align-review.md#review-copies-over-ssh)

Genome-backed study rows can also supply `validation_manifest`, the
`manifest.json` of a completed `twig locus-validate` run for their genome
and GFF releases. Twig verifies the input and evidence checksums and writes
a coordinate index inside the prepared directory. Experimental fragment review
uses it to trace disputed CDS intervals to exons on the original strand.
[Fragment review and genome coordinates](macse-prep.md#review-proposed-fragment-boundaries)

## Phased assemblies in a mixed panel

Continue to use a single `taxon` column for one assembly per taxon.
For a mixed panel, add a unique `sample` ID on **every** row. Supply a
shared `individual` identifier and distinct `haplotype` labels for the
phases of one individual. A single unphased assembly may leave haplotype
blank. Optional `sex` describes the individual, independent of phase.

```tsv
sample	taxon	individual	haplotype	pep	cds	gff	genome
A_h1	A	v01	h1	A1.pep	A1.cds	A1.gff3	A1.fa
A_h2	A	v01	h2	A2.pep	A2.cds	A2.gff3	A2.fa
B	B	v02		B.pep	B.cds	B.gff3	B.fa
```

Use the same rows for `search` and `graft`. DIAMOND searches
the three assemblies separately. Before normalizing scores, `families`
pools the hit blocks into two biological taxa, keeping cross-phase hits.
The protein IDs and the historical `taxon` column in memberships and copy
tables identify the **assembly**. For example, `A_h1__gene1` and
`A_h2__gene1` retain separate native coordinates. The `assemblies`
object in `prepare.json` links each assembly to its taxon and individual.

Use A and B in coverage rules. Two phases of A alone cannot satisfy
`--min-taxa 2`. Isoform selection remains scoped to the original
assembly. See [reviewing paired neighborhoods](align-review.md#paired-haplotype-neighborhoods)
before choosing representatives. Check the biological tip mapping
explicitly before species-tree inference or reconciliation.
