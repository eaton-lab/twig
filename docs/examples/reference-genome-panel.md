# Reference-genome panel

Follow 30 annotated public plant genomes from protein searches through rooted
gene trees. The panel includes *Cuscuta* and parasitic Orobanchaceae, close
nonparasitic relatives, and four legumes for comparison with the published
albumin 1 transfer into the broomrape lineage.
[Zhang et al. 2013](https://doi.org/10.1186/1471-2148-13-48)

## Set up the inputs

Use the protein FASTA, CDS FASTA, and GFF3 from the same annotation release.
List their paths in `samples.tsv` under `pep`, `cds`, and `gff`, with a unique
`taxon` for each row. Include the `genome` path to make the assembly available
for later HGT locus review. The [release manifest](reference-panel/releases.tsv)
lists the exact inputs for the 30 taxa. [Reference-genome input format](../reference-genome-data.md)

DIAMOND and MCL group proteins. Codon alignment needs the corresponding
nucleotide sequence for each family member. `twig prepare` connects those
records using FASTA identifiers and supported annotation aliases, even when
the protein and CDS files use different identifiers. Twig writes the links
to `protein-to-cds.tsv` so you can trace the sequence selected for each protein.
You supply the sequence files and annotation, and Twig builds the map.

## Search proteins and prepare families

```bash
twig diamond-pw \
  --samples samples.tsv \
  --check-only

twig diamond-pw \
  --samples samples.tsv \
  --jobs 6 \
  --threads 4 \
  -o search/

twig families \
  --search search/ \
  --threads 8 \
  -o families/

twig prepare \
  --samples samples.tsv \
  --workers 4 \
  -o input-review/

twig prepare \
  --samples samples.tsv \
  --groups families/memberships.tsv \
  --min-taxa 4 \
  --workers 4 \
  -o prepared/
```

The identity preflight on brain verified **1,358,423 proteins from 30 samples**. A separate `twig prepare` audit
matched all 1,358,423 CDS links using the archived CDS headers and produced
parent maps for all 30 samples. Search, clustering, and family export results
are pending.
[Per-sample counts and inventory checksums](reference-panel/preflight.tsv)

A completed [search](../diamond-pw.md) for 30 samples contains 900 directed
hit tables, including within-sample searches. The
[clustering step](../families.md) consumes the completed search and writes
`memberships.tsv`. [Prepare](../prepare.md) uses that table and the sample
manifest to export family CDS and flag families with at least four taxa for alignment.
The first `prepare` command audits the inputs without exporting families.
Check `input-review/id-link-review.tsv` for missing or ambiguous links and
`input-review/translation-qc.tsv` for translation discrepancies before
running the family export.

The 30-genome run uses the editable `twig-dev` installation on brain.
These direct commands also work on a workstation with sufficient resources.
For Slurm arrays, see [Running Twig on HPC](../hpc.md). For the downstream
command sequence, see the [orthology workflow](../protein-families.md). The
[50-genome example](../prepare.md#worked-example-200-families-from-50-plant-genomes)
also has verified outputs from an analysis that began with archived memberships.


## Calibrate and align

Calibration is optional. To compare settings for the hybrid workflow, run
a trial on prepared families and inspect `calibration/recommendation.json`.
If you choose the recommended profile, pass the named file under
`calibration/settings/` to `align --settings`.
[Calibration and profile selection](../align-calibrate.md)

```bash
twig align-calibrate \
  --prepared prepared/ \
  --sample-size 24 \
  --seed 2026 \
  --workers 4 \
  -o calibration/
```

For the worked run, use Twig's default hybrid alignment. The planned subset
takes 24 families from the prepared work list with at least 20 taxa, one
copy per represented taxon, and a longest CDS of 450–2,400 bases. The
final family IDs will be recorded one per line in `walkthrough-groups.txt`.
Read `alignments/families.tsv` and `alignments/copies.tsv` for coverage and
copy outcomes. [Default hybrid alignment](../align.md)

```bash
mapfile -t groups < walkthrough-groups.txt

twig align \
  --prepared prepared/ \
  --groups "${groups[@]}" \
  --workers 4 \
  -o alignments/
```

## Review and infer gene trees

Inspect `worksheet/exceptions.tsv` and record any decisions and reasons there
before applying it. The resulting `reviewed/gene-trees/input-manifest.tsv`
identifies the selected alignments for tree inference.
[Batch review](../align-review.md#batch-review-with-an-editable-worksheet)

```bash
twig review worksheet \
  --align alignments/ \
  -o worksheet/

# Inspect the worksheet and record any review decisions before applying it.
twig review apply \
  --align alignments/ \
  --worksheet worksheet/exceptions.tsv \
  -o reviewed/

twig tree-infer \
  -i reviewed/ \
  --iqtree iqtree3 \
  --workers 4 \
  -o gene-trees/
```

Read `gene-trees/trees.tsv` for inference outcomes and `copies.tsv` for
the retained tips. [Tree inference outputs](../tree-infer.md)

## Root the gene trees

Use the previously inferred [50-genome species tree](../species-tree.md),
pruned to the 30 samples while retaining its root. The pruned tree was checked
against all labels in `samples.tsv`. Inspect the root-edge scores for ties.
[Root scoring and interpretation](../tree-root.md)

```bash
twig tree-root \
  -i gene-trees/ \
  -s species-rooted.nwk \
  -o gene-roots/
```

The downstream commands are for review. Exact family IDs and counts will
come from the completed run receipts.

## Trace the albumin 1 case

The published case compares albumin 1 homologs in broomrapes with papilionoid
legumes. The panel includes the two published recipient species
(`Phelipanche_aegyptica` and `Orobanche_hederae`) and four legumes. The staged
*Medicago* FASTA contains `Medtr3g089970.1`, one of the published donor-side
references. Use the published identifiers to trace copies into the family
membership table, then check the rooted tree and the candidate recipient's
genomic context. Recovery of the recipient models and family membership is
pending verification. [Published case](https://doi.org/10.1186/1471-2148-13-48) ·
[HGT evidence](../hgt-evidence.md)
