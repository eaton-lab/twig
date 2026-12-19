# Prepare CDSs for alignment

`twig align-pre` takes an unaligned family of coding sequences, trims poorly
supported fragments and selects representatives for the supplied isoform
parents. The output is an unaligned nucleotide FASTA for `twig align-cds`.
Keep the original CDS and parent map from `twig graft` so that every
exclusion can be traced back to the input transcript and locus.

## Run one family

```bash
family=prepared/orthogroups/OG0000016
twig align-pre -i "$family/input.cds.fa" --isoform-parent-map "$family/isoform-parents.tsv" -o run/pre.nt.fa
twig align-cds -i run/pre.nt.fa -o run/aligned.nt.fa
twig align-post -i run/aligned.nt.fa -o run/filtered
```

The last step produces `filtered.nt.fa` and `filtered.aa.fa`. For multiple
prepared families, `twig align` runs the same stages and takes a `--workers`
option to distribute families across cores. Its default preset uses reviewed
homolog-blocks followed by hybrid codon alignment. Use `twig align --preset
macse` for MACSE pretrimming and joint MACSE.

With `--trim-method macse`, `align-pre` uses MACSE's `trimNonHomologousFragments` to find
homologous translated fragments. Use `--mem-length` to set the amino-acid
anchor length. The homology settings distinguish coverage across the whole CDS
from coverage between internal anchors. Twig can also filter by retained CDS
length and number of surviving sequences. Run `twig align-pre --help` for
current thresholds, sample-selection options and alternatives to an explicit
parent map.

## Compare fragment trimmers

A direct `twig align-pre` run defaults to `homolog-blocks` with reviewed fragment decisions. This method
works on unaligned CDSs in the standard nuclear genetic code. Both methods use
the same parent map to choose one isoform per locus and keep distinct loci
separate. Give each method its own output prefix.

```bash
family=prepared/orthogroups/OG0000016
twig align-pre -i "$family/input.cds.fa" --isoform-parent-map "$family/isoform-parents.tsv" \
    --trim-method macse -o baseline/pre.nt.fa
twig align-pre -i "$family/input.cds.fa" --isoform-parent-map "$family/isoform-parents.tsv" \
    --trim-method homolog-blocks --prepared prepared --reference-cache trial/reference-cache \
    -o trial/pre.nt.fa
```

Homolog-blocks searches the three forward translations of each
distinct CDS against the family's distinct annotated-frame proteins using
DIAMOND. For each query it scores up to eight of the best-supported other
samples (more when the requested quorum exceeds eight) and keeps evidence from
competing hits. Multiple isoforms in one sample contribute one vote per base.
By default three other samples must support an interval. An insertion is eligible
for trimming when homologs join its flanks in order, the interval meets the
internal length threshold and the evaluated hits provide no support for its
bases. Twig removes whole codons and saves the intervals needed to recover
the coordinates of every retained base. Terminal extensions, possible frame
changes and internal stops receive review flags. Family size, missing quorum
and reference-only support are recorded separately. Long, retained intervals
between anchors that lack the peer quorum appear in `internal_review_intervals`.
An exon supported by a reference alone can therefore be retained and flagged
at the same time. A masked interval is a
decision about alignment suitability. Its biological origin needs independent
evidence.

For genome-backed samples, a candidate insertion is retained for an own-genome
splice review when the prepared metadata supplies the genome. For transcriptomes
the family provides the comparative panel. Supplying `--prepared` also uses its
optional external PEP reference as independent comparative evidence, except
when the reference sample is the query itself. The method ranks eligible isoforms
by bases supported across samples, bases supported by the external reference,
and fraction covered before applying the existing tie breaks. The reference
protein search does not verify splice junctions against genomic DNA or RNA.

The `.homolog-blocks.json` sidecar records original-CDS intervals (zero-based,
half-open), chosen hits, source type, per-copy flags, coverage and the output
coordinate crosswalk. The provenance directory retains the input sequences,
DIAMOND hit tables, trim scores and isoform decisions. The external protein
database can be reused across families via `--reference-cache`. For a
prepared-panel comparison use
`--vary align-pre.trim-method=macse,homolog-blocks` in `twig align-calibrate`
or set `align-pre.trim-method` in the stages of a saved `twig align` profile.

### Review proposed fragment boundaries

With `--trim-method homolog-blocks`, open `<output>.fragment-review.tsv` to see
each disputed interval. The interval and proposed mask use zero-based, half-open
coordinates in the original CDS. `already_masked_nt` counts bases removed by
the experimental trimmer's existing internal mask. The new `keep`,
`trim_candidate` and `uncertain` decisions report evidence for review.
Terminal proposals leave the submitted sequence intact. The JSON sidecar
retains the identities and reading frames behind the counts.

A `keep` decision requires a local alignment that spans the disputed sequence
and its available flanks on one protein in the annotated frame. A short match
to a repeated protein domain, a conflicting frame, or a partial end can leave
the interval uncertain. An internal trim proposal requires independent samples
whose individual protein alignments bridge the interval. For terminal proposals,
the default quorum is three other samples with intact, concordant annotated ends
and coverage across the core. A 3′ proposal needs a stop at the supported end
followed by extra sequence. A 5′ proposal needs an upstream in-frame stop
before the supported start. Both proposals preserve the boundary codon.
These patterns also warrant inspection for genuine disrupted genes.

For mixed studies, supply each study genome and its GFF on its own sample
row. If you have run `twig locus-validate`, add the optional study-sample
column `validation_manifest` with the path to that run's `manifest.json`.
`twig graft` checks the genome and GFF checksums and indexes the validated
model coordinates once. A disputed interval gets genomic coordinates only for
a unique matching model with an exact reconstructed CDS. Separate stop features
outside the reconstructed CDS can leave the projection unassessed. Genomic
agreement confirms that the annotated bases exist. RNA support for splicing
and information about competing copies remain separate lines of evidence.
De novo samples use other family proteins and the optional, named external
reference. The workflow can run without RNA reads.

### Experimental fragment decisions and cached searches

Use a fresh output prefix to compare the reviewed internal masks against the original homolog-blocks method.

```bash
twig align-pre -i input.cds.fa -o trial/pre.fa \
    --isoform-parent-map isoform-parents.tsv --prepared prepared \
    --trim-method homolog-blocks --fragment-policy reviewed --hit-cache trial/hits
```

The reviewed policy masks whole codons where the original mask overlaps an internal fragment classified as a trim candidate. Other disputed intervals stay in the submitted CDS. An uncertain interval with two anchors on the same peer protein can receive a bounded peptide realignment across the interval and its flanks. That comparison can support retaining an interval. Weak comparisons, alternate frames, stops, private ends and conflicting genomic evidence remain visible. Terminal trim proposals are advisory. A genome-backed sample keeps its own genomic-coordinate veto. The reviewed policy governs interval masks. The usual copy-level filters and parent-based representative selection still run.

Inspect `pre.fa.fragment-review.tsv` for input coordinates and masked base counts. The JSON sidecar `pre.fa.homolog-blocks.json` also records the original mask, the applied mask, tested local windows and their evidence, and a digest of each trimmed CDS. Supply this sidecar to a subsequent experimental alignment. The cache stores DIAMOND tracebacks, including empty searches, by peptide, database identity, executable and search options. Twig recalculates sample votes and isoform decisions for the current family. A different family database invalidates its cached queries. The reviewed policy pins query-indexed DIAMOND seeding for the external proteome and double-indexed seeding within the family, in both cached and uncached searches. The original policy uses DIAMOND’s automatic algorithm unless an explicit cache is requested. A composed alignment or calibration using the reviewed policy shares a traceback cache in its output directory.

For an explicit MACSE sensitivity test, `--trim-method macse --reuse-identical-cds --isoform-parent-map isoform-parents.tsv` trims each exact CDS once per mapped sample and parent and restores the original records before selection. The alias crosswalk and trim-score evidence are retained. Removing duplicate observations can change the evidence available to MACSE, the retained intervals, and the selected representatives. Use full-input MACSE for a baseline.
