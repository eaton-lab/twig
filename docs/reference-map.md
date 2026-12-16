# Reference mapping in twig prepare

Declare one or more annotated genomes during [preparation](prepare.md). With family memberships, Twig maps **all eligible copies before isoform selection**. DIAMOND and minimap2 must be available. Each reference is indexed once per mapping project. Calibration and alignment automatically use verified placements to protect potential paralogs, rank representatives within parents and protect supported codons during trimming. Native GFF loci stay distinct even when they hit the same reference gene.

| Data in the study | Suggested starting point |
| --- | --- |
| Annotated genomes | Use the native gene order indexed by `prepare`. No external genome or mapping run is required. |
| Transcriptomes | Register annotated relatives with `prepare -e`. Keep the assembler parents and all isoforms. |
| Genomes and transcriptomes | Mark suitable genome rows in the study manifest with `reference_role`. Optionally add external genomes with `-e`. |

## Register the references

Here is an illustrative external manifest for Pedicularis. Paths are relative to the manifest. Use tabs between fields.

```text
taxon	reference_role	genome	gff	cds	pep
P_groenlandica	anchor	PG/genome.fa	PG/genes.gff3	PG/cds.fa	PG/pep.fa
P_cranolopha	anchor	LL/genome.fa	LL/genes.gff3	LL/cds.fa	LL/pep.fa
P_kansuensis	anchor	PK/genome.fa	PK/genes.gff3	PK/cds.fa	PK/pep.fa
L_philippensis	supplemental	LP/genome.fa	LP/genes.gff3	LP/cds.fa	LP/pep.fa
```

Each external row defaults to `anchor`. Designate at least one anchor. Use `supplemental` for another lineage that may help place divergent transcripts. Twig checks protein, CDS and GFF links automatically. Supply an [optional ID map](prepare.md#register-a-reference-for-later-review) where necessary.

A blank `reference_role` in **samples.tsv** leaves the study sample as a query. An annotated study genome explicitly marked as a target still contributes to family clustering, coverage and trees. Its own verified gene is recorded as native evidence. Register each assembly once. External reference rows never become study taxa.

Before local mapping or Slurm initialization, Twig repeats any
[reference CDS phase warnings](prepare.md#register-a-reference-for-later-review).
For an older prepared directory with an ID table but no phase summary, it checks
the original GFF against the saved links once, leaving the directory unchanged.
If you correct a reference GFF, prepare a new directory and build a new map.
You can reuse the original study memberships when only an external reference
changed. Recheck copy membership and alignments before reusing trees.

## Compare full and copy-specific alignments

```bash
twig prepare \
    -i samples.tsv \
    -g FAMS/memberships.tsv \
    -e references.tsv \
    --workers 2 \
    --threads 4 \
    -o PREP/

twig align-calibrate \
    -i PREP/ \
    -o CAL/

twig align \
    -i PREP/ \
    --settings CAL/ \
    -o FULL/

twig align \
    -i PREP/ \
    --settings CAL/ \
    --split-copies \
    -o COPIES/

twig tree-infer \
    -i COPIES/ \
    -o TREES/
```

Look for `Published ... mapped families` and check `PREP/reference-map/map.json`. `prepare.json` identifies the submitted sources and eligible families. It remains unchanged during mapping. When a mapping run is incomplete, Twig stops downstream processing. To restrict the pilot, use `--map-groups OG1 OG5` at preparation and `--groups OG1 OG5` downstream. An inclusive `--group-range 1:30` also works for mapping. The default covers all eligible families. Use `--skip-mapping` to register targets and postpone projection.

The full-family run preserves the original group boundaries for reconciliation and HGT analysis. The separate copy run creates identifiers such as `OG1.1` and `OG1.2`. Numeric suffixes are local to a parent and its evidence panel. Compare the component genes in `copy_loci` across different panels. The displayed gene label can change when you rename a reference. Each copy must pass the original taxon coverage criteria. Unassigned sequences stay in the original prepared family. A blank alignment in `COPIES/locus-inputs/copy-assignments.tsv` identifies a sequence omitted from the copy run. Analyze the two projects separately to avoid counting the same sequences twice.

For a genome-only study, try `twig align -i PREP -o COPIES --split-copies`. This uses the conserved neighborhoods and candidate paralog pairs prepared from verified Twig memberships. Native groups require direct conserved links to a center, at least three biological taxa, no conflicting paralog pair and at least two supported groups in the parent. A family without a supported split supplies no native-only child. Use full-family alignment guides separately.

## Interpret an assignment

1. DIAMOND searches source peptides against each target. An eligible protein hit has at least 40% identity and 70% query coverage. Competing genes within 95% of the top bit score block a unique call. Minimap2 aligns coding sequences and any supplied full transcripts with splicing enabled. Twig checks the strand, coding overlap, mapping quality, neighboring genes and source translation.
2. Twig compares the reference proteomes in both directions, grouping protein hits by annotated gene. Reciprocal unique hits require at least 40% identity, 50% coverage in both proteins and no competing gene at 95% of the best score. Twig retains reciprocal near ties and checks nearby markers before admitting a one-to-one link. See [Reference disagreements](#reference-disagreements).
3. Directly corresponding placements in two independent anchors can support a candidate even if another anchor has no match. A supplemental genome can corroborate compatible evidence with one strong anchor or unique protein matches across the anchors. This rescue requires evidence from every anchor. It cannot override agreeing anchors. A single external anchor alone can protect distinct placements within an assembler parent. It cannot establish a copy partition on its own.
4. During pretrimming, qualifying projected protein blocks can protect intervals from proposed masking. They never increase the number of independent study taxa supporting a block. Among passing isoforms within a parent, Twig favors supported representatives and penalizes multi-gene spans. Distinct projected loci can subdivide an assembler parent. A shared match alone never merges different parents. Phase-specific genomic loci retain their original identities.

A projected position describes the reference genome. Multiple transcriptomes projected onto one gene share a single observation of gene order. Candidate copy trees remain hypotheses for tree-based orthology assessment.

## Reference disagreements

An assembly and a gene identify a node in the reference graph. Each pair of genomes is compared independently. The first name in a copy label is for display. A missing gene in the alphabetically first genome has the same effect as a missing gene in any other genome. Partial panels include a suffix derived from the participating loci. Copy-specific alignments use only assigned sequences.

| Observation | Treatment |
| --- | --- |
| Two independent anchor placements agree and another has no eligible protein | Assign the copy and record the missing observation. |
| Another anchor has tied hits including the expected locus | Accept the two strong placements if the tie is compatible with genomic evidence. The tie adds no vote. |
| A duplicated anchor lacks a one-to-one edge | An ambiguous placement needs a compatible reciprocal candidate shared by all strong anchors. A unique incompatible placement requires review. |
| Two strong anchors disagree or are connected only through a third | Withhold the projection for review. A majority cannot override a conflicting placement. |
| A single external anchor supports a locus | Protect distinct placements during representative selection. Keep the single-anchor call out of projected splits unless a supplemental genome corroborates it. |
| Two native groups share a projected gene | Keep separate native groups and withhold ambiguous projected members. |

Twig uses unique reciprocal gene pairs as neighborhood markers, excluding the focal gene. It examines up to ten genes on each side and accepts inverted order. A tied pair must have support on both sides, unique among reciprocal alternatives at **both** genes. Two tandem candidates bracketed by the same markers remain ambiguous. An unverified near competitor prevents tie resolution. A candidate far outside the interval suggested by two markers on each side is flagged for review. Missing flanks alone provide no evidence of loss.

`PREP/reference-map/index/relationships.tsv` reports the candidate graph. The relationship and layout columns describe how many near candidates each endpoint has in the two searches and whether multiple candidates are adjacent. Directional hits are retained for inspection. `reciprocal` and `synteny_resolved` pairs enter `correspondence.tsv`. `competing`, `directional`, `unverified_competitor` and `neighborhood_conflict` remain outside the one-to-one set. An `empty_interval` row denotes a gene without a candidate where the nearest projected flanks are adjacent in the other genome. Assembly or annotation gaps can produce the same pattern as deletion. These records describe hypotheses. They cannot establish the timing of duplications or losses.

## Core-first copy alignment

Enable this experimental option to hold designated study samples and less certain assignments out of the initial protein alignment. Replace the illustrative IDs with exact sample IDs in your study manifest.

```bash
twig align \
    -i PREP/ \
    -o CORE/ \
    --split-copies \
    --core-first \
    --add-after-core M_roseum L_muraria \
    --core-min-overlap 0.5 \
    --core-min-identity 0.4
```

- Pretrimming and representative selection still consider the assigned members of each copy. Core construction starts **after** those steps. Clean, strongly supported representatives and supported native groups qualify for the core. A held sample cannot contribute to it.
- The default hybrid profile requires at least three biological taxa and 25 shared amino acid sites. A weak core rejects the copy. This mode skips joint MACSE fallback. An internal stop, an ambiguous base, an incomplete codon or an explicit less-reliable designation still excludes the representative. Twig reassesses alternative-frame matches after representative selection.
- MAFFT adds ordinary candidates to the fixed protein alignment. MACSE places candidates with unresolved reading frames against the same core in codons. Twig checks that removing insertion columns recovers the original core and that each retained row preserves the submitted bases. Each biological taxon supplies at most one observation at each site. Within-taxon disagreement abstains. An informative site needs the configured minimum number of taxa and at least half the core taxa represented, with a strict majority for one residue. The candidate's own taxon is excluded from its comparison.
- By default, at least 50% of both the informative core and the query must overlap, with at least the configured number of shared sites and 40% amino acid identity across those sites. Both fractions are adjustable. These are experimental thresholds pending biological validation.
- Inspect `twig-align/OG1.1/aligned.nt.fa.engine.json` for the placement, overlap, agreement and exclusion reason for each representative. The usual post-filter still operates on the resulting combined alignment and may remove rows or columns. Check `copies.tsv` for final retention.

### Reviewing core placements and coverage

Local runs and finalized Slurm arrays publish `core-audit.tsv` alongside `copies.tsv`. Each row follows one representative through placement and filtering. The table includes rejected placements and representatives in rejected copies. Families that never reach a placement decision have no rows. For all original inputs, including isoforms removed earlier, see `copies.tsv`.

- Filter `flags` for `alternative_frame_hit`. Follow `frame_route` and `frame_reason` to see which calls cleared locally and which needed MACSE. A blank route means no reassessment. Check `macse` to see whether placement was attempted. `markers` contains JSON with offsets in the trimmed CDS, and `partial_codons_1based` uses the combined alignment before filtering. Open `engine_path` relative to the alignment project for the supporting intervals and peer evidence.
- Check `placed_by` and `placement_reason` alongside the shared-site counts, `overlap` and `identity`. These scores apply to screened additions. A sequence that passed placement can still be removed by post-filtering. Check `post_status` for retention and `family_coverage` for the copy's coverage decision. A value of 1 in `tree_eligible` means the sequence entered the default alignment handoff. Review can still exclude it, and tree inference may be pending.
- Filter `low_coverage` for 1 to review short sequences in the core **and** additions. Twig warns below 50% `post_coverage`, calculated as complete A/C/G/T sense codons divided by all codon columns in the final filtered alignment. Gaps, ambiguous or masked triplets and stops contribute only to the denominator. An excluded row has blank coverage. A short sequence may have passed the earlier overlap screen because that screen uses informative core sites. The warning is independent of `--core-min-overlap` and never removes a sequence.

### How the fixed core handles competing reading frames

A short protein match after skipping one or two bases can come from an unusual translation at the end of a discarded isoform. With `--core-first`, Twig keeps the original `alternative_frame_hit` flag and checks each surviving interval against the actual representatives of this copy. This check uses saved DIAMOND blocks and reference projections. It adds no searches.

1. **Check local coverage.** A representative can use its original frame when only discarded targets explain the competing match and the expected translation covers the complete disputed interval in enough independent taxa. By default this requires three selected peer taxa, or two plus an independent anchor. The minimum follows the backbone taxon setting, with at least two peers. Each peer must have a single selected representative covering the interval. A genome serving both roles counts once. Native studies can qualify with peer evidence alone. If trimming removed the entire competing interval, the flag no longer affects placement.
2. **Place unresolved sequences with MACSE.** A competing match to a retained target, insufficient local support or missing block coordinates sends the candidate to MACSE `enrichAlignment`. Cleared rows follow the usual eligibility rules, including `--add-after-core`. Each aligner works independently against the original core. If MACSE changes a core column, Twig excludes that set of MACSE additions and keeps the core and accepted MAFFT additions. A failed backend command stops the task.
3. **Screen both sets of additions.** Twig applies the same shared-site, overlap and amino acid identity thresholds to both placements. Partial codons and internal stops count toward query length but supply no shared site or match. A passing MACSE placement goes directly into the combined codon alignment. Twig preserves insertions from the two aligners in separate columns because their homology to one another is unknown.
4. **Mask affected codons.** The raw `aligned.nt.fa` preserves MACSE’s `!` markers and the submitted bases. In the final nucleotide alignment, `align-post` masks each surviving partial codon as `NNN`. Ordinary filtering can still remove columns or whole sequences.

In the engine JSON, look for `placed_by: "macse"` and `frame_review.partial_codons_1based` in the sequence’s placement record. These codon numbers refer to the combined alignment before post-filtering. The Core alignment section of review also exposes the placement. Each reassessed interval includes original and trimmed nucleotide coordinates (zero-based, end exclusive), supporting taxa, anchor names and surviving and discarded competing targets. MACSE marker offsets count preceding bases in the trimmed CDS. Terminal padding and internal markers are reported separately. An internal marker alone cannot establish a biological frameshift.

Use a fresh alignment output directory when changing alignment code. Existing completed reference maps can be reused.

## Inspect or reuse evidence

- `PREP/reference-map/assignments.tsv` summarizes every query, parent, candidate and review flag. It also lists corresponding anchor genes, missing and ambiguous observations, and corroborating supplemental genomes. `PREP/reference-map/families/OG1.json` records competing loci, genomic intervals and reference-specific observations. `PREP/reference-map/index/correspondence.tsv` lists reciprocal genes and flanking support.
- Open the alignment in [twig review](align-review.md) to inspect the archived evidence for individual copies. The reference table includes the source parent, target locus, candidate copy, support and review flags.
- `twig locus-revise --reference-baseline FULL/ -o CHECK/` joins verified placements to observed filtering decisions. Compare `projected-placements.tsv`, `proposals.tsv` and `fragments.tsv`. This report runs no new searches or trials.
- `twig families-refine -i PREP/ -o REPORT/ --inflation 1.4` reports candidate copies mixed within clusters or split across clusters in `projected-copies.tsv`. These diagnostics remain separate from native neighborhood scores and advisory recommendations.

## Resume or distribute mapping

Resume a local run with `twig prepare -o PREP/ --resume`. Twig checks input, executable and code identities, reuses completed batches and retries unfinished ones. Inspect `PREP/reference-map/reference-map.json` for timing and status. To add targets later, create a **separate** map. Give the new manifest only the additional targets. Keep existing maps for reproducibility.

```bash
twig prepare \
    --prepared PREP/ \
    -e additional-references.tsv \
    --map-groups OG1 OG5 \
    -o EXTRA/

twig align \
    -i PREP/ \
    --reference-map EXTRA/ \
    --groups OG1 OG5 \
    -o EXTRA-ALIGN/
```

For a Slurm array, initialize once. The initial command exports CDS locally and writes a mapping script. It does not submit jobs. Set the cluster account, memory and partition before submission. The first worker builds the shared index under a lock. Each writes a separate log and receipt. Retry a failed batch by its original array index. The last successful worker publishes the map. Use `--finalize` to check completeness explicitly.

```bash
twig prepare \
    -i samples.tsv \
    -g FAMS/memberships.tsv \
    -e references.tsv \
    -o PREP/ \
    --batches 32 \
    --slurm-init cpus-per-task=8 mem=32G time=12:00:00

(cd PREP/reference-map/ && sbatch prepare.sbatch)

# After the array finishes
twig prepare \
    -o PREP/ \
    --finalize
```

See [Running Twig on HPC](hpc.md).

## Prepare on a compute node

On a login node, generate scripts without reading the sequence files or submitting jobs. Use the full flag `--slurm-scripts`. The setup job requests `--workers` CPUs. Array jobs use the requested `cpus-per-task`. Let Twig determine array IDs once the eligible families are known.

```bash
twig prepare \
    -i samples.tsv \
    -g families/memberships.tsv \
    -e references.tsv \
    -o PREP/ \
    --workers 4 \
    --batches 32 \
    --slurm-scripts jobs/ \
    --slurm-init cpus-per-task=8 mem=32G time=12:00:00
```

1. Inspect `jobs/prepare.sbatch` and `jobs/verify.sbatch`. Check paths, memory and account. Activate the Twig environment and submit `sbatch jobs/prepare.sbatch`.
2. After setup succeeds, inspect the eligible batches and submit `sbatch PREP/reference-map/prepare.sbatch`.
3. After the array succeeds, submit `sbatch jobs/verify.sbatch`. Check `PREP/reference-map/map.json` before starting alignment.

Keep the initialization directory accessible on compute nodes. The scripts return to it to resolve relative paths. If no references are declared or no families qualify, there is no array to run.
