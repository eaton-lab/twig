# Choose reviewed alignments for gene trees

## Worked example — 200 profile-05 alignments

Start in the same project directory as the [standalone alignment run](align.md). Supply the alignment project root, which contains the family and copy receipts as well as the FASTAs. Run on brain:

```bash
twig review \
  --align aligned-profile-05/ \
  -o review-profile-05/ \
  --ssh-host brain \
  --port 8896
```

The server prints `ssh -N -L 8896:127.0.0.1:8896 brain` and a private browser URL. Run the SSH command on your workstation and open that URL. Once all family receipts were indexed, the browser reported:

```text
200 ready for inference · 0 held · 0 awaiting alignment · 0 aligning · 0 with trees
```

**No family required a decision before inference.** All 200 met the project's taxon-coverage rule and had at least four retained tips. Of 7,842 retained sequences, 1,688 had advisory flags. Disputed coding ends appeared in 195 families. Of these, 51 also contained a copy nominated by the alignment screen. The five families with no flags were OG0011266, OG0011659, OG0011849, OG0012099 and OG0012397. [Initial decisions and reasons for every family](examples/public-200/profile-05-review.tsv)

| Find family | What to inspect |
| --- | --- |
| OG0011855 | Joint MACSE fallback recovered coverage. Twenty of its 43 retained copies have flags. Inspect the nominated copies and disputed ends before considering a membership change. |
| OG0011511 | Disputed coding ends affect 37 of 45 retained copies. Inspect the terminal intervals against the shared coding region before interpreting those ends. |
| OG0011266 | All 48 sequences passed without an advisory flag. The baseline can go directly into the tree handoff. |

Select a family row to see its evidence. Keep the baseline to carry its reviewed alignment forward, or record a hold and reason when the evidence warrants it. **Publish tree inputs** freezes the current decisions and shows the command for inference. **Awaiting** in the gene-tree column means a matching tree has yet to be attached.

## Reviewing a running project

The session directory stores command and timing details in `review.json` and keeps individual session invocations in `invocations/`. Worksheet, apply, and export runs write `invocation.json` in their output directories.

Open a review as soon as `twig align` has created its run directory on the server.

```bash
twig review --align project/alignments -o project/review --ssh-host brain
```

Forward the port with the SSH command printed in the terminal, then open the private URL. Run the same review command to resume. The browser refreshes every ten seconds. Each family becomes reviewable when its alignment writer publishes the final checksum receipt. Partially written sequence files never enter the queue. Indexing a large completed backlog can take several refreshes.

1. **Review alignments.** The table shows coverage, copy counts, alignment length, informative sites and flagged copies. Families passing the original taxon rule with at least four retained tips can go straight to inference. Click a family to inspect a flag or record a reason to hold it. Restore the baseline decision to withdraw a manual hold. Flags remain advisory.
2. **Save exclusions.** Hold a locus or exclude a transcript, all copies from a sample in that locus, or a range of codons. Codon ranges are one-based and inclusive. Twig binds them to the reviewed alignment checksum. Saving applies the decision to `exclusions.tsv` in the alignment directory. Run `twig tree-infer` directly on that directory to use the exclusions and all completed, eligible loci. Twig rechecks coverage and the four-tip minimum after exclusions.
3. **Inspect trees in this session.** Choose **Attach an existing tree-infer run** and enter its directory on the server. Twig associates finished trees with their loci and the exact alignment checksum. **Publish tree inputs** remains available to freeze an explicit handoff and watch its tree output.
4. **Resume.** Restart with `twig review -o project/review` and set `--reviewer NAME` when handing the session to another analyst. The session retains family holds, copy decisions, watched directories and publications.

Use `--groups OG0016322 OG0000016` to limit the live queue. One or more `--align` paths can share a session when their selected families are disjoint and their coverage rules agree. Optional `--species-tree`, `--outgroup` and `--placements` attach available biological evidence at creation. The full-family tree publication and a copy's codon-selection eligibility are independent decisions.

## Batch review with an editable worksheet

```bash
twig review worksheet --align project/alignments \
  --retained-copy-review project/retained-copies -o project/worksheet

# Edit the decision and reason cells in worksheet/exceptions.tsv, then apply.
twig review apply --align project/alignments \
  --worksheet project/worksheet/exceptions.tsv -o project/reviewed
```

Open `family-status.tsv` to see how every family was routed. Open `exceptions.tsv` to see the actual decisions requested. An eligible family with no supplied flag proceeds with its baseline. A family with a coverage exception, nominated trial or copy, or manual nomination gets a family row. Each flagged retained copy gets its own row. Families flagged for inspection still follow the existing coverage policy when you leave the sheet blank.

| Row | What to edit |
| --- | --- |
| Family (empty `protein_id`) | Enter `baseline`, `alternative` or `hold` and the reason. An alternative requires a verified candidate alignment. Holding the family excludes its alignment from this tree handoff. |
| Retained copy | Enter `keep`, `unresolved` or `sensitivity_only` and the reason. These record what is known about the copy. The selected FASTA determines whether it occurs in the primary tree. |

Leave both editable cells empty to use the proposed action. You may reorder rows. Keep all rows, the issued evidence cells and the companion `issued.json`. Twig checks the family and copy ledgers, source receipts, and reviewed alignment checksums before publishing. The output preserves the submitted worksheet, the issued evidence, and the normalized family and copy decisions.

### Default alignment-only screen

`twig review worksheet --align project/alignments -o project/worksheet` screens the retained CDS rows in each available baseline alignment. It records the number screened in `family-status.tsv`. A flagged transcript appears in `exceptions.tsv` with its evidence, the baseline FASTA and its checksum. Open the worksheet in `twig review serve` to inspect the transcript under **Flagged copies**. An untouched alignment-only nomination keeps the copy. If a copy already has a supplied assessment, the worksheet retains that assessment's proposed action alongside the new evidence.

The screen uses the standard nuclear genetic code and one-based alignment codon positions. Only unambiguous A/C/G/T triplets count as callable. It flags:

- A stop followed by another callable codon.
- Coverage of fewer than half of at least 50 peer-covered codons. A site needs an amino acid in at least half the other represented taxa, with a minimum of four taxa.
- A 20-codon window with at least 16 conserved, callable positions and at least six positions where no other taxon has the focal amino acid. At a conserved position, at least 80% of the callable peer taxa agree unanimously within each taxon. All copies of the focal taxon are left out of the comparison. The worksheet reports the window with the most such differences, breaking ties by comparable sites and then earliest position.

These thresholds identify alignments worth looking at, including partial transcripts and divergent homologs. Review decisions about copy membership, disruption, and codon-model eligibility remain separate. No reference genome or tree is needed.

### Review retained Trinity isoforms

When the alignment used a Corset parent map, the worksheet also checks the transcripts that survived post-alignment filtering. The `trinity_corset_disagreement` flag means that two different isoforms of the same Trinity gene in the same sample survived under different Corset clusters. Open **Flagged copies** to see each isoform and its cluster. The evidence links to the exact parent table used by `align-pre`. Different predicted ORFs of a single transcript alone do not trigger the flag.

Compare those tips in the final codon alignment. Synonymous differences can be informative even when the peptides are identical. Both assembly methods can group or split closely related copies, so the default keeps both tips for the full family tree. If available, reference placements and the inferred tree can help distinguish alternatives from paralogs. Record any representative choice for a named lineage separately from the full-family decision.

During worksheet creation you can also supply any of the following.

- `--retained-copy-review DIR` reads a completed retained-copy screen from `locus-revise`. For each flagged copy, the worksheet shows the peer with the largest overlapping reference span and links to the full pair table. `overlap_aa` and `shorter_span_aa` are measured on the homologous protein. `shared_callable`, `differing_bases` and `copy_only_callable` count A/C/G/T in the filtered nucleotide alignment.
- `--copy-evidence TSV` adds a checksum-bound retained-copy assessment, including a copy nominated after inspecting a tree. Use `orthogroup`, `protein_id`, `retained_copy_status`, `retained_copy_decision`, `retained_copy_reason`, `baseline_alignment_sha256` and `evidence_reference`. Separate disruption and selection assessments use the existing `--reviews` workflow below.
- `--candidates TSV` nominates one trial per family using `orthogroup`, `evidence` and optional `trial_id`, as described below. The verified candidate checksum appears beside the baseline checksum.
- `--flag-family OG1 OG2` adds families you want to inspect even when the other evidence supplies no flag. Species-tree discordance can motivate a nomination. The worksheet does not calculate a gene-tree discordance statistic.

## Supply family decisions directly

```bash
twig review apply --align project/alignments \
  --reviews project/reviews.tsv \
  -o project/reviewed
```

Use a tab-separated review file with the following columns. With `--align`, include only families that need an explicit decision. A header-only review file carries forward the existing coverage decisions for every family.

| Column | Value |
| --- | --- |
| `orthogroup` | Family ID from the alignment project |
| `decision` | `baseline`, `alternative`, or `hold` |
| `reason` | Reviewer's reason for this decision |
| `evidence` | Optional path to a rescue `decision.json` or a genomic locus-revision run's `trials.jsonl`. Relative paths start at the review TSV. Keep the original run and its evidence files accessible. |
| `trial_id` | Required for `trials.jsonl`. Identifies the precise proposal and parameter trial. |
| `alignment_sha256` | Required for `alternative`. Use the SHA-256 of the exact nucleotide alignment you reviewed. Optional for `baseline`. Leave blank for `hold`. |

For example, a minimal review can put a family on hold while other eligible families proceed.

```tsv
orthogroup	decision	reason
OG0000042	hold	Check the competing genomic copy before tree inference
```

An unlisted family with eligible baseline coverage keeps that baseline. Other unlisted families are held. For a rescue, inspect the placement evidence and use `alternative_sha256` from the rescue receipt to approve the alternative. For a genomic revision, inspect the specific trial and its exported post-alignment nucleotide FASTA. Twig checks its archived stage manifests, snapshots, original-control family and proposed sequence. A change to the selected alignment's bytes invalidates approval.

For archived trials without a `twig align` project, omit `--align` and provide an evidence path for every family. In this mode the reviewer supplies the association between each legacy trial and its family ID. With a project, Twig can also check the evidence against that project's baseline or family input. An explicit approval can select a recorded alignment even if it failed the original coverage policy. Record the justification in `reason`.

## Outputs

- `gene-trees/input-manifest.tsv` lists each selected FASTA, its SHA-256 and the decision. Resolve its paths relative to the **review output directory**. The selected FASTAs are stored alongside the manifest under `gene-trees/alignments/`.
- `families.tsv` records every family decision, reason, source, trial and selected digest, including holds.
- `copies.tsv` records baseline retention, trial inclusion where assessed, and actual membership in the selected FASTA. It also preserves pointers to model evidence, a disruption assessment and eligibility for codon-based selection analysis. A held family has no selected tree tips.
- `reviews.tsv`, optional `copy-evidence.tsv` and `review.json` preserve the submitted decisions and source receipt checksums.

Use `--copy-evidence assessments.tsv` to add a reviewed assessment for individual copies. Required columns are `orthogroup`, `protein_id` and `evidence_reference` (a traceable record, path or citation). Optional columns are `disruption_status`, `selection_eligibility` and `alignment_sha256`. Any explicit `eligible` or `ineligible` selection assessment requires the selected alignment's SHA-256. Eligibility also requires the copy to occur in that alignment. Other copies retain `unassessed`. This field records the supplied assessment for downstream tools. The command does not test selection or diagnose pseudogenes.

## Review copies over SSH

Pre-tree review starts from the completed `twig align` baseline. When a suitable annotated genome is available, include reference placement as the first part of this step. Register the genome during `twig prepare` with `--external-reference reference.tsv`. The reference TSV supplies the taxon, genome, GFF, CDS and PEP. [Reference inputs and matching rules](locus-revise.md#use-an-external-annotated-genome-to-review-transcriptome-families)

```bash
twig locus-revise --reference-baseline project/alignments -o project/reference-review
twig review worksheet --align project/alignments -o project/pre-tree-worksheet
twig review serve --session project/pre-tree-session --reviewer Deren \
  --align project/alignments --worksheet project/pre-tree-worksheet/exceptions.tsv \
  --placements project/reference-review --genetic-code 1 --ssh-host brain
```

With `--placements`, the server flags a **rare reference locus** when retained copies from just one voucher map to a reference gene and another locus in the family occurs in at least four vouchers and at least two thirds of confidently placed vouchers. Only `concordant_unique` protein and genome placements with a chromosome, a gene ID and no split-placement warning count. Twig uses the sample key from the roster as the voucher identifier. Multiple transcripts from one voucher count once per locus. A voucher can support several loci. The card shows each recurrent gene, its voucher count, and any of those genes also represented in the flagged voucher. Sparse reference coverage limits what the comparison can establish. The flag nominates a possible alternative family member for inspection and leaves FASTA membership to the reviewer.

The standard worksheet supplies alignment-only nominations and can also take `--copy-evidence` for prior assessments. For an alignment-only review, omit the reference command and `--placements`. Both paths can run before gene-tree inference.

For a later pass with tree evidence, start a separate session on the host that can read the original evidence. Supply the worksheet produced above. The tree, reconciliation, reference-placement, and species-tree inputs are optional.

```bash
twig review serve --session project/review-session --reviewer Deren \
  --align project/alignments --worksheet project/worksheet/exceptions.tsv \
  --trees project/inferred-trees --roots project/reconciliation \
  --placements project/reference-review --species-tree project/species.nwk \
  --outgroup OUTGROUP_TAXON --genetic-code 1 --ssh-host brain
```

Replace `OUTGROUP_TAXON` with the exact taxon label shared by the species tree and the copy table. Use `--genetic-code 1` for an assessment of internal stops in nuclear CDS translated from base one under the standard code. Without that option, original-CDS stop status is unassessed. The original-CDS evidence and MACSE markers have separate coordinate systems. Lowercase spans in the archived pre-trim mask use one-based inclusive positions. An ambiguous nucleotide in the final alignment does not identify the cause of masking.

Run the printed forwarding command **on your laptop**, e.g. `ssh -N -L 8765:127.0.0.1:8765 brain`. Open the private URL printed by Twig. Keep the terminal with the SSH tunnel open. The session database stays on the server. Treat the URL as a credential. Each new server process issues a new URL.

1. Open a family from **Exceptions**, **Automatic**, or **All families**. Each opens at the family overview, with the input count, retained copies, distinct flagged transcripts, and status of tree screening. Reference-overlap and worksheet nominations can occur before a gene tree is available. Select a concern to highlight the copy or both members of its pair. **Clear selection** restores the overview.
2. Inspect the full-width gene tree and its reference annotations. Internal edges show SH-aLRT / UFBoot when available. Use the branch-length layout to compare substitutions per site, or expand the species-tree comparison. The sortable reference table includes every original transcript and distinguishes the genomic overlap from the protein hit. Selecting a row shows its coordinates, MAPQ, competing hits and stage evidence. In the colored codon alignment, page through codons with the labels fixed at the left. The roster gives an upstream-excluded transcript a link to its most recent available sequence under **Last available sequence and trimming evidence**. Its original alignment columns apply only within the indicated stage.
3. Choose a decision scope. **Full-family alignment** starts with all sequences in the approved FASTA. **Named ortholog lineage** accepts at most one copy per taxon. Enter a lineage name, select a tested combination or choose members manually, and select an outgroup transcript or leave the preview unrooted. **Codon selection** includes only copies explicitly marked eligible. A decision in one scope leaves the other scopes independently editable.
4. Each **Flagged copies** entry shows why the transcript was flagged, whether it is included in the next full-family FASTA, and its latest saved full-family decision. **Exclude only this copy…** selects the transcript and prepares an exclusion in the full-family form. Enter a reason and click **Save exclusion for this copy**. An excluded copy shows **Include this copy again…**. For an unflagged aligned transcript, select it, set **Scope** to **Full-family alignment**, choose **exclude**, enter a **Reason**, and click **Save exclusion for this copy**. Every other transcript keeps its current membership. Open **Decision history** to check the saved revision. To revise it later, save another decision for the same transcript and scope. Worksheet evidence remains available across revisions. **Preview membership** is optional and available when a tree is loaded. The preview prunes the inferred topology and retains path distances. If a species tree is available, its comparison view uses the shared taxa. Support on the original edges remains available in the original tree. Enter the evidence for the choice and save. Multiple lineages can share copies. Adding an upstream-excluded copy that lacks aligned columns first requires an approved rescue or revision alignment.
5. For a reviewer handoff, stop the serving process and resume it with `twig review serve --session project/review-session --reviewer Rachel --ssh-host brain` under the session owner's account. Rachel can use her own SSH login for forwarding and receive the new private URL. The reviewer name is an attribution supplied at startup. One writer owns the session at a time, and stale browser edits are rejected.

### What puts a copy into the queue?

Twig reads the supported full-family tree and archived bootstrap replicates from `tree-infer`. To propose candidate lineages it looks for an internal edge with at least 95% original UFBoot, at least two shared taxa across the split, and at least four taxa on each side. It prioritizes taxon overlap, then balance and support, using a reproducible split order for ties. Without such a split, it tests the full family. These are hypotheses for review.

Within each candidate lineage, Twig compares sets containing one copy per shared taxon. It holds all other choices fixed when evaluating a copy substitution. A conflicting split must be incompatible with a resolved species split. Each bootstrap replicate gets at most one vote for each projected split. The default review threshold is 95% projected UFBoot for a conflict introduced by changing one copy. Set `--min-ufboot` when creating the session to change that threshold. Support for the immediate sister edge is a separate observation.

The first 64 combinations per lineage are tested in deterministic order. The interface lists the actual combinations and marks truncated comparisons incomplete. Families lacking the inputs for a comparison show tree evidence as unassessed and keep their worksheet routing. A flag places a copy in the review queue. Exclusion requires a saved decision.

The transcript roster distinguishes the reviewed alignment from a later membership decision. **In full-family alignment** means the transcript has aligned columns and is selected for the full-family export. A reviewer can exclude it from that export while inspecting the original alignment. A held family can still have baseline or candidate evidence. None of these states establishes horizontal transfer.

At `align-post`, trimAl can remove rows and Twig then tests the surviving pairs for a minimum number of shared nonmissing nucleotide sites (`--min-pair-overlap`, default 10). A copy can pass this test while covering only a small fraction of the family. A pairwise-overlap exclusion records the observed count, threshold and limiting partner in the stage evidence. A later reviewer nomination about sparse coverage applies to a retained copy.

For an upstream exclusion, the page reads the alignment attempt’s checksummed event logs. An isoform row names the transcript that `align-pre` selected within the group. Click **Inspect selected isoform** to highlight the representative and open its comparison with the alternative. The panel shows whether the representative reached the reviewed alignment and compares the ranking criteria when both score records are available. **Return to alternative isoform** takes you back. Inspecting either transcript leaves the saved decision unchanged. For other exclusions the page shows the recorded filter, or marks the reason unavailable when it has only a membership record.

### Review newly rescued copies

When `--trees` contains an approved alternative alignment, Twig runs the same per-copy screen as `twig review screen`. To inspect a trial for a held or sensitivity-only rescue, add `--rescue-trees PATH` when creating a session. This repeatable option takes a completed `tree-infer` directory. The trial alignment must match the SHA-256 of the selected alignment or the candidate nominated on the issued worksheet. The screen works without a species tree.

To write the same measurements without opening a server, run:

```bash
twig review screen --inferred project/rescue-trees -o project/rescue-screen.tsv
```

The queue puts **priority review** first when a rescued copy combines low relative amino-acid identity, a long terminal branch, and a shift in third-position GC. **Isolated copy** flags low relative identity and a long branch for inspection. The family view shows the measurements and identifies the selected or candidate alignment used to compute them. A result of **no joint warning** or **insufficient evidence** leaves the rescue unflagged by this screen. Each copy keeps its prior alignment decision and selection eligibility until a reviewer saves an edit.

### Export or replay decisions

```bash
twig review export --session project/review-session --revision 0 -o project/export-baseline
twig review export --session project/review-session -o project/export-v1
twig tree-infer --reviewed project/export-v1/full -o project/trees-full-v1
```

Each export writes to a new directory. `full/`, `selection/`, and each saved `lineages/NAME/` contain per-copy ledgers, alignments, coverage results, and a tree-inference manifest. An untouched full-family export preserves its prior approval. Each new membership is checked against the study's original taxon rule. The tree handoff also requires at least four tips for a new membership. `coverage.tsv` records membership and failed groups, including sets held from the tree handoff. Named-lineage tables record the analyst's outgroup separately from the original minimal-DLC results. `export.json` records the evidence version, revision, and file checksums. `decisions.tsv` lists reviewer, UTC time, reason and scope for each event.

For batch decisions, prepare a tab-separated file with the columns `evidence`, `family`, `scope`, `target`, `value`, and `reason`. Use the snapshot's evidence digest from `export.json`. The value is JSON, e.g. `"exclude"` for a full-family copy, `"eligible"` for a selection copy, or `{"members":["P1","P2"],"root":"P1"}` for a named lineage. Use JSON `null` for an unrooted lineage. With the server stopped, run the following, replacing 3 with the current revision.

```bash
twig review import --session project/review-session --reviewer Rachel \
  --revision 3 --input project/batch-decisions.tsv
```

Batch edits are applied together. To reproduce a historical export with its original attribution, use `review export --revision N`. Importing a table appends actions under the current reviewer.

### Check for a shared region before codon alignment

`twig align --shared-core-warning` computes an optional single-threaded MAFFT protein guide after trimming and isoform selection. In the live review table, choose **Weak shared core** to see families where the guide suggests that the copies cover different parts of a gene. A warning can appear while codon alignment is still running. The family keeps its ordinary coverage and tree-publication decision.

Twig looks for a contiguous 25-amino-acid window in which the same individual copies each have at least 20 callable residues. The clean copies must represent the taxa required by the prepared coverage rule. Twig also warns if fewer than 80% of all copies cover the best window or fewer than half of callable residues fall in columns that meet the taxon rule. Multiple copies of one taxon count once toward each taxon minimum. A failed guide is recorded as unassessed. The per-family `pre.nt.fa.shared-core.json` records the window in zero-based, half-open guide coordinates, the covered and uncovered copies, and the reason for review. Weak overlap can arise from genuine alternative domains, partial transcripts, or an erroneous family assignment.

### Resume an interrupted family

Repeat the original `twig align` command with `--resume`. Keep the same prepared data, selection, warning option and settings. Worker count and timeout can change. Twig checks saved outputs and their evidence after each completed stage. An interruption during `align-cds` can reuse a verified `align-pre`. An interruption during `align-post` can reuse both preceding stages. A missing evidence file or a changed alignment invalidates that stage and everything downstream. Twig retains prior attempts. The new attempt records reused stages in `stages.json`. For a different scientific profile or executable, choose a new output directory.

If the main process stops, its isolated family workers and their alignment tools also stop. The project lock protects the run until those workers exit, so a resumed run can safely reuse the last fully recorded stage.

On completion, the family table, copy table and tree-input manifest are published
together. If publication is interrupted, the preceding complete set stays available.
For a script that reads several tables while another run publishes, resolve
`project/alignments/.align-summaries/current` once and read all three tables
from that directory. Its `alignments/<family>/filtered.nt.fa` links to the
selected attempt, alongside its protein alignment and provenance. A malformed
checkpoint is preserved in `.align-checkpoints/<family>.invalid-*.json`;
resume rebuilds the affected family from verified inputs.

### Inspect disputed coding ends

In the family queue, **Disputed coding end** means the homolog-blocks screen found a terminal interval with limited support across the family. Open **Disputed coding ends** and select a copy. Coordinates refer to the original input CDS and start at 1. The panel shows the first and last triplets, nearby in-frame ATGs and stops, the genomic segments of the disputed interval when verified, and how much of it the external protein reference covers. The reason and any proposed trim come from the original align-pre receipt. A proposal alone leaves the copy eligible under the ordinary filtering rules.

To add existing splice evidence to a new session, supply a tab-separated manifest.

```bash
twig review --align project/align --splice-junctions junctions.tsv -o project/review-rna
```

```text
taxon	genome_sha256	library	star_junctions
Pedicularis_groenlandica	<assembly FASTA SHA-256>	bud	rna/bud-SJ.out.tab
```

Use one row per library, the sample label used by prepare, and the checksum of the assembly used for mapping. Paths may be absolute or relative to the manifest. Twig accepts STAR’s native nine-column `SJ.out.tab` files, including gzip-compressed files. It checks the taxon, assembly, strand and both intron boundaries before counting reads at the junction adjoining the first or last coding exon. Expand **RNA counts by library** to see uniquely mapped reads, multimapping reads and maximum overhang. A zero is a surveyed library with no matching stranded junction. **Unassessed** means Twig lacks the evidence for that comparison. A supported junction corroborates use of the exon. Translation start and stop positions require separate evidence.

## Reviewing rescue models

Open the original alignment project and supply the finished targeted rescue. To assess the location of each candidate, also supply the neighborhood trace directory produced by `twig hgt-evidence --anchors`. Its focal proteins must identify retained members of the family in other samples.

```bash
twig review \
  -i aligned-profile-05/ \
  --rescue targeted-rescue/ \
  --conserved-neighborhoods neighborhood-trace/ \
  -o review-rescue/
```

Open a family and look under **Targeted rescue models**. Each row is a separate trial of a released CDS or a genome projection. Two trials at the same coordinates can represent competing models of one locus.

| Field | What to look for |
|---|---|
| Family homology | Did the candidate survive filtering? How many aligned codons are callable in the candidate and at least two other taxa? When available, Twig also counts those in the submitted reading frame. Compare counts with alignment length. Even a short conserved domain can supply shared codons. |
| Genomic placement | Does a resolved pair of flanking genes from another family member enclose this candidate on the same target assembly? **Supported** requires complete containment and a qualifying same-strand genomic hit whose span covers at least half the candidate's coding bases. A qualifying competing hit elsewhere in the tested brackets leaves placement **unresolved**. This is support for the neighborhood; paralogy within a duplicated block can still require review. |

Neighborhood-supported copies appear first within each target taxon, alongside their native gene IDs when available. **Insufficient flank evidence** means that none of the tested flanking pairs defined a unique interval. Keep the homology candidate for consideration, especially near a contig end. **Placement conflict** means the candidate falls outside every resolved interval on the verified assembly. Compare it with any supported alternative and inspect gaps before deciding. **Unassessed** means that comparable evidence was unavailable, for example because the target assembly could not be matched. Bracket counts include overlapping tests. The underlying `intervals.tsv` and `genomic-hits.tsv` identify the flanking genes, intervals and genomic hits.

Both fields are advisory.
