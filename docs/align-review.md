# Choose reviewed alignments for gene trees

When the alignment used [reference mapping](reference-map.md) or native copy splitting, the reference table shows source parents, candidate groups, individual placements and review flags. Select a row to inspect coding coordinates and competing loci. These observations do not automatically exclude a copy.

## Worked example — 200 profile-05 alignments

Start in the same project directory as the [standalone alignment run](align.md). Supply the alignment project root, which contains the family and copy receipts as well as the FASTAs. Run on brain:

```bash
twig review \
  --align aligned-profile-05/ \
  -o review-profile-05/ \
  --ssh-host brain \
  --port 8896
```

For targeted twig revise results, add `--rescue targeted-rescue/` to inspect candidate alignments and native gene contributions. An optional conserved-neighborhood report adds evidence of genomic placement. [Reviewing rescue models](#reviewing-rescue-models)

The server prints `ssh -N -L 8896:127.0.0.1:8896 brain` and a private browser URL. Run the SSH command on your workstation and open that URL. Once all family receipts were indexed, the browser reported:

```text
200 ready for inference · 0 held · 0 awaiting alignment · 0 aligning · 0 with trees
```

**No family required a decision before inference.** All 200 met the project's sample-coverage rule and had at least four retained tips. Of 7,842 retained sequences, 1,688 had advisory flags. Disputed coding ends appeared in 195 families. Of these, 51 also contained a copy nominated by the alignment screen. The five families with no flags were OG0011266, OG0011659, OG0011849, OG0012099 and OG0012397. [Initial decisions and reasons for every family](examples/public-200/profile-05-review.tsv)

| Find family | What to inspect |
| --- | --- |
| OG0011855 | Joint MACSE fallback recovered coverage. Twenty of its 43 retained copies have flags. Inspect the nominated copies and disputed ends before considering a membership change. |
| OG0011511 | Disputed coding ends affect 37 of 45 retained copies. Inspect the terminal intervals against the shared coding region before interpreting those ends. |
| OG0011266 | All 48 sequences passed without an advisory flag. The baseline can go directly into the tree handoff. |

Select a family row to see its evidence. Keep the baseline to carry its reviewed alignment forward, or record a hold and reason when the evidence warrants it. **Publish tree inputs** freezes the current decisions and shows the command for inference. **Awaiting** in the gene-tree column means a matching tree has yet to be attached.

### Inspect a region of local disagreement

In **Codon alignment**, select **Show codons** beside a warning. Twig jumps to that interval, brings the affected copies into view, and outlines the window on their rows. Coordinates count codons in the filtered alignment from 1, including both endpoints. The outline identifies a comparison window. Individual bases within it can still be well supported.

For example, OG0011106 (R10 in the blinded review) has 207 codons and 51 copies. At codons 176–205, copies from *Panicum virgatum* and *Thinopyrum intermedium* diverge from their peers. At 178–207, the *Panicum* copy and a *Malus domestica* copy do so. The reviewer retained the full alignment and noted uncertainty at the 3′ end. A separate tree fit with the terminal interval masked could test its influence on a weakly supported branch.

The local screen translates unambiguous sense codons using the standard nuclear code. For each 30-codon window, each row's two peers come from different other samples and share at least 50% amino-acid identity over at least 30 callable codons outside the window. The warning requires at least two rows to fall below 30% identity to both peers inside the window, with a drop of at least 30 percentage points and at least 20 shared codons per comparison. At least three and at least half of the evaluated rows must still match both peers at 50% or higher identity.

Expand **Deeply separated copy groups** to inspect the members and compare median amino-acid identities within and between groups. A split between internally similar groups can reflect ancient paralogs. An extreme family-wide median below 30% is also displayed for context. Eligibility, alignment columns, and tree-input membership continue to follow the existing coverage rules and reviewer decisions. Family-level records in `twig review packet` include the same `alignment_advisory` evidence.

## Reviewing a running project

The session directory stores command and timing details in `review.json` and keeps individual session invocations in `invocations/`. Worksheet, apply, and export runs write `invocation.json` in their output directories.

Open a review as soon as `twig align` has created its run directory on the server.

```bash
twig review --align project/alignments -o project/review --ssh-host brain
```

Forward the port with the SSH command printed in the terminal, then open the private URL. Run the same review command to resume. The browser refreshes every ten seconds. Each family becomes reviewable when its alignment writer publishes the final checksum receipt. Partially written sequence files never enter the queue. Indexing a large completed backlog can take several refreshes.

1. **Review alignments.** The table shows coverage, copy counts, alignment length, informative sites and flagged copies. Families passing the original sample rule with at least four retained tips can go straight to inference. Click a family to inspect a flag or record a reason to hold it. Restore the baseline decision to withdraw a manual hold. Flags remain advisory.
2. **Save exclusions.** Hold a locus or exclude a transcript, all copies from a sample in that locus, or a range of codons. Codon ranges are one-based and inclusive. Twig binds them to the reviewed alignment checksum. Saving applies the decision to `exclusions.tsv` in the alignment directory. Run `twig infer-gtrees` directly on that directory to use the exclusions and all completed, eligible loci. Twig rechecks coverage and the four-tip minimum after exclusions.
3. **Inspect trees in this session.** Choose **Attach an existing infer-gtrees run** and enter its directory on the server. Twig associates finished trees with their loci and the exact alignment checksum. **Publish tree inputs** remains available to freeze an explicit handoff and watch its tree output.
4. **Resume.** Restart with `twig review -o project/review` and set `--reviewer NAME` when handing the session to another analyst. The session retains family holds, copy decisions, watched directories and publications.

Use `--groups OG0016322 OG0000016` to limit the live queue. One or more `--align` paths can share a session when their selected families are disjoint and their coverage rules agree. Optional `--species-tree`, `--outgroup` and `--placements` attach available biological evidence at creation. The full-family tree publication and a copy's codon-selection eligibility are independent decisions.

## Inspect divergent blocks

For an [alignment with block review](align.md#review-uncertain-blocks-without-applying-cuts), choose **Show → Divergent blocks**.
Select **Show codons** to inspect an interval alongside its flanks. Low
identity can reflect rapid evolution. The primary alignment retains these
codons and the warning alone never holds a family.

Use **Attach an existing infer-gtrees run** to attach a
[paired tree comparison](infer-gtrees.md#test-tree-sensitivity-to-divergent-blocks).
Open **Compare changed splits** to see which tip groups changed. The comparison
tests all proposed intervals together. Check the sequence and locus evidence
before deciding whether to exclude an interval.

## Review many families from a machine-readable packet

Export a snapshot of an existing live review session. The server can stay open during export. A packet freezes the current reviewer decisions and evidence for inspection by a person, a script, or a language model. For a small trial, add `--groups` followed by family IDs.

```bash
twig review packet \
  -i review-profile-05/ \
  -o review-packet/
```

Start with `families.tsv`. Each row gives the current decision and reason, alignment and tree status, tip and sample counts, informative sites, and the number of flagged tips. Waiting families appear in the index. A completed family supplies a family-level case for assessing the whole alignment, even when it passed the coverage rule. A case in the packet does not by itself require intervention.

`cases.jsonl` contains one JSON object per question. The `inference` cases describe the family gate and include the retained tip roster, a checksummed alignment path, callable-column statistics, the family receipt, and the matching tree when available. The `full` cases group related aligned transcripts from a voucher by native gene and contig or by Trinity gene. IDs without an established grouping stay separate. Follow the evidence keys for terminal intervals, placements, markers and existing representative proposals. Where an alignment path refers to a server, inspecting its individual bases requires access to that file.

Use `proposals.template.jsonl` to start a batch. Keep the rows of interest, retaining their `packet` and `case` identifiers. For each proposal, choose one of that case's `actions`, write a `reason`, and cite one or more keys from its `evidence` object. A citation can point to a specific field, e.g. `/alignment/callable_fraction`. For `include` or `exclude`, set `target` to an exact member ID. To use a representative nomination, supply its `proposal` key and the retained member as `target`. A case without sufficient evidence can remain `unresolved`. Family and full-tree membership are the supported scopes in this first release.

```bash
twig review preview \
  -i review-packet/ \
  --proposals proposals.jsonl \
  -o review-preview/
```

Read `preview.jsonl` for the before/after tip count, per-group sample coverage, tree readiness, and the original proposals and reasons. Multiple edits in one family are evaluated together. The preview checks the packet digest and report checksums and rejects conflicting edits to the same target. It reads the frozen packet offline. For a newer review state, export a fresh packet and revisit proposals against it. The preview saves no decisions, publishes no tree inputs, and needs no model service or credentials. Codon-selection eligibility and lineage assignments remain separate in the browser.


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

`twig review worksheet --align project/alignments -o project/worksheet` screens the retained CDS rows in each available baseline alignment. It records the number screened in `family-status.tsv`. A flagged transcript appears in `exceptions.tsv` with its evidence, the baseline FASTA and its checksum. Open the worksheet in `twig review serve` to inspect the transcript under **Transcript review cases**. An untouched alignment-only nomination keeps the copy. If a copy already has a supplied assessment, the worksheet retains that assessment's proposed action alongside the new evidence.

The screen uses the standard nuclear genetic code and one-based alignment codon positions. Only unambiguous A/C/G/T triplets count as callable. It flags:

- A stop followed by another callable codon.
- Coverage of fewer than half of at least 50 peer-covered codons. A site needs an amino acid in at least half the other represented samples, with a minimum of four samples.
- A 20-codon window with at least 16 conserved, callable positions and at least six positions where no other sample has the focal amino acid. At a conserved position, at least 80% of the callable peer samples agree unanimously within each sample. All copies of the focal sample are left out of the comparison. The worksheet reports the window with the most such differences, breaking ties by comparable sites and then earliest position.

These thresholds identify alignments worth looking at, including partial transcripts and divergent homologs. Review decisions about copy membership, disruption, and codon-model eligibility remain separate. No reference genome or tree is needed.

### Review retained Trinity isoforms

When the alignment used a Corset parent map, the worksheet also checks the transcripts that survived post-alignment filtering. The `trinity_corset_disagreement` flag means that two different isoforms of the same Trinity gene in the same sample survived under different Corset clusters. Open **Transcript review cases** to compare the flagged isoforms together. Twig groups them by voucher and full Trinity gene ID, including its component and gene suffix. Other identifiers stay in individual cases. Searching for one isoform shows its entire case. The evidence links to the exact parent table used by `align-pre`. Different predicted ORFs of a single transcript alone do not trigger the flag.

In live review, **Approve representative** appears for a set of flagged copies from the same voucher and Trinity gene when both the complete, unambiguous input CDS and the filtered nucleotide alignment rows match exactly. The case shows which copy will be kept and which copies will be excluded from the full-family tree input. When available, the longest primary reference-aligned transcript span breaks the coding-sequence tie. Stable identifier order breaks remaining ties. You can change the representative before approving. Conflicting locus placements, independent unresolved warnings, or existing membership decisions prevent a proposal. One approval records a reason for each affected copy and preserves all original sequences.

For genome annotations, review reads the checksum-bound native GFF parent assignments archived by `twig align`. A representative proposal can group genomic copies only within the same sample, contig, and resolved parent gene. Identical filtered rows from separate native loci remain separate tree tips, even when their full CDSs and external reference hits match. Expand **Identical in this tree alignment · distinct native genomic loci** to see the source contig and gene for each copy. Missing or ambiguous parent assignments leave the choice unresolved. Transcript-coordinate GFFs and Corset maps are identified separately.

**Identical in this tree alignment** marks copies of a voucher and Trinity gene with matching filtered nucleotide rows, including gaps and masks. Expand the case to see which rows match. When their original CDSs differ, Twig can offer **Approve … for this tree** for a pair from distinct Corset parents. The copy it proposes must have a unique coding placement, cover at least 70% of the same reference protein and span at least 95% of the other copy’s hit, with an advantage of at least 10 percentage points. Both copies need genomic support at that gene. The placement report must contain the full-transcript conflict check. Missing or conflicting evidence, independent warnings, and existing membership choices withhold the action. Approval records membership for exactly the two displayed copies in the next full-family tree input. Other copies and analysis scopes retain their own decisions. Opening a case only displays the evidence.



Compare those tips in the final codon alignment. Synonymous differences can be informative even when the peptides are identical. Both assembly methods can group or split closely related copies, so the default keeps both tips for the full family tree. If available, reference placements and the inferred tree can help distinguish alternatives from paralogs. Record any representative choice for a named lineage separately from the full-family decision.

### Compare tied copies on different native contigs

Run the optional neighborhood screen once, then open its evidence in live review. Twig finds the native genome and GFF in the prepared sample records associated with the alignment. The screen uses BLAST+ (`blastn` and `blastp` on your PATH). Omit `--groups` to screen all finished families.

```bash
twig review neighborhoods \
    -i aligned-profile-05/ \
    --groups OG0010156 OG0011450 OG0011723 OG0012028 OG0012469 \
    -o native-neighborhoods-review-v1/

twig review \
    -i aligned-profile-05/ \
    --native-neighborhoods native-neighborhoods-review-v1/ \
    -o review-neighborhoods/
```

Expand an **Identical in this tree alignment** card. Each pair shows the source chromosome designation when available, contig and gene, evidence from the 5′ and 3′ flanks, and neighboring proteins with matching order and orientation. Coverage measures how much of the compared flank aligns in order. Identity measures agreement within those aligned segments. A short contig or missing annotation can leave the pair unresolved.

In OG0010156 (*Cuscuta epithymum*), the 3′ flanks align across 82.8% of their length at 99.7% identity, and two downstream genes match. Only 5.3% of the 5′ flanks aligns in order. Twig reports **One-sided shared flank**. In OG0011723 (*Coffea arabica*), the GFF assigns the copies to chromosomes 2c and 2e. Those designations support retaining copies from both parental subgenomes. Strong matches on both sides can also occur after a recent segmental duplication. The screen provides no automatic collapse action.

`neighborhoods.json` binds each comparison to its aligned family receipt. Numbered pair directories contain the flank sequences, neighbor proteins and BLAST hits used for that comparison, in report generation order. The screen does not run read phasing or whole-contig mapping.

During worksheet creation you can also supply any of the following.

- `--retained-copy-review DIR` reads a completed retained-copy screen from `revise`. For each flagged copy, the worksheet shows the peer with the largest overlapping reference span and links to the full pair table. `overlap_aa` and `shorter_span_aa` are measured on the homologous protein. `shared_callable`, `differing_bases` and `copy_only_callable` count A/C/G/T in the filtered nucleotide alignment.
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

Pre-tree review starts from the completed `twig align` baseline. When a suitable annotated genome is available, include reference placement as the first part of this step. Register the genome during `twig graft` with `--external-reference reference.tsv`. The reference TSV supplies the sample, genome, GFF, CDS and PEP. [Reference inputs and matching rules](revise.md#use-an-external-annotated-genome-to-review-transcriptome-families)

```bash
twig revise --reference-baseline project/alignments -o project/reference-review
twig review worksheet --align project/alignments -o project/pre-tree-worksheet
twig review serve --session project/pre-tree-session --reviewer Deren \
  --align project/alignments --worksheet project/pre-tree-worksheet/exceptions.tsv \
  --placements project/reference-review --genetic-code 1 --ssh-host brain
```

### Compare retained Trinity isoforms against a reference

When Trinity groups two transcripts together and Corset assigns them to different parents, review compares each retained alternative against the annotated reference. For a family that has already aligned, the following commands add placement evidence without rerunning alignment. Use `--reference-prepared` when a different prepare project holds the verified external reference. Omit it when the baseline already registered that reference.

```bash
twig revise \
  --reference-baseline ALIGNED/ \
  --placements-only \
  --groups OG0000038 \
  --reference-prepared prepared-with-liuliu/ \
  --threads 4 \
  -o og0000038-liuliu-placements/

twig review \
  -i ALIGNED/ \
  --placements og0000038-liuliu-placements/ \
  -o REVIEW/
```

Each expanded case lists its transcripts, parent assignments, reference genes, placement confidence, coding-end calls, and full-family export status. Identical filtered nucleotide rows are marked within a case. A unique, concordant placement at a different gene for each copy, corroborated by other vouchers at both loci, lowers the priority of the naming flag. A shared gene calls for an exon-path and alignment comparison. Competing, split or missing placements leave the question open. All three outcomes preserve the original copy membership. A session opened without placements can register them on its next launch and retain its decision history.

With `--placements`, the server flags a **rare reference locus** when retained copies from just one voucher map to a reference gene and another locus in the family occurs in at least four vouchers and at least two thirds of confidently placed vouchers. Only `concordant_unique` protein and genome placements with a chromosome, a gene ID and no split-placement warning count. Twig uses the sample key from the roster as the voucher identifier. Multiple transcripts from one voucher count once per locus. A voucher can support several loci. The card shows each recurrent gene, its voucher count, and any of those genes also represented in the flagged voucher. Sparse reference coverage limits what the comparison can establish. The flag nominates a possible alternative family member for inspection and leaves FASTA membership to the reviewer.

The standard worksheet supplies alignment-only nominations and can also take `--copy-evidence` for prior assessments. For an alignment-only review, omit the reference command and `--placements`. Both paths can run before gene-tree inference.

For a later pass with tree evidence, start a separate session on the host that can read the original evidence. Supply the worksheet produced above. The tree, reconciliation, reference-placement, and species-tree inputs are optional.

```bash
twig review serve --session project/review-session --reviewer Deren \
  --align project/alignments --worksheet project/worksheet/exceptions.tsv \
  --trees project/inferred-trees --roots project/reconciliation \
  --placements project/reference-review --species-tree project/species.nwk \
  --outgroup OUTGROUP_SAMPLE --genetic-code 1 --ssh-host brain
```

Replace `OUTGROUP_SAMPLE` with the exact sample label shared by the species tree and the copy table. Use `--genetic-code 1` for an assessment of internal stops in nuclear CDS translated from base one under the standard code. Without that option, original-CDS stop status is unassessed. The original-CDS evidence and MACSE markers have separate coordinate systems. Lowercase spans in the archived pre-trim mask use one-based inclusive positions. An ambiguous nucleotide in the final alignment does not identify the cause of masking.

Run the printed forwarding command **on your laptop**, e.g. `ssh -N -L 8765:127.0.0.1:8765 brain`. Open the private URL printed by Twig. Keep the terminal with the SSH tunnel open. The session database stays on the server. Treat the URL as a credential. Each new server process issues a new URL.

1. Open a family from **Exceptions**, **Automatic**, or **All families**. Each opens at the family overview, with the input count, retained copies, distinct flagged transcripts, and status of tree screening. Reference-overlap and worksheet nominations can occur before a gene tree is available. Select a concern to highlight the copy or both members of its pair. **Clear selection** restores the overview.
2. Inspect the full-width gene tree and its reference annotations. Internal edges show SH-aLRT / UFBoot when available. Use the branch-length layout to compare substitutions per site, or expand the species-tree comparison. The sortable reference table includes every original transcript and distinguishes the genomic overlap from the protein hit. Selecting a row shows its coordinates, MAPQ, competing hits and stage evidence. In the colored codon alignment, page through codons with the labels fixed at the left. The roster gives an upstream-excluded transcript a link to its most recent available sequence under **Last available sequence and trimming evidence**. Its original alignment columns apply only within the indicated stage.
3. Choose a decision scope. **Full-family alignment** starts with all sequences in the approved FASTA. **Named ortholog lineage** accepts at most one copy per sample. Enter a lineage name, select a tested combination or choose members manually, and select an outgroup transcript or leave the preview unrooted. **Codon selection** includes only copies explicitly marked eligible. A decision in one scope leaves the other scopes independently editable.
4. Open a **Priority cases** row to compare its flagged transcripts. **Low priority** contains cases whose only remaining warning concerns an absent copy or a coding end already supported for retention. **Explained by reference** and **Decision recorded** remain available. **Keep…** and **Exclude…** prepare a full-family decision for the individual transcript. Enter a reason and click **Save exclusion for this copy**. Use **Keep…** to restore an excluded aligned copy. For an unflagged aligned transcript, select it, set **Scope** to **Full-family alignment**, choose **exclude**, enter a **Reason**, and click **Save exclusion for this copy**. Every other transcript keeps its current membership. Open **Decision history** to check the saved revision. To revise it later, save another decision for the same transcript and scope. Worksheet evidence remains available across revisions. **Preview membership** is optional and available when a tree is loaded. The preview prunes the inferred topology and retains path distances. If a species tree is available, its comparison view uses the shared samples. Support on the original edges remains available in the original tree. Enter the evidence for the choice and save. Multiple lineages can share copies. Adding an upstream-excluded copy that lacks aligned columns first requires an approved rescue or revision alignment.
5. For a reviewer handoff, stop the serving process and resume it with `twig review serve --session project/review-session --reviewer Rachel --ssh-host brain` under the session owner's account. Rachel can use her own SSH login for forwarding and receive the new private URL. The reviewer name is an attribution supplied at startup. One writer owns the session at a time, and stale browser edits are rejected.

### What puts a copy into the queue?

Twig reads the supported full-family tree and archived bootstrap replicates from `infer-gtrees`. To propose candidate lineages it looks for an internal edge with at least 95% original UFBoot, at least two shared samples across the split, and at least four samples on each side. It prioritizes sample overlap, then balance and support, using a reproducible split order for ties. Without such a split, it tests the full family. These are hypotheses for review.

Within each candidate lineage, Twig compares sets containing one copy per shared sample. It holds all other choices fixed when evaluating a copy substitution. A conflicting split must be incompatible with a resolved species split. Each bootstrap replicate gets at most one vote for each projected split. The default review threshold is 95% projected UFBoot for a conflict introduced by changing one copy. Set `--min-ufboot` when creating the session to change that threshold. Support for the immediate sister edge is a separate observation.

The first 64 combinations per lineage are tested in deterministic order. The interface lists the actual combinations and marks truncated comparisons incomplete. Families lacking the inputs for a comparison show tree evidence as unassessed and keep their worksheet routing. A flag places a copy in the review queue. Exclusion requires a saved decision.

The transcript roster distinguishes the reviewed alignment from a later membership decision. **In full-family alignment** means the transcript has aligned columns and is selected for the full-family export. A reviewer can exclude it from that export while inspecting the original alignment. A held family can still have baseline or candidate evidence. None of these states establishes horizontal transfer.

At `align-post`, trimAl can remove rows and Twig then tests the surviving pairs for a minimum number of shared nonmissing nucleotide sites (`--min-pair-overlap`, default 10). A copy can pass this test while covering only a small fraction of the family. A pairwise-overlap exclusion records the observed count, threshold and limiting partner in the stage evidence. A later reviewer nomination about sparse coverage applies to a retained copy.

For an upstream exclusion, the page reads the alignment attempt’s checksummed event logs. An isoform row names the transcript that `align-pre` selected within the group. Click **Inspect selected isoform** to highlight the representative and open its comparison with the alternative. The panel shows whether the representative reached the reviewed alignment and compares the ranking criteria when both score records are available. **Return to alternative isoform** takes you back. Inspecting either transcript leaves the saved decision unchanged. For other exclusions the page shows the recorded filter, or marks the reason unavailable when it has only a membership record.

### Review newly rescued copies

When `--trees` contains an approved alternative alignment, Twig runs the same per-copy screen as `twig review screen`. To inspect a trial for a held or sensitivity-only rescue, add `--rescue-trees PATH` when creating a session. This repeatable option takes a completed `infer-gtrees` directory. The trial alignment must match the SHA-256 of the selected alignment or the candidate nominated on the issued worksheet. The screen works without a species tree.

To write the same measurements without opening a server, run:

```bash
twig review screen --inferred project/rescue-trees -o project/rescue-screen.tsv
```

The queue puts **priority review** first when a rescued copy combines low relative amino-acid identity, a long terminal branch, and a shift in third-position GC. **Isolated copy** flags low relative identity and a long branch for inspection. The family view shows the measurements and identifies the selected or candidate alignment used to compute them. A result of **no joint warning** or **insufficient evidence** leaves the rescue unflagged by this screen. Each copy keeps its prior alignment decision and selection eligibility until a reviewer saves an edit.

### Export or replay decisions

```bash
twig review export --session project/review-session --revision 0 -o project/export-baseline
twig review export --session project/review-session -o project/export-v1
twig infer-gtrees \
  -i project/export-v1/full/ \
  -o project/trees-full-v1/
```

Each export writes to a new directory. `full/`, `selection/`, and each saved `lineages/NAME/` contain per-copy ledgers, alignments, coverage results, and a tree-inference manifest. An untouched full-family export preserves its prior approval. Each new membership is checked against the study's original sample rule. The tree handoff also requires at least four tips for a new membership. `coverage.tsv` records membership and failed groups, including sets held from the tree handoff. Named-lineage tables record the analyst's outgroup separately from the original minimal-DLC results. `export.json` records the evidence version, revision, and file checksums. `decisions.tsv` lists reviewer, UTC time, reason and scope for each event.

For batch decisions, prepare a tab-separated file with the columns `evidence`, `family`, `scope`, `target`, `value`, and `reason`. Use the snapshot's evidence digest from `export.json`. The value is JSON, e.g. `"exclude"` for a full-family copy, `"eligible"` for a selection copy, or `{"members":["P1","P2"],"root":"P1"}` for a named lineage. Use JSON `null` for an unrooted lineage. With the server stopped, run the following, replacing 3 with the current revision.

```bash
twig review import --session project/review-session --reviewer Rachel \
  --revision 3 --input project/batch-decisions.tsv
```

Batch edits are applied together. To reproduce a historical export with its original attribution, use `review export --revision N`. Importing a table appends actions under the current reviewer.

### Check for a shared region before codon alignment

`twig align --shared-core-warning` computes an optional single-threaded MAFFT protein guide after trimming and isoform selection. In the live review table, choose **Weak shared core** to see families where the guide suggests that the copies cover different parts of a gene. A warning can appear while codon alignment is still running. The family keeps its ordinary coverage and tree-publication decision.

Twig looks for a contiguous 25-amino-acid window in which the same individual copies each have at least 20 callable residues. The clean copies must represent the samples required by the prepared coverage rule. Twig also warns if fewer than 80% of all copies cover the best window or fewer than half of callable residues fall in columns that meet the sample rule. Multiple copies of one sample count once toward each sample minimum. A failed guide is recorded as unassessed. The per-family `pre.nt.fa.shared-core.json` records the window in zero-based, half-open guide coordinates, the covered and uncovered copies, and the reason for review. Weak overlap can arise from genuine alternative domains, partial transcripts, or an erroneous family assignment.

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
assembly	genome_sha256	library	star_junctions
Pedicularis_groenlandica	<assembly FASTA SHA-256>	bud	rna/bud-SJ.out.tab
```

Use one row per library, the assembly label used by graft, and the checksum of the assembly used for mapping. Paths may be absolute or relative to the manifest. Twig accepts STAR’s native nine-column `SJ.out.tab` files, including gzip-compressed files. It checks the sample, assembly, strand and both intron boundaries before counting reads at the junction adjoining the first or last coding exon. Expand **RNA counts by library** to see uniquely mapped reads, multimapping reads and maximum overhang. A zero is a surveyed library with no matching stranded junction. **Unassessed** means Twig lacks the evidence for that comparison. A supported junction corroborates use of the exon. Translation start and stop positions require separate evidence.

## Reviewing rescue models

Open the original alignment project and supply the finished targeted rescue. To assess the location of each candidate, also supply the neighborhood trace directory produced by `twig hgt-evidence --anchors`. Its focal proteins must identify retained members of the family in other samples. The same-sample `--native-neighborhoods` option serves a different purpose: comparing native loci of tied copies.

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
| Family homology | Did the candidate survive filtering? How many aligned codons are callable in the candidate and at least two other samples? When available, Twig also counts those in the submitted reading frame. Compare counts with alignment length. Even a short conserved domain can supply shared codons. |
| Genomic placement | Does a resolved pair of flanking genes from another family member enclose this candidate on the same target assembly? **Supported** requires complete containment and a qualifying same-strand genomic hit whose span covers at least half the candidate's coding bases. A qualifying competing hit elsewhere in the tested brackets leaves placement **unresolved**. This is support for the neighborhood; paralogy within a duplicated block can still require review. |

Neighborhood-supported copies appear first within each target sample, alongside their native gene IDs when available. **Insufficient flank evidence** means that none of the tested flanking pairs defined a unique interval. Keep the homology candidate for consideration, especially near a contig end. **Placement conflict** means the candidate falls outside every resolved interval on the verified assembly. Compare it with any supported alternative and inspect gaps before deciding. **Unassessed** means that comparable evidence was unavailable, for example because the target assembly could not be matched. Bracket counts include overlapping tests. The underlying `intervals.tsv` and `genomic-hits.tsv` identify the flanking genes, intervals and genomic hits.

Both fields are advisory. They accompany the models in the exported family review packet under `evidence.rescue_models`. Tree eligibility and copy decisions continue to follow the existing review workflow. [Targeted locus rescue](revise.md) · [Conserved neighborhood evidence](hgt-evidence.md)

## Paired haplotype neighborhoods

For a [phased panel](graft.md#phased-assemblies-in-a-mixed-panel),
prepare the native neighborhood evidence for completed alignments.

```bash
twig review neighborhoods \
    -i aligned/ \
    -o neighborhoods/

twig review \
    -i aligned/ \
    -o review/ \
    --native-neighborhoods neighborhoods/
```

For two phases of the same individual, Twig compares native GFF loci
even when their aligned sequences differ. Inspect the assembly labels,
contigs, genes, reciprocal neighbor matches and upstream and downstream
flank similarities together. A paired neighborhood requires ordered
reciprocal anchors on both sides and a DNA 15-mer Jaccard similarity
of at least 0.5 on each flank. Multiple supported partners stay ambiguous.
Missing flanks or anchors can leave a pair unresolved. Disagreement in
flanks or gene order warrants inspection, especially near contig ends or
structural variants. This evidence cannot establish allelism on its own.

The report stores these comparisons in each family's `phased` list in
`neighborhoods.json`. The separate within-assembly comparison of identical
rows on different contigs uses BLAST. Neither comparison removes a copy
or saves a reviewer decision.

## Reading frame evidence

For a family aligned with the [optional frame audit](align.md#check-for-missing-frameshift-evidence),
expand **Reading frame evidence**. The first entries show sites supported by
other samples where the raw alignment has no corresponding marker nearby.
Select a copy to inspect it. Purple highlights identify sites that can
be placed uniquely in the filtered alignment. For an ambiguous or removed
site, use the raw codon and source CDS base shown in the panel.

Distinguish an internal partial codon from padding at the end of an
incomplete transcript. A pair of sites ending in terminal padding does
not establish a return to the original frame. The panel does not change
family routing, select representatives or exclude copies. Without an
audit, this panel is absent.
