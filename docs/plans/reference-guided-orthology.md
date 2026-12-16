# Reference evidence for orthologous coding alignments

Design adopted 15 December 2026. Baseline is the four-treatment Pedicularis pilot at `55fa5e8`.

## Objective

Recover a well-aligned set of sequences from the same ancestral locus. Preserve plausible paralogs through isoform selection. Hold an uncertain sequence out of the copy alignment when there is no defensible placement. Evaluate outgroups by their homology to the core and their effect on it. A high tip count or an expected species topology alone is insufficient evidence of success.

## Study and reference roles

Genome and transcriptome rows in the study participate in clustering and can contribute tree tips. A sufficiently annotated nuclear study genome can additionally serve as an anchor or supplemental reference through `reference_role`. Register each assembly once. External genomes supply evidence only. Self-mapping is native evidence and phased assemblies of the same individual count once for independent support. A transcript projected onto another genome acquires no independent observation of local gene order.

Anchors define candidate copies. Supplemental genomes can corroborate compatible assignments, including weak placements of divergent taxa. They cannot overrule conflicting anchors, establish independent copy identities, or increase a study coverage quorum. Reference labels and input order must have no biological meaning.

## Implementation sequence

1. **Order-independent assignments.** Index genes as (assembly, gene) nodes. Keep direct, symmetric reference correspondences. Derive a consistent identifier for the supported locus independent of which subset the query hits. Require direct agreement among informative anchors. Do not join paralogs through a third genome. Distinguish missing evidence, unresolved near ties, contradictory placements and source quality problems. Preserve single-anchor evidence for review even when it cannot support a split.
2. **Synteny-aware correspondence.** Retain reciprocal protein candidates within the existing 95% cutoff after collapsing isoforms. Use unambiguous reciprocal neighbors up to ten genes either side as independent markers, allowing inversions. Resolve a tie only with unique two-sided positional support. Report competing, tandem and dispersed candidates and contradictory neighborhoods. Missing markers alone cannot show loss. Keep rejected hypotheses available for inspection.
3. **Duplication and loss.** Represent one-to-many and many-to-many hypotheses separately from one-to-one copy links. A missing annotation, an assembly gap and a real deletion can look identical. Report a possible empty interval only when conserved flanks support it. Preserve distinct genomic loci, mark co-orthology candidates and avoid forced assignments. Require explicit evidence before inferring event history. Use later gene trees for reconciliation without feeding the expected species topology into mapping.
4. **Native and projected evidence.** Reconcile conserved native study neighborhoods with projections at copy preparation. Preserve native groups where a projected gene spans two native paralogs. Withhold unresolved projected members and record why. Carry evidence through representative selection, pretrimming, review, calibration, copy assignments and provenance. Keep the original full family available separately.
5. **Core-first alignment.** Offer an explicit copy-alignment mode. Align independently supported representatives first. Evaluate less certain sequences against the fixed core with a profile addition, measuring overlap and agreement on informative core columns. Preserve core residues and homology exactly. Reject poor additions with a reason, fail closed when there is insufficient evidence and leave the previous alignment workflow available. Keep orthology assignment and alignment quality as separate decisions. Inspect downstream trimming and fallback paths before treating this mode as a default.

## Verification gates

- Permute rows and rename anchors. A locus supported by any two independent anchors must survive absence in a third, including the first by name. Different overlapping pairs describing the same supported locus must yield one label. A conflicting third placement must trigger review. A compatible ambiguity must not count as another independent vote.
- Test loss, reciprocal loss, recent tandem duplication, dispersed duplication, inversions, ambiguous flanks, a bridge through a third genome, duplicate phases and sparse panels. Never treat a near tie as a resolved lineage duplication by itself.
- Exercise mixed input, supplemental rescue, native conflicts and unassigned sequences. Check serialized evidence, file hashes, resume, batch execution, review and copy-specific output. Maintain existing projects as readable artifacts. Changes to mapping code invalidate reuse of incomplete mapping runs.
- For core-first alignment, test informative overlap, duplicates, short fragments, divergent additions, order invariance and unchanged core columns. Verify codon projection and retained sequence identities. Quantify changes after downstream filtering separately.
- Run targeted tests, the full suite where available, Ruff and Git whitespace checks. Verify a Git-synchronized editable installation in `twig-dev` on brain. Keep development separate from running analyses.

## Later biological validation

Use the original 32 comparison families as controls. Add families independently selected for discordant reference copy number and conserved flanks, including plausible reciprocal loss. Investigate OG764 runtime separately. Compare the original two Pedicularis anchors with a panel adding P. kansuensis. Assess Phtheirospermum, Striga and Lindenbergia individually as supplemental references after annotation checks. Hold family membership fixed for a mapping comparison before changing which genomes supply tips.

Report correct copy separation, ambiguous and excluded placements, aligned codon coverage, disruptive additions, branch lengths, matched-tip support and compute cost by family. Count retained outgroups as a secondary outcome. Keep suspected contamination and specimen identity issues separate. Schedule the biological pilot separately from software tests.

### Validate RNA masking thresholds on independent families

The 40-family Pedicularis pilot informed the masking rules, including the handling of internal differences in DE157. Keep these families as regression cases. Evaluate the current 12-codon cap, 90% callable-codon retention, two assigned markers per flank, Q20 minimum and three distinct spanning starts per library on held-out families across different read depths and copy divergences.

Compare exclusion, intact and masked alignments. Measure false retention of misassembled transcripts, loss of genuine variation, callable codons, placement and matched-tip bootstrap support. Include independently supported transcripts and known switch boundaries so shorter branches alone cannot count as evidence of improvement.
