# twig reference-map

Use this optional step between [prepare](prepare.md) and [align](align.md) to compare every eligible coding isoform against one or more annotated genomes. The map records where each sequence might originate, which assignments disagree and which alternatives should be protected during isoform selection.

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
L_philippensis	supplemental	LP/genome.fa	LP/genes.gff3	LP/cds.fa	LP/pep.fa
```

Each external row defaults to `anchor`. Designate at least one anchor. Use `supplemental` for another lineage that may help place divergent transcripts. Twig checks protein, CDS and GFF links automatically. Supply an [optional ID map](prepare.md#register-a-reference-for-later-review) where necessary.

A blank `reference_role` in **samples.tsv** leaves the study sample as a query. An annotated study genome explicitly marked as a target still contributes to family clustering, coverage and trees. Its own verified gene is recorded as native evidence. Register each assembly once. External reference rows never become study taxa.

## Compare full and copy-specific alignments

```bash
twig prepare -i samples.tsv -g FAMS/memberships.tsv -e references.tsv -o PREP
twig reference-map -i PREP -o REFS --threads 8
twig align-calibrate -i PREP -o CAL --reference-map REFS
twig align -i PREP -o FULL --settings CAL --reference-map REFS
twig align -i PREP -o COPIES --settings CAL --reference-map REFS --split-copies
twig tree-infer -i COPIES -o TREES
```

The calibration step is optional. Pass the same reference map explicitly when aligning. For a pilot, restrict mapping and downstream commands to the same families with `--groups OG1 OG5`. Mapping also supports `--group-range 1:30` and `--batch 0`. Each selected family must have a verified mapping result.

The full-family run preserves the original group boundaries for reconciliation and HGT analysis. The separate copy run creates identifiers such as `OG1.1` and `OG1.2`. Numeric suffixes are local to a parent and its evidence panel. Use the candidate gene labels to compare runs. Each copy must pass the original taxon coverage criteria. Unassigned sequences stay in the original prepared family. A blank alignment in `COPIES/locus-inputs/copy-assignments.tsv` identifies a sequence omitted from the copy run. Analyze the two projects separately to avoid counting the same sequences twice.

For a genome-only study, try `twig align -i PREP -o COPIES --split-copies`. This uses the conserved neighborhoods and candidate paralog pairs prepared from verified Twig memberships. Native groups require direct conserved links to a center, at least three biological taxa, no conflicting paralog pair and at least two supported groups in the parent. A family without a supported split supplies no native-only child. Use full-family alignment guides separately.

## Interpret an assignment

1. DIAMOND searches source peptides against each target. An eligible protein hit has at least 40% identity and 70% query coverage. Competing genes within 95% of the top bit score block a unique call. Minimap2 aligns coding sequences and any supplied full transcripts with splicing enabled. Twig checks the strand, coding overlap, mapping quality, neighboring genes and source translation.
2. Twig compares the reference proteomes in both directions, grouping protein hits by annotated gene. Reciprocal unique hits require at least 40% identity, 50% coverage in both proteins and no competing gene at 95% of the best score. Conserved flanking markers within ten genes on either side provide an independent description of the reference neighborhoods. An inversion is allowed. Missing flanks convey no evidence of loss.
3. Concordant anchor placements suggest a candidate copy. A supplemental genome can support a compatible placement with one strong anchor or unique protein matches in multiple anchors. It cannot override agreeing anchors. A single external anchor alone can protect distinct placements within an assembler parent. It cannot establish a copy partition on its own.
4. During pretrimming, qualifying projected protein blocks can protect intervals from proposed masking. They never increase the number of independent study taxa supporting a block. Among passing isoforms within a parent, Twig favors supported representatives and penalizes multi-gene spans. Distinct projected loci can subdivide an assembler parent. A shared match alone never merges different parents. Phase-specific genomic loci retain their original identities.

A projected position describes the reference genome. Multiple transcriptomes projected onto one gene share a single observation of gene order. Candidate copy trees remain hypotheses for tree-based orthology assessment.

## Inspect or reuse evidence

- `REFS/assignments.tsv` summarizes every query, parent, candidate and review flag. `REFS/families/OG1.json` records competing loci, genomic intervals and reference-specific observations. `REFS/index/correspondence.tsv` lists reciprocal genes and flanking support.
- Open the alignment in [twig review](align-review.md) to inspect the archived evidence for individual copies. The reference table includes the source parent, target locus, candidate copy, support and review flags.
- `twig locus-revise --reference-baseline FULL --reference-map REFS -o CHECK` joins verified placements to observed filtering decisions. Compare `projected-placements.tsv`, `proposals.tsv` and `fragments.tsv`. This report runs no new searches or trials.
- `twig families-refine -i PREP -o REPORT --reference-map REFS --inflation 1.4` reports candidate copies mixed within clusters or split across clusters in `projected-copies.tsv`. These diagnostics remain separate from native neighborhood scores and advisory recommendations.

## Resume or distribute mapping

Repeat a local mapping command with `--resume` to reuse verified batches. Search inputs and executables must match. The mapping plan pins tool and code identities. `reference-map.json` records invocation timing and status. A completed `map.json` binds the family evidence to its prepared project.

```bash
twig reference-map -i PREP -o REFS --slurm-init cpus-per-task=8 mem=32G time=12:00:00
cd REFS
sbatch reference-map.sbatch
```

Review the account, memory and partition before submitting. Initialization generates the template and uses `sbatch --test-only` when available. A worker builds shared indexes under a lock. Workers write separate search logs and batch receipts. The last successful batch publishes the map. Rerun a failed task using the same template and batch index. Use `twig reference-map -o ./ --finalize` from the mapping directory to check for missing batches. See [Running Twig on HPC](hpc.md).
