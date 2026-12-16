# twig locus-revise

Use `twig locus-revise` when a particular family warrants another look. A close relative might be missing from its gene tree, a transcript might map to a competing locus, or a released coding model might disagree with its genome. For a missing taxon, supply an existing alignment project, the family, and the sample name. Twig finds candidate loci and **runs the family alignments**. You decide which comparisons merit a **separate** [gene-tree fit](tree-infer.md).

| Input mode | What Twig does |
|---|---|
| `-i aligned/` with family–taxon targets | Searches the target genome, replays the baseline for families with hits, and aligns one alternative CDS at a time. Publishes ordinary alignment projects for tree inference. |
| `-i aligned/ --rna-libraries libraries.tsv` | Checks transcript switches with paired reads and proposes separate family alignments for review. |
| `--manifest revision.json` | Tests replacements for an exact CDS already present in a frozen family input. Runs the pre-alignment, codon-alignment and post-filtering stages, with verified cache reuse. Writes a revision evidence bundle. |
| `--reference-baseline aligned/` | Checks previously submitted transcripts against an external genome. Reuses the original alignment and realigns at most one proposed representative or parent change per family. |
| `--retained-copy-review reference-review/` | Reads saved placements to report retained copies with overlapping reference spans. This is a report-only pass. |

## Checking transcript switches with RNA reads

Supply reads **only to this step**. The prepared project and alignment can live on a cluster without the libraries. To check a flagged family on a machine with the reads, use a finalized alignment that includes `locus-inputs/copy-switches.tsv` and its original prepared project. Keep the same alignment code and executables. Use `--reference-prepared PREP` to specify a relocated, checksum-identical prepared project. If the original sample sheet is unavailable there, place its unchanged copy in `PREP/coverage/samples.tsv` (or `samples.tsv.gz` for a gzipped original). Older alignments lacking the screen require a separate new `align` run with copy evidence.

Create a tab-separated file with these four columns. Each `taxon` is the exact sample ID in the study, including any accession suffix. Paths are relative to this sheet or absolute. Supply synchronized paired-end, four-line Phred+33 FASTQ files, plain or gzip compressed. A subset of samples is fine. Use a unique library name per sample and a distinct pair of files per row.

```text
taxon	library	r1	r2
plant_A	leaf	reads/A_leaf_R1.fq.gz	reads/A_leaf_R2.fq.gz
plant_A	flower	reads/A_flower_R1.fq.gz	reads/A_flower_R2.fq.gz
plant_B	flower	reads/B_flower_R1.fq.gz	reads/B_flower_R2.fq.gz
```

```bash
twig locus-revise -i ALIGNED -o REVISED \
    --rna-libraries libraries.tsv --workers 4 --groups OG2537
```

Omit `--groups` to check all flagged groups, or select a specific child such as `OG2537.2`. The parent provides the competing copies even when checking one child. Twig verifies the baseline and uses MAFFT to locate markers in each relevant parent. Only held representatives and retained warnings get read tests. Twig streams each relevant library once against all targets for that sample. Read placements exist only in memory. Twig writes no BAM, SAM or extracted FASTQ files and leaves the supplied reads untouched. `--workers` limits simultaneous samples and defaults to one. `--timeout` limits each marker alignment and family trial. Genome-search options and per-family calibration overrides are incompatible with RNA revision.

### Reading the evidence

- `junctions.tsv` gives the screen action, diagnostic positions in the original CDS, link counts, assessment, possible replacement and trial outcome. No registered library, insufficient markers or inadequate linkage leaves the baseline unchanged.
- `libraries.tsv` lists input digests, pairs, fragment counts and distinct mapped starts per library and target. **L** and **R** identify the copy supported by each arm of the flagged transcript. **LL** and **RR** are the two unmixed paths. **LR** is the assembled switch, **RL** its reciprocal. Transcript IDs in the count columns denote exact continuous spans in a single read. A pair counts once per target. Counts across targets can overlap.
- `revision.json` records the command, timing, input provenance and output checksums. `trials/` holds separate realignments and `proposals.tsv` lists those that passed. Inspect these before accepting a change.

Twig uses a targeted ungapped mapper. It anchors both strands with 13-base seeds, rejects tied placements and checks inward-facing pairs. A fragment must resolve two diagnostic bases per arm at Q20 or higher. Each allele needs at least 80% agreement and three other biological taxa in its copy. For fragments without an exact span, Twig checks up to 40 bases outward from each inner marker on mates covering that marker. Each arm can match a different homolog in the parent alignment. A flank is weak when every comparable template has at least four mismatches and less than 90% identity at the mapped offset. A comparison requires at least 16 Q20 bases outside the diagnostic sites. Sparse context alone never disqualifies a link.

The `weak_links` columns report these fragments separately by path. Add them to the accepted counts to recover the original four-marker totals. Weak LL and RR links do not count toward the controls. A **likely assembly artifact** requires no accepted mixed links across libraries, plus at least 20 accepted unmixed links in one library with at least three distinct fragment starts for each copy. One weak mixed fragment can be discounted. Two or more across all libraries prompt review, as does any accepted mixed link or exact span of the flagged junction. Even consistent junction support cannot establish genomic gene conversion. Divergent or indel-rich transcripts and short reads may be uninformative.

A replacement must be a unique, unflagged coding sequence from the original selection group, sample, parent and assigned copy. When eligible IDs have the same complete, unambiguous CDS, Twig counts their evidence once under the lexicographically first ID and records the other IDs in `equivalent_alternatives`. A shared junction alone does not merge distinct coding sequences. One qualifying library must show at least three distinct starts spanning the alternative's exact junction. Twig replays the affected family with its saved settings and coverage rule. A proposal requires the requested membership change, no other tip changes and eligible final coverage. An already withheld transcript without a replacement needs no trial.

### Masking a short disputed tract

With `--rna-libraries`, Twig proposes masking by default when the reads localize a disputed tract. A unique supported replacement still takes priority. You decide which proposals to accept with `twig review apply`.

To keep the RNA linkage and replacement tests but disable masking, run

```bash
twig locus-revise -i ALIGNED --rna-libraries libraries.tsv --no-rna-mask --workers 4 -o REVISED
```

The usual linkage controls and vetoes apply first. Masking applies only to a retained transcript classified as a likely assembly artifact. It cannot reinstate a held transcript.

1. In the local marker panel (110 bases on either side of the switch), all diagnostic sites matching the competing copy must form one uninterrupted run among the informative sites, inside the competing block. Two consecutive diagnostics on each flank must agree with the assigned copy.
2. At least three distinct fragment starts in one library passing both controls must support the assigned path. Each fragment needs one continuous Q20 read spanning the outer anchors, matching both transcript flanks and every assigned-copy diagnostic allele. Non-diagnostic bases between the first and last disputed sites may differ from the assembly because they will be masked. Count starts separately for each observed sequence across that interval. Conflicting qualifying sequences, including across libraries, block a mask. Twig never substitutes read bases into the alignment.
3. Twig locates the unique, gap-free anchor interval in the CDS and final alignment in the same frame. It rounds the first and last disputed bases outward to whole codons and writes `NNN` in this row only. At most 12 codons can be masked and at least 90% of previously callable codons must remain. The limits describe the diagnostic differences. They do not establish the exact biological breakpoints.

A mask alone preserves the published alignment columns. When the same family also needs a replacement or exclusion, Twig repeats the projection after realignment and withholds the proposal if that fails. An unresolved tract or insufficient spanning evidence leaves the ordinary RNA exclusion decision in place.

Inspect `mask_status`, `mask_sites` and `mask_anchors` (one-based CDS bases), `mask_support` (qualifying starts per library), `mask_internal_differences` (additional CDS positions where the supported path differs) and `mask_codons` (one-based inclusive alignment interval) in `junctions.tsv`. The per-library counts are in `libraries.tsv`. The proposed alignment is `trials/<group>/masked.nt.fa`. For example, in the DE476 i9 regression, CDS bases 628, 629, 631 and 639 project to aligned codons 219–222.

### Accepting a proposal

Review the proposed FASTAs and keep only the rows you approve in a copy of `proposals.tsv` named `approved.tsv` in the same directory. Other families keep their baseline decisions. To publish a separate handoff, run

```bash
twig review apply --align ALIGNED --reviews REVISED/approved.tsv -o REVIEWED
```

The original alignments, prepared CDS and tree inputs are preserved. A revised alignment requires a new tree fit if you adopt it.

## Worked example — the missing lettuce homolog in OG0012322

The original family had 38 submitted sequences. The alignment retained 34, including the sunflower copy, *Helianthus annuus* HanXRQChr16g0501351. Lettuce (*Lactuca sativa*) was on the study roster but had no member assigned to this family. The source OrthoFinder table listed its released protein among the unassigned sequences. No lettuce sequence reached alignment filtering.

**“Baseline plus” specifies the input to a new alignment.** These are independent comparisons. The two lettuce sequences describe competing models of the same physical locus and each enters its own trial.

| Comparison | Input to the aligner | Question |
|---|---|---|
| Baseline | The 38 original family CDSs, with their original parent map | Can we reproduce the archived filtered NT and AA alignments under the saved settings? |
| Baseline plus released CDS | Those same 38, plus the lettuce CDS extracted using the released GFF exon coordinates | How much homologous sequence does the published annotation contribute? |
| Baseline plus projection | Those same 38, plus a CDS extracted from lettuce genomic bases at exon coordinates proposed by protein-to-genome alignment | Does a different exon or splice model change the supported coding span? |

“Plus” does not freeze the existing alignment columns. Each alternative goes through trimming, isoform selection, alignment and post-filtering with the original settings and taxon-coverage rule. Existing sequences can change alignment or fall out. The output records changes in copy membership.

From the public example project on brain, using its development environment with miniprot on PATH:

```bash
twig locus-revise \
  -i aligned-profile-05/ \
  --groups OG0012322 \
  --rescue-taxa Lactuca_sativa \
  --threads 4 \
  --timeout 1800 \
  --cache-dir targeted-rescue-cache/ \
  -o revision-lettuce/
```

The family and taxon are the only biological targets supplied. Twig reads the target genome and optional GFF from the prepared study. It translates the original CDSs of retained family members and uses proteins of at least 30 residues without internal stops as miniprot queries. This lets a genomic hit reveal a missed locus even when the annotated peptide gives a weak match. The mode currently assumes the standard nuclear genetic code. It addresses taxa missing from the submitted family. For a submitted copy that dropped out during alignment, inspect its copy ledger first.

Twig groups identical projected exon chains, ranks them by the number of distinct query taxa supporting them and then by best query coverage, and tests the leading two by default. It also tests annotated transcripts whose coding exons overlap those projections on the same strand. A released-model trial uses the supplied GFF and genome; a reduced pilot CDS FASTA may omit that transcript. Candidates with unsupported annotation conventions or incomplete initial codons remain unresolved. Projection support measures agreement among related sequences. It does not verify that the plant expressed that splice form.

For a batch, replace `--groups` and `--rescue-taxa` with `--targets requests.tsv`, a tab-separated table with `family` and `taxon` columns. The paired table avoids the cross-product of the two lists. The genome index can be reused for other families on the same assembly. For targeted rescue, `--max-genomic-candidates` accepts 1 or 2. Every reported exon chain remains in the search evidence. Missing genomes are recorded as unassessed (`not_assessable`).

### Selecting candidates from different loci

The default tests the highest-ranked exon chains, which can be alternative models of one gene. Add `--one-per-locus` when a missing taxon may have multiple copies. With a two-projection budget, Twig keeps the first chain and selects the highest-ranked chain on a distinct coding footprint. Two chains share a locus if they are on the same contig and strand and overlap at least half the coding bases of the shorter chain. If every hit shares the first locus, Twig tests the second-ranked chain there.

With a one-projection budget the first choice is identical in both modes. The budget applies to projections; overlapping released annotations are still tested separately. Inspect the `selected` field in `chains.json` or the original projected model rank in `comparison.tsv`. This option applies to family–taxon targets missing from the submitted family.

For example, with *Mimulus guttatus* withheld from OG0011037:

```bash
twig locus-revise \
  -i held-out-alignment/ \
  --groups OG0011037 \
  --rescue-taxa Mimulus_guttatus \
  --one-per-locus \
  -o rescue-distinct/
```

### Does a projection cross native gene boundaries?

Each projected exon chain gets a native fusion check when a GFF is supplied. Twig flags a **possible fusion** when projected exons cover at least 90 coding bases unique to **each** of two or more same-strand native genes. Isoforms of one gene share a parent. Introns and coding bases shared by two genes do not contribute. An unlinked native CDS can prevent a unique assignment. A confirmed coding region split between two annotated gene IDs can trigger the same warning as a fused projection.

Open the baseline alignment and the completed rescue together:

```bash
twig review \
  -i aligned-profile-05/ \
  --rescue targeted-rescue/ \
  -o review/
```

Select the family and look under **Targeted rescue projections**. Check which gene IDs contribute coding bases, which splice boundaries would connect them, and how the model ranks. The panel shows the selected projections and any additional flagged ranks. Exon coordinates in the browser are one-based inclusive. In `chains.json` they are zero-based half-open. `comparison.tsv` records the check for each projected trial. **Unassessed** indicates missing overlapping native CDS evidence or an unresolved parent. **No fusion warning** means fewer than two linked gene models met the threshold. Neither outcome establishes that a projection is correct. Use splice evidence or curated copy boundaries when the native annotation may itself be fragmented or fused. The warning preserves the candidate and its replay eligibility.


### What the blind run found

Twig rediscovered *Lactuca sativa* Lsat_1_v5_gn_8_121381.1 on linkage group 8 with no lettuce gene ID, coordinates or sunflower query specified. Its search with all 34 retained family proteins reported ten distinct projected exon chains. The two leading chains overlapped the same released transcript. The default limit therefore produced three candidate alignments in addition to the baseline.

| Trial | Retained copies | Alignment length | Shared lettuce codons | Of those, in the submitted frame |
|---|---:|---:|---:|---:|
| Original family | 34 | 81 codons | — | — |
| Released annotation (228 nt) | 35 | 81 codons | 64 | 17 |
| Projection 1 (237 nt, five query taxa) | 35 | 81 codons | 74 | 74 |
| Projection 2 (264 nt, four query taxa) | 35 | 81 codons | 79 | 79 |

The [downloadable comparison table](examples/public-200/lettuce-revision.tsv) lists the relative alignment paths and the independent checksum matches. All three trials retained every original tip. The baseline, released model and projection 2 reproduced the NT **and** AA files of the earlier independently staged comparisons byte for byte. The released model preserved all original columns; projection 2 changed five columns among the original tips. Projection 1 is an additional splice hypothesis surfaced by the multi-query search. The numbers support a lettuce homolog, but independent lettuce RNA spanning the disputed junction would be needed to distinguish the expressed models.

The first run on brain took 6 min 3 s with four miniprot threads and a peak of 20.1 GiB, including creation of the lettuce genome index. With the index available, the complete comparison took 2 min 37 s and peaked at 4.4 GiB. These timings apply to this family and genome.

We also withheld all lettuce members from two other families. Every other input CDS and parent assignment was retained, and both masked baselines passed the original coverage rule. In OG0013600, Twig recovered the known chromosome 4 CDS exactly. In OG0011900, it recovered the known chromosome 2 CDS exactly and found the second known locus on chromosome 9. The chromosome 9 hit ranked 11th among 23 exon chains, so it did not enter the two default projection trials. Thus all three known loci had genomic hits and two of the three were realigned. In a multicopy family, inspect the competing loci in `chains.json` before interpreting a missing copy as a loss. [Held-out results](examples/public-200/lettuce-holdouts.tsv)

Selected log lines from the warm run:

```text
[locus-revise] OG0012322 / Lactuca_sativa: searching the target genome with 34 retained family proteins.
[locus-revise] OG0012322 / Lactuca_sativa: 10 distinct projected exon chains; testing 3 projected and annotated models. Replaying the original family.
[locus-revise] OG0012322 / Lactuca_sativa: released trial retained 35 copies, 64 shared candidate codons; coverage eligible.
```

### Read the results and choose the next step

Open `comparison.tsv` at the output root. Each row identifies the model, whether the candidate survived filtering, the number of shared codons and the alignment project for that comparison. A shared codon has three callable sense bases in the candidate and a callable sense codon in at least two other taxa at the same column. `shared_in_source_frame` counts the subset aligned in the candidate's submitted reading frame when an exact coordinate trace is available. `unassessed` means the trace could not be established. Check `coverage` before submitting a tree.

Under each family/taxon directory, `queries.fa` and `hits.gff` record which proteins hit the target and where. `chains.json` lists the distinct exon chains, query support and overlapping annotations when hits were found. `candidates.json` preserves both the genomic coordinates (zero-based, half-open) and extracted sequence of the trial models. A search with no reported hit leaves absence unresolved.

For an eligible candidate, pass the **alignment directory from its row** to tree inference. For example, to fit the tree for the first released annotation trial:

```bash
twig tree-infer \
  -i revision-lettuce/OG0012322/Lactuca_sativa/released-01/aligned/ \
  --iqtree ./iqtree3_intel \
  --threads 1 \
  -o revision-lettuce/tree-released/
```

This separate command reproduced the earlier 35-tip released-model tree byte for byte. Sunflower and lettuce were sisters with 95.8% SH-aLRT and 99% ultrafast bootstrap support. The baseline tree paired sunflower with *Cornus florida* at 0% and 11%, respectively.

Use the same tree settings for the baseline and each projection that you want to compare, with separate output directories. The baseline alignment project ends in `baseline/`; projected alignment projects end in `projected-01/aligned/`, etc. A successful alignment or a strongly supported sister group establishes neither the true splice junction nor suitability for a codon-selection test. Record those decisions separately.

## Revising a copy already in the family

In OG0010156, nine annotated models from a 15-sequence panel were submitted as manifest cases. All nine original controls survived filtering, and the validation evidence proposed zero alternative extractions. Eight cases reused the first alignment from cache. The *Mimulus guttatus* model MgNONTOL.O0080.1.p contributed 315 callable bases across the 513 final NT columns, compared with 510 for GWHPBHPV004306 (*Orobanche cumana*). A retained tip can still contribute much less information than its neighbors.

```bash
twig locus-revise \
  --manifest revision-manifest.json \
  --macse /path/to/macse \
  --trimal /path/to/trimal \
  --tool-resource /path/to/macse.jar \
  --tool-resource /path/to/java \
  --cache-dir project/cache/locus-revise/ \
  -o project/analyses/locus-revise/
```

The original model establishes a reference using the filtering defaults.
Add `--coverage-test 2` to test minimum match coverage, or
`--mem-length-test 5` to test a shorter exact-match anchor. Each option
adds a separate trial per model labeled `sensitivity_only`.
`--max-genomic-candidates 0|1|2` bounds local hypotheses (default 2).
`--timeout` bounds each trial (default 600 seconds).

Supply a completed **run directory**, not an implicit newest result, in each
case. Validation-model inputs can also resolve the existing validation pointer;
use a pinned run directory for reproducible panels. Relative paths resolve from
the revision manifest. Full alignment headers are exact identities, not regexes.

```json
{
  "schema_version": 1,
  "cases": [
    {
      "case_id": "candidate-1",
      "source": {
        "kind": "summary_subject",
        "run": "/project/locus-summary/runs/SELECTED_RUN",
        "subject_id": "EXACT_SUMMARY_SUBJECT"
      },
      "input_fasta": "/project/frozen-group.fa",
      "input_sha256": "SHA256_OF_FILE_BYTES",
      "alignment_header": "EXACT_TARGET_HEADER"
    }
  ],
  "supporting_evidence": []
}
```

For a reviewed annotation or technical control, use source
`{"kind":"validation_model","run":"/project/validation/runs/RUN","model_id":"EXACT_MODEL_ID"}`.
Optional supporting evidence entries require `path`, `sha256`, and `role`.
Benchmark truth is retained as supporting evidence; it does not influence the
revision classifier. Original source headers and functional descriptions remain
in the retained model record even when alignment headers differ.

## Alternatives and decisions

| Alternative | Eligibility | Decision |
|---|---|---|
| Original CDS | Exact input sequence and source identity match | `original_control` |
| Verified phase convention | Existing reviewed-export checks pass; reconstructed CDS differs | `verified_convention_candidate` |
| Annotation-consistent extraction | Resolved/literal frame, clean or partial genomic model, original extraction mismatch, reconstructed translation matches supplied protein | `needs_review` |
| Genomic hypothesis | Existing context binds a local recovered model to the same assembly and case, with an independent reference and overlap of original coding bases | `needs_review` |
| Coverage override | Explicit `--coverage-test 2` | `sensitivity_only` |
| Exact-match anchor override | Explicit `--mem-length-test 5` | `sensitivity_only` |
| Incomplete alignment evidence | No confirmed final participation | `execution_unresolved` |

A genomic hypothesis uses the **unmodified genomic exon concatenation** retained
by contextual validation. No reference residues are substituted, no frameshift
bases deleted, and no stops repaired. Identical sequence/coordinate hypotheses
are combined while retaining all supporting candidate IDs. Distinct hypotheses
are selected in stable candidate-ID order, not by which looks most intact;
excess alternatives remain in `omitted.jsonl`. This is a computational bound,
not a ranking of biological credibility.

No candidate is automatically accepted, including verified convention
candidates. A model's interpretation and its actual alignment participation
are separate fields. A successful alignment, stop-free fragment, or greater
retention does not establish biological repair or gene functionality. Existing
phase ambiguity, sensitivity comparisons, and context uncertainty remain intact.

## Outputs and provenance

Every invocation writes an immutable `runs/<id>/` bundle:

- `inputs.jsonl`: original model, full original headers, genomic context,
  sensitivity results, recovered models, and exact case binding.
- `trials.jsonl`: proposal sequence/coordinates, source candidate IDs, cache
  identity, alignment stage manifests, actual inclusion/exclusion and group
  rejection, lesion tracing, marker locations, and conservative decision.
- `comparison.tsv`: original versus trial participation, sequence and final
  alignment lengths, final ACGT counts, override, decision, and cache status.
- `omitted.jsonl`: hypotheses outside the configured bound.
- `manifest.json`, `events.jsonl`, `artifacts/`: shared version-2 evidence,
  including original version-1 alignment manifests/events/snapshots, input
  sequences, raw MACSE masks/scores, commands, logs, and trial outputs.

Genomic-to-CDS mapping requires exact agreement with the retained exon
concatenation (or a verified initial phase offset). MACSE's case-preserving mask
then provides an exact map through pre-trimming. Each original context lesion
keeps its original description, trial CDS offsets, and counts of bases present
and surviving pre-trimming. A lesion outside a replacement model is still
recorded with zero bases present; it is not considered repaired.

Later snapshots report frameshift, stop-codon and N positions in their own
alignment coordinate spaces. An exact source CDS and a unique match of the
final codon patterns to the raw alignment allow Twig to report the final
columns and bases that overlap each lesion. The matching step accounts for
MACSE's final stop and frameshift masks. When the codon match is ambiguous,
the trace stays at the last verified mapping. N positions can include input
ambiguity. Final columns include masked sites, whereas final ACGT counts
exclude them.

Filter rejection is a valid trial outcome, not an execution failure. Genuine
backend errors and timeouts fail the invocation, retaining its evidence and
completed preceding trials. They do not become successful cache entries.

## Cache behavior

The cache fingerprints ordered input sequences and full headers, coverage
override, runtime source files (including filter defaults), backend executables,
explicit backend resources, Python version and relevant environment settings.
Always supply transitive resources such as the MACSE jar with `--tool-resource`;
a launcher checksum alone cannot detect changes to a jar it invokes.

Every cached generation contains a checksummed inventory of its logs,
provenance, and outputs. Reuse verifies that inventory and the chained alignment
snapshots. Altered or incomplete generations are retained and recomputed.
`--cache-mode refresh` creates a new generation without deleting previous ones.
Each invocation retains copies of the successful trial artifacts in its own
bundle, including cache hits. There is no automatic promotion or iterative
search for thresholds that maximize inclusion.

## Use an external annotated genome to review transcriptome families

Supply the transcriptome vouchers in the ordinary sample manifest, with CDS, PEP,
transcript-coordinate GFF and assembler parent maps where available. The optional
`--external-reference` takes a separate one-row TSV with `taxon`, `genome`,
`gff`, `cds` and `pep` columns. Paths may be absolute or relative to that TSV.
Use the optional `id_map` column when reference FASTA and GFF records have
different identifiers. It points to a TSV with `transcript_id`, `cds_id` and
`protein_id`. This review currently supports nuclear genetic code 1.

```bash
twig prepare \
  --samples vouchers.tsv \
  --groups families.tsv \
  --external-reference reference.tsv \
  --min-taxa 6 \
  -o prepared/
twig align \
  -i prepared/ \
  --groups OG0000012 OG0000134 \
  -o baseline/
twig locus-revise \
  --reference-baseline baseline/ \
  --threads 4 \
  -o reference-review/
```

Occupancy and family membership come from the vouchers. The external reference
enters at the review step. Twig checks its model translations and coordinates,
then uses DIAMOND for protein matches and minimap2 for spliced placements. Both
executables must be available on PATH or supplied with `--diamond` and
`--minimap2`. Optional transcript FASTAs add evidence of coding or untranslated
regions mapping to different loci. The review uses assembled sequences and can
run without RNA reads.

Read `placements.tsv` for every family member, including excluded sequences.
A strong assignment requires agreement between a unique protein locus and a
confident same-strand genomic placement overlapping annotated CDS. Competing
loci and reference QC exceptions receive their own labels. For assembler-parent
groups, Twig uses the original isoform exclusion journal to identify a candidate
and the representative that displaced it. It can test an alternative parent
assignment or another representative of the same locus. It records at most one
alignment trial per family. Complementary fragments are listed separately.

Use `proposals.tsv` to inspect the reason for each proposed trial and
`comparison.tsv` to see whether the candidate actually survived all three
alignment stages and which tips changed. Each trial has its own inputs and stage
receipts. The original tree handoff continues to point to the baseline. Check
independent family homologs, or optional RNA evidence for the particular voucher,
before adopting a revised alignment or changing a copy-number interpretation.

`copy-review.tsv` joins each source protein and original parent to its default
and trial disposition, including representatives withdrawn explicitly during a
sensitivity test. `review.json` pins the reference files, baseline, tools and
output tables for later inspection.

### Review pairs that survived alignment

```bash
twig locus-revise \
  --retained-copy-review reference-review/ \
  -o retained-copies/
```

This report uses the saved placements and checks the original family alignments. In each
voucher and family it compares retained transcripts with distinct assembler
parents and source transcripts. A pair is reported when both have a concordant
unique assignment to the same reference protein and gene, and at least 90% of
the shorter protein span overlaps the longer span. Coordinates in
`retained-copy-pairs.tsv` are zero-based, half-open amino-acid positions.
Several pairs can involve the same transcript. An overlap can reflect a shared
exon, an unrepresented paralog, or redundant assembly. Partial overlaps and
competing placements can still merit individual review.

Use the retained-copy evidence with a batch review:

```bash
twig review apply \
  --align baseline/ \
  --reviews family-decisions.tsv \
  --copy-evidence retained-copies/copy-evidence.tsv \
  -o reviewed/
```

For each assessed protein, retain the baseline
alignment SHA-256, cite the evidence, record the reason and set
`retained_copy_decision` to `unresolved`, `keep`, or `sensitivity_only`. The last
label records testing that tip in a sensitivity comparison. Actual tree
membership comes from the selected alignment and appears in `tree_included`.

### Screening a rescue tree before recruiting more homologs

Run the optional check on a completed alternative `twig tree-infer` fit.

```bash
twig review screen \
  --inferred trees/rescue/ \
  -o review/rescue-warnings.tsv
```

The check writes one row per newly included copy. It compares that copy with baseline-retained copies from other taxa in the same tree. Other rescued copies cannot serve as references. Comparisons need at least 30 shared callable codons, three comparator taxa, and three cross-taxon reference pairs. Both identity and third-position GC use matched sites. Multiple copies from a single taxon are summarized by their median before combining taxa. The identity ratio compares the rescue to the typical cross-taxon reference pair. The branch ratio compares its terminal length to the median reference terminal length.

| Warning | Interpretation |
| --- | --- |
| `isolated_copy` | The amino-acid identity ratio is below 0.60 and the branch ratio is at least 3. Deep divergence and sparse taxon sampling can produce this warning in genuine homologs. |
| `priority_review` | An isolated copy also differs by at least 15 percentage points in third-position GC (absolute median paired difference). Inspect attachment support and consider a targeted homolog search. |
| `no_joint_warning` | The joint identity and branch criteria were not met. Placement may still be unstable. |
| `insufficient_evidence` | Too little matched sequence or taxon representation, or a zero reference denominator prevented the comparison. |

These experimental thresholds prioritize follow-up. All screening decisions are advisory. Alignment inclusion, locus identity, codon-selection eligibility and bootstrap attachment support remain separate assessments.
