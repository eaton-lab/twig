# Bounded locus revision

`twig locus-revise` makes and tests explicit alternatives to an original CDS
alignment. It runs the existing `align-pre`, `align-cds`, and `align-post` stages
in separate worker processes and compares actual participation, trimming,
frameshift markers, and masking. It never overwrites or promotes a candidate to
the selected CDS/PEP or alignment release, and never runs OrthoFinder.

This initial version supports nuclear code-1 validation inputs and small local
revision panels. It is not an automated gene reannotation or pseudogene caller.

## Command

```bash
twig locus-revise --manifest revision-manifest.json \
  --macse /path/to/macse --trimal /path/to/trimal \
  --tool-resource /path/to/macse.jar --tool-resource /path/to/java \
  --cache-dir PROJECT/cache/locus-revise \
  -o PROJECT/analyses/locus-revise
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
twig align --prepared prepared --groups OG0000012 OG0000134 -o baseline
twig locus-revise --reference-baseline baseline --threads 4 -o reference-review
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

`twig locus-revise --retained-copy-review reference-review -o retained-copies`
uses the saved placements and checks the original family alignments. In each
voucher and family it compares retained transcripts with distinct assembler
parents and source transcripts. A pair is reported when both have a concordant
unique assignment to the same reference protein and gene, and at least 90% of
the shorter protein span overlaps the longer span. Coordinates in
`retained-copy-pairs.tsv` are zero-based, half-open amino-acid positions.
Several pairs can involve the same transcript. An overlap can reflect a shared
exon, an unrepresented paralog, or redundant assembly. Partial overlaps and
competing placements can still merit individual review.

Pass `retained-copies/copy-evidence.tsv`, or a reviewed copy, to
`twig review apply --align baseline --reviews family-decisions.tsv --copy-evidence
copy-evidence.tsv -o reviewed`. For each assessed protein, retain the baseline
alignment SHA-256, cite the evidence, record the reason and set
`retained_copy_decision` to `unresolved`, `keep`, or `sensitivity_only`. The last
label records testing that tip in a sensitivity comparison. Actual tree
membership comes from the selected alignment and appears in `tree_included`.

### Screening a rescue tree before recruiting more homologs

Run the optional check on a completed alternative `twig tree-infer` fit.

```bash
twig review screen --inferred trees/rescue -o review/rescue-warnings.tsv
```

The check writes one row per newly included copy. It compares that copy with baseline-retained copies from other taxa in the same tree. Other rescued copies cannot serve as references. Comparisons need at least 30 shared callable codons, three comparator taxa, and three cross-taxon reference pairs. Both identity and third-position GC use matched sites. Multiple copies from a single taxon are summarized by their median before combining taxa. The identity ratio compares the rescue to the typical cross-taxon reference pair. The branch ratio compares its terminal length to the median reference terminal length.

| Warning | Interpretation |
| --- | --- |
| `isolated_copy` | The amino-acid identity ratio is below 0.60 and the branch ratio is at least 3. Deep divergence and sparse taxon sampling can produce this warning in genuine homologs. |
| `priority_review` | An isolated copy also differs by at least 15 percentage points in third-position GC (absolute median paired difference). Inspect attachment support and consider a targeted homolog search. |
| `no_joint_warning` | The joint identity and branch criteria were not met. Placement may still be unstable. |
| `insufficient_evidence` | Too little matched sequence or taxon representation, or a zero reference denominator prevented the comparison. |

These experimental thresholds prioritize follow-up. All screening decisions are advisory. Alignment inclusion, locus identity, codon-selection eligibility and bootstrap attachment support remain separate assessments.
