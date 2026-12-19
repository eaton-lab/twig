# Genomic evidence and alignment participation

`twig locus-summary` joins completed contextual validation to recorded alignment
attempts. It reads existing evidence; it never runs alignment tools, changes
sequences, chooses a revised sequence, or changes filtering rules.

```bash
twig locus-summary --manifest summary-manifest.json -o project/summary
```

Every invocation produces an immutable `OUT/runs/RUN_ID/` bundle. Successful runs
publish `OUT/latest.json`; failures preserve their diagnostics and inputs without
replacing the previous successful pointer. Inputs, full original headers,
alignment artifacts, event logs, and implementation files are retained with hashes.
Output manifests and events use the shared version-2 provenance schema.

## Explicit identities and input selection

The [manifest schema](schemas/locus-summary-manifest-v1.schema.json) describes four
arrays. File paths are relative to the manifest; run paths identify exact run
directories, not mutable `latest.json` pointers.

- `universe`: unique requested `family_id`/`sample_id` combinations. Include requested
  loci with no model or alignment evidence so they remain in the denominator.
- `subjects`: unique versioned models with `subject_id`, `family_id`, `sample_id`,
  `copy_id`, `context_run`, `case_id`, `variant`, and `source_model_id`. The context
  model, assembly, sample, and family must match. One sample cannot combine distinct
  assemblies in the same summary; summarize those samples separately. Copy and
  family assignments are supplied hypotheses, not inferred orthology.
- `attempts`: unique `attempt_id`, `family_id`, explicit `selected` boolean, and
  ordered `stages`. At most one attempt per family can be selected. Historical
  attempts remain visible but do not change selected-release counts. Each stage
  specifies `run`, `manifest_sha256`, and `events_sha256`; fingerprints bind the
  exact version-1 alignment evidence observed when preparing the manifest.
- `sequences`: explicit mappings from a `subject_id` and `attempt_id` to an exact
  `alignment_header`, `source_header`, `source_kind`, and `sequence_sha256`.
  `source_kind` is `original_cds` or `reviewed_cds`. The latter also requires an
  `export_run` from `locus-export`, with a matching model decision and exported
  sequence hash. Original and reviewed sequence hashes are both retained.

Sequence SHA256 values hash the concatenated sequence characters, without the
header or line breaks, exactly as retained in the source evidence. Headers include
their complete description. Equal short IDs, prefixes, or sequence similarity do
not establish a source binding. Reusing the same source model as multiple subjects
is rejected; use multiple attempts for repeated analysis of one subject.

For example, the structure for one annotated target is:

```json
{
  "schema_version": 1,
  "universe": [{"family_id": "family1", "sample_id": "target"}],
  "subjects": [{
    "subject_id": "target:model1", "family_id": "family1", "sample_id": "target",
    "copy_id": "copy1", "context_run": "context/runs/EXACT_RUN_ID",
    "case_id": "target:model1", "variant": "default", "source_model_id": "EXACT_MODEL_ID"
  }],
  "attempts": [{
    "attempt_id": "original", "family_id": "family1", "selected": true,
    "stages": [{
      "run": "group.pre.fa.provenance/EXACT_RUN_ID",
      "manifest_sha256": "REPLACE_WITH_SHA256", "events_sha256": "REPLACE_WITH_SHA256"
    }]
  }],
  "sequences": [{
    "subject_id": "target:model1", "attempt_id": "original",
    "alignment_header": "target|model1", "source_kind": "original_cds",
    "source_header": "model1 original annotation", "sequence_sha256": "REPLACE_WITH_SHA256"
  }]
}
```

Replace the placeholders with actual recorded identities and checksums. Append
align-cds and align-post stage specifications to describe a complete pipeline.
Hashes of each preceding output and subsequent input must match exactly; failed,
skipped, rejected, or incomplete predecessors cannot silently feed a later stage.

## Tables

Each table is available as TSV and JSONL; nested TSV cells contain JSON.

| Output | Unit and purpose |
|---|---|
| `sequence-attempts` | Each explicitly mapped sequence version and alignment attempt; stage snapshots, hashes, exclusions, whole-locus rejections, original headers, and selected/historical status |
| `copy-assessments` | Each explicit family/sample/copy; all model assessments and conflicting isoform evidence |
| `locus-sample` | Each requested family/sample, including unlinked requests; biological flags and selected participation |
| `sample-summary` | Distinct requested loci, assessment denominators, evidence categories, and overall participation counts per sample |
| `sample-category-participation` | Distinct loci by evidence category and participation of the subjects carrying that evidence |
| `sample-exclusion-reasons` | Distinct loci by recorded removal stage/reason; categories can overlap |

`subjects.jsonl` retains full original records, contextual evidence (including
lesions and reference-specific observations), sensitivity comparisons, and summary
event IDs. Tables link through subject/attempt/model IDs; event lines and retained
artifacts connect the join back to the original alignment evidence.

`retained` requires membership in a completed align-post `final_export` snapshot.
`excluded` means an observed individual removal in a completed/rejected pipeline.
`locus_rejected` applies to a supplied sequence whose group failed a locus-level
criterion without evidence that the sequence itself was removed. Both kinds of
evidence remain available if individual removal precedes whole-group rejection.
`failed`, `unvalidated_skip`, and `incomplete` never establish final retention.
`not_supplied` requires an explicit source binding and absence from the attempt's
input; missing mappings produce `not_linked`. Processing failures can preserve
observed removals while their final participation remains `failed`.

For family-level participation, any retained subject makes that family represented;
otherwise conflicting component states yield `mixed`. The component states are
always retained. The category cross-table instead uses only subjects carrying that
category: an excluded disrupted copy plus a retained intact copy counts as a
represented family **and** an excluded disruption candidate. Intact alternatives
do not erase evidence at another copy.

## Biological interpretation and counting rules

The initial rule uses the contextual validator's existing priority screen for
`candidate_disruption`; it does not upgrade candidates to confirmed pseudogenes.
`intact_coding_model_supported` requires baseline `no_disruption_detected` plus
strong homolog-supported frame evidence. Other cases remain `unresolved`.
Baseline partial models, phase ambiguity, pair/extraction status, weaker lesions,
and conflicting support remain in the detailed evidence. A pair or extraction
`mismatch` sets the separate annotation/extraction-problem flag; this observation
does not establish its cause or exclude a coexisting genomic disruption.

`context_assessed` counts completed context evaluations, including successful
no-hit searches. `coding_assessable` requires at least one independent reference
with 80% query and 50% original-CDS coverage and no ambiguous inferred CDS bases.
These are coverage denominators, not mutation confirmation. No local no-hit,
missing model, or alignment exclusion establishes gene absence. Absence-assessable
counts are zero and confirmed-loss/validated-disruption counts are null because
those assessments are not implemented here.

Count families per sample, not event rows, transcripts, copies, or attempts. Category
counts may overlap and should not be summed into a total. Denominators come only
from the explicit universe. Unknown copy assignments need resolution outside this
tool; the summary cannot establish native-copy loss versus xenolog replacement.

Version-1 alignment evidence retains stage sequences but no base-by-base coordinate
maps. The summary marks maps unavailable and preserves the snapshots; it does not
invent genomic positions for trimmed alignment columns. It currently reads
completed contextual bundles and original/reviewed CDS sources, not arbitrary
revision exports. It does not implement alignment revision or genome-wide loss
classification.

## Reviewed DNA/RNA evidence

Use `--read-evidence review.json` to attach version-bound observations of genomic
disruption, competing copies, ambiguous transcripts, and unresolved homopolymers.
See [reviewed read evidence](locus-read-evidence.md) for the schema, classification
rules, provenance, and limitations. This does not change alignment filtering.
