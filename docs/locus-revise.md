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
