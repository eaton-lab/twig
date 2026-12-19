# Alignment provenance

`align-pre`, `align-cds`, and `align-post` automatically retain a separate evidence
bundle for every invocation. Filtering thresholds, tie-breaking, output FASTAs,
exception behavior, and the existing `--keep`/`--force` behavior are unchanged.
No additional CLI flags are required.

For `align-pre` and `align-cds`, bundles are written under
`<outpath>.provenance/<run-id>/`. For `align-post`, they are under
`<out-prefix>.provenance/<run-id>/`. Each invocation uses a new run ID, including
forced reruns and skips, so earlier evidence is not overwritten. Evidence storage
is mandatory: an I/O error is reported rather than silently losing the record.

## Contents

- `manifest.json`: schema version, run ID, workflow, timestamps, status, all CLI
  parameters, twig/Python versions, implementation source hashes, and an artifact
  inventory with original paths, retained paths, byte sizes, and SHA-256 checksums.
- `events.jsonl`: one JSON object per decision, stage snapshot, ID mapping, or
  external command event. Sequence IDs preserve the full FASTA header.
- Numbered artifact files: exact copies of the input and intermediate files,
  including MACSE trim scores and mask details, unmasked alignments, temporary
  reliable/less-reliable inputs, and final outputs. These survive normal cleanup.

Statuses are `running`, `completed`, `rejected`, `failed`, or `skipped`.
`rejected` means an explicit whole-locus filtering criterion failed; `failed`
means an exception occurred without such a decision. An abruptly killed process
may leave a `running` manifest; it must not be interpreted as a completed run.
Manifests are replaced atomically. Events are appended and closed individually.

## Explicit GFF parent assignments

`twig graft parents` builds per-sample parent tables before alignment. Use
repeatable `--gff SAMPLE=PATH` arguments or a `--samples` TSV with `assembly`
and `gff` columns. Supply the exported-to-source ID table as
`--protein-crosswalk` and a new directory as `--output`. The builder keeps
unresolved records in the sample maps with blank parent coordinates. It
records candidate parents and any disjoint gene intervals in
`unresolved.tsv`, and the input and map checksums in `receipt.json`.

`twig align-pre --isoform-parent-map parents.tsv` accepts these tab-separated
columns in order.

```tsv
protein_id	assembly	contig	gene_id
Plant_A__XP.1	Plant_A	chr1	gene-17
Plant_A__XR.2	Plant_A	chr1	gene-17
Plant_A__XP.3	Plant_A	chr2	gene-17
```

Use IDs that match the first token of the input FASTA header. The first two
records are ranked as isoforms of the same locus. The third stays separate
because it maps to another contig. A record with blank contig and gene fields
or no map entry remains a singleton. The `isoform_parent_map` artifact retains
the input TSV, and the `isoform_grouping` event records each assignment or
reason for retaining a singleton. The `isoform` event records the scores and
representative when an isoform is dropped.

## Inspect an exclusion

1. Find the relevant run's manifest and inspect its parameters and status.
2. Search `events.jsonl` for the full `sequence_id`.
3. Follow `before_artifact` to the stage input containing the sequence and
   `after_artifact` to the stage output. Detailed decision events supplement these
   stage comparisons: isoform selection records competing scores and the selected
   ID; length filters record observed lengths and thresholds; overlap filtering
   records the overlap value, threshold, and partner at removal.
4. For MACSE/trimAl decisions, inspect the saved command, raw tool evidence, and
   stage snapshots. The trimAl ID-map event connects its temporary IDs to the
   original headers. MACSE trimming metrics include whether they came from a
   real score file or the existing length-based fallback.

In `align-post`, the `trimal/mask_codons` events record each stop or
frameshift that Twig masks in trimAl's working inputs. For example, a MACSE
frameshift codon `G!!` becomes `NNN` in the nucleotide input and `X` in the
corresponding protein column. Each event identifies the sequence, original
codon and amino-acid symbol, and the codon's 1-based starting column in the
edge-trimmed alignment. `input_nt_starts_1based` gives the corresponding
nucleotide columns in the original alignment passed to `align-post`.
A list with multiple entries records an ambiguous match. An empty list means
the original position could not be mapped. Genome coordinates require the
transcript's annotation. The original aligned input, MACSE exports and trimAl
working inputs are all retained with their checksums.

A sequence can have both a detailed exclusion event and a stage-comparison
exclusion event. These describe the same removal; do not sum event rows as a
count of removed sequences. Count distinct IDs per stage or compare snapshots.
Whole-locus rejection records the threshold and remaining IDs where applicable;
those IDs were not individually excluded by that criterion.

Command events include exact argv, executable checksums, return codes, captured
stdout/stderr, and tool versions when available from the active Conda environment's
package metadata. Unknown versions are null. Diagnostics inherited by the terminal
in verbose mode are not captured; command arguments and output artifacts still
are. Partial outputs are retained after command failures, but are not evidence of
successful completion. Existing files at output paths may be stale after failures;
use the command outcome and run status when interpreting them.

## Scope of this first version

Evidence bundles are durable records, not a validated computation cache. Existing
output files still trigger the original skip behavior, recorded explicitly as
`existing_output_unvalidated`. A skip does not associate that output with the new
inputs or parameters. Use `--force` to recompute. Matching artifact hashes can link
one stage's output to the next stage's input.

The original sequence and each transformation's snapshots are preserved, including
frameshift/stop symbols before final masking. This version does not yet calculate
base-by-base coordinate maps through trimming, infer genomic coordinates from
FASTA headers, or classify pseudogenes/HGT. Those require additional data and
methods. External tool decisions are recorded as observations, not biological
classifications.

Bundles retain multiple snapshots and can consume substantially more disk than
final alignments alone. They are not removed by ordinary temporary-file cleanup;
archive or delete them explicitly according to the project's retention policy.

## Baseline locus workflows

The new [baseline locus validator](locus-validation.md) uses a separate, shared
version 2 evidence recorder with explicit source identities and independent model
assessments. Alignment workflows retain the version 1 behavior described above;
this addition does not change their filtering or existing-output skip semantics.

[locus-summary](locus-summary.md) joins those version-1 alignment bundles to
version-2 contextual evidence through exact model, sequence, header, and artifact
hash bindings. It retains excluded sequences in biological summaries and keeps
whole-locus rejection, failures, skipped outputs, and missing links explicit.
