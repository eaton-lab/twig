# Locus validation

`twig locus-validate` audits annotated genomic loci without filtering, renaming,
repairing, or exporting production sequences. It is independent of OrthoFinder and
can run before clustering. Baseline evidence also supplies the model identities for
[homolog recovery](homolog-recovery.md) and the contextual stage documented below.

```bash
twig locus-validate --manifest inputs.json --stage baseline -o validation/baseline
```

Input manifest (paths are relative to the manifest file):

```json
{
  "schema_version": 1,
  "taxa": [
    {
      "taxon_id": "Pedicularis_cranolopha",
      "specimen_id": "Liuliu",
      "assembly_release": "PCr262426N1",
      "annotation_release": "2025-N1",
      "compartment": "nuclear",
      "genetic_code": 1,
      "genome": "genome.fa",
      "gff": "annotation.gff3",
      "cds": "cds.fa",
      "pep": "protein.fa"
    }
  ]
}
```

All five input files (manifest and four data files) must exist. CDS and PEP records
and CDS annotation features must be nonempty. GFF3 and GTF are supported; FASTA
and annotation files can be gzip-compressed. Genetic code and compartment must be
explicit. Only code 1 translation is implemented; other codes are retained but
translation-dependent comparisons are unassessed. Nuclear start TTG/CTG to initial
M and a partial terminal codon represented as X are recognized as conventions,
not rewritten. A separate annotated terminal stop can explain CDS export differences.

Default linkage requires exact transcript/CDS/protein IDs. An optional `id_map`
manifest path supplies a TSV with `transcript_id`, `cds_id`, `protein_id` columns.
No prefix stripping, sequence-based remapping, or same-ID cross-version substitution
is automatic. Unmatched and duplicate FASTA records remain in the report. Reused
IDs in different annotation releases get different model identities.
For INSDC GFF exports that attach CDS features directly to a gene, explicit CDS
IDs with protein accessions identify separate coding models. This preserves
isoforms even when the file has no mRNA features; the original gene parent is
retained. The ID map uses those CDS IDs instead of inventing transcript IDs.

`--taxa all` is the default. Supply a file of whitespace-separated exact taxon IDs
to limit the run. `--dry-run` validates the manifest and source paths without reading
genome sequences; it does not imply data consistency. No automatic downloads or
external executables are used by the baseline stage. The contextual stage uses
miniprot and its own local-search cache; reviewed export is a separate command.

## Results

Every invocation writes a new `OUT/runs/RUN_ID/`. `OUT/latest.json` points to the
most recent successful actual validation; failed and dry runs do not replace it.

- `inputs.lock.json`: source identities, versions, paths, byte sizes and SHA256s.
- `loci.jsonl`: original full headers/sequences, CDS features and retained genomic
  slices, reconstructed CDS, observations, and independent assessment axes.
- `summary.tsv`: compact per-model status, suitable for selecting records to inspect.
- `events.jsonl`: observations and classification events with artifact links.
- `manifest.json` and `artifacts/`: version 2 run state, checksums and retained inputs.

The shared [provenance v2 schema](schemas/provenance-v2.schema.json) describes run
manifests and event envelopes. Version 1 alignment provenance remains unchanged.
The v2 recorder is in `twig.utils.provenance_schema`; it is independent of the
alignment recorder and supports future methods without altering alignment behavior.
This is durable evidence, **not a computation cache**.

Genomes are hashed external sources, not copied per run. GFF/CDS/PEP and optional
ID maps are retained. Original sequences and reconstructed CDS slices are also in
locus records. Sources are rehashed after processing; mutation fails the run.
Memory is bounded by the largest genome contig plus annotation and locus records,
not a constant-size streaming window. Large annotations/evidence can use substantial
RAM and disk. A deleted external genome prevents full reruns but not inspection of
retained CDS evidence. Failed runs and partial evidence stay available for inspection.

## Interpretation

The report separates:

- **Pair consistency:** whether supplied CDS translation matches supplied protein.
- **Extraction consistency:** whether annotated genome slices match supplied CDS.
- **Model integrity:** definite internal stops, partial model, no detected disruption,
  or unassessed because prerequisites fail.

Exact pair consistency is not proof of an intact coding sequence. The Liuliu
regression fixtures retain all 69 and 131 internal stops despite consistent pairs.
Likewise, a wrong PEP paired to an intact reconstructed CDS is an input discrepancy,
not evidence of a pseudogene. Frame diagnostics never select a stop-free frame as
an automatic correction. Subsequent GFF phases are checked against the accumulated
CDS; bases are not removed independently from each exon.

Genomic intervals in observations use **0-based half-open** coordinates; strands
are explicit. Amino-acid positions are 1-based. Stops spanning exon boundaries
carry multiple genomic segments. Initial-phase handling preserves both raw and
phase-adjusted CDS. Duplicate/overlapping features, missing contigs, out-of-bounds
coordinates, phase conflicts and unsupported translational exceptions are visible
rather than silently coerced into a valid model.

Interpretation is always `unresolved`, biological classification is null, and
analysis eligibility is `not_evaluated` in this baseline. `no_disruption_detected`
is not a claim of completeness or function. There is no automatic pseudogene,
TE-disruption, HGT, or absence call. No repeat or read evidence is evaluated yet.
Trans-splicing and translation exceptions are conservatively unassessed. The
current alignment filters, thresholds and output files remain unchanged.

## Explicit review of mixed phase encodings

The default remains literal GFF3 interpretation. Rule `baseline-3` adds an opt-in
`phase_review` path to each taxon entry. It points to a JSON review containing
`schema_version: 1`, `policy: "mixed_standard_and_codon_offset"`, the exact
`taxon_id`, `assembly_release`, `annotation_release`, a `source_sha256` object for
**all** genome/GFF/CDS/PEP and optional ID-map inputs, and a nonempty `evidence`
object recording the audit and its rationale. An optional `parent_run_id` links
the original validation. A changed input or release identity rejects the review.
The review file is copied into the evidence bundle, hashed, and rechecked at the
end of the run. The [review schema](schemas/locus-phase-review-v1.schema.json)
documents its format.

This policy is appropriate only after an audit demonstrates mixed encodings in
that exact release. It is not automatic phase repair or a taxon-specific default.
The [GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
defines phase as bases forward to the next codon. Some audited models instead
encode the complementary codon offset; conversion is `effective = (-original) % 3`.

The validator compares two fixed whole-model hypotheses in transcription order:
standard phases and complementary offsets. It retains internal split-codon bases
and checks every downstream CDS boundary. Exactly one coherent hypothesis is
accepted. If both give identical phases, the result is equivalent; if both are
coherent but give different initial offsets, it is ambiguous. If neither works,
it is conflicting. Ambiguous/conflicting models remain integrity-unassessed;
translations, stop counts, and supplied proteins never select a hypothesis.
An accepted phase interpretation can still reveal internal stops or partial models.

Reviewed records retain:

- `features[].phase`: original values, original lines, attributes and genomic slices.
- `source_phase_assessment`: complete literal-phase observations, coding sequence,
  and assessment axes, including original stop calls.
- `phase_resolution`: both candidates, their phases and boundary conflicts,
  selection/status and effective phases (null when unresolved).
- Top-level assessments: reviewed interpretation; the phase-adjusted CDS is null
  when a unique interpretation is unavailable. Raw genomic CDS remains available.
- `source_phase` observation events and `baseline` reviewed events, linked to all
  input artifacts, including the phase review. Run manifests retain parent IDs and
  code hashes; earlier runs are never rewritten.

Pair agreement in unresolved models uses the supplied CDS without a presumed
initial offset. Raw genome/CDS agreement can still be reported independently of
frame ambiguity. A CDS-derived protein remains non-independent evidence even if
it matches exactly. This mechanism is durable provenance, not a result cache;
each invocation creates a new run. No GFF or production sequence is rewritten.

## Experimental homolog context API

`twig.locus.context` provides a report-only Python API, tested against an
Orobanchaceae benchmark. The contextual CLI below orchestrates this API with
validated inputs and cached local-window searches. Baseline remains the default.

```python
from twig.locus.context import evaluate_locus_context, compare_locus_contexts

# Inputs come from checksum-verified validation and recovery evidence bundles.
# Select the requested family explicitly before calling this method.
result = evaluate_locus_context(original_record, candidates, references_by_id)
comparison = compare_locus_contexts({"default": result, "alternative": other_result})
```

The original record supplies its assembly/taxon/model identity and CDS features.
Candidates retain miniprot PAF/CIGAR, inferred exon sequences, genomic windows,
assembly/taxon bindings, and explicit reference IDs. `references_by_id` supplies
the reference taxon and protein identity. The caller verifies bundle checksums,
selects the family, and stores outputs with `EvidenceRun`; the pure API performs
no file I/O, caching, selection of references, or filtering.

`lift_window_alignment` copies and lifts a parsed local-window model, preserving
raw coordinates and rejecting a second lift. `frameshift_events` decodes F/G
alignment operations and verifies both genomic and protein span consumption.
All genomic intervals and the explicitly named query amino-acid positions in
this API are zero-based. The [context record schema](schemas/locus-context-v2.schema.json)
documents the output alongside the shared v2 run/event provenance schema.
Context rule `locus-context-2` keeps each query amino-acid position on its
reference-specific observation. Earlier rule-1 records stored the first reference's
position on the aggregated genomic lesion; that position could depend on reference
order. Original records remain unchanged, and their raw alignments retain all
reference coordinates. Genomic lesion positions and priority rules are unchanged.

Context records separate original coding coverage, query coverage, strand
conflicts, frame support, ambiguous genomic bases, and coordinate-level lesions.
Strong frame support requires at least 80% coverage of both the original CDS and
query, 60 shared coding bases, 95% frame agreement, and no observed alignment
disruption or ambiguous inferred coding bases. This supports a frame hypothesis,
not functional intactness. Self-taxon references cannot provide independent votes.

Interior lesion priorities require at least two reference taxa with at least 80%
query and 50% original-CDS coverage. Events must be inside the original CDS,
unambiguous, outside the annotated terminal codon, and at least six bases from
both original and inferred feature edges. All weaker/boundary/extension events
remain available. Stops are not localized from naive translations across a
frameshift. Alignment operations never become confirmed mutations or pseudogene
calls, and duplicate scopes or isoforms do not increase taxon support.

`compare_locus_contexts` retains per-setting evidence and identifies priority
coordinates shared across every supplied setting. It refuses comparisons between
different source models. Callers must retain every planned setting, including
no-hit and unassessable results. A missed or truncated alignment cannot establish
gene absence or an intact original locus. Missing-model placement, copy/synteny
resolution, and repeat/read integration remain separate work before this becomes
an end-to-end biological assessment method.

## Contextual validation CLI

```bash
twig locus-validate --stage contextual --manifest context-manifest.json \
  --miniprot /path/to/miniprot --threads 4 \
  --cache-dir project/cache/contextual -o project/validation/contextual

# Optional bounded comparison of the five frozen benchmark settings.
twig locus-validate --stage contextual --manifest context-manifest.json \
  --miniprot /path/to/miniprot --threads 4 --sensitivity \
  --cache-dir project/cache/contextual -o project/validation/sensitivity
```

The [context manifest schema](schemas/locus-context-manifest-v1.schema.json) differs
from the baseline taxon manifest. It identifies exact models in completed baseline
bundles and explicit validated homolog references, with no inference from reused
gene names:

```json
{
  "schema_version": 1,
  "cases": [{
    "case_id": "target:gene1",
    "family_id": "family1",
    "validation_run": "baseline/target/runs/completed-run-id",
    "source_model_id": "exact entity.model_id from loci.jsonl"
  }],
  "references": [{
    "reference_id": "family1:reference:gene2",
    "family_id": "family1",
    "taxon_id": "reference",
    "assembly_release": "assembly-v1",
    "annotation_release": "annotation-v1",
    "protein_fasta": "reference.pep.fa",
    "protein_id": "gene2",
    "validation_run": "baseline/reference/runs/completed-run-id",
    "source_model_id": "exact reference entity.model_id"
  }],
  "supporting_evidence": []
}
```

Paths resolve relative to the manifest. Case and reference IDs must be unique;
reference families must be requested. Reference admission uses the existing
verified-translation rules from homolog recovery. Self-taxon references are
excluded from local searches; their IDs and all reference rejection reasons remain
available. Optional `supporting_evidence` entries specify `path`, `sha256`, and
`role`; their bytes are verified and retained, but are not automatically interpreted
as read support, model assignments, or alignment participation.

Target genome paths come from the completed baseline input lock. Actual genome
hashes must still match. Original annotation evidence is the retained baseline
record, not a fresh interpretation of a possibly changed GFF at the same path.
Missing/invalid coordinates and unavailable reference evidence produce explicit
`not_assessable` rows. A successful search with no hits is `not_recovered`, never
an absence call. Backend/parsing failures produce `failed` rows and a failed run,
preserving commands and partial output without replacing a successful latest run.

The default window is the original model extent plus 10 kb on each side, clipped
to the contig. `--flank`, `--splice-model {0,1}` and `--frameshift-penalty` configure
one setting. `--sensitivity` instead uses the fixed 2/10/20 kb windows, an alternate
splice model, and a frameshift penalty of 12; individual overrides cannot be mixed
with this preset. Searches run serially with `--threads` as the total thread budget.
No models are selected merely for being stop-free or better-scoring.

Cache keys bind the assembly/model, window coordinates and exact bases, reference
identities/proteins, backend binary/version, options, and parser/extraction code.
Raw search outputs and logs are checksum-verified before reuse. Corrupt or
incomplete generations are preserved but recomputed. `--cache-mode refresh`
publishes a new generation; `off` keeps private search artifacts inside the run.
Context is always recalculated. Each completed run retains copies of raw local
search evidence, so later cache deletion cannot erase it. `--dry-run` verifies
case bindings but does not search or publish latest, and explicitly does not claim
genome/reference content verification.

Outputs use the shared v2 evidence recorder under `runs/<run_id>/`:

| File | Contents |
| --- | --- |
| `originals.jsonl` | Selected original records, full headers/sequences, feature evidence and locked identities |
| `references.jsonl` | Every reference decision and retained original protein records |
| `requests.jsonl` | Every case/setting, status, reference selection, source IDs, cache generation and window |
| `candidates.jsonl` | All reported inferred alignments, raw and lifted coordinates, unmodified genome/exon bases |
| `contexts.jsonl` | Context records and observation-event links, or explicit unassessable/failed states |
| `sensitivity.jsonl` | Comparisons only when every planned setting was assessable; omitted/failed settings never imply stability |
| `summary.tsv` / `summary.json` | Inspectable summaries; no biological-loss rate or automatic eligibility changes |
| `events.jsonl` / `manifest.json` | Evidence links, code, source checksums, parameters and parent runs |

This command does not export corrected CDS, revise MACSE alignments, or select
sequences for downstream analyses. `analysis_eligibility` is unchanged and
`alignment_participation=not_linked` until actual alignment provenance is joined.
Use [locus-summary](locus-summary.md) to join actual alignment provenance without
changing these contextual records. The [alignment-revision plan](plans/homolog-recovery-locus-validation.md#downstream-deliverables-and-implementation-order)
defines the additional tests required before automatic revision.

## Reviewed DNA/RNA evidence

Use `--read-evidence review.json` to attach version-bound observations of genomic
disruption, competing copies, ambiguous transcripts, and unresolved homopolymers.
See [reviewed read evidence](locus-read-evidence.md) for the schema, classification
rules, provenance, and limitations. This does not change alignment filtering.
