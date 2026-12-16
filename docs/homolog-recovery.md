# Reviewed exports and reference-driven homolog recovery

Implemented scope (2026-10-21): explicit reviewed CDS/PEP exports and a miniprot
reference-to-genome candidate search. The engine is general; the first technical
controls use Orobanchaceae. Existing alignment filtering is unchanged.

## Workflow order

1. Run baseline `locus-validate` on the selected genome, annotation and CDS/PEP.
2. Review extraction and phase conventions; retain the original assessment.
3. Export reviewed sequences with `locus-export`, separating unresolved models.
4. Run `twig locus-revise recover` with explicitly validated reference proteins and selected
   family/taxon requests. This can precede orthogroup inference.
5. Inspect candidate loci and their evidence before adding models to any protein
   input release. An initial orthogroup run can later identify additional targets.

Neither command launches OrthoFinder. Orthogroup import and contextual validation
of recovered models are future stages; do not feed inferred exon concatenations
into selection analyses as though they were validated coding sequences.

## Reviewed sequence export

```bash
twig locus-export --validation validation/Pedicularis_kansuensis \
  --policy verified-phase -o reviewed/Pedicularis_kansuensis
```

The validation input may be an immutable run or its parent with `latest.json`.
It must be a completed, checksum-verified, single-taxon bundle using code 1.
The command writes a new `runs/<uuid>` and publishes `latest.json` only on success.

- `reviewed.cds.fa`, `reviewed.pep.fa`: retain original sequence IDs. CDS uses the
  already verified genomic frame. Only the initial offset is removed; internal
  split-codon bases and trailing incomplete codons remain. Protein translation
  consumes complete codons and omits a terminal stop. Partial models remain
  explicitly partial; export is not approval for selection analysis.
- `unresolved.cds.fa`, `unresolved.pep.fa`: source records with original full
  headers; duplicates are retained. `unresolved.loci.jsonl` preserves their full
  validation evidence and original assessment.
- `records.jsonl`: one disposition per input model, original full headers and
  sequence hashes, source entity/run, phase decision, and exact transformation.
- `release.json`: counts, source release and the fact that proteins are derived
  translations, not independent evidence.

Unique source CDS and protein records, a resolved/equivalent/literal frame,
consistent extraction and input pairing, and no internal stop in the reviewed
frame are required. Ambiguous/conflicting phases, missing models, mismatches,
unsupported sequences and disrupted models remain unresolved. The command never
selects a frame by searching for a stop-free translation. Earlier files are not
rewritten; formatting and case are normalized as in baseline evidence, while
original source-file checksums and retained source files remain linked.

## Recovery inputs and command

```bash
twig locus-revise recover --manifest pilot-manifest.json \
  --references pilot-references.json --targets pilot-targets.tsv \
  --miniprot /path/to/miniprot --threads 4 \
  --cache-dir cache/homolog-recovery -o recovery/pilot
```

The taxon manifest uses `{"schema_version": 1, "taxa": [...]}` with unique
`taxon_id`, `assembly_release`, `annotation_release`, `genetic_code: 1`,
`compartment: "nuclear"`, and `genome` / optional `gff` paths. Missing genomes
produce explicit `not_assessable` request rows. Supply `validation_run` for reviewed
targets: their genome, GFF and optional `phase_review` are checked against the
validation bundle's source hashes and release identity before indexing. GFF is
used for coordinate overlaps only; its phase values do not alter miniprot models.

The reference manifest uses `{"schema_version": 1, "references": [...]}`. Each
reference requires:

```json
{
  "reference_id": "DE88-g2.t1",
  "family_id": "query-family-DE88-g2.t1",
  "taxon_id": "Pedicularis_latituba",
  "assembly_release": "DE88-local-BRAKER",
  "annotation_release": "DE88-local-BRAKER",
  "protein_fasta": "/absolute/path/to/selected.pep.fa",
  "protein_id": "g2.t1",
  "validation_run": "/absolute/path/to/validation/runs/UUID",
  "source_model_id": "model hash from the validation entity"
}
```

References must match the exact validated translation of a model assessed as
`no_disruption_detected`, with consistent extraction and matching taxon/releases.
They must contain at least 30 residues, with standard amino acids or X. Every
reference decision and rejection reason is retained. Self references are excluded
unless `--allow-self-reference` is explicitly used for technical controls.

Targets are a TSV with `family_id`, `taxon_id`, `reason`; each pair must be unique.
A query-defined family is just a search label, not an inferred orthogroup.
Relative input paths resolve beside their containing manifest. `--dry-run` checks
configuration only; it does not validate file contents or publish a successful
analysis pointer.

## Evidence and interpretation

`requests.tsv` / `requests.jsonl` account for every requested family/taxon:
`candidates_found`, `not_recovered`, or `not_assessable`. A completed no-hit search
is **not evidence of gene absence**. Backend failure leaves a failed run and all
request outcomes; it cannot become a cached no-hit result.

`candidates.jsonl` retains each reported alignment separately, including:

- Query/reference and assembly identities; 0-based, half-open genomic coordinates.
- Miniprot mRNA/CDS/stop features with raw GFF lines, query coverage, PAF fields,
  protein CIGAR, difference string, backend frameshift and stop counts.
- Original genomic windows (default 10 kb flanks, clipped at contig boundaries),
  preserving lowercase masking; exon slices and their unmodified concatenation.
- Same-strand CDS overlaps with selected annotation model IDs.
- `biological_classification: null` and `analysis_eligibility: "not_evaluated"`.

Raw `--gff --aln` output, argv, stderr, binary SHA256/version/help, source hashes,
parent validation runs and code hashes are in the shared v2 evidence bundle.
Large genomes and validation JSONL files remain external, checksum-bound sources;
windows and backend evidence are retained in the new run. Keep those source
bundles available for complete audit reconstruction.

Coverage >= 0.8 is called `near_complete`; this is coverage of the query, not proof
of an intact gene. Multiple alignments are never silently collapsed into one copy.
Miniprot is run with general splice scoring (`-j 1`), at most 100 reported secondary
alignments, score-ratio thresholds 0.5 and output coverage threshold 0.1. These
limits are explicit search settings, not exhaustive detection guarantees. The
backend's default maximum intron length applies (200 kb in pinned miniprot 0.17).
TE fragments, distant/divergent or severely disrupted homologs may remain undetected.
No automatic orthology, HGT, functional-loss, or pseudogene calls are made.

## Cache and resource behavior

Index keys include genome hash, binary identity and indexing options. Search keys
add the index file hash, reference sequences/query IDs, search options and parser
hash. A per-key filesystem lock prevents duplicate concurrent generation. Each
attempt uses a fresh directory; only completed, parsed, checksum-verified outputs
and logs receive a completion record and atomic pointer. Altered, failed or
interrupted entries cannot count as cache hits. `--cache-mode refresh` retains the
old generation; `off` creates a private cache for that run.

One target is processed at a time, with `--threads` as the total budget. Default
command timeout is 1,800 seconds. The parser streams output and genome evidence
extraction holds one contig at a time; baseline GFF and reference FASTA ingestion
remain memory-resident. A full-genome search is presently required per selected
target; there is no targeted-window or alternate-aligner fallback yet.

## Remaining pilot work

The initial cross-species technical controls test execution, coordinate/evidence
retention and cold/warm cache behavior. They do not establish sensitivity or
specificity. The planned 48-case panel (held-out intact loci, known extraction
issues, TE-associated cases and missing loci), read/repeat/synteny integration,
recovered-model validation, and orthogroup/context import still need implementation
and biological review. Original unresolved records remain part of the audit.
