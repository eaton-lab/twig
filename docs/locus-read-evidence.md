# Reviewed DNA, RNA, and competing-copy evidence

`locus-validate` (baseline or contextual) and `locus-summary` accept
`--read-evidence review.json`. This optional layer imports a reviewed, checksummed
interpretation of read and assembly analyses. It does not run a variant caller,
change sequences, promote annotations, trim alignments, or alter filtering.

```bash
twig locus-validate --stage contextual --manifest context-manifest.json \
  --miniprot /path/to/miniprot --cache-dir project/cache \
  --read-evidence reviewed-read-evidence.json -o project/validation

twig locus-summary --manifest summary-manifest.json \
  --read-evidence reviewed-read-evidence.json -o project/summary
```

A summary also inherits reviews from the explicitly selected contextual run.
Its input manifest must point to that new run; earlier completed runs are not
modified. Direct import into a summary of an older context gives the same read
evidence flags. Exact complete entity equality prevents reviews being applied
to another annotation, assembly, specimen, or source model with the same name.
Unmatched reviews are errors: supply a review file for the selected subjects.

## Input and provenance

The [version 1 schema](schemas/locus-read-evidence-v1.schema.json) requires:

- `sources`: evidence IDs, paths, roles and SHA256 checksums. Relative paths resolve
  against the review JSON. Supply compact frozen counts, read-level evidence,
  methods, source manifests and limitations; large BAM/FASTQ dependencies may
  remain external in those retained producer manifests.
- `reviews`: unique review ID, reviewer, review date, rationale, complete baseline
  `entity`, explicit limitations, and observations. Every observation references
  source evidence IDs and carries a location in `genome_0based_half_open` space.
- Read observations declare DNA/RNA, copy-assignment scope, specimen relationship,
  and counting unit. PacBio subreads must not be relabeled independent molecules.
  Detailed library, platform, quality, allele, reference-set and endpoint evidence
  belongs in the preserved `details` object and source files.
- Competing-copy observations carry a second assembly-bound location, the
  interpretation favored by evidence, whether the biological relationship is
  resolved, and whether an intact coding model is observed there.

Imported review bytes and source files are retained and checksummed with an
`import_review` provenance event. Inherited evidence is reverified and retained
with an `inherit_review` event. Original records and prior runs remain available.
Conflicting assertions at the same site remain visible. There is no last-write-wins
correction. To compare interpretations, select separate explicit review/run inputs.

The read-evidence layer is outside the local-window search payload: reading a
review does not substitute for a genomic search, and changing a review does not
itself change search inputs. Cache keys continue to fingerprint backend, parameters,
sequences and implementation. A changed implementation may invalidate old entries.

## Classification and tables

The following overlapping flags appear on subjects, sequence attempts, copy
assessments, locus/sample rows, sample totals, and category-by-participation tables:

| Flag | Meaning |
| --- | --- |
| `read_evidence_assessed` | At least one bound review; false means unassessed. |
| `dna_supported_disruption` | A reviewed stop or frameshift has supporting DNA observations consistently assigned across competing references, is not from an explicitly different specimen, and has no refutation at that site. |
| `conflicting_disruption_evidence` | A supported site also has a refutation. |
| `unresolved_homopolymer` | A reviewed tract discrepancy remains unresolved. |
| `competing_copy_evidence` | At least one competing genomic context is recorded. |
| `copy_relationship_unresolved` | At least one context could still represent another copy or an alternative assembly/haplotype representation. |
| `ambiguous_transcript_evidence` | RNA assignment remains ambiguous. |
| `intact_homolog_evidence` | A reviewed competing context contains an intact coding model; this alone does not prove its function. |

Baseline/contextual TSV reports also expose these flags. Baseline integrity and
homology-alignment assessment remain separate. Unknown specimen correspondence is
permitted in the DNA-support flag but remains explicit in every observation; the
flag is **reviewed read support**, not a confirmed mutation in the assembly's
individual, a functional test, or gene-family loss. A refuted site is withheld
from support, while another independently located supported site can still support
a disrupted homolog. No exact homopolymer length is chosen automatically.

`copy_count` and summary `copies` count explicit input groupings, not measured
biological copy number. `copy_count_status` makes that limitation explicit. Added
assembly contexts do not inflate those counts. Sample counts are distinct requested
family/sample units, with overlapping categories; they are not pseudogene prevalence
estimates. `validated_disruption`, confirmed loss, and absence assessments remain
unassessed rather than being inferred from read counts.
