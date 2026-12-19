# align-cds

## The `align-cds` subcommand

`twig align-cds` wraps `macse -prog alignSequences` to write an intermediate
codon-aware CDS alignment. The output from this step should usually be passed to
`twig align-post` for trimming and filtering.

```bash
twig align-cds -i CDS.nt.fa -o OUT.msa.nt.fa
twig align-cds -i CDS.nt.fa -o OUT.msa.nt.fa -m 100
twig align-cds -i CDS.nt.fa -o OUT.msa.nt.fa --seq-lr '^pseudo_' '^partial_'
twig align-cds -i CDS.nt.fa -o OUT.msa.nt.fa --seq-lr seq_lr_patterns.txt
```

## Ambiguous nucleotides

Twig submits a working copy to MACSE with `RYSWKMBDHV` represented as `N`. This applies to joint alignment and to hybrid profile addition. On return, Twig checks the nucleotide stream against the working copy, skipping alignment gaps and frameshift markers. Only after this check does it restore the submitted IUPAC calls at their aligned positions. For example, `K` still means G or T in the nucleotide alignment. An unexpected nucleotide substitution or length change fails validation. Profile addition also checks the positions of the original backbone codons. Downstream trimming and masking can still exclude a site.

## Less-reliable sequences with `--seq-lr`

Use `--seq-lr` when some input records should be aligned as MACSE
less-reliable sequences via `-seq_lr`.

- Inline mode: pass one or more regex selectors directly.
- File mode: pass one existing file path; each nonblank, non-comment line is
  treated as one selector.
- Matching uses Python regular expressions with `re.search()` against each FASTA
  header.

When `--seq-lr` matches one or more records, `twig` writes temporary FASTAs for
reliable and less-reliable sequences and passes both to MACSE. If nothing
matches, `twig` warns and falls back to a normal `align-cds` run without
`-seq_lr`.

## Reviewing a targeted rescue

`twig revise add-copies` tests additions to a completed alignment after a
required sample was lost or evidence nominates a copy for review. It reads
the original raw codon backbone and filtering settings from the completed
`align-post` provenance and verifies the checksums before a trial.

```bash
twig revise add-copies \
  -i prepare/orthogroups/OG0001234/input.cds.fa \
  --pre twig-pre/OG0001234/pre.nt.fa \
  --baseline twig-post/OG0001234/filtered.nt.fa \
  --isoform-parent-map prepare/orthogroups/OG0001234/isoform-parents.tsv \
  --evidence review/OG0001234/evidence.tsv \
  -o twig-rescue/OG0001234
```

Keep the baseline FASTA beside its `filtered.provenance` directory.
`--baseline-manifest` selects a specific matching run if the same final
FASTA was produced under different settings. The coverage rule and sample
roster come from the archived baseline by default. If coverage was not
recorded, `--min-samples-map` and `--samples` specify the rule for both
alignments. Supplemental CDSs supplied with `--candidates` use the same
evidence format as prepared copies.

The evidence TSV uses `sequence_id`, `cds_sha256`, `model_status`,
`homology_status`, and `evidence_reference`. The checksum is calculated
from the untrimmed, uppercase CDS bases. A verified `intact` copy with
`supported` homology can enter a trial when it represents a missing sample
from a failed coverage group. `disrupted` and `partial` models with
supported homology can be nominated from locus evidence. An optional
`placement_status` of `defer` explicitly nominates an otherwise supported
copy. Copies already in the final baseline remain part of that baseline.

The command keeps the expanded MACSE alignment as evidence and projects
the additions onto the original codon columns. For intact candidates it
uses MAFFT on the translated backbone and keeps codons placed identically
by both methods. An alternative can pass the placement check with at
least 30 agreeing codons and agreement at 80% or more of the codons placed
by both programs. `--mafft` can point to a specific executable. The trial
runs post filtering once, on the projected raw alignment.

Read `decision.json` and `copies.tsv` in the new trial directory. A trial
is ready for review when it preserves every baseline copy, passes the
applicable coverage rule, and independently places its retained additions.
Candidates with unresolved placement, including disrupted copies that
need a separate genomic placement check, stay on hold. Reviewable and
held alternatives are saved separately from the baseline.

## Options

```text
-i, --input path             input CDS fasta (aligned or unaligned)
-o, --outpath path           output path for aligned nucleotide fasta
-m, --max-refine-iter int    maximum MACSE refinement iterations (-1 uses MACSE default)
--seq-lr str [str ...]       regex selectors or one selector-file path for less-reliable sequences
-v, --verbose                print MACSE progress to stderr
-f, --force                  overwrite existing output files
-l, --log-level level        stderr logging level (DEBUG, [INFO], WARNING, ERROR)
```

### Review excluded loci across samples

Add `--review-all-loci` to the same `twig revise add-copies` command to review all gene parents in a family, including parents from samples that already pass coverage. Supply the prepared parent map and checksum-bound evidence as usual. A retained transcript represents its parent. Other transcripts from that parent enter the isoform ledger. An unknown parent remains unresolved. For each absent, identified parent with supported homology and an intact, partial or disrupted model, Twig runs an independent trial against the same baseline and records the path to its decision.

`excluded.tsv` links transcripts to exclusion events and evidence. `loci.tsv` reports one row per affected parent or unresolved record. For trial alignments it includes the number of unambiguous codons, the 1-based codon columns shared with at least two other baseline samples, and how many retained alignment rows changed. A change in aligned width counts as a row change. Blank metrics mean no assessable trial. `samples.tsv` counts absent, identified parents reviewed, rescued for review, and held, separately from represented parents with excluded isoforms and records lacking a parent. Each `trials/*/decision.json` can be inspected for a subsequent alignment decision. This review produces independent alternatives; selecting one for a tree and assessing suitability for codon-selection analysis are separate decisions.

### Comparing an intact-protein alignment with joint MACSE

```bash
twig align-cds -i trial/pre.fa -o trial/joint.nt.fa
twig align-cds -i trial/pre.fa -o trial/hybrid.nt.fa \
    --engine hybrid --pre-evidence trial/pre.fa.homolog-blocks.json
twig align-post -i trial/hybrid.nt.fa -o trial/post
```

The default engine, `macse`, can align coding sequences across frame changes. Two opt-in engines use MAFFT on the executable search path and the standard nuclear genetic code. `mafft-protein` translates each CDS, aligns its protein and projects the gaps through the original codons, including a submitted terminal stop. The command reports an error if any copy is uncertain. `hybrid` uses the intact copies for a protein backbone and places uncertain CDS with MACSE enrichment. The default backbone requires three identified samples (`--backbone-min-samples`) and 25 shared amino-acid positions in each backbone copy (`--backbone-min-sites`). The sample threshold applies to each shared position as well. Hybrid retries joint MACSE on all original CDS if the backbone is too small, overlap is insufficient, enrichment omits a copy, or enrichment changes an original backbone column. In the last case, provenance retains the original backbone and the rejected placement, and the engine receipt records `enrichment_changed_backbone`. Use `--fallback-max-refine-iter` to set the joint fallback refinement limit (default −1). MACSE profile addition uses its own placement settings. An explicit `--backbone` run stops if the supplied columns change.

Provide the homolog-blocks JSON for frame and homology evidence. Twig checks the trimmed CDS digest of each submitted copy. Without the JSON, the screen uses nucleotide ambiguity, translation and incomplete terminal codons. Two compensating frame changes can leave a stop-free ORF of length divisible by three. A known affected copy can also be nominated using `--seq-lr`. The engine receipt beside the alignment records the route, per-copy reasons, fallback, and alignment digest. All input bases and identities are checked before the experimental alignment is published. `align-post` still applies the usual masks, overlap filters and coverage rules.

The full `twig align` workflow defaults to reviewed homolog-blocks and
`hybrid`. To replay a calibration profile, use
`twig align --settings profile.json`. Twig passes the per-family evidence
automatically when pretrimming uses homolog-blocks.

```json
{
  "schema_version": 1,
  "stages": {
    "align-pre": {"trim-method": "homolog-blocks", "fragment-policy": "reviewed"},
    "align-cds": {"engine": "hybrid"}
  }
}
```
