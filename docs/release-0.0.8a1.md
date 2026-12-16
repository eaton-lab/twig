# Twig 0.0.8a1

This development release moves reference mapping into [prepare](prepare.md), simplifies the workflow commands and adds adaptive and local filtering to [calibration](align-calibrate.md). Run `twig --help` for the core workflow or `twig --help-all` for specialist commands.

## Migrating a study

| Earlier invocation | Current invocation |
| --- | --- |
| `twig reference-map -i PREP/ -o REFS/` | `twig prepare --prepared PREP/ -o REFS/` for an existing project. For a new project, declare references during preparation. |
| `twig isoform-map` | `twig prepare parents` for a standalone parent map. The normal preparation workflow resolves parents from the sample manifest. |
| `twig align-roles` | `twig align roles` for one pretrimmed family |
| `twig align-rescue` | `twig locus-revise add-copies` for a trial against a saved backbone |
| `twig homolog-recover` | `twig locus-revise recover` for an independent search of target genomes |
| `twig tree-rooter` | `twig tree-root newick` for an explicit outgroup or minimal ancestor deviation. `twig tree-root` still handles project reconciliation. |

Use the same specialist arguments after the new command names. For a mapping subset, use `--map-groups`. The `--groups` argument to `prepare` takes the family membership table.

## New projects

For a genome-only study, keep the native annotations and leave `reference_role` empty unless you specifically want projection. For a transcriptome study, include an annotated relative in `references.tsv`. A mixed study can also use annotated study genomes as anchors. Keep the full MCL families for HGT inference.

```bash
twig prepare \
    -i samples.tsv \
    -g families/memberships.tsv \
    -e references.tsv \
    --workers 2 \
    --threads 4 \
    -o prepared/

twig align-calibrate \
    -i prepared/ \
    --sample-size 12 \
    --seed 2026 \
    -o calibration/

twig align \
    -i prepared/ \
    --settings calibration/ \
    -o aligned/
```

The mapping log reports the number of indexed targets and mapped families. Compare `prepared/orthogroups/selection/eligible.tsv` with `prepared/reference-map/assignments.tsv`. The latter contains one row per candidate copy. Check `copy_loci`, support and conflicting votes before testing `--split-copies` in a separate alignment project. A self-placement does not provide independent support. The [mapping guide](reference-map.md) covers extra references, retries and Slurm arrays.

Use `calibration/recommendation.json` to inspect `by_filter`. A complete family evaluates four upstream combinations against five post-filters. Profiles 01–12 retain their earlier settings. Profiles 13–16 choose per family between automated1 and skipping trimAl. Profiles 17–20 use local homology. Inspect the winning profile's coverage in `comparison.tsv` and the active settings in `setting-usage.tsv`. Replaying calibration uses the coverage winner. Omitting `--settings` uses the production defaults.

## Check one public family

From the [worked example](prepare.md#worked-example-200-families-from-50-plant-genomes), use the existing 50-genome prepared directory. This family has 68 input copies. Calibration does not require a separate external genome.

```bash
twig align-calibrate \
    -i prepared/ \
    --groups OG0010156 \
    --max-members 80 \
    --workers 2 \
    -o calibration-one/

twig align \
    -i prepared/ \
    --groups OG0010156 \
    --settings calibration-one/settings/profile-01.json \
    -o replay-one/
```

The release trial on Brain reported the following progress.

```text
Calibration completed in 13.79s (20 of 20 trials recorded)
Best tested for hybrid: settings/profile-01.json (1/1 families eligible)
```

| Filter | First tied winner | Retained copies | Shared codons | Coverage score |
| --- | --- | ---: | ---: | ---: |
| Fixed trimAl | 01 | 64 | 161 | 0.96494 |
| Adaptive, chose configured trimAl | 13 | 64 | 161 | 0.96494 |
| Local | 17 | 64 | 172 | 0.96402 |

All three winners passed the taxon rule. To repeat the other replays, change the profile and choose a fresh output directory. Compare the `nt_sha256` and `aa_sha256` columns in `calibration-one/comparison.tsv` to the checksums of `replay-one/twig-post/OG0010156/filtered.nt.fa` and `filtered.aa.fa`. Both matched for every winning profile, as did intermediate filtering snapshots and the adaptive choice. Local kept more shared codons, with a slightly lower combined score. One family cannot establish a general winner. Inspect representative families in [review](align-review.md) before committing to new settings.

## Decisions behind the release

- Use homolog-blocks, hybrid codon alignment and trimAl automated1 by default. Direct `align-cds` selects hybrid when given `--pre-evidence` and joint MACSE for bare CDS. Pass `--engine macse` for explicit joint alignment without backbone evidence. Saved MACSE profiles retain their original interpretation.
- Use verified reference placements for parent protection, representative ranking and trimming. Preserve native loci. Conflicting anchors, incomplete copy assignments and potential transcript switches warrant review. RNA-supported alternatives remain a separate trial.
- Keep `align-resolve` separate for difficult families. Keep insertion-boundary refinement and selection masks optional. Local homology may recover true ends but may retain unrelated codons. Use independent tests before choosing filters for selection analyses.
- Keep completed projects and their receipts. Use the original software for unfinished arrays whose worker checksums were created by an earlier version. Use new output paths for comparisons.

See the [50-genome example](prepare.md#worked-example-200-families-from-50-plant-genomes) and the [archived calibration results](align-calibrate.md#replaying-the-original-12-profile-comparison-on-200-families).
