# twig align

Use `twig align` to turn each eligible family's CDS into a filtered nucleotide alignment and its corresponding amino-acid alignment. Twig trims poorly supported sequence and selects isoform representatives where it has parent evidence, aligns the retained CDS, and filters alignment columns. It then reapplies the taxon coverage rule from `prepare` to the surviving copies. Each submitted copy has a row in the final decision table.

## Worked example — 200 public plant families

Start in the project directory from the [prepare example](prepare.md#worked-example-200-families-from-50-plant-genomes). A plain `twig align` uses reviewed homolog-blocks trimming with three peer taxa, hybrid codon alignment with a three-taxon, 25-site backbone minimum, and trimAl's `automated1`. MACSE pretrimming is opt-in.

The [12-profile calibration](align-calibrate.md#default-hybrid-grid-on-200-families) selected profile 05 for these families. It raises the minimum shared backbone length to 40 amino acids and uses `gappyout` for post-filtering. Pass the saved profile explicitly. Twig reads the coverage rule and isoform parent maps from the prepared project.

```bash
twig align \
  -i prepared/ \
  --settings calibration-hybrid-grid/settings/profile-05.json \
  --workers 12 \
  -o aligned-profile-05/ \
  > align-profile-05.stdout.log 2> align-profile-05.log
```

`-i` and `--prepared` accept the same prepared project. Omitting `--groups` selects every eligible family. Each worker processes one family at a time. Omitting both `--settings` and `--preset` selects the default hybrid profile. Hybrid uses MAFFT on intact translated copies and MACSE for uncertain copies or when the family lacks an adequate backbone.

### How hybrid selects an alignment route

At the start of codon alignment, Twig screens the submitted CDS and reads the matching homolog-blocks evidence, when supplied. An internal stop, ambiguous nucleotide, incomplete terminal codon, or explicit less-reliable designation routes a copy away from the backbone. Evidence from trimming can do this even for an intact ORF, for example an alternative-frame hit, an uncertain terminal extension, weak independent homology, an internal interval below peer quorum, or a protected disputed fragment. A single ordinary terminal stop is allowed. Outgroup status alone has no effect.

With clean copies from at least three identified taxa by default, hybrid aligns their proteins with MAFFT. Under the default profile, each backbone row needs at least 25 occupied amino-acid positions shared by three or more taxa; these positions need not be consecutive. Twig projects the amino-acid alignment onto the original codons. If uncertain copies remain, MACSE adds them under less-reliable scoring while Twig checks backbone integrity. If the clean taxa are too few, the projected backbone lacks shared coverage, or enrichment rearranges backbone columns or omits a copy, Twig tries joint MACSE on all submitted CDS. A nucleotide-integrity failure stops the family.

To change routing, set `align-cds.backbone-min-taxa` or `align-cds.backbone-min-sites` in the calibration grid. Set `align-cds.fallback-max-refine-iter` to limit refinement on the joint fallback route. Replay the saved JSON with `twig align --settings`. [Settings and usage counts](align-calibrate.md#compare-engines-or-tune-settings-within-an-engine)

Read `twig-align/<family>/aligned.nt.fa.engine.json` for the engine actually used, any fallback reason, and each copy's flags. The receipt distinguishes protein projection alone, MACSE addition to the projected backbone, and joint fallback.

### Results

The command ran independently on brain with a fresh output directory. Its final log was

```text
[align] 200 families, 12 workers, engine=hybrid.
[align] 200/200 families eligible for tree inference; 0 failed or timed out. See families.tsv.
```

All 200 final nucleotide FASTAs and all 200 corresponding amino-acid FASTAs matched the calibration byte for byte by SHA-256. The [example checksum audit](examples/public-200/profile-05-replay.tsv) lists the two independently computed hashes for each file. All 200 tree-input manifest entries also matched the nucleotide FASTAs.

Across 8,503 submitted copies, the run retained 7,842 and excluded 661. Six families used protein projection alone, 193 used MACSE addition, and OG0011855 used joint fallback. That family retained 43 of 45 copies across 17 taxa, including the ten required additional taxa. The earlier 25-site profile retained only nine additional taxa. OG0011451 retained 40 of 53 copies and passed coverage.

### Inspect a family

In OG0010936, `families.tsv` reports 52 submitted copies and 49 retained. All three excluded copies already have `pretrim_status=excluded` in `copies.tsv`. The other 49 passed both pretrimming and post-filtering and still met the three taxon minimums. To inspect the three exclusions, start with the pretrim evidence in `twig-pre/OG0010936/`. To inspect the sequence used for tree inference, open `twig-post/OG0010936/filtered.nt.fa`.

| File under `aligned-profile-05/` | How to use it |
| --- | --- |
| `families.tsv` | Read execution status and coverage separately. A completed alignment can fall below the required coverage. The selected alignment path and checksum identify the tree input. |
| `copies.tsv` | Compare each protein's pretrim and final status. An unassessed copy came from an unfinished assessment. Sequence exclusion by itself does not establish gene loss. |
| `twig-pre/<family>/pre.nt.fa` and `twig-align/<family>/aligned.nt.fa` | Compare the sequences entering codon alignment with its output before column filtering. |
| `twig-post/<family>/filtered.nt.fa` and `filtered.aa.fa` | Inspect the final codons and corresponding residues together. Read `stages.json` and `execution.log` from the attempt for diagnostics. |
| `gene-trees/input-manifest.tsv` | Lists alignments passing the coverage rule with their SHA-256 digests. The family and copy tables also retain excluded and incomplete cases. |

## Continue to review or resume

Open a review while alignment is running or after it finishes. Inspect flagged families and publish a reviewed set of tree inputs from the browser. [Review workflow](align-review.md)

```bash
twig review \
  --align aligned-profile-05/ \
  -o review/ \
  --ssh-host brain
```

To recover from an interruption, repeat the alignment command with the same inputs, profile and output directory, adding `--resume`. Twig checks the saved settings, input identities and stage outputs before reusing work. To compare a different profile, use a new output directory. Use `--groups` followed by family IDs to restrict a separate run to particular cases.
