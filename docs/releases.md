# Twig releases

## 0.0.8a1

This alpha moves reference mapping into `twig prepare`, folds several
standalone commands into the core workflow, and adds adaptive and local
filtering to calibration. See the [0.0.8a1 release notes](release-0.0.8a1.md)
for the command migration table and a worked replay of one public family.

- [Prepare](prepare.md) maps all eligible copies to declared references and
  can defer reference preparation to compute nodes with standalone Slurm setup
  and verification jobs. The [mapping guide](reference-map.md) covers extra
  references, retries and Slurm arrays.
- `reference-map`, `isoform-map`, `align-roles`, `align-rescue`,
  `homolog-recover` and `tree-rooter` are replaced by subcommands of
  `prepare`, `align`, `locus-revise` and `tree-root`. Run `twig --help` for the
  core workflow and `twig --help-all` for specialist commands.
- [Calibration](align-calibrate.md) now evaluates 20 profiles. Profiles 01–12
  keep their earlier fixed trimAl settings, 13–16 choose per family between
  trimAl automated1 and no trimming, and 17–20 use local homology.
- Completed projects and their receipts remain valid. Finish arrays started by
  an earlier version with that version, and use new output paths for
  comparisons.

## 0.0.7a1

This alpha adds Slurm array initialization, resumable batches, and automatic
finalization to the all-pairs search, alignment, and tree inference workflow.
Live review can save locus, sample, transcript, and codon exclusions while
alignment is running. Tree inference snapshots completed alignment receipts
and review decisions at startup.

## 0.0.6rc1

The [public plant example](prepare.md) follows 200 gene families through preparation, [hybrid calibration](align-calibrate.md), [codon alignment](align.md) and [interactive review](align-review.md). Each step includes the command, its outputs and guidance on interpreting the results.

- Calibration compares 12 hybrid profiles. Its usage table counts the families that exercised each setting, including joint MACSE fallback.
- The winning example profile reproduced all 200 nucleotide and 200 amino-acid alignments by SHA-256. A plain alignment uses the default profile. Pass the calibration's saved JSON to replay its settings.
- Review distinguishes taxon coverage from alignment quality. All 200 example families initially passed coverage. After inspecting the alignment and rooted tree for OG0011855, the reviewer held it from inference. The linked initial queue is a snapshot taken before that decision.
- The [HGT evidence guide](hgt-evidence.md) documents genomic neighborhoods, block comparisons and shareable reports.

See the [installation guide](installation.md) for the ToyTree development version used for tree operations.
