# Twig releases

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
