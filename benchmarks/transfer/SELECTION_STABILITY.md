# Testing selection alignments on simulated families

This experiment uses the existing taxon-scale simulations and their BUSTED fits.
It does not change any Twig CLI defaults. Every family has nested 8-, 16-, 32-
and 64-taxon panels, with two extra paralogous copies. Keep the four panels of a
family together for evaluation. They share a simulated evolutionary history.

## Separate measurement from treatment

1. Read the archived phylogeny and selection alignments, site identities and
   BUSTED receipts. For significant calls compute twice the per-site difference
   between the unconstrained and optimized-null log likelihoods. Reject a mismatch
   with the reported LRT. The largest contribution identifies the peak column.
   Contributions can be negative. A peak has no separate significance test.
2. Trace each raw codon through whole-column filtering and per-copy realignment.
   Compare precision and recall on the same ten focal copies using the known
   ancestral identities. Score a pair as correct only when its source IDs match.
   Keep alternative and original columns separate.
3. Translate intact ungapped inputs, reverse residue and record order and use
   Twig's fast MAFFT protein path. Restore the original orientation and map each
   residue by copy and ordinal. In the strict treatment remove a primary column
   if any of its occupied residues fall in different columns on the second
   alignment. In the 16-taxon copy treatment mask only dissenting codons with
   NNN, masking all occupied codons in tied columns without an absolute majority.
   This checks sensitivity to alignment perturbation. Stable errors remain possible.
4. Compare pre-test prediction of BUSTED calls in strict null families and
   positive-selection families separately. Use five grouped folds, training-only
   standardization and ridge logistic regression. Compare sample count and
   foreground design alone with added coverage and variation, indel context,
   and the fraction of unstable columns. Brier scores measure squared error
   and AUC measures ranking. A prediction here is specific to these simulations.

## Reproduce the benchmark

From the editable Twig installation, set `BASE` to the taxon-scale run root,
`TRIAL` to a separate output directory, and `ENGINE` to the HyPhy 2.5.93 prefix.
The original `data/` contains the raw alignments, truth, four arms, tree, per-panel
calls and archived fits. Run both array stages with indices 0 through 399.
The coprime stride assigns each independent history to exactly one task.

```bash
python -m benchmarks.transfer.selection_audit \
  "$BASE/data" \
  "$BASE/data" \
  "$BASE/final" \
  "$TRIAL/audit"

python -m benchmarks.transfer.selection_trial \
  "$BASE/data" \
  "$TRIAL/panels" \
  "$SLURM_ARRAY_TASK_ID"

# After all assessments finish, repeat the array with the engine.
python -m benchmarks.transfer.selection_trial \
  "$BASE/data" \
  "$TRIAL/panels" \
  "$SLURM_ARRAY_TASK_ID" \
  --engine "$ENGINE"

python -m benchmarks.transfer.selection_risk \
  "$BASE/final" \
  "$TRIAL/audit" \
  --panels "$TRIAL/panels"
```

For a local replay the second audit argument can point to a separate directory
containing the significant fits in the same layout. For the copy-mask evaluation
set `TRIAL/data` to the original panel inputs, or link that path to them.

```bash
python -m benchmarks.transfer.selection_cells "$TRIAL"

python -m benchmarks.transfer.selection_report \
  "$TRIAL" \
  "$BASE/final"
```

## Read the outputs

- `audit/stage-summary.tsv` compares raw and post-filtered alignment quality.
  The processing routes reflect adaptive decisions and are not randomized.
- `audit/design.tsv` pairs BUSTED calls on the known true alignment (oracle)
  with calls on the phylogeny, realigned and selection inputs using the same
  tree. Foregrounds test a single terminal branch, one clade or two clades.
  The two-clade treatment also puts a simulated insertion-bearing lineage
  in the foreground. Both tested branch count and branch identity change.
- `audit/peaks.tsv` lists the peak in each significant phylogeny or selection
  fit. `origins` stores copy ID, one-based raw codon and zero-based simulation
  site ID. The full per-site table is `audit/sites.tsv.gz`.
- `audit/heldout.tsv` reports the 320 histories outside development fold zero.
  `audit/cell-summary.tsv` compares the additional copy-mask treatment at 16 taxa.
  These are within-benchmark comparisons. The aggregate baseline results were
  already known when the treatment was designed.
- `audit/prediction-summary.tsv` and `audit/predictions.tsv` report out-of-fold
  performance and probabilities. Never use the gene's observed p-value, known
  misalignment status or simulated regime to decide how to filter study data.
- `panels/<family>/<taxa>/columns.tsv` records the raw and primary codon
  positions. `assessed.tsv` freezes the resulting matrices and removed columns.
  `refits.tsv` contains the validated, refitted gene tests.
- The 16-taxon random control removes the same number of columns as the strict
  treatment. For strict null false positives with a mixed peak, separately
  remove the peak or a correctly aligned site closest in callable depth.
  These last two interventions were chosen after seeing the signal. They
  diagnose a mechanism and cannot estimate a prospective false-positive rate.

For the primary comparison, summarize BUSTED calls at p < 0.05 separately
in 200 null, 100 relaxed and 100 positive histories, keeping the held-out
subset distinct. Use paired gains and losses. Do not count taxon panels as
independent replicates or extrapolate the fitted error rates to an empirical
family without independent validation.
