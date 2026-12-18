# Command name changes

Twig's main workflow commands were renamed, and `twig ingest` is now a
required first step.

| Old name | New name |
| --- | --- |
| `twig extract` | [`twig ingest`](ingest.md) |
| `twig diamond-pw` | [`twig search`](search.md) |
| `twig prepare` | [`twig graft`](graft.md) |
| `twig locus-revise` | [`twig revise`](revise.md) |
| `twig tree-infer` | [`twig infer-gtrees`](infer-gtrees.md) |
| `twig species-tree` | [`twig infer-sptree`](infer-sptree.md) |
| `twig tree-root` | [`twig root-gtrees`](root-gtrees.md) |

`twig families`, `twig align`, `twig review`, `twig families-refine` and
`twig align-calibrate` keep their names.

**Old names still work for now.** Each prints a one-line notice and runs the
new command. They will be removed in a later release, so update your scripts.

**Existing projects stay readable.** Output directories, receipts and Slurm
plans written by earlier versions keep their file names, for example
`diamond-pw.sbatch` and `prepare.json`, and the new commands read them as
before. Only the `exec twig ...` line in newly generated job scripts uses the
new name.

**Run `twig ingest` before search and graft.** Both commands now refuse a
sample sheet that ingest did not write. Run ingest on your existing sheet once:

```bash
twig ingest -i samples.tsv -o ingested/
twig search -i ingested/samples.tsv -o search/
```

Ingest replaces `twig diamond-pw --check-only` and `twig prepare` without
`--groups`. Both still run on a raw sheet with a deprecation notice.

**Organelle genes are removed by default.** Ingest drops chloroplast and
mitochondrial genes found by the GFF, the FASTA descriptions or contig names.
Use `--keep-organelles` to keep them. See [twig ingest](ingest.md#organelle-genes).

**The sample sheet uses `id` and `haplotype`.** `id` replaces `taxon`, and
phased assemblies share an `id` with distinct `haplotype` labels instead of
separate `sample` and `individual` columns. Old sheets still work: ingest reads
`taxon`, `sample`/`individual`, `specimen_id` and `annotation` with a warning,
and ignores `proteins`, `compartment` and `sex`. Ingest no longer merges
different individuals into one taxon. See the
[sample sheet reference](sample-sheet.md).
