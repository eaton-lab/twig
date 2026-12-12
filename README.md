
# TWIG

### IN DEVELOPMENT (use with caution)


### TODO
1. write stats file from PREP as tsv.
2. isoform collapse in separate function.

$ twig macse-trim ...
$ twig isoform-collapse -i SEQ -o OUT -s STATS -r '...' -R '...' -d '|' -di 0
...


### Tree-based workflow for integrative genomics
`twig` provides a toolkit of commands for comparative genomic analyses.


### Installation
Create a Conda environment from the repository root and install the checkout in
editable mode. Source edits then take effect the next time you run `twig`.

```bash
conda env create -f environment-dev.yml
conda activate twig-dev
python -m pip install -e .
python -m pip check
twig --help
```

See the [installation guide](docs/installation.md) for dependency inspection,
development ToyTree versions, and building a release candidate.

### Top-level command
```bash
-----------------------------------------------------
|  twig: tree-based workflows for integrative genomics |
-----------------------------------------------------

options:
  -h, --help         show this help message and exit
  -v, --version      show program's version number and exit

subcommands:
  --------------     -----------------------------------------------------
    csubst           run csubst in wrapper
    diamond-bl       search blastp hits of one protein fasta to another
    diamond-pw       write .tsv blast hits for all pairs of fasta sequence files
    filter-concat    filter loci and genes, concatenate down or right, convert .fa/.phy/.nex
    format-fasta     format fasta to sort/filter/subset/relabel/modify sequences
    format-gff       format gff to filter and relabel genes and scaffolds
    genome-table     write table with chrom/scaff [names lengths ngenes]
    isoform-prune    ...
    macse-trim       trim/filter/score CDS for macse alignment
    macse-align      run macse alignment (CDS/AA)
    macse-refine     trim/filter/convert alignments
    partition-cds    write a partition file for phylogenetic inference
    tree-filter      filter and relabel a set of trees for downstream analyses
    tree-rooter      Re-root gene trees by outgroup, species tree, and/or MAD
    tree-skeleton    Force gene tree to match species tree topology
```

### Subcommands

### Testing
Run the annotation-transfer unit tests with:
```bash
python -m unittest -v tests/test_diamond_bl_annotate_unittest.py
```

### Consensus GO vote output
Example `diamond-bl` run that also writes GO-term support across query sequences
for one orthogroup label:
```bash
diamond-bl -q group.fa -t Araport11_pep.fa \
  --best-hit-only \
  --target-annotations tair.gaf.gz \
  --consensus-go-out group_go_consensus.tsv \
  --consensus-go-id OG_9999 \
  --consensus-go-min-support 0.5
```

### Locus review and homolog recovery

`twig locus-validate` audits genome/GFF/CDS/PEP consistency. `twig locus-export`
creates explicit reviewed CDS/PEP releases while retaining unresolved source
records. `twig homolog-recover` searches selected genomes using validated protein
references and preserves candidate alignments, genomic windows and provenance.
See [supported commands and limitations](docs/homolog-recovery.md).
These commands do not launch OrthoFinder or change alignment filtering.

`twig locus-summary` joins genomic evidence to actual alignment inclusion and
exclusion records, retaining original IDs and all analysis attempts. It produces
sequence, locus/sample, and per-sample assessment tables without treating exclusion
as gene loss. See the [join manifest and counting rules](docs/locus-summary.md).

`twig locus-revise` tests bounded phase, extraction, and local genomic alternatives
through the existing alignment pipeline, retaining original evidence and actual
inclusion/exclusion results. Optional coverage sensitivity trials are separate
from unchanged filtering defaults; candidates are never automatically promoted.
See the [revision workflow](docs/locus-revise.md).

### Preparing and aligning families

Build a shared sample manifest using the [reference genome guide](docs/reference-genome-data.md)
or [transcriptome guide](docs/transcriptome-data.md). Start with the
[worked reference-genome guide](docs/examples/reference-genome-panel.md) and use
the [orthology workflow](docs/protein-families.md) to trace command handoffs.

The command guides cover [protein identity checks and directed searches](docs/diamond-pw.md),
[family inference with MCL](docs/families.md), and
[CDS export and taxon coverage](docs/prepare.md).

`twig align --prepared prepared --workers 2 --timeout 300 -o alignments`
runs the default pretrim, CDS alignment and post-filter stages on eligible
families. Use `--groups OG0000001 OG0000002` for a subset. Inspect
`families.tsv`, `copies.tsv` and `gene-trees/input-manifest.tsv` in the
output directory. The tree manifest uses paths relative to the alignment
project root and includes each selected alignment's SHA-256.
`--resume` verifies the inputs, code, tools and family evidence before reuse.
Earlier attempts remain available when an incomplete family is retried.

For **pre-tree review with an annotated reference**, register the reference at
preparation with `twig prepare --external-reference reference.tsv` alongside the
sample and membership inputs. After `twig align`, run
`twig locus-revise --reference-baseline alignments -o reference-review`.
Use `twig review worksheet` to issue the baseline worksheet and pass
`--placements reference-review` to `twig review serve`. This makes the protein
hits and spliced genome placements available while judging the alignment.
Use `twig review export` to write the manually reviewed membership for tree inference.
[Pre-tree review commands](docs/align-review.md#review-copies-over-ssh)

For batch review after inspecting rescue or revision trials, use `twig review apply` to record
which alignment to use for each gene tree and why. Held and excluded copies
remain in the per-copy evidence table. [Review decisions and file formats](docs/align-review.md)

`twig tree-infer --reviewed project/reviewed -o project/gene-trees` infers the
selected full-family nucleotide trees, checks their tip IDs and carries the
review into the copy ledger. [Tree command, support model and outputs](docs/tree-infer.md)
