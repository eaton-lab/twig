
# TWIG

### IN DEVELOPMENT (use with caution)


### Tree-based workflow for integrative genomics
`twig` provides a toolkit of commands for comparative genomic analyses.


### Installation
Create the `twig` Conda environment from the repository root. It installs the
external tools (DIAMOND 2.2.9 or newer, MCL, MAFFT, MACSE, trimAl, IQ-TREE 2,
minimap2, miniprot, BLAST+) and the checkout itself.

```bash
conda env create -f environment.yml
conda activate twig
twig --help
```

For development, use `environment-dev.yml`, which adds testing and build tools,
and install the checkout in editable mode. Source edits then take effect the
next time you run `twig`.

```bash
conda env create -f environment-dev.yml
conda activate twig-dev
python -m pip install -e .
python -m pip check
twig --help
```

See the [installation guide](docs/installation.md) for dependency inspection,
development ToyTree versions, and building a release candidate.

### Workflow

Run `twig --help` for the main workflow and `twig --help-all` for specialist tools.
See [release 0.0.8a1](docs/release-0.0.8a1.md) for command migrations.
[Prepare](docs/graft.md) can now map all eligible copies to declared references.
[Calibration](docs/align-calibrate.md) compares fixed, adaptive and local filtering
before [alignment](docs/align.md).

### Testing
Run the full test suite from the repository root with the editable install:
```bash
python -m pytest -q tests
```

Tests that call external tools such as DIAMOND, MAFFT, MCL, trimAl, BLAST+ or
IQ-TREE are skipped when those executables are not on `PATH`. Use the
development environment above to run all of them. To run one module, pass its
path:
```bash
python -m pytest -q tests/test_diamond_bl_annotate_unittest.py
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
records. `twig revise recover` searches selected genomes using validated protein
references and preserves candidate alignments, genomic windows and provenance.
See [supported commands and limitations](docs/homolog-recovery.md).
These commands do not launch OrthoFinder or change alignment filtering.

`twig locus-summary` joins genomic evidence to actual alignment inclusion and
exclusion records, retaining original IDs and all analysis attempts. It produces
sequence, locus/sample, and per-sample assessment tables without treating exclusion
as gene loss. See the [join manifest and counting rules](docs/locus-summary.md).

`twig revise` tests bounded phase, extraction, and local genomic alternatives
through the existing alignment pipeline, retaining original evidence and actual
inclusion/exclusion results. Optional coverage sensitivity trials are separate
from unchanged filtering defaults; candidates are never automatically promoted.
See the [revision workflow](docs/revise.md).

### Preparing and aligning families

Build a shared sample manifest using the [reference genome guide](docs/reference-genome-data.md)
or [transcriptome guide](docs/transcriptome-data.md). Start with the
[worked reference-genome guide](docs/examples/reference-genome-panel.md) and use
the [orthology workflow](docs/protein-families.md) to trace command handoffs.

Every run starts with `twig ingest -i samples.tsv -o ingested/`, which checks
all inputs, derives missing CDS and proteins, removes organelle genes and writes
the sheet that `twig search` and `twig graft` require. The core workflow is
`ingest → search → families → graft → align → review → infer-gtrees →
infer-sptree → root-gtrees`; see [command name changes](docs/migration.md) for
the old names.

The command guides cover [input checks](docs/ingest.md),
[directed protein searches](docs/search.md),
[family inference with MCL](docs/families.md), and
[CDS export and sample coverage](docs/graft.md).

`twig align --prepared prepared --workers 2 --timeout 300 -o alignments`
runs the default pretrim, CDS alignment and post-filter stages on eligible
families. Use `--groups OG0000001 OG0000002` for a subset. Inspect
`families.tsv`, `copies.tsv` and `gene-trees/input-manifest.tsv` in the
output directory. The tree manifest uses paths relative to the alignment
project root and includes each selected alignment's SHA-256.
`--resume` verifies the inputs, code, tools and family evidence before reuse.
Earlier attempts remain available when an incomplete family is retried.

For **pre-tree review with an annotated reference**, register the reference at
preparation with `twig graft --external-reference reference.tsv` alongside the
sample and membership inputs. After `twig align`, run
`twig revise --reference-baseline alignments -o reference-review`.
Use `twig review worksheet` to issue the baseline worksheet and pass
`--placements reference-review` to `twig review serve`. This makes the protein
hits and spliced genome placements available while judging the alignment.
Use `twig review export` to write the manually reviewed membership for tree inference.
[Pre-tree review commands](docs/align-review.md#review-copies-over-ssh)

For batch review after inspecting rescue or revision trials, use `twig review apply` to record
which alignment to use for each gene tree and why. Held and excluded copies
remain in the per-copy evidence table. [Review decisions and file formats](docs/align-review.md)

`twig infer-gtrees --reviewed project/reviewed -o project/gene-trees` infers the
selected full-family nucleotide trees, checks their tip IDs and carries the
review into the copy ledger. [Tree command, support model and outputs](docs/infer-gtrees.md)
