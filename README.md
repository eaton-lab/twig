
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
While in development the best way to install twig is to install dependencies with
conda and the install twig from GitHub using pip.
```bash
# install dependencies into a conda env
conda install toytree diamond macse -c conda-forge -c bioconda

# clone the repo
git clone git@github.com:eaton-lab/twig.git

# install local source code in development mode
cd twig/
pip install -e . --no-deps

# test it
twig -h
```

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
