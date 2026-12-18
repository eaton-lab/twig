# Installing Twig

## Users

From a Twig checkout, create the `twig` environment. It installs the external
tools Twig calls and then installs the checkout with pip.

```bash
conda env create -f environment.yml
conda activate twig
twig --help
```

`environment.yml` provides DIAMOND, MCL, MAFFT, MACSE, trimAl, IQ-TREE 2,
minimap2, miniprot and BLAST+. Twig's Python requirements come from
`pyproject.toml`.

### Minimum DIAMOND version

Twig requires DIAMOND 2.2.9 or newer. DIAMOND 2.1.21 hung repeatedly during
a 20-genome `search` search on a Slurm cluster: a pair would use about two
minutes of CPU and then wait indefinitely with no output, on different pairs
and nodes each time. The same search finished without hangs under 2.2.9.
Similar intermittent hangs are reported upstream for 2.1.x
([#732](https://github.com/bbuchfink/diamond/issues/732),
[#801](https://github.com/bbuchfink/diamond/issues/801)). No release between
2.1.21 and 2.2.9 has been tested. Check the active version with
`diamond version`.

### Optional tools

Some specialist commands need tools that are not in `environment.yml`.
Install them into the same environment when you use those commands:
ASTRAL for species trees and FastTree for the HGT block comparisons.

## Development

From a Twig checkout, create the named environment and register the local package.

```bash
conda env create -f environment-dev.yml
conda activate twig-dev
python -m pip install -e .
python -m pip check
twig --help
```

The development recipe installs the same tools and minimum versions as
`environment.yml`, plus Python development tools, RAxML-NG and samtools. Pip reads Twig's Python requirements and installs the
`twig` command from the checkout. For `twig infer-gtrees`, supply IQ-TREE 2 on
your PATH as `iqtree2` or use `--iqtree` with its executable path.

An editable install uses the checkout each time a new Python process starts.
Rerun `python -m pip install -e .` after changing dependency metadata or adding
a console entry point.

Twig 0.0.8a1 installs ToyTree from its public Git revision `cf7ea9b6`
(`4.0.0.dev1`). This requires Git and access to GitHub on the first install.
`root-gtrees` uses ToyTree's `root_on_minimal_dlc`, and `infer-gtrees` needs
ToyTree's quoted Newick labels to round-trip reviewed IDs that contain
punctuation such as a colon. Check the active build with
`python -c 'import toytree; print(toytree.__version__, toytree.__file__)'`.

## Inspect the environment

```bash
conda list
python -m pip show twig toytree
python -m pip list --editable
python -c 'import sys, twig; print(sys.executable); print(twig.__file__)'
command -v twig diamond mcl
```

`conda list` shows package versions and channels. `pip show twig` lists the
Python packages Twig directly requires. The imported file path identifies
which source is running if you have multiple checkouts.

### Switching from a pilot virtual environment

If the shell prompt shows both `(twig-dev)` and the pilot's `(twig-env)`,
the pilot executable can still come first on `PATH`. The pilot also sets
`PYTHONPATH` to a frozen source tree. From that double prompt, leave both
environments and activate the editable install in a clean shell state.

```bash
conda deactivate
deactivate
unset PYTHONPATH
conda activate twig-dev
hash -r
command -v twig
twig families --help
```

The executable should be under `$CONDA_PREFIX/bin`. From a fresh login on
brain, `conda activate twig-dev` is sufficient.

## Check the release artifacts

Run the tests with the editable install, then build a source distribution and
a wheel from the repository root.

```bash
python -m pytest -q tests
python -m build
```

To check a wheel independently, install it into a fresh environment with the
same supported dependencies and run the CLI and tests from outside the checkout.
Include a check that the browser review assets ship in the wheel. Keep the
source revision and resolved environment with the release test results.
