# Installing Twig for development

From a Twig checkout, create the named environment and register the local package.

```bash
conda env create -f environment-dev.yml
conda activate twig-dev
python -m pip install -e .
python -m pip check
twig --help
```

The Conda recipe installs Python, development tools, DIAMOND, MCL, MACSE, trimAl,
MAFFT, and RAxML-NG. Pip reads Twig's Python requirements and installs the
`twig` command from the checkout. For `twig tree-infer`, supply IQ-TREE 2 on
your PATH as `iqtree2` or use `--iqtree` with its executable path.

An editable install uses the checkout each time a new Python process starts.
Rerun `python -m pip install -e .` after changing dependency metadata or adding
a console entry point.

For the full reviewed-tree workflow, install a ToyTree 4 development checkout
with the active environment's Python. The pilot and release checks used
`4.0.0.dev1` at commit `cf7ea9b6`. Install that revision before Twig.
`tree-root` uses ToyTree's `root_on_minimal_dlc`, and `tree-infer` needs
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
