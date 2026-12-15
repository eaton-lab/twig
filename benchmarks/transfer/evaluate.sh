#!/usr/bin/env bash
# Run after both alignment arms finish. Uses only the existing editable install.
set -euo pipefail
unset PYTHONPATH
test "$(command -v twig)" = "$CONDA_PREFIX/bin/twig"
test "$(python -c 'from pathlib import Path; import twig; print(Path(twig.__file__).resolve())')" = "$PWD/src/twig/__init__.py"
out=${1:?Provide a scored project}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1 -Xmx2g"
python -m benchmarks.transfer.child_first "$out"
python -m benchmarks.transfer.placement "$out"
python -m benchmarks.transfer.trees "$out"
python -m benchmarks.transfer.report "$out"
