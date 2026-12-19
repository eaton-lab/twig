#!/usr/bin/env bash
# Run from the Twig checkout with its active editable Conda installation.
set -euo pipefail
unset PYTHONPATH
test "$(command -v twig)" = "$CONDA_PREFIX/bin/twig"
test "$(python -c 'from pathlib import Path; import twig; print(Path(twig.__file__).resolve())')" = "$PWD/src/twig/__init__.py"
out=${1:?Provide a fresh output path}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1 -Xmx2g"
if [[ ! -f $out/data/dataset.json ]]; then
  python -m benchmarks.transfer -o "$out/data" --repeats "${REPEATS:-12}"
fi
python -m benchmarks.transfer.check "$out/data" | tee "$out/check.json"
(
  cd "$out"
  exec 2>>workflow.log
  set -x
  twig diamond-pw -i data/inputs/samples.tsv -o search/ -j 4 -t 1
  twig families -i search/ -o families/ --threads 4
  twig prepare -i data/inputs/samples.tsv -g families/memberships.tsv \
    --min-samples 6 -o prepared/ --workers 3
  twig families-refine -i search/ -f families/ -p prepared/ -o calibration/ \
    --min-samples 6 --large 22 --hgt-group R1,R2,R3,R4=S1,S2,S3,S4 --threads 3
)
python -m benchmarks.transfer.score "$out"
