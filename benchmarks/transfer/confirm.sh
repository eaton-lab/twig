#!/usr/bin/env bash
# Confirm the frozen gate with matched complete Twig alignments.
set -euo pipefail
unset PYTHONPATH
test "$(command -v twig)" = "$CONDA_PREFIX/bin/twig"
test "$(python -c 'from pathlib import Path; import twig; print(Path(twig.__file__).resolve())')" = "$PWD/src/twig/__init__.py"
cd "${1:?Fresh benchmark project}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1 -Xmx2g"
mapfile -t panel < <(awk -F '\t' '$3=="adaptive" && $NF=="current" {print $1}' merges-test/within/methods.tsv)
(( ${#panel[@]} )) || { echo "No groups routed to profile alignment"; exit 0; }
arm=${2:?standard or guided}
extra=()
case "$arm" in
 standard) ;;
 guided) extra+=(--family-calibration calibration/) ;;
 *) exit 2 ;;
esac
if [[ -f $arm/run.json ]]; then extra+=(--resume); fi
set -x
twig align -i prepared/ -o "$arm/" --groups "${panel[@]}" --workers "${WORKERS:-3}" "${extra[@]}"
