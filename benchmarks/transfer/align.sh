#!/usr/bin/env bash
# Use an existing scored project. Allow comparison arms to run independently.
set -euo pipefail
unset PYTHONPATH
test "$(command -v twig)" = "$CONDA_PREFIX/bin/twig"
test "$(python -c 'from pathlib import Path; import twig; print(Path(twig.__file__).resolve())')" = "$PWD/src/twig/__init__.py"
cd "${1:?Scored project}"
arm=${2:?standard or guided}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1 -Xmx2g"
extra=()
case "$arm" in
 standard) mapfile -t og < <(tail -n +2 scores/panel.tsv | cut -f1) ;;
 guided) mapfile -t og < <(awk -F '\t' '$2=="1"{print $1}' scores/panel.tsv)
         extra+=(--family-calibration calibration/) ;;
 *) exit 2 ;;
esac
(( ${#og[@]} )) || { echo "No selected groups for $arm"; exit 0; }
if [[ -f $arm/run.json ]]; then extra+=(--resume); fi
set -x
twig align -i prepared/ -o "$arm/" --groups "${og[@]}" --workers "${WORKERS:-4}" "${extra[@]}"
