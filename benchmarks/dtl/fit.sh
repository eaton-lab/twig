#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
binary=${ALERAX:-/mnt/data0/deren/parasitic-plant-hgt/software/AleRax-v1.5.0/build/bin/alerax}
input=$1
model=$2
out=fit/$input-$model
param=GLOBAL
if [[ $model == C ]]; then param=clades.txt; fi
mkdir -p fit
[[ ! -e $out ]] || exit 1
set -x
/usr/bin/time -v -o "$out.time" nice -n 14 mpirun --bind-to none -np "${NP:-6}" "$binary" -s species.nwk -f "$input.txt" -r UndatedDTL --species-tree-search SKIP --origination ROOT --min-covered-species 3 --gene-tree-rooting UNIFORM --model-parametrization "$param" --transfer-constraint PARENTS --seed 123 -g 0 -p "$out" > "$out.log" 2>&1
test -s "$out/model_parameters/per_species_rates.tsv"
touch "$out.done"
