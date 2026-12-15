#!/usr/bin/env bash
# Run in the blinded input folder on a host with AleRax and MPI.
set -euo pipefail
export OMP_NUM_THREADS=1
binary=${1:?Supply an absolute AleRax executable path}
sha256sum -c sha256 > validated.log
sha256sum "$binary" > binary.sha256
common=(-s species.nwk -r UndatedDTL --species-tree-search SKIP --gene-tree-rooting UNIFORM --model-parametrization GLOBAL --transfer-constraint PARENTS --seed 123)
set -x
if [[ -z ${2:-} ]]; then
nice -n 10 mpirun -np 4 "$binary" -f fit.txt "${common[@]}" -g 1 -p fit >fit.log 2>&1
fi
read -r d l t < <(python3 - "${2:-fit/model_parameters/per_species_rates.tsv}" <<'PY'
import csv, sys
with open(sys.argv[1]) as f:
    rates = {tuple(row[k] for k in 'DLT') for row in csv.DictReader(f,delimiter='\t')}
if len(rates)!=1:
    raise ValueError('Expected shared rates')
print(*rates.pop())
PY
)
nice -n 10 mpirun -np 4 "$binary" -f test.txt "${common[@]}" -g 50 --fix-rates --d "$d" --l "$l" --t "$t" -p test >test.log 2>&1
