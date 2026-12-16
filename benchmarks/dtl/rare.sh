#!/usr/bin/env bash
set -euo pipefail
python3 evaluate.py L0-800 init
{
for seed in 123 321; do
    key=L-oracle
    if [[ $seed == 321 ]];then key=L-oracle-repeat;fi
    echo "L0-800 $key 100 $seed"
done
for n in 100 250 500 1000 2500 5000; do
    for r in 1 2 3; do
        for model in G C;do
            echo "L0-800 L$r-$n-$model 100 123"
        done
    done
done
} | xargs -r -P "${PARALLEL:-9}" -n4 bash -c '
set -e
if [[ $2 != *oracle* ]]; then
    NP=4 bash fit.sh "${2%-*}" "${2##*-}"
fi
nice -n 14 python3 evaluate.py "$@"
' _
