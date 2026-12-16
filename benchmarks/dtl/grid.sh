#!/usr/bin/env bash
set -euo pipefail
for n in 100 250 500 1000 2500 5000; do
    for r in 1 2 3; do
        for truth in H U; do
            for model in G C; do
                if [[ ! -e fit/$truth$r-$n-$model.done ]];then
                    echo "$truth$r-$n $model"
                fi
            done
        done
    done
done | xargs -n2 -P "${PARALLEL:-6}" bash fit.sh
