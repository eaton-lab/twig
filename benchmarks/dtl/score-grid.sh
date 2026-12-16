#!/usr/bin/env bash
set -euo pipefail
for p in H U; do
    if [[ ! -d template-${p}0-400 ]];then python3 evaluate.py "${p}0-400" init;fi
done
{
for p in H U; do
    for key in oracle oracle-repeat; do
        seed=123
        if [[ $key == oracle-repeat ]];then seed=321;fi
        if [[ ! -e scores/${p}0-400.$p-$key.json ]];then
            echo "${p}0-400 $p-$key 100 $seed"
        fi
    done
done
for n in 100 250 500 1000 2500 5000;do
    for r in 1 2 3; do
        for p in H U; do
            for model in G C;do
                key=$p$r-$n-$model
                if [[ ! -e scores/${p}0-400.$key.json ]];then
                    test -f "fit/$key.done"
                    echo "${p}0-400 $key 100 123"
                fi
            done
        done
    done
done
} | xargs -r -P "${PARALLEL:-10}" -n4 nice -n 14 python3 evaluate.py
