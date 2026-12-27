#!/bin/bash
set -euo pipefail
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HPX_NUM_THREADS=1
unset ASTROTIGER_CUDA
mkdir "${1:?output directory}"
date -Is
for i in 1 2 3 4 5 6; do
    order="base candidate"
    if ((i % 2 == 0)); then order="candidate base"; fi
    for name in $order; do
        /usr/bin/time -f '%e %M' -o "$1/$name-$i.rss" "b-$name/split" 3 > "$1/$name-$i.csv"
    done
done
date -Is
python3 compare/report.py "$1"
