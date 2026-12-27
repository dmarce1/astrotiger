#!/bin/bash
set -euo pipefail
export APEX_DISABLE=1 HPX_NUM_THREADS=1 OMP_NUM_THREADS=1
unset OCTOII_CUDA
out=${1:?new output directory}
candidate=${2:-shuffle}
mkdir "$out"
for ((i=1; i<=${PAIRS:-10}; ++i)); do
    order="original $candidate"
    if ((i % 2 == 0)); then order="$candidate original"; fi
    for variant in $order; do
        /usr/bin/time -f '%e %M' -o "$out/$variant-$i.rss" \
            "b-main/measure_$variant" > "$out/$variant-$i.csv"
    done
done
python3 endpoint/report.py "$out" "$candidate"
