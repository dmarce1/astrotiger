#!/bin/bash
# Run on one idle core, exclusively on the assigned GPU.
set -euo pipefail
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HPX_NUM_THREADS=1
unset ASTROTIGER_CUDA
out=${1:?new output directory}
mkdir "$out"
for ((i=1; i<=${PAIRS:-6}; ++i)); do
    order="base candidate"
    if ((i % 2 == 0)); then order="candidate base"; fi
    for name in $order; do
        /usr/bin/time -f '%e %M' -o "$out/$name-$i.rss" "b-$name/gray" "${ROUNDS:-2}" > "$out/$name-$i.csv"
        if ((i <= ${PULSE_PAIRS:-0})); then
            /usr/bin/time -f '%e %M' -o "$out/pulse-$name-$i.rss" "b-$name/pulse" > "$out/pulse-$name-$i.csv"
        fi
    done
done
