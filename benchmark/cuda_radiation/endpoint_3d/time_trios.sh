#!/bin/bash
# One sample for each ordering of the three frozen executables.
set -euo pipefail
export APEX_DISABLE=1 HPX_NUM_THREADS=1 OMP_NUM_THREADS=1
unset OCTOII_CUDA
out=${1:?new output directory}
mkdir "$out"
i=0
for order in "original shared lanes" "lanes shared original" \
             "shared lanes original" "original lanes shared" \
             "lanes original shared" "shared original lanes"; do
    ((i+=1))
    j=0
    for variant in $order; do
        ((j+=1))
        path="$out/$variant-$i"
        /usr/bin/time -f '%e %M' -o "$path.rss" "b-main/measure_$variant" > "$path.csv"
        read -r wall rss < "$path.rss"
        if (( i==1 && j==1 )); then
            echo "variant,pair,wall_s,peak_rss_kib,$(head -1 "$path.csv"),position" > "$out/samples.csv"
        fi
        cut -d, -f1-6,8- "$path.csv" > "$path.moves"
        cmp "$path.moves" "$out/original-1.moves"
        awk -v prefix="$variant,$i,$wall,$rss" -v j="$j" 'NR>1 {print prefix "," $0 "," j}' \
            "$path.csv" >> "$out/samples.csv"
    done
done
