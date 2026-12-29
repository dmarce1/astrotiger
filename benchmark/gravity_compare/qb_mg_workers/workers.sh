#!/bin/bash
# Run in a four-node Queen Bee CPU allocation with the benchmark built.
set -euo pipefail
exe=${1:?compare binary}
out=${2:?output directory}
mkdir -p "$out"
export MG_TUNE=3 MG_NODES=4
measure() {
    local total=$1 t=$2
    export MG_WORKERS=$t MG_SITES=$((total/t))
    local stem="$out/${MG_NODES}_${MG_SITES}_${MG_WORKERS}_${MG_WIDTH}"
    echo "$stem $(date -Iseconds)"
    timeout -k 5s 240s "${MPIEXEC_EXECUTABLE:-mpiexec}" -n "$MG_SITES" \
        --map-by "ppr:$((MG_SITES/MG_NODES)):node:PE=$t" --rank-by slot --bind-to core \
        "$exe" --hpx:threads="$t" --hpx:use-process-mask --hpx:localities="$MG_SITES" \
        --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
        > "$stem.csv" 2> "$stem.err" || { tail "$stem.csv" "$stem.err"; exit 1; }
    grep -q '^QB_VERIFIED' "$stem.csv"
    awk -v p="$MG_SITES" -v t="$t" -v n="$MG_NODES" '$1=="QB_POOL" {
        if ($5!=t || NF!=5+t || seen[$2]++) exit 1
        nodes[$3]++
        found=0
        for(i=6;i<=NF;i++) {
            if (cores[$3,$i]++) exit 1
            if ($i==$4) found=1
        }
        if(!found) exit 1
    } END{if(length(nodes)!=n||length(seen)!=p)exit 1;for(h in nodes)if(nodes[h]!=p/n)exit 1}' "$stem.err"
}
export MG_WIDTH=128
for total in 16 32 64 128; do
    # One locality per pair of fine planes is the 128^3 MG ceiling.
    for t in 1 2 4; do measure "$total" "$t"; done
done
export MG_WIDTH=256
for total in 128 64 32 16; do
    for t in 4 2 1; do measure "$total" "$t"; done
done
