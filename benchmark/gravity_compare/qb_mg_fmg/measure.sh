#!/bin/bash
# Run inside a four-node CPU allocation. Only HPX carries solver data.
set -euo pipefail
build=${1:?build directory}
out=${2:?output directory}
mkdir -p "$out"
export MG_TUNE=3
measure() {
    export MG_NODES=$1 MG_SITES=$2 MG_WORKERS=$3 MG_WIDTH=$4
    local tag=$5 programs="control compare"
    if test "$tag" = reverse; then programs="compare control"; fi
    local peers=$((MG_SITES/MG_NODES))
    echo "$tag $1 x $peers x $3 $4 $(date -Iseconds)"
    for program in $programs; do
        export MG_ORDER=0
        if test "$program" = compare; then
            export MG_ORDER=1
            if test "$tag" = reverse; then export MG_ORDER=2; fi
        fi
        local stem="$out/${tag}_${1}_${2}_${3}_${4}_$program"
        timeout -k 5s 180s "${MPIEXEC_EXECUTABLE:-mpiexec}" -n "$2" \
            --map-by "ppr:$peers:node:PE=$3" --rank-by slot --bind-to core \
            "$build/$program" --hpx:threads="$3" --hpx:use-process-mask --hpx:localities="$2" \
            --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
            > "$stem.csv" 2> "$stem.err" || { tail "$stem.err"; exit 1; }
        grep -q '^QB_VERIFIED' "$stem.csv"
        awk -v p="$2" -v t="$3" -v n="$1" '$1=="QB_POOL" {
            if ($5!=t || NF!=5+t || seen[$2]++) exit 1
            nodes[$3]++
            found=0
            for(i=6;i<=NF;i++) {
                if (cores[$3,$i]++) exit 1
                if ($i==$4) found=1
            }
            if(!found) exit 1
        } END{if(length(nodes)!=n||length(seen)!=p)exit 1;for(h in nodes)if(nodes[h]!=p/n)exit 1}' "$stem.err"
    done
}
# Hold the partition or total cores fixed. Reverse both the binary
# order and the method order for the second half of the experiment.
layouts=("32 1 256" "32 2 256" "64 1 256" "32 4 256" "64 2 256" "128 1 256"
         "64 4 256" "128 2 256" "16 2 128" "32 2 128" "32 4 128" "64 4 128")
for layout in "${layouts[@]}"; do measure 4 $layout main; done
for ((i=${#layouts[@]}-1; i>=0; --i)); do measure 4 ${layouts[i]} reverse; done
