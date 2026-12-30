#!/bin/bash
# Four nodes, 64 physical cores per node. All field traffic uses HPX.
set -euo pipefail
build=${1:?build directory}
out=${2:?results directory}
mkdir -p "$out"
export MG_TUNE=3 MG_NODES=4 MG_SINGLE=0
measure() {
    local pass=$1
    export MG_WIDTH=$2 MG_SITES=$3 MG_WORKERS=$4
    local peers=$((MG_SITES / MG_NODES))
    local programs="original weighted"
    export MG_REVERSE=0
    if test "$pass" = reverse; then
        programs="weighted original"
        export MG_REVERSE=1
    fi
    if test "$pass" = parts; then
        programs=weighted
        export MG_SINGLE=1
    fi
    for exe in $programs; do
        export MG_ROLE=1
        if test "$exe" = original; then export MG_ROLE=0; fi
        if test "$pass" = parts; then export MG_ROLE=2; fi
        local name="${pass}_${2}_${3}_${4}_$exe"
        echo "$name $(date -Iseconds)"
        timeout -k 5s 160s "${MPIEXEC_EXECUTABLE:-mpiexec}" -n "$MG_SITES" \
            --map-by "ppr:$peers:node:PE=$MG_WORKERS" --rank-by slot --bind-to core \
            "$build/$exe" --hpx:threads="$MG_WORKERS" --hpx:use-process-mask \
            --hpx:localities="$MG_SITES" --hpx:ini=hpx.parcel.mpi.enable=1 \
            --hpx:ini=hpx.parcel.bootstrap=mpi >"$out/$name.csv" 2>"$out/$name.err" ||
            { tail "$out/$name.err"; exit 1; }
        grep -q '^QB_VERIFIED' "$out/$name.csv"
    done
}

measure main 256 32 1
measure main 256 32 2
measure main 256 32 4
measure main 256 64 2
measure main 256 64 4
measure main 256 128 2
measure main 128 32 4
measure main 128 64 4
measure reverse 128 64 4
measure reverse 128 32 4
measure reverse 256 128 2
measure reverse 256 64 4
measure reverse 256 64 2
measure reverse 256 32 4
measure reverse 256 32 2
measure reverse 256 32 1
measure parts 256 32 4
measure parts 256 64 4
measure parts 256 128 2
measure parts 128 32 4
measure parts 128 64 4
