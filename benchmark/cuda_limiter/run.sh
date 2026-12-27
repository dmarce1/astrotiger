#!/usr/bin/env bash
# Invoke inside an assigned slot and take the device/timing locks externally.
# Run from the build directory, with one CPU pinned for check and time.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HPX_NUM_THREADS=1 APEX_DISABLE=1
unset HPX_COMMANDLINE_OPTIONS ASTROTIGER_CUDA

case "$1" in
check)
    ./edges
    for id in serial warp; do
        ./native_"$id" >"$id.bin" 2>"$id.resources"
        ./focused_"$id" --gtest_color=no >"$id.check"
        grep -F '[  PASSED  ]' "$id.check"
        if grep -F '[  SKIPPED ]' "$id.check"; then exit 1; fi
        ./probe_"$id" check >"$id.modal" 2>"$id.probe"
    done
    cmp serial.bin warp.bin
    cmp serial.probe warp.probe
    cmp serial.modal warp.modal
    wc -c serial.bin serial.modal
    sha256sum serial.bin warp.bin serial.modal warp.modal
    cat serial.resources warp.resources
    ;;
time)
    for ((i = 1; i <= ${2:-4}; ++i)); do
        variants=(serial warp)
        if (( i % 2 == 0 )); then variants=(warp serial); fi
        for id in "${variants[@]}"; do
            echo "$i $id $(date -Is)"
            ./native_"$id" time >"native.$i.$id.csv"
            ./timing_"$id" multi >"wall.$i.$id.csv" 2>"wall.$i.$id.log"
        done
    done
    ;;
*) exit 2 ;;
esac
