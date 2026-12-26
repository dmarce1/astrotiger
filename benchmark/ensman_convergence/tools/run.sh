#!/usr/bin/env bash
# One run per mode:mesh:model:sphere tuple. See README for the study patch.
set -eu
cd "$(dirname "$0")/.."
out=${RESULTS:-"$PWD/runs"}
run_case() {
    local mode=$1 mesh=$2 model=$3 sphere=$4
    local dest="$out/${sphere}_m${model}_${mesh}_${mode}" id="ensman_${sphere}_m${model}"
    local exe=$ASTROTIGER
    if [[ "$mode" != standard ]]; then exe=${TEST_DRIVER:?}; fi
    # Use the optional local expansion only on new higher-moment runs.
    if [[ "$mode" == fixed && $model -ge 2 && -n "${CACHE_DRIVER:-}" ]]; then
        if (( mesh > 1280 )) || [[ $mesh == 1280 && "$sphere" == cooling ]]; then
            exe=$CACHE_DRIVER
        fi
    fi
    mkdir -p "$dest"
    echo "$(date -Iseconds) $dest"
    (
        cd "$dest"
        export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ENSMAN_STUDY="$mode"
        "$exe" --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind --run.problem="$id" \
            --grid.cellsPerAxis="$mesh" --radiation.clightRsla=1 > console.log 2>&1 || { tail console.log; exit 1; }
        test -s "$id.csv"
        tail -1 console.log
    )
}
if (( $# > 0 )); then
    for spec in "$@"; do IFS=: read -r mode mesh model sphere <<< "$spec"; run_case "$mode" "$mesh" "$model" "$sphere"; done
else
    : "${TEST_DRIVER:?Set TEST_DRIVER to the benchmark-only executable.}"
    for sphere in heating cooling; do
        for model in 1 2 3; do
            for mesh in 40 80 160 320; do run_case standard "$mesh" "$model" "$sphere"; done
            for mesh in 80 160 320 640 1280 2560 5120 10240; do run_case fixed "$mesh" "$model" "$sphere"; done
            run_case half 160 "$model" "$sphere"
        done
        for mesh in 80 160 320 640 1280 2560 5120 10240; do run_case hll "$mesh" 1 "$sphere"; done
    done
    if [[ -n "${CACHE_DRIVER:-}" ]]; then
        out="$out/../checks"
        TEST_DRIVER="$CACHE_DRIVER"
        for model in 2 3; do
            run_case fixed 1280 "$model" heating
            run_case fixed 160 "$model" cooling
        done
    fi
fi
