#!/usr/bin/env bash
# Start in the run directory printed by density_bound/reproduce.sh --sweep.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 APEX_DISABLE=1
unset COMPARE_USE_HLL SEDOV_CONTROL SEDOV_COMMON
export SEDOV_DIAGONALS=1 SEDOV_SMOOTH=1 SEDOV_EPSILON=0.0031622776601683794

case ${1:-all} in
    build)
        mkdir positivity
        cd positivity
        python3 "$here/build.py"
        ;;
    hll|hllc)
        cd positivity
        mkdir "$1"
        cd "$1"
        if [[ $1 == hll ]]; then export COMPARE_USE_HLL=1; fi
        exec ../scaled --hpx:threads=1 --hpx:use-process-mask >run.log 2>&1
        ;;
    compare)
        cd positivity
        python3 "$here/analyze.py"
        python3 "$here/plot.py"
        ;;
    all)
        for action in build hll hllc compare; do
            bash "$here/run.sh" "$action"
        done
        ;;
    *) exit 2 ;;
esac
