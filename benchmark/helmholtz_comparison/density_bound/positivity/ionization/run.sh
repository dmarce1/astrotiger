#!/usr/bin/env bash
# Run from the new comparison folder alongside positivity/ in the sweep.
set -euo pipefail
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset COMPARE_USE_HLL SEDOV_CONTROL SEDOV_COMMON
export SEDOV_DIAGONALS=1 SEDOV_SMOOTH=1 SEDOV_EPSILON=0.0031622776601683794
export SEDOV_GAS=$1
case $2 in
    hll) export COMPARE_USE_HLL=1 ;;
    hllc) ;;
    *) exit 2 ;;
esac
mkdir "${1}_$2"
cd "${1}_$2"
exec ../sedov --hpx:threads=1 --hpx:use-process-mask >run.log 2>&1
