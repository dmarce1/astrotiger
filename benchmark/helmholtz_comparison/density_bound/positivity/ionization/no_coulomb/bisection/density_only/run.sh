#!/usr/bin/env bash
# Same carbon-12 setup as the smooth bisection control. These flags test presence.
set -euo pipefail
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset COMPARE_USE_HLL SEDOV_CONTROL SEDOV_COMMON SEDOV_SMOOTH SEDOV_EPSILON
export SEDOV_DIAGONALS=1 SEDOV_GAS=carbon_saha
case "$1" in
    hll) export COMPARE_USE_HLL=1 ;;
    hllc) ;;
    *) exit 2 ;;
esac
mkdir "carbon_saha_$1"
cd "carbon_saha_$1"
exec ../sedov --hpx:threads=1 --hpx:use-process-mask >run.log 2>&1
