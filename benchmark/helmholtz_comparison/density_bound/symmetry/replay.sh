#!/usr/bin/env bash
# From a completed sweep scratch directory using the Unix Makefiles generator.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
unset COMPARE_USE_HLL SEDOV_CONTROL SEDOV_COMMON RESTART PATCH TRIAL UNTIL WATCH CELL LAST STOP
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 APEX_DISABLE=1
export SEDOV_DIAGONALS=1 SEDOV_SMOOTH=1 SEDOV_EPSILON=0.0031622776601683794
run() (
    mkdir "$1"
    cd "$1"
    if [[ $1 != hllc && $1 != same_time ]]; then export COMPARE_USE_HLL=1; fi
    ../diag --hpx:threads=1 --hpx:use-process-mask >run.log 2>&1
)

# Use --controls from a diagnosis directory with diag, hll and hllc and no previous controls.
if [[ ${1:-} != --controls ]]; then
    mkdir diagnosis
    cd diagnosis
    python3 "$here/build.py"
    run hll
    run hllc
fi

# Inspect the two cells that dominate the pre-reset factor difference.
RESTART=../hll/step_290.bin STOP=292 WATCH=1162 LAST=1169 CELL=1376 run front

# Same eight cells at the nearest HLLC stage time.
RESTART=../hllc/step_350.bin STOP=354 WATCH=1402 LAST=1417 CELL=2004 run same_time

# Single change after the EOS check at step 293, stage 2.
(
    export RESTART=../hll/step_292.bin STOP=295 WATCH=1170 LAST=1181 CELL=2004
    run reference
    PATCH=1171 TRIAL=1 run paired
)
# Hold the smooth factor equal across all symmetry partners in two windows.
(
    export TRIAL=3 PATCH=2 UNTIL=10000
    RESTART=../hll/step_54.bin STOP=81 run early
    RESTART=../hll/step_275.bin STOP=295 run late
)
if [[ ${1:-} != --controls ]]; then
    python3 "$here/analyze.py"
fi
