#!/bin/bash
set -euo pipefail
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HPX_NUM_THREADS=1
unset ASTROTIGER_CUDA
for name in base candidate; do
    "b-$name/cuda_tests" --gtest_color=no --gtest_filter='CudaRadiation.*' | tee "tests-$name.log"
    grep -q -E '\[  PASSED  \] [1-9]' "tests-$name.log"
    if grep -q SKIPPED "tests-$name.log"; then exit 1; fi
    "b-$name/gray_audit" | tee "audit-$name.log"
    "b-$name/gray" 1 "$name.dat" > "parity-$name.csv"
    "b-$name/pulse" "$name-pulse.dat" > "pulse-$name.csv"
done
cmp base.dat candidate.dat
cmp base-pulse.dat candidate-pulse.dat
wc -c base.dat base-pulse.dat
sha256sum base.dat candidate.dat base-pulse.dat candidate-pulse.dat
