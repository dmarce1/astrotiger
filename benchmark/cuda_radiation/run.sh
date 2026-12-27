#!/bin/bash
# Run inside the allocation from a scratch directory containing
# base/, candidate/, optionally main/, and these files under compare/.
set -euo pipefail
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HPX_NUM_THREADS=1
if [[ -n "${CT_AB_SILO_ROOT:-}" ]]; then
    export CMAKE_PREFIX_PATH="$CT_AB_SILO_ROOT${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
fi
bash compare/build.sh base candidate
bash compare/check.sh
bash compare/time.sh timing
if [[ -f main/include/cuda_radiation.hpp ]] && grep -q 'class M1Cache' main/include/cuda_radiation.hpp; then
    bash compare/build.sh main
    b-main/cuda_tests --gtest_filter='CudaRadiation.*' --gtest_color=no | tee tests-main.log
    if grep -q SKIPPED tests-main.log; then exit 1; fi
    b-main/audit
    b-main/split 1 main.dat > parity-main.csv
    cmp candidate.dat main.dat
fi
