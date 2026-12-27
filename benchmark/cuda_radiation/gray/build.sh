#!/bin/bash
# From a scratch root containing base/ and candidate/ source archives and compare/.
set -euo pipefail
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HPX_NUM_THREADS=1
unset ASTROTIGER_CUDA
export PATH="/usr/local/cuda/bin:$PATH"
common=(-DCMAKE_BUILD_TYPE=Release -DASTROTIGER_CUDA=ON -DBUILD_TESTING=ON
        -DASTROTIGER_JAMES=OFF -DASTROTIGER_BUILD_MMS=OFF
        -DCMAKE_CUDA_ARCHITECTURES="${SM:?provide SM}"
        -DCMAKE_PROJECT_astrotiger_INCLUDE="$PWD/compare/focus.cmake")
if [[ -n "${HPX_DIR:-}" ]]; then common+=(-DHPX_DIR="$HPX_DIR"); fi
if [[ -n "${CUDAHOSTCXX:-}" ]]; then common+=(-DCMAKE_CUDA_HOST_COMPILER="$CUDAHOSTCXX"); fi
if [[ -n "${GTEST_SOURCE:-}" ]]; then common+=(-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST="$GTEST_SOURCE"); fi
if (( $# == 0 )); then set -- base candidate; fi
for name in "$@"; do
    reuse=ON
    if [[ $name == base ]]; then reuse=OFF; fi
    date -Is
    cmake -S "$name" -B "b-$name" "${common[@]}" -DREUSE="$reuse" > "configure-$name.log" 2>&1 ||
        { tail -55 "configure-$name.log"; exit 1; }
    cmake --build "b-$name" -j "${JOBS:-2}" --target ${TARGETS:-cuda_tests gray gray_audit pulse} > "build-$name.log" 2>&1 ||
        { tail -70 "build-$name.log"; exit 1; }
    tail -5 "build-$name.log"
done
date -Is
