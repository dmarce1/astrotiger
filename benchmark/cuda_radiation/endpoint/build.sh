#!/bin/bash
# From the gray kit's scratch root with the verified merged sources in main/.
set -euo pipefail
export CUDA_VISIBLE_DEVICES="" APEX_DISABLE=1 HPX_NUM_THREADS=1 OMP_NUM_THREADS=1
unset OCTOII_CUDA
# Pinned sources use their original project and option names.
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' main/CMakeLists.txt)
: "${project:?Missing project name in archived CMakeLists.txt}"
cp main/src/cuda_radiation.cu endpoint/shuffle.cu
patch --batch -s endpoint/shuffle.cu <endpoint/shuffle.patch
cmake -S main -B b-main "-DCMAKE_PROJECT_${project}_INCLUDE=$PWD/endpoint/endpoint.cmake" > endpoint-config.log 2>&1 ||
    { tail -45 endpoint-config.log; exit 1; }
for variant in original shuffle; do
    cmake --build b-main -j "${JOBS:-2}" --target "measure_$variant" "test_$variant" > "build-$variant.log" 2>&1 ||
        { tail -55 "build-$variant.log"; exit 1; }
    tail -4 "build-$variant.log"
    echo "$variant"
    grep -E -A3 "Compiling entry function .*dgM1|Compiling entry function .*scatterM1" "build-$variant.log" || true
done
python3 endpoint/resources.py
