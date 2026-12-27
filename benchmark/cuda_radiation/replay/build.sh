#!/bin/bash
set -euo pipefail
export CUDA_VISIBLE_DEVICES="" APEX_DISABLE=1 HPX_NUM_THREADS=1 OMP_NUM_THREADS=1
unset OCTOII_CUDA
# Pinned sources use their original project and option names.
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' main/CMakeLists.txt)
: "${project:?Missing project name in archived CMakeLists.txt}"
cp main/src/cuda_radiation.cu replay/graph.cu
patch --batch -s replay/graph.cu < replay/replay.patch
cmake -S main -B b-main "-DCMAKE_PROJECT_${project}_INCLUDE=$PWD/replay/replay.cmake" > replay-config.log 2>&1 ||
    { tail -35 replay-config.log; exit 1; }
cmake --build b-main -j "${JOBS:-2}" --target direct graph graph_audit graph_tests >replay-build.log 2>&1 ||
    { tail -60 replay-build.log; exit 1; }
grep -A3 -E 'Compiling entry function .*scatterM1' replay-build.log || true
tail -4 replay-build.log
