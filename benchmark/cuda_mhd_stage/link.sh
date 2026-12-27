#!/bin/bash
set -euo pipefail
root=$(realpath "$1")
# This source-only archive omits the top-level CMakeLists.txt.
prefix=$(sed -nE 's/.*getenv\("([[:alnum:]_]+)_CUDA"\).*/\1/p' "$root/src/cuda_backend.cu")
: "${prefix:?Missing CUDA selector in archived cuda_backend.cu}"
obj=${HOST_OBJECTS:-.}
nv=${CUDACXX:-nvcc}
"${CXX:-g++}" -std=c++23 -O2 -march=native -DNDEBUG "-D${prefix}_CUDA" \
    -I"$root/include" -I"$root/src" -MMD -c stage_main.cpp
for d in control vote; do
    common=("$d/kernel.o" "$obj"/{backend,serial,host}.o)
    "$nv" -Xcompiler -pthread "${common[@]}" "$obj"/test_cuda_mhd*.o "$obj"/gtest*.o -o "$d/tests"
    "$nv" "${common[@]}" "$obj/wave_steps.o" stage_main.o -o "$d/probe"
done
