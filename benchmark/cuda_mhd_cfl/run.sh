#!/bin/bash
# Run from a fresh directory containing the kit, with the pinned checkout in $1.
set -euo pipefail
root=$(realpath "$1")
# This source-only archive omits the top-level CMakeLists.txt.
prefix=$(sed -nE 's/.*getenv\("([[:alnum:]_]+)_CUDA"\).*/\1/p' "$root/src/cuda_backend.cu")
: "${prefix:?Missing CUDA selector in archived cuda_backend.cu}"
gt=${GTEST_SOURCE:?Set GTEST_SOURCE to the GoogleTest source directory}
if [[ -d "$gt/googletest" ]]; then gt="$gt/googletest"; fi
cxx=${CXX:-g++}
nv=${CUDACXX:-nvcc}
mkdir before after
ln -s "$root/include" "$root/src" before/
mkdir after/src
if [[ -n ${GUARDED_SOURCE:-} ]]; then
    cp "$GUARDED_SOURCE" after/src/cuda_mhd.cu
    # Historical controls predate the two private kernel headers.
    if grep -q '^#include "cuda_mhd_seams.cuh"' "$GUARDED_SOURCE"; then
        cp "$(dirname "$GUARDED_SOURCE")"/cuda_mhd_{seams,stages}.cuh after/src/
    fi
else
    cp before/src/cuda_mhd.cu after/src/
    patch -d after -p1 < variant.patch
fi
flags=(-std=c++23 -march=native -DNDEBUG "-D${prefix}_CUDA" -Ibefore/include -Ibefore/src)
device=(-std=c++17 -O3 -arch=sm_${SM:-61} -Ibefore/include -Ibefore/src "-D${prefix}_CUDA")
(
    "$cxx" "${flags[@]}" -O3 -c before/src/amr_mhd.cpp -o host.o
    "$cxx" "${flags[@]}" -O2 -c serial.cpp wave_steps.cpp
    "$cxx" "${flags[@]}" -O1 -I"$gt" -I"$gt/include" -c "$gt"/src/{gtest-all,gtest_main}.cc \
        "$root"/tests/test_cuda_mhd{,_faces,_subcycle}.cpp
) > host.log 2>&1 &
host=$!
"$nv" "${device[@]}" -c before/src/cuda_backend.cu -o backend.o
for d in before after; do
    "$nv" "${device[@]}" -c "$d/src/cuda_mhd.cu" -o "$d/mhd.o"
done
wait "$host" || { tail -n 40 host.log; exit 1; }
for d in before after; do
    "$nv" -Xcompiler -pthread "$d/mhd.o" backend.o host.o serial.o test_cuda_mhd*.o gtest*.o -o "$d/tests"
done
bash compile-probe.sh
bash check.sh
if [[ -f old-body.txt ]]; then
    bash legacy.sh
    legacy/probe > legacy/check.log
    grep -E '^probe=.* case=[013467] ' before/values > legacy/current
    cmp legacy/current legacy/check.log
fi
if [[ ${CHECK_ONLY:-0} != 1 ]]; then python3 pairs.py; fi
