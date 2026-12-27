#!/usr/bin/env bash
# Build only the gravity sources, in a scratch directory.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
nvcc=( "${CUDACXX:-nvcc}" -std=c++17 -O3 -DNDEBUG --fmad=false -arch="sm_${SM:?}" )
if [[ -n ${CUDAHOSTCXX:-} ]]; then nvcc+=(-ccbin "$CUDAHOSTCXX"); fi
common=( "${CXX:-g++}" -O3 -DNDEBUG -std=c++23 -march=native -ffp-contract=off )
if [[ -n ${CUDA_HOME:-} ]]; then export LIBRARY_PATH="$CUDA_HOME/lib64:${LIBRARY_PATH:-}"; fi
for src in base main; do
    out=b-$src
    mkdir -p "$out"
    # This source-only archive omits the top-level CMakeLists.txt.
    prefix=$(sed -nE 's/.*getenv\("([[:alnum:]_]+)_CUDA"\).*/\1/p' "$src/src/cuda_backend.cu")
    : "${prefix:?Missing CUDA selector in archived cuda_backend.cu}"
    host=("${common[@]}" "-D${prefix}_CUDA" "-D${prefix}_JAMES")
    inc=(-I"$src/include" -I"$src/src")
    if [[ ${1:-} != relink ]]; then
        for f in gravity gravity_james gravity_multipole gravity_fmm; do
            if [[ -e $src/src/$f.cpp ]]; then
                "${host[@]}" "${inc[@]}" -c "$src/src/$f.cpp" -o "$out/$f.o"
            fi
        done
        "${nvcc[@]}" "${inc[@]}" -c "$src/src/cuda_backend.cu" -o "$out/backend.o"
    fi
    echo "built $src host"
    if [[ ${1:-} == host ]]; then continue; fi
    "${host[@]}" "${inc[@]}" -c "$here/audit.cpp" -o "$out/audit.o"
    for algorithm in original warp; do
        source=base/src/cuda_gravity.cu
        if [[ $algorithm == warp ]]; then source="${WARP_SOURCE:-candidate/src/cuda_gravity.cu}"; fi
        "${nvcc[@]}" "${inc[@]}" -I"$PWD" -DGRAVITY_SOURCE="\"$source\"" --ptxas-options=-v \
            -c "$here/kernels.cu" -o "$out/$algorithm.o" 2>"$out/$algorithm.ptxas" ||
            { tail -50 "$out/$algorithm.ptxas"; exit 1; }
        "${host[@]}" "$out"/gravity*.o "$out"/{audit,backend}.o "$out/$algorithm.o" \
            -lfftw3 -lcudart -o "$out/$algorithm"
    done
done
