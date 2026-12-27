#!/bin/bash
# Compile each checkStage variant once, including private kernel probes.
# Run from a fresh scratch directory with the original solver in $1.
set -euo pipefail
root=$(realpath "$1")
# This source-only archive omits the top-level CMakeLists.txt.
prefix=$(sed -nE 's/.*getenv\("([[:alnum:]_]+)_CUDA"\).*/\1/p' "$root/src/cuda_backend.cu")
: "${prefix:?Missing CUDA selector in archived cuda_backend.cu}"
gt=${GTEST_SOURCE:?Set GTEST_SOURCE to GoogleTest sources}
if [[ -d "$gt/googletest" ]]; then gt="$gt/googletest"; fi
cxx=${CXX:-g++}
nv=${CUDACXX:-nvcc}
opt=(-std=c++23 -march=native -DNDEBUG "-D${prefix}_CUDA" -I"$root/include" -I"$root/src")
cuda=(-std=c++17 -O3 -arch=sm_${SM:-61} -I"$root/include" -I"$root/src" "-D${prefix}_CUDA")
mkdir -p control/src vote/src
cp "$root/src/cuda_mhd.cu" control/src/
cp "$root/src/cuda_mhd.cu" vote/src/
patch -d vote -p1 < vote.patch
# Keep the directory containing stage_probe.cu free of cuda_mhd.cu.
test ! -f cuda_mhd.cu
for d in control vote; do
    "$nv" -I"$d/src" "${cuda[@]}" -MMD -MF "$d/kernel.d" -c stage_probe.cu -o "$d/kernel.o" > "$d/build.log" 2>&1 &
    if [[ $d == control ]]; then a=$!; else b=$!; fi
done
wait "$a" || { tail -n 40 control/build.log; exit 1; }
wait "$b" || { tail -n 40 vote/build.log; exit 1; }
if [[ -z ${HOST_OBJECTS:-} ]]; then
    "$cxx" "${opt[@]}" -O3 -MMD -c "$root/src/amr_mhd.cpp" -o host.o &
    p=$!
    "$nv" "${cuda[@]}" -c "$root/src/cuda_backend.cu" -o backend.o
    "$cxx" "${opt[@]}" -O2 -MMD -c "$root/benchmark/amr_mhd_nested/serial.cpp" \
        "$root/benchmark/cuda_mhd_cfl/wave_steps.cpp"
    "$cxx" "${opt[@]}" -O1 -MMD -I"$gt" -I"$gt/include" -c "$gt"/src/{gtest-all,gtest_main}.cc \
        "$root"/tests/test_cuda_mhd{,_faces,_subcycle}.cpp
    wait "$p"
fi
bash link.sh "$root"
