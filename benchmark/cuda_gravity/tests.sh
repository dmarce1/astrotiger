#!/usr/bin/env bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
g="${GTEST_SOURCE:?}/googletest"
cxx=("${CXX:-g++}" -std=c++23 -pthread -DNDEBUG -I"$g" -I"$g/include")
if [[ ! -e gtest-all.o ]]; then
    "${cxx[@]}" -O1 -c "$g/src/gtest-all.cc" -o gtest-all.o
    "${cxx[@]}" -O1 -c "$g/src/gtest_main.cc" -o gtest_main.o
fi
# This source-only archive omits the top-level CMakeLists.txt.
prefix=$(sed -nE 's/.*getenv\("([[:alnum:]_]+)_CUDA"\).*/\1/p' main/src/cuda_backend.cu)
: "${prefix:?Missing CUDA selector in archived cuda_backend.cu}"
"${cxx[@]}" -O3 -march=native -ffp-contract=off "-D${prefix}_CUDA" "-D${prefix}_JAMES" \
    -Imain/include -c "${TEST_SOURCE:-candidate/tests/test_cuda_gravity.cpp}" -o tests.o
for kind in original warp; do
    "${cxx[@]}" tests.o gtest*.o b-main/gravity*.o b-main/{backend,"$kind"}.o -lfftw3 -lcudart -o "test-$kind"
done
