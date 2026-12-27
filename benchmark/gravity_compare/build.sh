#!/usr/bin/env bash
# Standalone CPU build using the production gravity target's Release flags.
set -euo pipefail
root=$(cd "$(dirname "$0")"/../.. && pwd)
out=${1:-build/gravity_compare}
mkdir -p "$out"
cxx=${CXX:-g++}
flags=(-std=c++23 -O3 -DNDEBUG -march=native -Wall -Wno-comma-subscript -DASTROTIGER_JAMES -I"$root/include")
read -r -a fftw_cflags <<< "$(pkg-config --cflags fftw3)"
read -r -a fftw_libs <<< "$(pkg-config --libs fftw3)"
# The finite-difference stencil has a stricter contraction policy in CMake.
"$cxx" "${flags[@]}" -ffp-contract=off -c "$root/src/gravity.cpp" -o "$out/gravity.o"
"$cxx" "${flags[@]}" "${fftw_cflags[@]}" "$root/benchmark/gravity_compare/compare.cpp" \
    "$root/src/gravity_fmm.cpp" "$root/src/gravity_multipole.cpp" "$root/src/gravity_james.cpp" \
    "$out/gravity.o" "${fftw_libs[@]}" -o "$out/compare"
