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
objects=("$out/gravity.o")
for unit in gravity_fmm gravity_multipole gravity_james; do
    "$cxx" "${flags[@]}" "${fftw_cflags[@]}" -c "$root/src/$unit.cpp" -o "$out/$unit.o"
    objects+=("$out/$unit.o")
done
for program in compare tune; do
    "$cxx" "${flags[@]}" "$root/benchmark/gravity_compare/$program.cpp" \
        "${objects[@]}" "${fftw_libs[@]}" -o "$out/$program"
done
