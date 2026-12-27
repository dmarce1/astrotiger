#!/usr/bin/env bash
# Standalone, single-locality CPU comparison from the AstroTiger root.
set -euo pipefail
out=${1:?provide an output directory}
mkdir -p "$out"
cxx=${CXX:-g++}
read -r -a fft_cflags <<< "$(pkg-config --cflags fftw3)"
read -r -a fft_libs <<< "$(pkg-config --libs fftw3)"
flags=(-std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off
       -Wall -Wno-comma-subscript -DASTROTIGER_JAMES -DASTROTIGER_GRAVITY_FFTW
       -Iinclude "${fft_cflags[@]}")
objects=()
for unit in gravity gravity_multipole gravity_james gravity_fft gravity_fmm; do
    "$cxx" "${flags[@]}" -c "src/$unit.cpp" -o "$out/$unit.o"
    objects+=("$out/$unit.o")
done
"$cxx" "${flags[@]}" benchmark/gravity_compare/fft/compare.cpp \
    "${objects[@]}" "${fft_libs[@]}" -o "$out/compare"
