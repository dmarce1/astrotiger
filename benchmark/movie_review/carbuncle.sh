#!/usr/bin/env bash
# Build both cuts from a single copy of the OctoII Mach 20 benchmark.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
bench=$(dirname "$here")
out=${1:?provide a new scratch directory}
mkdir "$out"
cd "$out"
patch -s -F 0 -o carbuncle.cpp "$bench/bow_shock.cpp" < "$here/carbuncle.patch"
flags=(-I"$bench/../include" -I"$bench" -std=c++23 -O3 -march=native -fno-fast-math -ffp-contract=off)
for mode in off on; do
    switch=()
    if [[ $mode == off ]]; then switch=(-DORIGINAL_HLLC); fi
    "${CXX:-g++}" "${flags[@]}" "${switch[@]}" -MMD -MF "$mode.d" carbuncle.cpp -o "$mode"
    "./$mode" 61 16 1e-6 "$mode" 4
done
