#!/usr/bin/env bash
# Run from the source root on a GCC x86 host supporting AVX2 and AVX-512.
set -euo pipefail
dir=${1:-build/comparison}
mkdir -p "$dir"
for mode in scalar avx2 avx512; do
    case "$mode" in
        scalar) flags=(-DBFP_SCALAR -fno-tree-vectorize) ;;
        avx2) flags=(-mno-avx512f -mprefer-vector-width=256) ;;
        avx512) flags=(-mprefer-vector-width=512) ;;
    esac
    for program in tests bench; do
        "${CXX:-g++}" -std=c++17 -O3 -march=native "${flags[@]}" -Iinclude \
            "$program/host.cpp" -o "$dir/${program}_$mode"
    done
    "$dir/tests_$mode"
done
for mode in scalar avx2 avx512; do
    "$dir/bench_$mode" > "$dir/$mode.csv"
done
