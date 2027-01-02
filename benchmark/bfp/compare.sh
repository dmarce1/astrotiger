#!/usr/bin/env bash
# Run on a GCC x86 host supporting AVX2 and AVX-512.
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
export TMPDIR=${TMPDIR:-/var/tmp}
dir=${1:-$(mktemp -d "$TMPDIR/octoii_bfp_comparison.XXXXXXXX")}
mkdir -p "$dir"
printf 'BFP output directory %s\n' "$dir"
for mode in scalar avx2 avx512; do
    case "$mode" in
        scalar) flags=(-DBFP_SCALAR -fno-tree-vectorize) ;;
        avx2) flags=(-mno-avx512f -mprefer-vector-width=256) ;;
        avx512) flags=(-mprefer-vector-width=512) ;;
    esac
    "${CXX:-g++}" -std=c++17 -O3 -march=native "${flags[@]}" -I"$root/include" \
        "$root/tests/bfp/host.cpp" -o "$dir/tests_$mode"
    "${CXX:-g++}" -std=c++17 -O3 -march=native "${flags[@]}" -I"$root/include" \
        "$root/benchmark/bfp/host.cpp" -o "$dir/bench_$mode"
    "$dir/tests_$mode"
done
for mode in scalar avx2 avx512; do
    "$dir/bench_$mode" > "$dir/$mode.csv"
done
