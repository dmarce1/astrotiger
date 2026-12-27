#!/bin/bash
set -euo pipefail
export APEX_DISABLE=1 HPX_NUM_THREADS=1 OMP_NUM_THREADS=1
unset OCTOII_CUDA
candidate=${1:-shuffle}
for variant in original "$candidate"; do
    b-main/test_"$variant" --gtest_filter='CudaRadiation.*' --gtest_color=no > "endpoint-$variant.log" 2>&1 ||
        { tail -40 "endpoint-$variant.log"; exit 1; }
    grep -E 'PASSED' "endpoint-$variant.log"
    if grep -q SKIPPED "endpoint-$variant.log"; then exit 1; fi
    b-main/measure_"$variant" "$variant.bin" > "endpoint-$variant.csv"
    cut -d, -f1-6,8- "endpoint-$variant.csv" > "$variant.moves"
done
cmp original.bin "$candidate.bin"
cmp original.moves "$candidate.moves"
wc -c original.bin
sha256sum original.bin "$candidate.bin"
cat original.moves
