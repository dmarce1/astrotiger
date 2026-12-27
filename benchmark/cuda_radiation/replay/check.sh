#!/bin/bash
set -euo pipefail
export APEX_DISABLE=1 HPX_NUM_THREADS=1 OMP_NUM_THREADS=1
unset ASTROTIGER_CUDA
b-main/graph_tests --gtest_filter='CudaRadiation.*' --gtest_color=no >replay-tests.log 2>&1 ||
    { tail -30 replay-tests.log; exit 1; }
grep PASSED replay-tests.log
if grep -q SKIPPED replay-tests.log; then exit 1; fi
b-main/graph_audit
for name in direct graph; do
    b-main/"$name" "$name.bin" > "$name.csv"
    cut -d, -f1-6,8- "$name.csv" > "$name.moves"
done
cmp direct.bin graph.bin
cmp direct.moves graph.moves
wc -c direct.bin
sha256sum direct.bin graph.bin
cat direct.moves
