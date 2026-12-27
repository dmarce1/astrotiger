#!/usr/bin/env bash
# Start in an empty job scratch folder populated with base/, candidate/ and main/.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset ASTROTIGER_CUDA
if [[ -n ${CUDA_HOME:-} ]]; then export LIBRARY_PATH="$CUDA_HOME/lib64:${LIBRARY_PATH:-}"; fi
bash "$here/build.sh"
bash "$here/tests.sh"
for host in main base; do
    dir=b-$host
    for algorithm in original warp; do
        "$dir/$algorithm" "$dir/$algorithm.bin" > "$dir/$algorithm.csv"
    done
    cmp "$dir/original.csv" "$dir/warp.csv"
    cmp "$dir/original.bin" "$dir/warp.bin"
done
for algorithm in original warp; do
    "./test-$algorithm" --gtest_color=no | tee "$algorithm.gtest"
    grep -q 'PASSED  ] 6 tests' "$algorithm.gtest"
done
python3 "$here/measure.py" timings.csv --pairs "${PAIRS:-8}" | tee summary.txt
