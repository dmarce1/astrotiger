#!/bin/bash
# Restore only the de832a8 checkSubfaces signature and body.
# Use the current packed representation and the same launch arguments.
set -euo pipefail
# This source-only archive omits the top-level CMakeLists.txt.
prefix=$(sed -nE 's/.*getenv\("([[:alnum:]_]+)_CUDA"\).*/\1/p' before/src/cuda_backend.cu)
: "${prefix:?Missing CUDA selector in archived cuda_backend.cu}"
mkdir -p legacy
sed -e '/__global__ void checkSubfaces(/,/^    }/ {
    s/, int first = 0, int end = 0) {/) {/
    /if (end && (c < first || c >= end))/,+1d
}' before/probe_kernel.cuh > legacy/probe_kernel.cuh
sed -e 's/nullptr, first, end);/nullptr);/' \
    -e '/for (int scenario = 0;/a\        if (scenario == 2 || scenario == 5 || scenario >= 8) continue;' \
    -e '/if (iterations >= 0)/,+1d' probe.cu > legacy/test.cu
"${CUDACXX:-nvcc}" -std=c++17 -arch=sm_${SM:-61} -O3 -Ibefore/include -Ibefore/src "-D${prefix}_CUDA" legacy/test.cu -o legacy/probe
sed -n '/__global__ void checkSubfaces(/,/^    }/p' legacy/probe_kernel.cuh > legacy/body
cmp legacy/body old-body.txt
