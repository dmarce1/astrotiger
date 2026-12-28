#!/usr/bin/env bash
# Both baselines must use the original wrappers, reductions and assembly helpers.
set -euo pipefail
revision=3dddcdf3cdcd0b2b49d0c136354ee1028cd68ed6
out=${1:?usage: bash bench/freeze_assembly.sh BUILD_INCLUDE_DIRECTORY}
git cat-file -e "$revision^{commit}"
mkdir -p "$out/original"
for name in bfp detail integer asm_vectors asm_wide simd_vectors; do
    git show "$revision:include/bfp/$name.hpp" |
        sed 's/namespace bfp/namespace original/g' > "$out/original/$name.hpp"
done
