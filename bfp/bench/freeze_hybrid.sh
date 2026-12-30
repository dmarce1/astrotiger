#!/usr/bin/env bash
# Generate a separate namespace so the optimizer cannot substitute new helpers.
set -euo pipefail
revision=2d4d9bdd698b43a7368c7ced382890ac2546ebeb
out=${1:?usage: bash bench/freeze_hybrid.sh BUILD_INCLUDE_DIRECTORY}
git cat-file -e "$revision^{commit}"
mkdir -p "$out/baseline"
for name in bfp detail integer; do
    git show "$revision:include/bfp/$name.hpp" |
        sed 's/namespace bfp/namespace baseline/g' > "$out/baseline/$name.hpp"
done
