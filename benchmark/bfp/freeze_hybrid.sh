#!/usr/bin/env bash
# Generate a separate namespace so the optimizer cannot substitute new helpers.
set -euo pipefail
revision=2d4d9bdd698b43a7368c7ced382890ac2546ebeb
out=${1:?usage: bash benchmark/bfp/freeze_hybrid.sh BUILD_INCLUDE_DIRECTORY}
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
# The imported upstream revision has include/bfp at its tree root.
git -C "$root" cat-file -e "$revision^{commit}"
mkdir -p "$out/baseline"
for name in bfp detail integer; do
    git -C "$root" show "$revision:include/bfp/$name.hpp" |
        sed 's/namespace bfp/namespace baseline/g' > "$out/baseline/$name.hpp"
done
