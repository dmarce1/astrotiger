#!/usr/bin/env bash
# Use the strict build produced by run.sh.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../../.." && pwd)
cd "${1:-build/gravity_profile}"
read -r -a fft_libs <<< "$(pkg-config --libs fftw3)"
python3 -B "$here/orders.py" "$root/src/gravity_fmm.cpp" > variant.cpp
"${CXX:-g++}" -std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off \
    -DASTROTIGER_JAMES -I"$root/include" -I"$root/src" -I"$here/../.." \
    variant.cpp "$here/orders.cpp" objects/{gravity,gravity_multipole,gravity_james}.o \
    "${fft_libs[@]}" -o orders
python3 -B -u "$here/orders.py" > orders.csv
cat orders.csv
