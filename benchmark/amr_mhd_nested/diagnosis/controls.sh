#!/bin/bash
# Diagnostic experiment on the uniform strip only, no change to the cube build.
set -euo pipefail
root=$1
prior=$2
# The pinned unsplit solver already has the numerical flux in strip.cpp.
# Inline it for newer sources so the same substitution reaches the call.
sed '/^#include "amr_mhd\/flux\.ipp"$/ {
    r '"$root"'/src/amr_mhd/flux.ipp
    d
}' strip.cpp |
    sed 's/return solveRiemannProblem(left, right, i, ch_);/#include "flux.inc"/' > exchange.cpp
test "$(grep -Fc '#include "flux.inc"' exchange.cpp)" = 1
mkdir exchange
g++ -std=c++23 -O3 -march=native -DNDEBUG -I"$root/include" -iquote "$root/src" -I. -c exchange.cpp
g++ -O3 modes.o "$prior/serial.o" exchange.o -o exchange/strip
cp cases.py exchange/
cd exchange
python3 -u cases.py strip 8 12 16 20 24 32 48 64
python3 -u cases.py strip 8 12 16 20 24 32 48 64 --hll
