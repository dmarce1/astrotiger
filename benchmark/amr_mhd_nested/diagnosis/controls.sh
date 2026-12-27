#!/bin/bash
# Diagnostic experiment on the uniform strip only, no change to the cube build.
set -euo pipefail
root=$1
prior=$2
pattern='return solveRiemannProblem(left, right, i, ch_);'
test "$(grep -Fc "$pattern" strip.cpp)" = 1
sed 's/return solveRiemannProblem(left, right, i, ch_);/#include "flux.inc"/' strip.cpp > exchange.cpp
mkdir exchange
g++ -std=c++23 -O3 -march=native -DNDEBUG -I"$root/include" -I. -c exchange.cpp
g++ -O3 modes.o "$prior/serial.o" exchange.o -o exchange/strip
cp cases.py exchange/
cd exchange
python3 -u cases.py strip 8 12 16 20 24 32 48 64
python3 -u cases.py strip 8 12 16 20 24 32 48 64 --hll
