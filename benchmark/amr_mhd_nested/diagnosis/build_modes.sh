#!/bin/bash
# Usage: bash build_modes.sh <solver root> <convergence build directory>
# The prior build provides wave.cpp, norms.hpp, on.o and serial.o.
set -euo pipefail
src=$1
prior=$2
flags=(-std=c++23 -O3 -march=native -DNDEBUG -I"$src/include" -iquote "$src/src" -I"$prior" -I.)
sed '/^void MHD<D, N>::configure(.*{/a #include "diagonal.inc"
     /^template class MHD<2,/d' "$src/src/amr_mhd.cpp" > strip.cpp
grep -q '^#include "diagonal.inc"' strip.cpp
sed '/^#include "norms.hpp"/a #include "spectrum.hpp"
     /convergence::report(g, t);/a\    convergence::spectrum(g, t);' "$prior/wave.cpp" > modes.cpp
g++ "${flags[@]}" -c modes.cpp -o modes.o
g++ -O3 modes.o "$prior"/{serial,on}.o -o cube
g++ "${flags[@]}" -c strip.cpp -o strip.o
g++ -O3 modes.o "$prior/serial.o" strip.o -o strip
