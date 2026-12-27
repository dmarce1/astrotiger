#!/bin/bash
# Run in a fresh study directory with a pinned AstroTiger source tree in $1.
set -euo pipefail
root=$1
source_file="$root/src/amr_mhd.cpp"
test "$(grep -Fc 'Basis::minimizeInteriorEnergy(' "$source_file")" = 1
sed 's/Basis::minimizeInteriorEnergy(.*);/(void)0;/' "$source_file" > control.cpp
test "$(grep -Fc 'Basis::minimizeInteriorEnergy(' control.cpp)" = 0
flags=(-std=c++23 -O3 -march=native -DNDEBUG -I"$root/include" -iquote "$root/src")
g++ "${flags[@]}" -c control.cpp -o off.o &
control=$!
g++ "${flags[@]}" -c "$source_file" -o on.o
wait "$control"
g++ "${flags[@]}" -c wave.cpp
g++ "${flags[@]}" -c serial.cpp
for mode in on off; do
    g++ -O3 wave.o serial.o "$mode.o" -o "$mode"
done
