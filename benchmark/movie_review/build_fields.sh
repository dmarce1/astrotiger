#!/usr/bin/env bash
# Standalone CPU recorders. Run from the OctoII root in an empty scratch directory.
set -euo pipefail
export TMPDIR=/var/tmp
: "${HPX:?Set HPX to the CPU HPX installation}"
: "${MATHLIB:?Set MATHLIB to your mathlib project root}"
mkdir -p "${1:?Supply a new build path below /var/tmp}"
work=$(realpath "$1")
[[ "$work" == /var/tmp/* && ! -e "$work/gravity_cuts.inc" ]]
tools=$(realpath benchmark/movie_review)
flags=(-MMD -std=c++23 -DNDEBUG -O2 -march=native -fno-fast-math -ffp-contract=off
       -Isrc -Iinclude -I"$work" -I"$MATHLIB/include" -ffunction-sections -fdata-sections
       -pthread -D_GLIBCXX_USE_TBB_PAR_BACKEND=0 -DSTDEXEC_DEMANGLE_SENDER_NAMES
       -isystem "$HPX/include" -isystem /usr/include/hdf5/serial)
if [[ -d /usr/local/cuda/targets/x86_64-linux/include ]]; then
    # Some host HPX installations expose CUDA types through their public headers.
    flags+=(-isystem /usr/local/cuda/targets/x86_64-linux/include
            -isystem /usr/local/cuda/targets/x86_64-linux/include/cccl)
fi
libs=(-Wl,--gc-sections -L"$HPX/lib" -Wl,-rpath,"$HPX/lib" -lhpx -lhpx_core -lhwloc -ldl -lrt
      -L/usr/lib/x86_64-linux-gnu/hdf5/serial -lsiloh5 -lhdf5_cpp -lhdf5 -lstdc++exp)
python3 -B "$tools/gravity_cuts.py" src/self_gravity_run.cpp "$work/gravity_cuts.inc"
# Isolate the required RK instance. Retain the 2D MHD instances referenced
# by the shared HPX action in their own translation unit to limit compiler RSS.
sed '/^template class HydroImpl</{ /<Hydro::RK, 3>;/!d; }' src/amr_hydro.cpp > "$work/gas.cpp"
sed '/^template class MHD</{ /<3, 3>;/!d; }' src/amr_mhd.cpp > "$work/wave.cpp"
sed '/^template class MHD<3, 3>;/d' src/amr_mhd.cpp > "$work/other.cpp"
for file in "$work"/{gas,wave,other}.cpp src/amr_{parallel,collectives,poisson,magnetic_launch}.cpp \
            src/{util,cosmology}.cpp src/abel{,_cooling,_rates,_modern}.cpp \
            src/gravity{,_fmm,_multipole,_james}.cpp; do
    g++ "${flags[@]}" -DOCTOII_JAMES -c "$file" -o "$work/$(basename "$file" .cpp).o"
done
g++ "${flags[@]}" "$tools/three_d.cpp" "$work"/{gas,wave,other,util,cosmology}.o \
    "$work"/amr_{parallel,collectives,poisson,magnetic_launch}.o \
    "$work"/abel{,_cooling,_rates,_modern}.o "${libs[@]}" -o "$work/three_d"
g++ "${flags[@]}" -DOCTOII_JAMES -I"$tools" "$tools/gravity_cuts.cpp" \
    "$work"/gravity{,_fmm,_multipole,_james}.o "${libs[@]}" -lfftw3 -o "$work/grav"
