#!/usr/bin/env bash
# Build each kernel once per revision. Reuse the object files for numerical checks.
set -euo pipefail
src=$(realpath "$1")
out=$(realpath -m "$2")
suite=$3
side=$4
bench=$(cd "$(dirname "$0")" && pwd)
cd "$src"
mkdir -p "$out"
common=(-std=c++23 -march=native -fno-fast-math -ffp-contract=off -fopenmp-simd
    -ffunction-sections -fdata-sections -pthread -Iinclude -Iinclude/third_party -Isrc
    -Isrc/mcfld -Isrc/nuclear -Isrc/eb -isystem /usr/include/hdf5/serial
    -DSTDEXEC_NO_CUDA_STD_ATOMIC -D_GLIBCXX_USE_TBB_PAR_BACKEND=0)
flags=(-O3 -DNDEBUG)
if [[ "$side" = debug ]]; then flags=(-O1 -UNDEBUG); fi
if [[ "$side" = before ]]; then flags+=(-DFPE_BEFORE); fi
libs=()
case "$suite" in
    gray) units=(constants radiation);;
    moment) units=(constants m2_transport m2_closure);;
    mc) units=();;
    gr) units=(grrad grrad_angles grrad_transport grrad_spectrum grrad_exchange fo_ccz4 valencia valencia_coupled);;
    abel) units=(chemistry abel abel_modern abel_rates abel_cooling);;
    sweeps)
        units=(constants bsk24 radiation grrad grrad_angles grrad_spectrum grrad_transport
            grrad_diffusion grrad_exchange fo_ccz4 kerr_schild valencia valencia_coupled
            m2_transport m2_closure m3_closure m3_slab m4_closure m4_slab planck multigroup)
        libs=(-Wl,--as-needed -lhpx -lhpx_core)
        ;;
    *) exit 2;;
esac
objs=()
for file in "${units[@]}" "bench_$suite"; do
    args=()
    path=src/$file.cpp
    if [[ $file = bench_sweeps ]]; then
        path=$bench/sweeps.cpp
    elif [[ $file = bench_* ]]; then
        path=$bench/bench.cpp
        args=(-DKERNEL_HEADER="\"${suite}_bench.hpp\"" -DKERNEL_ENTRY="${suite}Bench")
    fi
    obj=$out/$file.o
    if [[ ! -s "$obj" ]]; then
        "${CXX:-g++}" "${common[@]}" "${flags[@]}" "${args[@]}" -MMD -MF "$obj.d" -c "$path" -o "$obj"
    fi
    objs+=("$obj")
done
"${CXX_LINK:-${CXX:-g++}}" -pthread -Wl,--gc-sections "${objs[@]}" "${libs[@]}" -o "$out/$suite"
if [[ $suite = sweeps ]]; then
    for name in slab1 slab2 slab3 fixed emission opacity spectral lepton; do
        ln -s sweeps "$out/$name"
    done
fi
