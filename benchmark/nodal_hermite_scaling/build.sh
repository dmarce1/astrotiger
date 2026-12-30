#!/bin/bash
# Usage: bash build.sh path_to_radial_benchmark frozen_root build_dir old|mixed 8|12|16 [--interior]
# frozen_root contains old/include, mixed/include, old/benchmark, archive/libgravity.a
set -euo pipefail
src=$(dirname "$(realpath "$0")")
radial=$1
frozen=$2
build=$3
method=$4
side=$5
case "$side" in 6|8|10|12|14|16) ;; *) exit 2 ;; esac
case "$method" in old|mixed) ;; *) exit 2 ;; esac
lib="$frozen/archive/libgravity.a"
star="$frozen/old/benchmark/nodal_star_3d.cpp"
printf '%s  %s\n' \
    55ffcf94a3b16b788725c623eb2328c4f7d119b1eba4c246bd3899415e3f6dc2 "$lib" \
    c7f995ac6ffb14ecce2835ba0621ed10d0b0a6e491df4c3d7b233890198f098e "$star" | sha256sum -c -
python3 -B "$src/prepare.py" "$radial" "$frozen/$method/include" "$method" "$build" "${@:6}"
prefix=$(sed -n 's/.*getenv("\([A-Z0-9_]*\)_GRAVITY_HERMITE").*/\1/p' "$star")
: "${prefix:?historical configuration not found}"
flags=(-O3 -march=native -std=gnu++23 -DNDEBUG -ffp-contract=off -fopenmp
       "-D${prefix}_JAMES" "-D${prefix}_NODAL_MULTIGRID" "-D${prefix}_NODAL_TIMING"
       "-D${prefix}_NODAL_SIMD_GRAVITY" "-D${prefix}_STELLAR_LIMITER_AUDIT")
g++ "${flags[@]}" "-DSTAR_SIDE=$side" -I"$build" -I"$frozen/old/benchmark" -MMD \
    -MF "$build/run.d" "$src/run.cpp" "$lib" -lfftw3 -o "$build/run"
sha256sum "$build/run"
