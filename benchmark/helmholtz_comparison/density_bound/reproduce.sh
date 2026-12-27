#!/usr/bin/env bash
# Build a benchmark-only variant of the original measured source.
set -euo pipefail
sweep=0
if [[ ${1:-} == --sweep ]]; then
    sweep=1
    shift
fi
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/sedov_density.XXXXXXXX")
echo "Run directory $scratch"
cd "$scratch"
mkdir src
git -C "$repo" archive 09669ab3ddf717579de4bd16a8667241a2666edd | tar -xf - -C src
# Pinned sources use their original project and option names.
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' src/CMakeLists.txt)
: "${project:?Missing project name in archived CMakeLists.txt}"
prefix=${project^^}
patch -d src -p1 < "$here/../measure.patch"
patch -d src -p1 < "$here/../reuse.patch"
patch -d src -p1 < "$here/density.patch"
cp "$here/sedov.cpp" src/
cp "$here/check.cpp" src/
cp "$here/density_limiter.hpp" src/include/
cat >> src/CMakeLists.txt <<'CMAKE'

string(TOUPPER "${PROJECT_NAME}" prefix)
add_executable(sedov_density sedov.cpp)
target_link_libraries(sedov_density PRIVATE astro_helmholtz HPX::hpx grid_io ${${prefix}_STACKTRACE_LIBRARY})
target_compile_options(sedov_density PRIVATE -march=native)
add_executable(check_density check.cpp)
target_link_libraries(check_density PRIVATE dg_transforms)
target_compile_options(check_density PRIVATE -march=native)
CMAKE
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
    "-D${prefix}_BUILD_MMS=OFF" "-D${prefix}_HELMHOLTZ=ON" \
    -DCMAKE_DISABLE_FIND_PACKAGE_helmholtz=ON "$@"
cmake --build build --target sedov_density check_density --parallel "${JOBS:-1}"

unset SEDOV_CONTROL SEDOV_DIAGONALS SEDOV_COMMON SEDOV_SMOOTH SEDOV_EPSILON
./build/check_density
SEDOV_DIAGONALS=1 ./build/check_density
SEDOV_DIAGONALS=1 SEDOV_COMMON=1 ./build/check_density
SEDOV_DIAGONALS=1 SEDOV_SMOOTH=1 ./build/check_density
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 APEX_DISABLE=1

run_flux_pair() {
    local kind=$1 flux folder
    for flux in hll hllc; do
        folder="${kind}_${flux}"
        mkdir "$folder"
        (
            cd "$folder"
            unset COMPARE_USE_HLL
            if [[ $flux == hll ]]; then export COMPARE_USE_HLL=1; fi
            ../build/sedov_density --hpx:threads=1 --hpx:use-process-mask >run.log
            echo "$folder $(tail -1 run.log)"
        )
    done
}

if (( sweep )); then
    export SEDOV_DIAGONALS=1 SEDOV_SMOOTH=1
    for epsilon in 0.001 0.0031622776601683794 0.01 0.03162277660168379 0.1; do
        export SEDOV_EPSILON=$epsilon
        ./build/check_density
        run_flux_pair "eps_$epsilon"
    done
    python3 "$here/sweep.py"
    python3 "$here/plot_sweep.py"
    exit 0
fi

for kind in control bounded eight common smooth; do
    (
        if [[ $kind == control ]]; then export SEDOV_CONTROL=1; fi
        if [[ $kind == eight || $kind == common || $kind == smooth ]]; then export SEDOV_DIAGONALS=1; fi
        if [[ $kind == common ]]; then export SEDOV_COMMON=1; fi
        if [[ $kind == smooth ]]; then export SEDOV_SMOOTH=1; fi
        run_flux_pair "$kind"
    )
done
python3 "$here/compare.py"
python3 "$here/plot.py"
python3 "$here/plot_common.py"
python3 "$here/plot_smooth.py"
