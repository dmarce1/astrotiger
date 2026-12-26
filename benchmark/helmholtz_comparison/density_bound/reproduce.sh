#!/usr/bin/env bash
# Build a benchmark-only variant of the original measured source.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/sedov_density.XXXXXXXX")
echo "Run directory $scratch"
cd "$scratch"
mkdir src
git -C "$repo" archive 09669ab3ddf717579de4bd16a8667241a2666edd | tar -xf - -C src
patch -d src -p1 < "$here/../measure.patch"
patch -d src -p1 < "$here/../reuse.patch"
patch -d src -p1 < "$here/density.patch"
cp "$here/sedov.cpp" src/
cp "$here/check.cpp" src/
cp "$here/density_limiter.hpp" src/include/
cat >> src/CMakeLists.txt <<'CMAKE'

add_executable(sedov_density sedov.cpp)
target_link_libraries(sedov_density PRIVATE astro_helmholtz HPX::hpx grid_io ${ASTROTIGER_STACKTRACE_LIBRARY})
target_compile_options(sedov_density PRIVATE -march=native)
add_executable(check_density check.cpp)
target_link_libraries(check_density PRIVATE dg_transforms)
target_compile_options(check_density PRIVATE -march=native)
CMAKE
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
    -DASTROTIGER_BUILD_MMS=OFF -DASTROTIGER_HELMHOLTZ=ON \
    -DCMAKE_DISABLE_FIND_PACKAGE_helmholtz=ON "$@"
cmake --build build --target sedov_density check_density --parallel "${JOBS:-1}"

unset SEDOV_CONTROL SEDOV_DIAGONALS SEDOV_COMMON SEDOV_SMOOTH
./build/check_density
SEDOV_DIAGONALS=1 ./build/check_density
SEDOV_DIAGONALS=1 SEDOV_COMMON=1 ./build/check_density
SEDOV_DIAGONALS=1 SEDOV_SMOOTH=1 ./build/check_density
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 APEX_DISABLE=1
for kind in control bounded eight common smooth; do
    for flux in hll hllc; do
        folder="${kind}_${flux}"
        mkdir "$folder"
        (
            cd "$folder"
            unset SEDOV_CONTROL SEDOV_DIAGONALS SEDOV_COMMON SEDOV_SMOOTH COMPARE_USE_HLL
            if [[ $kind == control ]]; then export SEDOV_CONTROL=1; fi
            if [[ $kind == eight || $kind == common || $kind == smooth ]]; then export SEDOV_DIAGONALS=1; fi
            if [[ $kind == common ]]; then export SEDOV_COMMON=1; fi
            if [[ $kind == smooth ]]; then export SEDOV_SMOOTH=1; fi
            if [[ $flux == hll ]]; then export COMPARE_USE_HLL=1; fi
            ../build/sedov_density --hpx:threads=1 --hpx:use-process-mask >run.log
            echo "$folder $(tail -1 run.log)"
        )
    done
done
python3 "$here/compare.py"
python3 "$here/plot.py"
python3 "$here/plot_common.py"
python3 "$here/plot_smooth.py"
