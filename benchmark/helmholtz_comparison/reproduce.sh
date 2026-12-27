#!/usr/bin/env bash
# Run in an isolated directory, leaving all working copies untouched.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/helmholtz_comparison.XXXXXXXX")
echo "Run directory $scratch"
cd "$scratch"
mkdir src
git -C "$repo" archive 09669ab3ddf717579de4bd16a8667241a2666edd | tar -xf - -C src
# Pinned sources use their original project and option names.
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' src/CMakeLists.txt)
: "${project:?Missing project name in archived CMakeLists.txt}"
prefix=${project^^}
patch -d src -p1 < "$here/measure.patch"
if [[ ${REUSE:-1} == 1 ]]; then
    patch -d src -p1 < "$here/reuse.patch"
fi
cp "$here/sod_reference.cpp" src/
cat >> src/CMakeLists.txt <<'CMAKE'

add_executable(sod_reference sod_reference.cpp)
target_link_libraries(sod_reference PRIVATE astro_helmholtz)
target_compile_options(sod_reference PRIVATE -ffp-contract=off)
CMAKE
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
    "-D${prefix}_BUILD_MMS=OFF" "-D${prefix}_HELMHOLTZ=ON" \
    -DCMAKE_DISABLE_FIND_PACKAGE_helmholtz=ON "$@"
cmake --build build --target "$project" sod_reference --parallel "${JOBS:-1}"
./build/sod_reference 16384 > fan.csv
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset COMPARE_USE_HLL
for problem in sod sedov; do
    for flux in hllc hll; do
        echo "Running $problem $flux"
        mkdir "${problem}_$flux"
        (
            cd "${problem}_$flux"
            if [[ $flux == hll ]]; then export COMPARE_USE_HLL=1; fi
            "../build/$project" --hpx:threads=1 --hpx:use-process-mask \
                --run.problem="$problem" --hydro.eos=helmholtz --output.interval=0 > run.log
            tail -1 run.log
        )
    done
done
python3 "$here/compare.py"
