#!/usr/bin/env bash
# Rebuild and repeat the measurements from pinned local Git objects.
# The first argument is a new scratch directory. No network or Git writes.
set -euo pipefail
if [ "$#" != 3 ]; then
    echo "Usage: bash reproduce.sh NEW_DIRECTORY OCTOII_REPO HELMHOLTZ_REPO" >&2
    exit 2
fi
paper=$(cd "$(dirname "$0")" && pwd)
repo=$(realpath "$2")
eos=$(realpath "$3")
code=05f78fb5b3809089d349874f463aa44da68865f5
dep=c5ada4f1e10ee5eae159758b404b98187027ca81
git -C "$repo" cat-file -e "$code^{commit}"
git -C "$eos" cat-file -e "$dep^{commit}"
mkdir "$1"
work=$(realpath "$1")
mkdir "$work/src" "$work/eos" "$work/measurements"
git -C "$repo" archive "$code" | tar -xf - -C "$work/src"
git -C "$eos" archive "$dep" | tar -xf - -C "$work/eos"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
jobs=${JOBS:-4}
hpx=${HPX_DIR:-"$HOME/local/hpx/Release/lib/cmake/HPX"}
build="$work/build"
cd "$work"
# Pinned sources use their original project and option names.
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' src/CMakeLists.txt)
: "${project:?Missing project name in archived CMakeLists.txt}"
prefix=${project^^}
driver="$build/$project"
cmake -S src -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$hpx" \
    -DBUILD_TESTING=ON "-D${prefix}_JAMES=ON" "-D${prefix}_BUILD_MMS=ON" \
    "-D${prefix}_HELMHOLTZ=ON" -DFETCHCONTENT_SOURCE_DIR_HELMHOLTZ="$work/eos" \
    -DFETCHCONTENT_FULLY_DISCONNECTED=ON
cmake --build "$build" --parallel "$jobs"
ctest --test-dir "$build" -j "$jobs" --output-on-failure --no-tests=error \
    --output-junit "$work/tests.xml" | tee "$work/ctest.log"
export APEX_DISABLE=1
cd "$work/measurements"
run_one() {
    "$driver" --hpx:use-process-mask --hpx:threads=1 --output.enabled=false "$@"
}
for boundary in james multipole periodic; do
    for order in 2 4; do
        for width in 16 32 64; do
            run_one --run.problem=gravity --run.mode="$boundary" --grid.order="$order" \
                --grid.cellsPerAxis="$width"
        done
    done
done >gravity.log
{
    "${driver}_tests" \
        --gtest_filter='DgM2.ReconstructedBeamConvergesAtDesignOrderWithReducedLightSpeed:DgM3.CounterstreamingBeamsConvergeAtDesignOrder' \
        --gtest_output=xml:beams.xml
    "$build/mhd_tests" --gtest_filter=MHD.ObliqueAlfvenConvergence:MHD.AlfvenWithIdenticalTimeSteps
} >targets.log
for solver in hlld hll; do
    for cleaning in ct glm; do
        for name in brio_wu alfven_wave orszag_tang; do
            run_one --run.problem="$name" --hydro.mhdSolver="$solver" --hydro.mhdCleaning="$cleaning"
        done
    done
done >magnetic.log
cmake -S "$paper/alfven" -B "$work/probe" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DHPX_DIR="$hpx" -DOCTOII_BUILD_DIR="$build" -DOCTOII_SOURCE_DIR="$work/src"
cmake --build "$work/probe" --parallel "$jobs"
"$work/probe/alfven_comparison" >alfven.csv
"$work/probe/mixed_contact" >mixed_contact.csv
python3 "$paper/patches.py" "$driver" "$work/probe/checkpoint_check" "$work/probe/radial" >patches.log
bash "$paper/adaptive.sh" "$driver" >adaptive.log
env "$prefix=$driver" RESULTS="$work/measurements/ensman" \
    bash "$work/src/benchmark/ensman_convergence/tools/run.sh" standard:80:{1,2,3}:{heating,cooling}
bash "$paper/exchange.sh" "$build" "$work/measurements" "$project"
python3 "$work/src/benchmark/multigroup.py" "$driver" >multigroup.log
for grid in sod sod_amr; do
    flag=OFF
    if [[ "$grid" == sod_amr ]]; then flag=ON; fi
    cmake -S "$work/src/benchmark/srhd_sod" -B "$grid" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$hpx" -DSOD_PATCH_AMR="$flag"
    cmake --build "$grid" --parallel "$jobs"
    for flux in hll hllc; do
        (cd "$grid" && "./sod_$flux" --hpx:threads=1 --hpx:use-process-mask > "$flux.txt")
    done
done
for mode in hydro radiation coupled; do
    "$build/mms_convergence" --fields --check --mode="$mode" \
        --hpx:threads="${MMS_THREADS:-1}" --hpx:use-process-mask >"mms_$mode.csv"
done
python3 "$paper/collect.py" "$work/measurements" --source "$work/src" --out "$work/data"
echo "Results saved in $work/data"
