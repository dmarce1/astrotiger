#!/usr/bin/env bash
# Rebuild and repeat the measurements from pinned local Git objects.
# The first argument is a new scratch directory. No network or Git writes.
set -euo pipefail
if [ "$#" != 3 ]; then
    echo "Usage: bash reproduce.sh NEW_DIRECTORY ASTROTIGER_REPO HELMHOLTZ_REPO" >&2
    exit 2
fi
paper=$(cd "$(dirname "$0")" && pwd)
repo=$(realpath "$2")
eos=$(realpath "$3")
code=ceb84b6a97bd7f8b80196c6d277a585356839fcc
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
cmake -S src -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$hpx" \
    -DBUILD_TESTING=ON -DASTROTIGER_JAMES=ON -DASTROTIGER_BUILD_MMS=ON \
    -DASTROTIGER_HELMHOLTZ=ON -DFETCHCONTENT_SOURCE_DIR_HELMHOLTZ="$work/eos" \
    -DFETCHCONTENT_FULLY_DISCONNECTED=ON
cmake --build "$build" --parallel "$jobs"
ctest --test-dir "$build" -j "$jobs" --output-on-failure --no-tests=error \
    --output-junit "$work/tests.xml" | tee "$work/ctest.log"
export APEX_DISABLE=1
cd "$work/measurements"
run_one() {
    "$build/astrotiger" --hpx:use-process-mask --hpx:threads=1 --output.enabled=false "$@"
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
    "$build/astrotiger_tests" \
        --gtest_filter='DgM2.ReconstructedBeamConvergesAtDesignOrderWithReducedLightSpeed:DgM3.CounterstreamingBeamsConvergeAtDesignOrder' \
        --gtest_output=xml:beams.xml
    "$build/mhd_tests" --gtest_filter=MHD.ObliqueAlfvenConvergence
    for name in brio_wu alfven_wave orszag_tang; do run_one --run.problem="$name"; done
} >targets.log
for name in brio_wu alfven_wave orszag_tang; do
    run_one --run.problem="$name" --hydro.mhdSolver=hll
done >mhd_hll.log
cmake -S "$paper/alfven" -B "$work/probe" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DHPX_DIR="$hpx" -DASTROTIGER_SOURCE_DIR="$work/src"
cmake --build "$work/probe" --parallel "$jobs"
"$work/probe/alfven_comparison" >alfven.csv
ASTROTIGER="$build/astrotiger" RESULTS="$work/measurements/ensman" \
    bash "$work/src/benchmark/ensman_convergence/tools/run.sh" standard:80:{1,2,3}:{heating,cooling}
bash "$paper/exchange.sh" "$build" "$work/measurements"
cmake -S "$work/src/benchmark/srhd_sod" -B sod -G Ninja -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$hpx"
cmake --build sod --parallel "$jobs"
for flux in hll hllc; do
    (cd sod && "./sod_$flux" --hpx:threads=1 --hpx:use-process-mask > "$flux.txt")
done
for mode in hydro radiation coupled; do
    "$build/mms_convergence" --fields --check --mode="$mode" --hpx:use-process-mask >"mms_$mode.csv"
done
python3 "$paper/collect.py" "$work/measurements" --source "$work/src" --out "$work/data"
echo "Results saved in $work/data"
