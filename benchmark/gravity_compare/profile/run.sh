#!/usr/bin/env bash
# Standalone Linux/x86-64 profiling build. Use a scratch output directory.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../.." && pwd)
if grep -q denseM2L "$root/src/gravity_fmm.cpp"; then
    echo "This profile instruments the original solver. See profile/README.md to run it at 27c15fb." >&2
    exit 2
fi
out=${1:-build/gravity_profile}
mkdir -p "$out"
cd "$out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C
cxx=${CXX:-g++}
flags=(-std=c++23 -O3 -DNDEBUG -march=native -Wall -Wno-comma-subscript -DASTROTIGER_JAMES
       -I"$root/include" -I"$root/src" -I"$here")
read -r -a cflags <<< "$(pkg-config --cflags fftw3)"
read -r -a libs <<< "$(pkg-config --libs fftw3)"
"$cxx" --version | head -1
"$cxx" "${flags[@]}" -ffp-contract=off -c "$root/src/gravity.cpp" -o gravity.o
"$cxx" "${flags[@]}" "${cflags[@]}" -c "$root/src/gravity_james.cpp" -o james.o
"$cxx" "${flags[@]}" -c "$root/src/gravity_multipole.cpp" -o multipole.o
"$cxx" "${flags[@]}" -c "$here/measure.cpp" -o measure.o

function profile_case() {
    local label=$1
    shift
    echo "Building $label at ${SECONDS}s"
    "$cxx" "${flags[@]}" -no-pie "$@" gravity.o james.o multipole.o measure.o "${libs[@]}" -o "$label"
    echo "Profiling $label at ${SECONDS}s"
    if [[ $label == production ]]; then
        ./production > production.csv
    else
        "./$label" compare > "$label.csv"
    fi
    python3 "$here/report.py" "$label" "$here/../summary.csv"
    size "$label"
}

profile_case production -g "$root/src/gravity_fmm.cpp"
python3 "$here/prepare.py" "$root/src/gravity_fmm.cpp"
profile_case phases instrumented.cpp
if grep -qw avx512f /proc/cpuinfo; then
    profile_case siblings -DSIBLINGS instrumented.cpp
    profile_case fixed -DSIBLINGS -DFIXED_SLOTS instrumented.cpp slots.cpp
fi
echo "Profile complete at ${SECONDS}s"
