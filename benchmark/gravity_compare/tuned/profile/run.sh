#!/usr/bin/env bash
# From the repository root, under a single reserved CPU on Linux x86-64.
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 LC_ALL=C
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../../.." && pwd)
out=${1:-build/gravity_profile}
mkdir -p "$out"
cd "$out"
cxx=${CXX:-g++}
flags=(-std=c++23 -Wall -Wno-comma-subscript -DNDEBUG -O3 -march=native
       -DASTROTIGER_JAMES -I"$root/include" -I"$root/src" -I"$here" -I"$here/../..")
if grep -q -- '-fno-fast-math' "$here/../../build.sh"; then
    flags+=(-fno-fast-math -ffp-contract=off)
fi
read -r -a fft_cflags <<< "$(pkg-config --cflags fftw3)"
read -r -a fft_libs <<< "$(pkg-config --libs fftw3)"
"$cxx" --version | head -1
pkg-config --modversion fftw3
grep -m1 'model name' /proc/cpuinfo
grep Cpus_allowed_list /proc/self/status
if grep -qw avx512f /proc/cpuinfo; then
    lanes=8
elif grep -qw avx2 /proc/cpuinfo; then
    lanes=4
else
    echo "Expected AVX2 or AVX-512" >&2
    exit 2
fi
python3 "$here/instrument.py" "$root/src/gravity_fmm.cpp" > measured.cpp
bash "$here/../../build.sh" objects
common=(objects/gravity.o objects/gravity_james.o objects/gravity_multipole.o)
"$cxx" "${flags[@]}" -c "$here/measure.cpp" -o measure.o
"$cxx" -no-pie measure.o "${common[@]}" objects/gravity_fmm.o "${fft_libs[@]}" -o production
"$cxx" "${flags[@]}" "${fft_cflags[@]}" "$here/periodic.cpp" "${common[@]}" \
    objects/gravity_fmm.o "${fft_libs[@]}" -o periodic
printf 'control problem n modes plan_flops discrete_residual phi_vs_mg g_vs_mg phi_vs_wave g_vs_wave\n' | tr ' ' , > fft.csv
./periodic >> fft.csv
cat fft.csv
echo 'Sampling unmodified solver objects'
./production > production.log
grep '^check,' production.log
echo 'Profiling scratch copy'
"$cxx" "${flags[@]}" -c measured.cpp -o measured.o
"$cxx" -no-pie measure.o "${common[@]}" measured.o "${fft_libs[@]}" -o measured
./measured phases > phases.log
python3 "$here/report.py" "$here/../results.csv" "$lanes"
cat checks.csv phases.csv assembly.csv
sha256sum production measured periodic objects/tune
echo 'All checks passed'
