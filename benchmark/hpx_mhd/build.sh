#!/bin/bash
# Run from a disposable source copy. All inputs are local to this directory
# or its sibling trial/ containing frozen control and dispatch-only sources.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 APEX_DISABLE=1 HPX_NUM_THREADS=1
# Pinned sources use their original project and option names.
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' CMakeLists.txt)
: "${project:?Missing project name in archived CMakeLists.txt}"
prefix=${project^^}
unset "${prefix}_CUDA"
study=benchmark/hpx_mhd
chmod u+x "$study"/launch.py
mkdir -p ../trial/{ready,candidate}
cp src/amr_mhd.cpp ../trial/candidate/
cp src/amr_magnetic_launch.cpp ../trial/ready/
cp ../trial/original.cpp ../trial/control/amr_mhd.cpp
python3 "$study"/inject.py ../trial/probe.cpp
for version in control candidate; do
    python3 "$study"/instrument.py ../trial/$version/amr_mhd.cpp
done
grep -qF 'include(benchmark/hpx_mhd/study.cmake)' CMakeLists.txt || printf '\ninclude(benchmark/hpx_mhd/study.cmake)\n' >> CMakeLists.txt
extra=()
if [[ -n ${GTEST_SOURCE:-} ]]; then
    extra+=("-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=$GTEST_SOURCE")
fi
cmake -S . -B ../build -DCMAKE_BUILD_TYPE=Release "-D${prefix}_BUILD_MMS=OFF" \
  "-D${prefix}_CUDA=OFF" "-D${prefix}_HELMHOLTZ=OFF" "-D${prefix}_JAMES=OFF" \
  -DBUILD_TESTING=ON \
  -DHPX_DIR="${HPX_DIR:?point to the installed HPX package}" "${extra[@]}"
cmake --build ../build --target magnetic_study -j "${JOBS:-2}"
ctest --test-dir ../build -R '^AmrDistributed[.]HpxOnly$' --output-on-failure
../build/mhd_tests --gtest_filter='AmrMHD.Distributed*:AmrMHD.Ader*'
