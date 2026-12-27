#!/usr/bin/env bash
# From an empty bisection/ beside the completed no_coulomb/ benchmark.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
control=../no_coulomb
test -f "$control/build.py"
test ! -e saha.cpp
cp "$control"/{saha.cpp,build.py} .
ln -s "$control"/{include,sedov.o,helmholtz_eos.o,saha_data.hpp} .
echo '1c9d8c863b7a55ad6d80d87841113f252451167c3d85b99a73ddb4a4aea2d5e1  saha.cpp' | sha256sum -c -
patch -s -F0 saha.cpp "$here/inversion.patch"
sha256sum "$control/saha.cpp" saha.cpp include/saha.hpp saha_data.hpp helmholtz_eos.o sedov.o >build.log
python3 build.py
sha256sum saha.o sedov >>build.log

# The production regression uses the default Coulomb term. These probes
# exercise the actual Coulomb-off failures with the benchmark's Saha object.
helm=../helmholtz
if [[ ! -d "$helm/include" ]]; then helm=../build/_deps/helmholtz-src; fi
g++ -std=c++23 -ffp-contract=off -O1 -Iinclude -I"$helm/include" "$here/check.cpp" \
    saha.o ../build/_deps/helmholtz-build/libhelmholtz.a -o check
./check
