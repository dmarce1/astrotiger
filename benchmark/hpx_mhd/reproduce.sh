#!/bin/bash
# Reconstruct the matched study in a new directory. Use a local clone
# containing the recorded source revision and an installed HPX package.
set -euo pipefail
kit=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$kit" rev-parse --show-toplevel)
root=${1:?choose a new working directory}
rev=3bf932c37acb418f1a4a03a3391f8681ec3a0f91
mkdir "$root"
cd "$root"
mkdir -p src trial/control trial/early
git -C "$repo" archive "$rev" CMakeLists.txt include src tests 'benchmark/*.cpp' \
    'benchmark/*.hpp' 'benchmark/*.py' | tar xf - -C src
cp src/src/amr_mhd.cpp trial/original.cpp
cp src/src/amr_magnetic_launch.cpp src/include/{amr_mhd,amr_magnetic_launch}.hpp trial/control/
cd src
patch -p1 --batch < "$kit"/ready.patch
cp src/amr_magnetic_launch.cpp ../trial/early/
patch --batch ../trial/early/amr_magnetic_launch.cpp < "$kit"/early.patch
mkdir benchmark/hpx_mhd
cp "$kit"/*.{py,cpp,cmake,sh} benchmark/hpx_mhd/
sha256sum -c --quiet "$kit"/sources.sha256
if [[ ${2:-} != --sources-only ]]; then
    bash benchmark/hpx_mhd/build.sh
fi
