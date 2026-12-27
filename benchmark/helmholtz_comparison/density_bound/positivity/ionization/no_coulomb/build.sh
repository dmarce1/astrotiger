#!/usr/bin/env bash
# Run in an empty no_coulomb/ next to a completed ionstudy/.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
test -f ../ionstudy/sedov.o
ln -s ../ionstudy/{include,sedov.o,helmholtz_eos.o,saha_data.hpp} .
sed 's/^    coulomb(h,/    if constexpr (false) coulomb(h,/' ../ionstudy/saha.cpp >saha.cpp
sha256sum -c <<'SHA'
c94663d3d84e0ea1a846b6086b0881ccfc6830f15ca86624293395cfcf957116  ../ionstudy/saha.cpp
1c9d8c863b7a55ad6d80d87841113f252451167c3d85b99a73ddb4a4aea2d5e1  saha.cpp
SHA
# Reuse the original driver's compiler and link commands, rebuilding only
# its Saha object. The unchanged objects are symlinks to the control build.
sed -n '1,/^scaled = /p; /^units = /,$p' "$here/../build.py" |
    sed 's/^for name in ("saha", "helmholtz_eos", "sedov"):/for name in ("saha",):/' >build.py
grep -Fxq 'for name in ("saha",):' build.py
sha256sum ../ionstudy/saha.cpp saha.cpp include/saha.hpp saha_data.hpp helmholtz_eos.o sedov.o >build.log
python3 build.py
sha256sum saha.o sedov >>build.log

# Recheck the rejected trial directly before advancing either solver.
helm=../helmholtz
if [[ ! -d "$helm/include" ]]; then helm=../build/_deps/helmholtz-src; fi
g++ -std=c++23 -ffp-contract=off -O1 -Iinclude -I"$helm/include" "$here/carbon.cpp" \
    saha.o ../build/_deps/helmholtz-build/libhelmholtz.a -o carbon
echo '12769.298062263177 0.00010556807828804012' | ./carbon >probe.txt
