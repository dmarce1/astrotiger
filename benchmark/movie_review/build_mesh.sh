#!/usr/bin/env bash
# Run at the root of the solver checkout, using its matched external build.
set -eu
tools=$(cd "$(dirname "$0")" && pwd)
work=${1:?Provide a private build directory}
: "${BUILD:?Set BUILD to the matching OctoII build tree}"
: "${HPX:?Set HPX to the HPX installation prefix}"
: "${MATHLIB:?Set MATHLIB to the mathlib checkout}"
mkdir -p "$work"
flags=(-O3 -DNDEBUG -std=c++23 -march=native -fno-fast-math -ffp-contract=off -pthread
       -DSTDEXEC_NO_CUDA_STD_ATOMIC -D_GLIBCXX_USE_TBB_PAR_BACKEND=0
       -Iinclude -Isrc -I"$MATHLIB/include" -isystem "$HPX/include" -isystem /usr/include/hdf5/serial)
case "${2:-}" in
    kh)
        # Optimize just the Newtonian RK 3D instance from the same sources.
        sed '/^template class HydroImpl</{ /<Hydro::RK, 3>;/!d; }' src/amr_hydro.cpp > "$work/rk3d.cpp"
        grep -Fqx 'template class HydroImpl<Hydro::RK, 3>;' "$work/rk3d.cpp"
        inputs=("$work/rk3d.cpp" "$tools/kh_amr.cpp" "$BUILD/CMakeFiles/octoII.dir/src/util.cpp.o")
        ;;
    mhd)
        # Resolve remaining orders referenced by the HPX action from the archive.
        sed '/^template class MHD</{ /<2, 2>;/!d; }' src/amr_mhd.cpp > "$work/mhd2.cpp"
        grep -Fqx 'template class MHD<2, 2>;' "$work/mhd2.cpp"
        inputs=("$work/mhd2.cpp" "$tools/mhd_amr.cpp" -lamr_mhd)
        ;;
    *) echo "Use build_mesh.sh DIRECTORY kh|mhd" >&2; exit 2 ;;
esac
g++ "${flags[@]}" -L"$BUILD" "${inputs[@]}" -lamr_parallel -lcosmology -lchemistry \
    -L"$HPX/lib" -Wl,-rpath,"$HPX/lib" -lhpx -lhpx_core -lhwloc -ldl -lrt \
    -L/usr/lib/x86_64-linux-gnu/hdf5/serial -lsiloh5 -lhdf5_cpp -lhdf5 -lstdc++exp -o "$work/${2}_amr"
