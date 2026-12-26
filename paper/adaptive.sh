#!/usr/bin/env bash
# Full-period Alfvén waves on mixed meshes.
set -euo pipefail
wave() {
    "$1" --hpx:threads=1 --hpx:use-process-mask --output.enabled=false \
        --hydro.mhdSolver=hlld --amr.levels=1 "${@:2}"
}
for cleaning in ct glm; do
    wave "$1" --run.problem=alfven_wave --grid.cellsPerAxis=16 \
        --amr.regridInterval=4 --hydro.mhdCleaning="$cleaning"
done
wave "$1" --run.problem=alfven_wave_3d --grid.cellsPerAxis=8 \
    --amr.layout=octree --amr.blockSize=4 --hydro.mhdCleaning=ct
