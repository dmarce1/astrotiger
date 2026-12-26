#!/usr/bin/env bash
# Full-period Alfvén waves, matching the regrid interval in fine steps.
set -euo pipefail
exe=$(realpath "$1")
wave() {
    "$exe" --hpx:threads=1 --hpx:use-process-mask --output.enabled=false \
        --hydro.mhdSolver=hlld --amr.levels=1 --amr.subcycle="$subcycle" "$@"
}
for subcycle in false true; do
    interval=4
    if [[ "$subcycle" == true ]]; then interval=2; fi
    for cleaning in ct glm; do
        wave --run.problem=alfven_wave --grid.cellsPerAxis=16 \
            --amr.regridInterval="$interval" --hydro.mhdCleaning="$cleaning"
    done
    wave --run.problem=alfven_wave_3d --grid.cellsPerAxis=8 --amr.layout=octree \
        --amr.blockSize=4 --amr.regridInterval="$interval" --hydro.mhdCleaning=ct
    for size in 16 8; do
        name=alfven_wave
        if [[ "$size" == 8 ]]; then name=alfven_wave_3d; fi
        wave --run.problem="$name" --grid.cellsPerAxis="$size" --amr.layout=patch \
            --amr.regridInterval=0 --hydro.mhdCleaning=ct
    done
done
