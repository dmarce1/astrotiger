#!/bin/bash
set -eu
build=$(realpath "$1")
project=${3:-octoII}
work=$(realpath -m "$2")
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for rank in 1 2 3; do
  for order in 1 2 3 4; do
    if [ "$rank" = 1 ] && [ "$order" != 1 ]; then continue; fi
    for ratio in 1 4; do
      dir="$work/exchange/m${rank}_s${order}_R${ratio}"
      mkdir -p "$dir"
      (
        cd "$dir"
        "$build/$project" --hpx:threads=1 --hpx:use-process-mask --run.problem="radiation_m$rank" \
          --grid.order="$order" --radiation.clightRsla="$ratio" >run.log 2>&1
      )
    done
  done
done
