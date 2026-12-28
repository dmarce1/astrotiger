#!/usr/bin/env bash
# One HPX locality per listed logical CPU. Use disjoint physical cores.
# The launcher starts processes. HPX owns communication and the parcelport.
set -euo pipefail
if (( $# < 2 )); then
    echo "Usage: $0 /path/to/gravity_scaling cpu0 [cpu1 ...]" >&2
    exit 2
fi
# MrCharlie gravity sweep, both boundary conditions. An explicit 0
# still requests one whole block per peer.
export HPXFFTW_STRIP_KIB=${HPXFFTW_STRIP_KIB-512}
program=$1
shift
export APEX_DISABLE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
app=("$program" --hpx:threads=1 --hpx:use-process-mask --hpx:localities="$#"
     --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi)
command=()
for cpu in "$@"; do
    if (( ${#command[@]} )); then command+=(:); fi
    command+=(-n 1 taskset -c "$cpu" "${app[@]}")
done
exec mpiexec --bind-to none "${command[@]}"
