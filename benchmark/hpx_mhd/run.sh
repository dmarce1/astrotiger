#!/bin/bash
# Run in an isolated benchmark source copy under the assigned CPU masks.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 APEX_DISABLE=1
unset ASTROTIGER_CUDA ASTROTIGER_TIME_PROBLEM MHD_ACCOUNT
: "${HPX_LAUNCH:?set an HPX launcher accepting the executable as its next argument}"
: "${SITES:?set the locality count}"
mode=${1:-check}
study=benchmark/hpx_mhd
common=(--launcher "$HPX_LAUNCH" --localities "$SITES" --distributed-threads "${THREADS:-1}")
case "$mode" in
  check)
    read -ra launcher <<< "$HPX_LAUNCH"
    "${launcher[@]}" "$(realpath ../build/faults)" --hpx:threads="${THREADS:-1}" \
      --hpx:use-process-mask --hpx:localities="$SITES" --hpx:ini=hpx.parcel.mpi.enable=1
    python3 "$study"/compare.py ../build "${common[@]}" --memory
    python3 "$study"/compare.py ../build "${common[@]}"
    ;;
  time)
    python3 "$study"/compare.py ../build "${common[@]}" --time --repeats "${REPEATS:-12}"
    ;;
  *) exit 2 ;;
esac
