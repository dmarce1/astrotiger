#!/usr/bin/env bash
# Run named three-closure benchmarks in an isolated output directory.
set -eu
cd "$(dirname "$0")/.."
if [[ -n "${ASTROTIGER_RESULTS:-}" ]]; then
    mkdir -p "$ASTROTIGER_RESULTS"
    cd "$ASTROTIGER_RESULTS"
fi
mkdir -p profiles logs
: "${ASTROTIGER:?Set ASTROTIGER to the absolute path of the Release executable.}"
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
run() {
    id="$1"
    shift
    name="$id"
    if [[ "$id" == marshak_m1 ]]; then name=marshak; fi
    tmp=$(mktemp -d "$PWD/profiles/tmp.XXXXXXXX")
    log="$PWD/logs/$id.log"
    echo "$(date -Iseconds) $id"
    (
      cd "$tmp"
      echo "astrotiger --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind --run.problem=$id --radiation.clightRsla=1 $*"
      "$ASTROTIGER" --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind --run.problem="$id" --radiation.clightRsla=1 "$@"
    ) >"$log" 2>&1 || { tail -20 "$log"; exit 1; }
    test -s "$tmp/$name.csv" || { ls -al "$tmp"; tail -5 "$log"; exit 1; }
    mv "$tmp/$name.csv" "profiles/$id.csv"
    rmdir "$tmp"
    tail -3 "$log"
}
if [[ $# = 0 ]]; then
    for family in gaussian_diffusion streaming_front streaming_wave equilibrium_sphere marshak ensman_heating ensman_cooling radiating_blast supercritical_shock subcritical_shock gaussian_pulse radiation; do
        for m in m1 m2 m3; do set -- "$@" "${family}_$m"; done
    done
fi
for id in "$@"; do
    case "$id" in
       radiation_m*) run "$id" --grid.order=1 ;;
       *) run "$id" ;;
    esac
done
# M1 is fixed at first order. Keep the two additional default-order runs separate.
if [[ " $* " == *" radiation_m2 "* || " $* " == *" radiation_m3 "* ]]; then
    mkdir -p defaults
    for id in "$@"; do
        if [[ "$id" == radiation_m[23] ]]; then
            (cd defaults; "$ASTROTIGER" --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind \
                --run.problem="$id" --radiation.clightRsla=1 > "$id.log" 2>&1)
        fi
    done
fi
