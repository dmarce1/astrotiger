#!/bin/bash
# Use the two optimized executables and one with assertions enabled.
set -euo pipefail
build=${1:?build directory}
out=${2:?output directory}
mkdir -p "$out"
export MG_NODES=1 MG_TUNE=3 MG_REVERSE=0 MG_SINGLE=0
launch() {
    local exe=$1 path="$out/$MG_WIDTH-$1"
    timeout -k 5s 240s "${MPIEXEC_EXECUTABLE:-mpiexec}" -n "$MG_SITES" \
        --map-by "ppr:$MG_SITES:node:PE=$MG_WORKERS" --rank-by slot --bind-to core \
        "$build/$exe" --hpx:threads="$MG_WORKERS" --hpx:use-process-mask \
        --hpx:localities="$MG_SITES" --hpx:ini=hpx.parcel.mpi.enable=1 \
        --hpx:ini=hpx.parcel.bootstrap=mpi > "$path.csv" 2> "$path.err" ||
        { tail "$path.err"; exit 1; }
}
for shape in '5 2 8' '3 2 64' '4 4 128' '4 4 256'; do
    read -r MG_SITES MG_WORKERS MG_WIDTH <<< "$shape"
    export MG_SITES MG_WORKERS MG_WIDTH
    if test "$MG_WIDTH" -le 64; then
        launch regression
        grep -q WEIGHTED_PRESET_OK "$out/$MG_WIDTH-regression.csv"
    else
        export MG_SINGLE=1
    fi
    for exe in original weighted check_weighted; do
        export MG_ROLE=3
        if test "$exe" = original; then export MG_ROLE=0; fi
        launch "$exe"
        grep -q QB_VERIFIED "$out/$MG_WIDTH-$exe.csv"
    done
    awk -F, '$1=="QB" {
        split($6,label,"_")
        if(label[2]=="fft4") next
        control=(label[2]=="control" || label[2]=="prime" || label[2]=="original")
        key=label[1] control
        sig=$17":"$18":"$19":"$20":"$23
        if(key in hash && hash[key]!=sig) {print "MISMATCH",$4,$6,sig,hash[key];exit 3}
        hash[key]=sig
        count++
    } END{print "MATCH CHECKS",count}' "$out/$MG_WIDTH-"*.csv
done
echo PROOF_OK
