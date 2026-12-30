#!/bin/bash
# The caller supplies the site environment inside an allocated CPU job.
set -euo pipefail
build=${1:?build}
out=${2:?measurements directory}
mode=${3:?check, profile, screen, refine or confirm}
mkdir -p "$out"
export MG_TUNE=3 MG_COLOR=0 MG_ALL=0 MG_HISTORY=0 MG_NODES=4
run() {
    local tag=$1 exe=$2
    export MG_WIDTH=$3 MG_SITES=$4 MG_WORKERS=$5 MG_PER=$6 MG_ISO=${7:-$6}
    local peers=$((MG_SITES/MG_NODES)) stem="$out/$tag"
    test ! -e "$stem.csv"
    printf '%s\n' "$exe $MG_NODES $MG_SITES $MG_WORKERS $MG_WIDTH $MG_COLOR $MG_ALL $MG_HISTORY" \
        "$MG_PER" "$MG_ISO" > "$stem.spec"
    echo "$tag $exe $MG_WIDTH $MG_SITES x $MG_WORKERS $(date -Iseconds)"
    timeout -k 5s 240s "${MPIEXEC_EXECUTABLE:-mpiexec}" -n "$MG_SITES" \
        --map-by "ppr:$peers:node:PE=$MG_WORKERS" --rank-by slot --bind-to core \
        "$build/$exe" --hpx:threads="$MG_WORKERS" --hpx:use-process-mask \
        --hpx:localities="$MG_SITES" --hpx:ini=hpx.parcel.mpi.enable=1 \
        --hpx:ini=hpx.parcel.bootstrap=mpi > "$stem.csv" 2> "$stem.err" ||
        { tail -10 "$stem.err"; exit 1; }
    grep -q '^QB_VERIFIED$' "$stem.csv"
    echo "done $tag"
}
case "$mode" in
check)
    export MG_NODES=1
    for shape in "64 3 2" "128 4 4"; do
        read -r n p t <<< "$shape"
        run "plain$n" plain "$n" "$p" "$t" "old now fft4"
        trials="now old seed extra tail v12 v21 short w110-120-115-103-100-9"
        export MG_COLOR=0
        run "proof$n" probe "$n" "$p" "$t" "$trials traceOld traceNow"
        run "debug$n" debug "$n" "$p" "$t" "$trials"
        export MG_COLOR=1
        run "color$n" probe "$n" "$p" "$t" "$trials"
        export MG_COLOR=0
    done
    ;;
profile)
    for pass in f r; do
        order="32x1 32x4 64x4 128x2"
        exe="plain probe"
        plain="old now fft4"
        timed="now traceNow traceOld old"
        if test "$pass" = r; then
            order="128x2 64x4 32x4 32x1"
            exe="probe plain"
            plain="fft4 now old"
            timed="old traceOld traceNow now"
        fi
        for pair in $order; do
            p=${pair%x*}
            t=${pair#*x}
            for solver in $exe; do
                methods=$plain
                if test "$solver" = probe; then methods=$timed; fi
                run "$pass${pair}_$solver" "$solver" 256 "$p" "$t" "$methods"
            done
        done
    done
    ;;
screen)
    export MG_HISTORY=1
    general="now seed extra short tail v12 v21 late serial thick cut32 r7 r5"
    for n in 256 128; do
        run "choices$n" probe "$n" "$((n/4))" 4 "$general repeat"
    done
    for bc in per iso; do
        beta=110
        if test "$bc" = iso; then beta=100; fi
        list="now"
        for w in 110-120-115 120-110-115 105-120-115 120-105-115 115-115-110 115-115-120 115-115-125 110-110-120 120-120-115; do
            list+=" w$w-$beta-100-9"
        done
        for w in 97 101 102 103 104 105 107 109; do
            list+=" w115-115-115-$w-100-9"
        done
        for w in 95 102 105 108; do
            list+=" w115-115-115-$beta-$w-9"
        done
        if test "$bc" = per; then per="$list"; else iso="$list"; fi
    done
    run tune probe 256 64 4 "$per repeat" "$iso repeat"
    ;;
refine)
    # Search combinations of the best single-factor changes. Selection
    # uses only the diagonal wave and centered sphere, on the larger mesh.
    per="now"
    iso="now"
    for ab in 100-118 103-119 105-120 108-119 110-110 110-120 115-115 119-104; do
        for c in 115 120 124; do
            for d in 105-100 107-100 109-100 110-97; do per+=" w$ab-$c-$d-9"; done
            for d in 99-102 100-100 100-103 101-105; do iso+=" w$ab-$c-$d-9"; done
        done
    done
    run refine probe 256 64 4 "$per repeat" "$iso repeat"
    ;;
confirm)
    export MG_ALL=1
    for pass in f r; do
        per_list="now ${PER_TEST:?} r7 r5"
        iso_list="now ${ISO_TEST:?} r7 r5"
        order="256 128"
        if test "$pass" = r; then
            order="128 256"
            per_list="r5 r7 $PER_TEST now"
            iso_list="r5 r7 $ISO_TEST now"
        fi
        for n in $order; do
            p=$((n/4))
            if test "$pass" = f; then run "ref$n" plain "$n" "$p" 4 "now fft4"; fi
            run "verify$pass$n" probe "$n" "$p" 4 "$per_list" "$iso_list"
        done
    done
    ;;
*) exit 2 ;;
esac
echo "PASS $mode"
