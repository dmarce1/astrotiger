#!/usr/bin/env bash
# Run only inside the owner's reservation, with site environment already loaded.
set -euo pipefail
plan=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 APEX_DISABLE=1 HPX_NUM_THREADS=1
unset OCTOII_CUDA HPX_COMMANDLINE_OPTIONS
check_id() { [[ $1 =~ ^[a-zA-Z0-9_]+$ ]] || { echo "Bad revision ID $1" >&2; exit 2; }; }
if [[ -n ${SLURM_JOB_ID:-} ]]; then
    export CPLUS_INCLUDE_PATH="$BOOST_ROOT/include${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
fi
case "${1:-}" in
build)
    [[ $# == 3 ]]
    check_id "$2"
    [[ -f "$3/src/cuda_hydro.cu" ]]
    src=$(cd "$3" && pwd)
    dir="$PWD/build/$2"
    # Use the same architecture and CUDA host compiler for all snapshots.
    if [[ -n ${SLURM_JOB_ID:-} ]]; then
        sm=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | sed -n '1s/\.//p')
        [[ $sm =~ ^[0-9]{2,3}$ ]]
        flags=(-DCMAKE_CUDA_ARCHITECTURES="$sm" -DCMAKE_CUDA_HOST_COMPILER="$CXX"
            -DCMAKE_CUDA_COMPILER="$CUDACXX" -DHPX_DIR="$HPX_DIR" -DHDF5_ROOT="$HDF5_ROOT"
            -DSILO_INCLUDE_DIR="$CT_AB_SILO_ROOT/include" -DSILO_LIBRARY="$CT_AB_SILO_ROOT/lib/libsiloh5.so")
    else
        flags=(-DCMAKE_CUDA_ARCHITECTURES=61 -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-8
            -DHPX_DIR="${HPX_DIR:-$HOME/workspace/octoII_old/.deps/hpx-install/lib/cmake/HPX}")
    fi
    cmake -S "$plan" -B "$dir" -DROOT="$src" -DCMAKE_BUILD_TYPE=Release "${flags[@]}"
    cmake --build "$dir" --parallel "${JOBS:-1}"
    ;;
measure)
    [[ $# == 5 ]]
    cpu=$2
    refs=("$3" "$4" "$5")
    for id in "${refs[@]}"; do check_id "$id"; done
    [[ $3 != "$4" && $3 != "$5" && $4 != "$5" && $cpu =~ ^[0-9]+$ ]]
    out="$PWD/results/$(hostname)-$(date +%Y%m%dT%H%M%S)-$$"
    mkdir -p "$out"
    echo "$out"
    printf '%s\n' "${refs[@]}" >"$out/revisions"
    nvidia-smi --query-gpu=name,compute_cap,driver_version,memory.total --format=csv >"$out/gpu.txt"
    lscpu >"$out/cpu.txt"
    taskset -pc "$cpu" "$$"
    order=("${refs[@]}")
    if [[ ${REVERSE:-0} == 1 ]]; then order=("$5" "$4" "$3"); fi
    for id in "${order[@]}"; do
        "$PWD/build/$id/probe" check > /dev/null 2>"$out/$id.probe" ||
            { tail -20 "$out/$id.probe"; exit 1; }
    done
    for id in "${order[@]}"; do
        echo "$id $(date -Is)" >>"$out/order"
        timer=()
        if [[ -x /usr/bin/time ]]; then timer=(/usr/bin/time -f 'max_rss_KiB=%M'); fi
        "${timer[@]}" "$PWD/build/$id/timing" multi >"$out/$id.csv" 2>"$out/$id.log" ||
            { tail -20 "$out/$id.log"; exit 1; }
    done
    python3 "$plan/compare.py" "$out"
    ;;
*)
    echo 'Usage: bash run.sh build ID SOURCE | measure CPU DE832A8_ID PARENT_ID CANDIDATE_ID' >&2
    exit 2
    ;;
esac
