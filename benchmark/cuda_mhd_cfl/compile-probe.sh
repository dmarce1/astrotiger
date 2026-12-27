set -euo pipefail
# This source-only archive omits the top-level CMakeLists.txt.
prefix=$(sed -nE 's/.*getenv\("([[:alnum:]_]+)_CUDA"\).*/\1/p' before/src/cuda_backend.cu)
: "${prefix:?Missing CUDA selector in archived cuda_backend.cu}"
for d in before after; do
    sed '/^    __host__ __device__ constexpr int seamSize/,$d' "$d/src/cuda_mhd.cu" | sed '$d' > "$d/probe_kernel.cuh"
    echo '} }' >> "$d/probe_kernel.cuh"
    (
        flags=()
        if [[ $d == after && -n ${GUARDED_SOURCE:-} ]]; then
            flags=(-DGUARDED_CFL -DSM86_PATH=1)
        elif [[ $d == before && ${BASELINE_SM80_ONLY:-0} == 1 ]]; then
            flags=(-DGUARDED_CFL -DSM86_PATH=0)
        fi
        "${CUDACXX:-nvcc}" "${flags[@]}" -std=c++17 -arch=sm_${SM:-61} -O3 -I"$d" -Ibefore/include -Ibefore/src "-D${prefix}_CUDA" -c probe.cu -o "$d/probe.o"
        "${CUDACXX:-nvcc}" "$d/probe.o" "$d/mhd.o" backend.o host.o serial.o wave_steps.o -o "$d/probe"
    ) >"$d/probe-build.log" 2>&1 &
    if [[ $d == before ]]; then base=$!; else candidate=$!; fi
done
wait "$base" || { tail -25 before/probe-build.log; exit 1; }
wait "$candidate" || { tail -25 after/probe-build.log; exit 1; }
