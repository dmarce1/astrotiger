# Resident Euler CFL reduction on MrCharlie

## Decision on the Quadro P400

Keep the existing CFL reduction. Although the trial writes fewer partials,
it won only 9 of 40 rate comparisons, including 2 of 24 for grids of
4,096 cells or more. Its paired median time for the 65,536-cell
synchronized rate increased by 0.22%. For complete RK and ADER cycles
the absolute paired median changes were below 0.06%. These four pairs
per case do not establish a reliable end-to-end speedup. The trial is
preserved in [bounded.patch](bounded.patch).

## Timings

The run on MrCharlie used an exclusive P400 and a **shared CPU host**.
The worker was pinned to CPU 9 with sibling 33 reserved. In a one-second
preflight, the CPU host was 62.88% busy, the two siblings were 96.97% and
96.00% idle, and the GPU showed zero utilization and no compute processes.
The one-minute host load average was 30.87 before and 30.94 after.
The GPU reported 32 °C and 139 MHz before, 38 °C and 1,252 MHz after.
Clocks were not fixed. Results apply to this configuration.

The [raw records](pairs.csv) contain four pairs in control-first,
trial-first, control-first, trial-first order. Each rate measurement
uses one untimed warm-up call followed by the listed number of timed calls.
Each full-cycle measurement times a two-cycle batch after a two-cycle
warm-up. Times below are medians in microseconds per call or per cycle.
The ratio is the median of the four paired control times divided by their
corresponding trial times. Values above one favor the trial. A win
means a shorter trial time in one pair.

| Operation | Cells | Schedule | Control µs | Trial µs | Ratio | Wins |
|---|---:|---|---:|---:|---:|---:|
| CFL | 216 | synchronized | 306.481 | 306.774 | 0.9991 | 2/4 |
| CFL | 216 | subcycled | 307.507 | 307.126 | 1.0015 | 3/4 |
| CFL | 1296 | synchronized | 1727.104 | 1734.662 | 0.9956 | 1/4 |
| CFL | 1296 | subcycled | 1730.951 | 1734.808 | 0.9980 | 1/4 |
| CFL | 4096 | synchronized | 5411.438 | 5430.266 | 0.9966 | 0/4 |
| CFL | 4096 | subcycled | 5421.131 | 5429.035 | 0.9985 | 0/4 |
| CFL | 32771 | synchronized | 43107.173 | 43209.138 | 0.9977 | 0/4 |
| CFL | 32771 | subcycled | 43195.918 | 43211.872 | 0.9997 | 0/4 |
| CFL | 65536 | synchronized | 86192.776 | 86390.625 | 0.9978 | 0/4 |
| CFL | 65536 | subcycled | 86368.859 | 86365.163 | 1.0001 | 2/4 |
| RK | 1296 | synchronized | 86861.157 | 86909.204 | 0.9996 | 1/4 |
| ADER | 1296 | synchronized | 177537.087 | 177569.930 | 1.0004 | 3/4 |
| RK | 1296 | subcycled | 307064.836 | 307032.969 | 1.0004 | 4/4 |
| ADER | 1296 | subcycled | 617008.603 | 616718.666 | 1.0005 | 4/4 |

## Method

[Castro 26.10](https://github.com/AMReX-Astro/Castro/blob/371ba40de0ef71963fa8f185d45c7d54e84ec041/Source/hydro/Castro_hydro.cpp#L208-L253)
recovers one sound speed per zone before evaluating directional Courant numbers.
[AMReX 26.10](https://github.com/AMReX-Codes/amrex/blob/015c14b65715b277fbc54706ebe7455b196d2254/Src/Base/AMReX_Reduce.H#L676-L725)
limits the number of blocks and accumulates a tuple in a grid-stride loop.
[A final block](https://github.com/AMReX-Codes/amrex/blob/015c14b65715b277fbc54706ebe7455b196d2254/Src/Base/AMReX_Reduce.H#L911-L925)
reduces the partials. See also [Zhang et al., §7.2](https://arxiv.org/pdf/2009.12009#page=8)
and [NVIDIA's two-pass reduction](https://developer.nvidia.com/blog/faster-parallel-reductions-kepler/).

The existing kernel already shares sound speed across axes. In the trial each
block visits cells at the grid stride, still assigning one thread to each of
the 64 Lobatto nodes. Thread zero updates three maxima after scaling each
cell by its own spacing and number of substeps. The second pass still sums
three independent directional maxima. The block limit of 1,024 follows the
existing resident field reduction. The load barrier protects the previous
read of the high warp's result. The second barrier completes all reads of
the shared state before loading another cell.

## Correctness

The control uses the seven CUDA split files at `14ddddf` in a strict
`4957edb` CUDA build. The host client was built once with GCC 13 at -O1.
Both device objects used sm_61, -O3 and the project flags for strict
rounding. The trial differs only in the two CFL functions. The 4,978,352
output bytes compared equal, SHA256
`50222aeafe0a20c356dbce4b96c7e5dbaa50cd4988b7d27b111206d979e22096`.

- Twenty positive sizes span singleton, warp, block and grid boundaries,
  including ragged counts and a final cell beyond eight passes. Distinct
  winners on three levels give exactly 440 synchronized and 168 subcycled.
- Zero, negative and NaN thermodynamic means and nonfinite momenta are
  rejected. Excluding the last cell succeeds. Both control and trial
  accept positive infinity in density, energy or entropy when all recovered
  speeds remain finite. The production kernel now requires finite, positive
  means. The [CUDA hydro regression](../../tests/test_cuda_hydro.cpp) covers
  both schedules. The benchmark retains the original control and trial.
- Nonconstant modes exercise both warps and the entropy pressure switch.
  The client checks one eight-byte download and zero uploads per rate call.
- RK and ADER both take four full cycles on a three-level hierarchy under
  each schedule. The comparison covers the two batch clocks, binding energies and
  every published modal coefficient.

## Cost

The face workspace is reused. There is no reduction in allocated device
capacity and no change in HPX messages or bytes. A partial contains three
doubles. The first pass writes and the second reads 48 bytes in total per
partial, excluding the common final scalar store. At 65,536 cells the
requested partial payload falls from 3,145,728 to 49,152 bytes. These counts describe source-level
requests. Actual DRAM traffic was not measured.

The first kernel used 48 registers per thread in the control and 60 in
the trial. The compiler reported
504 bytes of shared memory per block in both cases, and zero spills.
Static disassembly counts including padding were 864 and 876 in the first
kernel and 384 in the unchanged final kernel. These counts describe code
size. They do not measure dynamic instruction counts.

## Reproduction

Use a CUDA Release build of `4957edb` with Unix Makefiles and the
`cuda_gravity_hpx` target built. Set `build` to its absolute build path.
The following commands create the control overlay in an empty working
directory using Git objects from `repo`. Set `bench` to the absolute path
of this benchmark directory. Both executables link the same host client
and the same remaining libraries. The executable's hydro object takes
precedence over the hydro member of the static archive.

```sh
mkdir control candidate
git -C "$repo" archive 4957edb include src | tar -x -C control
git -C "$repo" archive 14ddddf include/cuda_hydro.hpp \
    include/cuda_hydro_batch_layout.ipp include/cuda_hydro_batch_mixture.ipp \
    src/cuda_hydro.cu src/cuda_hydro_flux.cuh src/cuda_hydro_predictor.cuh \
    src/cuda_hydro_mortars.cuh | tar -x -C control
mkdir candidate/src
cp control/src/cuda_hydro.cu candidate/src/
patch -d candidate -p1 < "$bench/bounded.patch"
python3 "$bench/build.py" "$build" control candidate/src/cuda_hydro.cu
./base.exe >base.bin
./trial.exe >trial.bin
cmp base.bin trial.bin
```

With the CPU pair and GPU reserved for measurement, pin the worker to
one logical CPU and run the following Bash loop. It writes the same
format as the archived results. Each rate measurement includes the
synchronous scalar return. Cycle timings include publishing the endpoint.

```sh
echo 'pair,build,operation,cells,coarsest,repetitions,microseconds' >results.csv
for i in 1 2 3 4; do
    if ((i % 2)); then order='base trial'; else order='trial base'; fi
    for v in $order; do
        "./$v.exe" --time | sed "s/^/$i,$v,/" >>results.csv
    done
done
```
