# Bernstein minima in the CUDA DG limiter

## Question

Can a single warp reduce the Bernstein bounds faster without changing the
limiter's decisions? The serial kernel stages the controls in shared memory,
synchronizes the block, then folds each minimum from the left on thread zero.
There are nine controls in two dimensions and 27 in three. Relativistic
hydrodynamics reduces one scalar factor. Euler reduces three bounds.

[OctoTiger's CUDA flux kernel](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f/src/unitiger/hydro_impl/flux_cuda_kernel.cpp#L179-L222)
halves the set of candidates at each step and carries an extremum's index.
[CosmicTiger](https://github.com/dmarce1/cosmictiger/blob/52e94b5cb/src/core/flops.cu#L38-L50)
uses warp shuffles to exchange register values.
[NVIDIA's warp primitives guide](https://developer.nvidia.com/blog/using-cuda-warp-level-primitives/)
and the [CUDA programming guide](https://docs.nvidia.com/cuda/archive/12.6.3/cuda-c-programming-guide/index.html#warp-shuffle-functions)
require every named, live lane to execute the same collective and each read to
name a participating lane. I found no direct published test for this limiter.

The experiment uses a compile-time mask for lanes 0–8 or 0–26. Each
participating lane reads the next run of controls at offsets 1, 2, 4, 8
and, in 3D, 16. A lane with no partner reads itself. Only lane zero
consumes the final result. This avoids introducing an infinity when all
controls are NaN. Increasing offsets keep adjacent controls in their original
left-to-right order. An earlier decreasing-offset tree gave different NaN
payloads in 153 of 2,142 comparisons on the P400 and was discarded.
The payload observation applies to the tested toolchain and GPU.
See also the [PTX floating-point minimum rules](https://docs.nvidia.com/cuda/archive/12.6.3/parallel-thread-execution/index.html#floating-point-instructions-min).

## Results on MrCharlie, 2026-12-27

Both variants used the same solver host objects at `d658cd9`.
The serial header matches the review baseline `bebcd17`. The two header
SHA-256 sums are recorded below. The measurement used the Quadro P400
(sm_61), CUDA 12.0, driver 580.196.07, GCC 13.3 for C++23 and GCC 8 as
nvcc's host compiler. CPU 10 was pinned, its sibling 34 was reserved
and the GPU and machine timing locks were held. Preflight showed three
consecutive seconds of 100% node idle, both logical CPUs idle and zero
GPU utilization with no active compute clients before each pair.

[Paired medians](pairs.csv) include 660 kernel samples and 920 solver
wall samples summarized over two complete pairs. The first pair ran
serial then warp. A second pair did not fit the original allocation,
so its incomplete samples were discarded. The reverse pair ran in a
separate exclusive window on the same core and GPU with unchanged
binaries. The table gives serial time divided by warp time.

| Scope | Serial first | Warp first | Median across cases | Faster by paired median | Faster in both orders |
|---|---:|---:|---:|---:|---:|
| Native 2D | 1.01683 | 1.00832 | 1.01335 | 9/9 | 9/9 |
| Native 3D | 1.03411 | 1.02459 | 1.02924 | 6/6 | 6/6 |
| Solver 2D | 1.00946 | 0.99994 | 1.00470 | 23/24 | 12/24 |
| Solver 3D | 1.01170 | 1.00353 | 1.00777 | 6/6 | 4/6 |

The kernel improved in every case in both orders. The order effect
matters in the wall results, especially for ADER. The median speedups
for 2D and 3D ADER were 1.00298 and 1.00241, with reverse-order
medians of 0.99879 and 0.99762. SSPRK3 medians were 1.00746 and
1.01280, with both orders faster in 14 of 15 cases. The only paired
wall regression was 2D uniform ADER at 64 cells (0.99963).
Two order-balanced pairs provide limited precision for small differences.
The basis for retaining the change is the consistent native result,
lower shared memory, and the representative SSPRK3 gains. These
measurements do not establish a wall improvement for every workload.

### Resource use and checks

| Kernel | Registers/thread | Local bytes/thread | Shared bytes/block, serial | Shared bytes/block, warp |
|---|---:|---:|---:|---:|
| 2D relativistic | 56 | 0 | 608 | 392 |
| 2D Euler | 128 | 120 | 784 | 568 |
| 3D Euler | 168 | 144 | 1704 | 1056 |

The register and thread-local counts were unchanged. The compiler reported
zero spill stores and loads in each variant. For one evaluation of each
of the 30 solver cases, both implementations recorded 291 uploads
(25,576,368 bytes), 184 downloads (50,254,432 bytes), 352 device copies
(36,311,136 bytes), 366 allocations and 2,794 launches. The maximum
additional live device allocation in the probes was 9,616,044 bytes.
The copy counts and error columns match per case.

On the measured revision, 29 tests passed per variant. The same header
comparison on `052b7dd` with the hydro split passed 42 tests per variant.
All 2,142 edge comparisons matched. The 15 direct kernel streams
(8,185,404 bytes) and the 30 solver streams (9,592,476 bytes) were
bitwise identical across the two headers. Maximum scaled solver error
against the CPU reference was 2.000163273e-15. Compute Sanitizer found
no synchronization or memory errors and no shared-memory hazards.

The untimed integration check on `9f05079` applied the current strict
floating-point flags to both variants. Each passed 46 tests across hydro,
limiter, residency and species. The 2,142 edge checks matched again.
The serial and warp streams matched byte for byte on this revision, as did
the allocation, launch and copy probes. The native stream retained its
earlier hash. The solver stream changed across revisions for both headers.
Its maximum scaled error against the current CPU reference was
2.000380113e-15. The sanitizer checks were clean again, with the same
registers, local storage, shared memory and zero spills. The timing table
above describes only `d658cd9`.

```text
serial 50550c77a042577f27e46400b265298edaf9a404783c25b23e2191283d68cb4b
warp   d4d108d71b3d20d6c869091a160a36c8db2ea5890f2e55bf074afce1d31f5f32
```

## Reproduction

Use a private export of the tested OctoII source. The commands pin the
benchmark and warp header to `7f36bea4` for the historical comparison.
Current Euler kernels use moment limiting on both uniform and patch meshes.
The CMake target is separate from the production build.
The commands below assume Bash and the release dependencies used by
`benchmark/cuda_hydro`, including HPX, HDF5, Silo and CUDA.
Choose the CUDA host compiler and architecture appropriate to the device.

```sh
base=d658cd9c789f22ed4dcc76911a574cf5aa3d2ad1
export TMPDIR=/var/tmp
study=$(mktemp -d "$TMPDIR/limiter-study.XXXXXXXX")
git archive "$base" include src tests benchmark/cuda_hydro | tar -C "$study" -xf -
git archive 7f36bea4 benchmark/cuda_limiter | tar -C "$study" -xf -
git show 7f36bea4:src/cuda_hydro_limiter.cuh > "$study/warp.cuh"
cd "$study"
cp src/cuda_hydro_limiter.cuh serial.cuh
cp warp.cuh src/cuda_hydro_limiter.cuh
cmake -S benchmark/cuda_limiter -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_ARCHITECTURES=61 -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-8 \
  -DHPX_DIR="$HPX_DIR" -DGTEST_ROOT_SRC="$GTEST_ROOT_SRC" \
  -DSERIAL_HEADER="$PWD/serial.cuh"
cmake --build build --parallel 2
cd build
taskset -c "$cpu" bash ../benchmark/cuda_limiter/run.sh check
# Run only on an idle host and GPU in a separate timing window.
taskset -c "$cpu" bash ../benchmark/cuda_limiter/run.sh time 2
python3 ../benchmark/cuda_limiter/summarize.py >pairs.csv
```

Set `cpu` to one reserved hardware thread, `HPX_DIR` to the HPX package
directory and `GTEST_ROOT_SRC` to the GoogleTest source tree or omit the
latter option with an installed GoogleTest package. The probe instruments
CUDA allocation, launch and copy calls. Timing executables carry no probe.
The two variants share all solver host objects. Device code uses CUDA C++17
and `--fmad=false`. HPX uses one worker bound to the process mask.

To check the integrated sources, use `base=9f05079` and stop after
`run.sh check`. This version of the source also picks up
the strict floating-point flags, the extra chemistry dependencies and the
species and residency tests. In either case, start from a clean export.
The original post-split check used `052b7dd` and the seven split paths from
`14ddddf`. Test and timing windows were separate.
Run the CUDA synchronization checker on `edges` and `native_warp` and the
memory and race checkers on `native_warp` separately from any timings.

## Coverage

* Each of 14 edge inputs is tested with the exceptional value at each
  control position. The nine-control test uses blocks of 9, 24, 30, 32 and
  64 threads. The 27-control test uses 27, 32, 60 and 64. These include
  partially populated warps, spare lanes, all-NaN and mixed-NaN inputs,
  infinities, signed zeros and adjacent representable values near both
  positivity thresholds.
* The isolated production kernel runs 64, 512 and 4,096 cells for Euler
  characteristic and patch moments in 2D and 3D plus 2D relativistic
  component limiting. Compare all modes, pressure outputs, loss records
  and status words. CUDA events measure 11 rounds per case, each over
  32,768 cell updates with immutable inputs.
* The whole solver uses the 24 original 2D cases, including uniform HLLC
  and mixed AMR with synchronized and subcycled steps, plus six 3D
  rotating octree cases at 4³, 8³ and 16³. The two integrators are
  SSPRK3 and ADER. The 3D driver checks the number of on-device limits
  and compares all four-step modal endpoints against the CPU path.
  Wall measurements include the data movement and limiter work within
  the solver steps. They exclude construction of the initial grid. Discard one
  warmup from each path, then alternate CPU and GPU ordering for five or
  nine rounds.
* Each timing pair reverses the previous pair's variant order. Summarize
  the rounds for each case by their median, then divide the serial median
  by the warp median. A ratio greater than one favors the warp method.
  Report the median of paired ratios per case, then the median across
  cases within each dimension. Case counts weight each size equally.
