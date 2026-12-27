# Block vote in MHD stage validation on a Quadro P400

## Mechanism

[Octo-Tiger's monopole kernel](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f/src/monopole_interactions/legacy/monopole_cuda_kernel.cpp#L79-L86)
skips masked work and [CosmicTiger](https://github.com/dmarce1/cosmictiger/blob/52e94b5cb/src/core/flops.cu#L72-L92)
uses a warp vote to agree on a common path. AstroTiger's radiation kernel
also uses a block vote. Here one cell spans up to two warps, so only
agreement across the whole block permits returning early. The
[CUDA synchronization functions](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html)
provide a combined barrier and predicate reduction.

Each thread in `checkStage` computes a limiting factor, either one
or the lower endpoint of a 24-step bisection in [0,1]. After CT
projection, trial sampling, validation and any failure reports, the
candidate replaces the barrier following the factor store with
`__syncthreads_or(factor < 1.)`. When every factor is one, all
threads return together. This saves 8, 15 or 63 serial minima per
smooth cell in 2D P1, 2D P2 or 3D P2 respectively, and a second
barrier. If any node needs limiting, the existing shared minimum,
rescaling and validation run as before. An invalid mean or anchor
still sets the failure flag even when all factors are one.

## Correctness

The fixtures use the actual solver kernel and a serial host adapter.
Both binaries passed all 19 CUDA MHD tests. In 59 additional checks
we compared every output slot bit for bit with the expected state
and checked the rejection flag. These cover CT and GLM in both
dimensions, a smooth cell, a preexisting failure, an invalid mean
or CT anchor, retry with restored state, the first and last node
alone, competing factors in both orders, and a near-vacuum state
scaled by $2^{-600}$. Node 63 alone forces the limiting path in 3D.
Separate checks exercise coupled projection rows and the CT energy
correction. Compute Sanitizer reported no errors in synccheck,
memcheck or racecheck for the candidate's isolated checks.

## Measurements

The timing comparison uses `886be7f`. Its `src/cuda_mhd.cu` is
identical to the review baseline `bebcd17`. Only [the vote](vote.patch)
differs between the two builds. The C++23 host compiler was GCC 13.3
and the device compiler was NVCC 12.0 targeting SM 6.1 on MrCharlie.
The single-device process has no inter-locality traffic.

Each of 12 pairs alternates which executable runs first. Columns give
median times and the median of the 12 paired control/vote ratios. A win
means the vote took less time. CUDA events enclose each kernel call after
five warm-ups. Each sample averages 24 calls on 4,096 cells in 2D or
1,408 in 3D. The harness restores the packed inputs before starting
each event and verifies the intended cells were limited. These fixtures
use the normal basis on artificial states.

The [3D P2 Alfvén harness](../cuda_mhd_cfl/wave_steps.cpp) uses HLLD,
CT and RK with an 8³ base grid. It times three whole CFL advances
after one warm-up, including transfers and fine ticks. Ragged refinement
splits a corner box unevenly. Nested refinement uses two centered
levels. Each measurement checks that the GPU completed every step.
The comparison requires identical final timesteps, elapsed simulated
times, update counts, state fingerprints, divergence diagnostics and
host/device transfer counts and sizes.

| Stage check | Troubled cells | Control (µs) | Vote (µs) | Speedup | Wins |
|---|---|---:|---:|---:|---:|
| 2D P1 CT | None | 1578.01 | 1460.40 | 1.081× | 12/12 |
| 2D P1 GLM | None | 1089.77 | 972.02 | 1.121× | 12/12 |
| 2D P2 CT | None | 2225.62 | 1975.77 | 1.127× | 12/12 |
| 2D P2 GLM | None | 1453.20 | 1215.55 | 1.196× | 12/12 |
| 3D P2 CT | None | 4909.46 | 4499.01 | 1.092× | 12/12 |
| 3D P2 CT | 1 in 16 | 5561.77 | 5272.38 | 1.059× | 12/12 |
| 3D P2 CT | All | 13581.27 | 13592.87 | 1.000× | 7/12 |
| 3D P2 GLM | None | 1435.53 | 1110.00 | 1.293× | 12/12 |

The vote had no clear benefit when every cell needed rescaling. In that
case the separate time medians slightly favor the control. Compiler
resource counts were identical in both builds. For 2D P1, 2D P2 and
3D P2 respectively the kernel used 86, 88 and 90 registers per thread,
144, 200 and 584 shared bytes per block and 56 local bytes per thread.
Hardware instruction counts and DRAM traffic were not collected.

| 3D step | Clock | Control (ms) | Vote (ms) | Speedup | Wins |
|---|---|---:|---:|---:|---:|
| Uniform | Shared | 25.791 | 25.369 | 1.0162× | 12/12 |
| Nested | Shared | 75.080 | 73.775 | 1.0177× | 12/12 |
| Nested | Subcycled | 227.245 | 223.760 | 1.0154× | 12/12 |
| Ragged | Shared | 48.921 | 48.139 | 1.0169× | 12/12 |
| Ragged | Subcycled | 87.878 | 86.646 | 1.0139× | 12/12 |

The five final states had maximum absolute divergence coefficients
at most 2.23e-16 and normal jumps at most 1.00e-15. The mean per step
was one upload and two downloads for both builds. Device-bound and
host-bound byte counts were 794,624 and 794,664 on the uniform mesh,
2,185,216 and 2,185,256 on the nested mesh and 1,446,464 and 1,446,504
on the ragged mesh. Peak host RSS for the timing campaign was
138,760 KiB. The same CPU core (10) drove both versions with sibling
34 idle. No speedup is claimed for other GPUs or other integrators.

The block vote now lives in `src/cuda_mhd_stages.cuh` after a mechanical
source split. The patch and commands below target the measured revision.

## Reproduction

Use a fresh directory with the GPU reserved, set `REPO` to the absolute
repository path and `GTEST_SOURCE` to a GoogleTest source tree. Bind the
build to two available hardware threads and the test shell to one idle
physical core with its sibling idle.

~~~bash
set -eu
mkdir source
git -C "$REPO" archive 886be7f include src/amr_mhd.cpp src/cuda_backend.cu src/cuda_common.cuh 'src/cuda_mhd*' 'tests/test_cuda_mhd*.cpp' benchmark/amr_mhd_nested/serial.cpp benchmark/cuda_mhd_cfl/wave_steps.cpp | tar -xf - -C source
cp "$REPO"/benchmark/cuda_mhd_stage/{*.sh,*.cu,*.cuh,*.cpp,*.patch,*.py} .
export SM=61 CUDA_VISIBLE_DEVICES=0 GTEST_SOURCE
bash build.sh source
bash check.sh
for tool in synccheck memcheck racecheck; do
    compute-sanitizer --tool "$tool" --error-exitcode 99 ./vote/probe -1
done
PAIRS=12 CALLS=24 python3 timing.py
~~~

Use the sanitizer injection directory for the installed toolkit if
auto-discovery is unavailable. [Paired measurements](pairs.csv) report
microseconds per kernel launch or whole step.
