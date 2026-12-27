# Mixed-face MHD speed reduction on Pascal and Ampere GPUs

We retain direct maxima on the P400 and use a warp reduction for CFL
on compute capabilities 8.0 and [8.6](#sagan-rtx-3090). The [A100 follow-up](#a100-follow-up-and-device-selection)
includes production guard timings and the device selection rule.

## Original P400 experiment

The experimental warp reduction slowed all four CFL cases by about
1.4–2.1% in the paired
medians. The largest paired median change for a complete step was 0.11%.
The original unconditional patch remains here to reproduce this experiment.

## What changed

Octo-Tiger at `623bf699f` reduces wave speeds inside a block and then a
warp in [flux_cuda_kernel.cpp, lines 179–222](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f/src/unitiger/hydro_impl/flux_cuda_kernel.cpp#L179-L222).
AstroTiger needs only directional maxima, with no winning cell index.
We preserved unsigned comparison of the binary64 bit patterns. All lanes
reach [synchronized register shuffles](https://developer.nvidia.com/blog/using-cuda-warp-level-primitives/)
with zero for padding, excluded levels and rejected states. The 24-thread
2D P1 block uses three eight-lane groups. The other blocks have full warps.
Only leaders update global memory. A null speed pointer skips the reduction.
The existing failure flag and retry behavior are unchanged.

For 768 valid mixed subfaces in 3D the CFL pass has 12,288 nodes.
The source issues 36,864 atomic maxima before aggregation and 1,152
after. These counts describe the code, without hardware counter data.
No extra kernel, allocation, transfer or inter-locality operation is
needed. The timings show that fewer atomics alone do not predict
a faster kernel on this device.

[Marcello et al.](https://arxiv.org/abs/2101.08226) overlap communication
and computation with HPX. [Daiß et al.](https://arxiv.org/abs/2210.06438)
aggregate fine tasks to increase GPU utilization, and their
[HPX–SYCL work](https://arxiv.org/abs/2303.08058) uses completion events
to avoid blocking a worker. This single-device experiment leaves task
submission and synchronization unchanged, isolating aggregation within
a kernel. See also [NVIDIA's warp aggregation technique](https://developer.nvidia.com/blog/cuda-pro-tip-optimized-filtering-warp-aggregated-atomics/).

## Kernel time

Times are median microseconds per call from CUDA events, with five
warm-up calls and 48 measured calls per sample. The probe uses synthetic
packed states, basis coefficients and interpolation weights. Real
Alfvén steps are measured separately. The older column uses the
`de832a8` kernel body with the same fixture. That version predates the
level filter. The current column is `28c05ad`. Ratios are medians of
12 paired current/candidate times. A win means the candidate was faster.

| Dimension, polynomial, cleaning | Subfaces | Mode | Older µs | Current µs | Candidate µs | Ratio | Wins |
|---|---:|---|---:|---:|---:|---:|---:|
| 2D P1 CT | 769 | CFL | 69.60 | 69.30 | 70.76 | 0.9799 | 1 |
| 2D P2 GLM | 769 | CFL | 74.81 | 76.74 | 78.14 | 0.9822 | 1 |
| 3D P2 CT | 768 | CFL | 866.11 | 867.94 | 879.77 | 0.9864 | 1 |
| 3D P2 CT | 4097 | CFL | 4574.50 | 4580.92 | 4650.38 | 0.9850 | 0 |
| 2D P1 CT | 769 | Stage | 34.29 | 34.81 | 33.72 | 1.0302 | 12 |
| 2D P2 GLM | 769 | Stage | 39.58 | 40.67 | 40.63 | 1.0008 | 6 |
| 3D P2 CT | 768 | Stage | 693.02 | 693.18 | 693.15 | 0.9994 | 5 |
| 3D P2 CT | 4097 | Stage | 3658.70 | 3654.97 | 3658.36 | 0.9991 | 1 |

The stage path with a null speed pointer improved consistently only in
2D P1. Registers per thread there fell from 64 to 53. The 2D P2 and
3D P2 counts stayed at 52 and 70. CUDA function attributes gave the same
static shared bytes per block (1,728, 2,304 and 9,216 respectively)
and zero local bytes per thread for all versions.

## Whole 3D Alfvén steps

The full solver uses P2, HLLD, CT and RK on an 8³ base. Nested refinement
adds two centered levels. The ragged mesh refines a 3×4×5 periodic
corner and splits its fine patch unevenly. Each process runs one warm-up
and three measured CFL advances per layout. Wall time includes the speed
pass, transfers and all fine ticks, excluding setup and final diagnostics.
The uniform case has no mixed faces and serves as a control.

| Layout and clock | Mixed faces | Current ms | Candidate ms | Ratio | Wins | Bytes to GPU / from GPU per step |
|---|---:|---:|---:|---:|---:|---:|
| Uniform | 0 | 25.788 | 25.785 | 1.00102 | 8 | 794624 / 794664 |
| Nested synchronized | 768 | 75.910 | 75.875 | 1.00029 | 6 | 2185216 / 2185256 |
| Nested subcycled | 768 | 226.090 | 226.225 | 0.99949 | 5 | 2185216 / 2185256 |
| Ragged synchronized | 376 | 48.956 | 48.937 | 1.00054 | 7 | 1446464 / 1446504 |
| Ragged subcycled | 376 | 87.793 | 87.753 | 1.00058 | 8 | 1446464 / 1446504 |

Every warm step used one upload and two downloads. There were no
inter-locality messages. All measured runs agreed on the final field
and potential fingerprints, last timestep, elapsed physical time,
update counts, CT diagnostics and transfers. The largest endpoint
divergence coefficient was 2.23e-16 or less and the largest normal
trace mismatch was 1.00e-15 or less. Each advance had to increment the
device completion counter. The older GPU path lacks the same subcycling
support, so only the kernel uses that third comparison.

## Checks and reproduction

Both builds passed the 19 existing CUDA MHD tests, including rejected
stage reuse and a CFL maximum at a hanging node. All 480 direct cases
agreed exactly on hexadecimal speeds and failure flags. Cases cover
both cleaning methods, partially filled blocks, excluded invalid cells,
invalid active cells, seeded flags and speed maxima, and null speed.
The older kernel matched the 288 cases applicable without a level filter.
Compute Sanitizer reported zero synchronization and memory errors in
the candidate and zero race hazards on its isolated kernel probes.
The sanitizer run used `f463e6e` before the host Options header update.
The refreshed host tests and timings used `28c05ad` with the same
CUDA code. The benchmark uses the one-process serial patch adapter.

The exclusive MrCharlie run used CPU 12 with sibling 36 idle, a Quadro
P400 (SM 6.1), CUDA 12.0 and GCC 13.3. The order was current, candidate,
older, reversed on alternate pairs. Total wall time for the timed
processes and harness was 73.52 seconds. Maximum resident set size from
GNU time was 138,536 KiB for this sweep. This is host memory, with no
per-variant breakdown. [All paired samples](pairs.csv) give microseconds.
Kernel keys encode dimension and basis size, subface count, CT flag
and CFL flag. The final digit of step keys is the subcycling flag.

Use a fresh scratch directory with `REPO` pointing to the repository and
`GTEST_SOURCE` to GoogleTest sources. Use a shell pinned to the allocated
CPUs. The build can use two concurrent compilers. Generate `old-body.txt`
for the historical kernel comparison or omit that command for two builds.

~~~bash
set -eu
mkdir source
git -C "$REPO" archive 28c05ad include src tests | tar -C source -xf -
cp "$REPO"/benchmark/amr_mhd_nested/serial.cpp .
cp "$REPO"/benchmark/cuda_mhd_cfl/{*.sh,*.py,*.cpp,*.cu,*.patch} .
git -C "$REPO" show de832a8:src/cuda_mhd.cu |
    sed -n '/__global__ void checkSubfaces(/,/^    }/p' > old-body.txt
export GTEST_SOURCE
SM=61 PAIRS=12 CALLS=48 bash run.sh source
~~~

The scripts patch a private copy and compare the historical kernel
body byte for byte when requested. They require Python assertions.
Reproduce sanitizer checks with `compute-sanitizer --tool synccheck
after/probe`, repeat with `memcheck`, and use `racecheck` with
`after/probe -1` for the isolated kernel.

## A100 follow-up and device selection

On Queen Bee the same experiment showed the opposite kernel result.
[The unguarded A100 pairs](queenbee.csv) use the old `3ac1dda` host
with the archived patch. The four CFL measurements won all 12 pairs
and sped up by 1.352×, 1.470×, 2.124× and 3.551× in the table order above.
The uniform step ratio was 0.99761×. Mixed step ratios ranged from
1.00684× to 1.01520×. These wall measurements include much more than
the hanging-face check.

The initial A100 guard selected the warp kernel only for CFL evaluation
on a device with compute capability 8.0. [NVIDIA documents that the compile-time
architecture is virtual](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html)
and that [the driver can compile PTX for a newer GPU](https://docs.nvidia.com/cuda/cuda-programming-guide/01-introduction/cuda-platform.html).
We query the actual device when configuring a mixed face plan and cache
the choice for the lifetime of the mesh on that device. A check with
no speed output always uses the ordinary kernel. The reduction uses
registers and existing global maxima. It adds no allocation, copy,
message or kernel launch.

[Production guard measurements](queenbee_guarded.csv) used the unchanged
`3ac1dda` MHD host and the same inputs as the original A100 experiment.
The tests ran on qbd538. The first timing attempt hit a Python 3.6
incompatibility reversing a dictionary. Job 1292093 on qbd496 reused the
same binaries with the ordering fixed and collected 12 new pairs.
The initial partial pair is excluded.

| A100, 48 calls per sample | Subfaces | Direct µs | Guarded µs | Median ratio | Wins |
|---|---:|---:|---:|---:|---:|
| 2D P1 CT | 769 | 8.318 | 5.921 | 1.40602× | 12/12 |
| 2D P2 GLM | 769 | 9.948 | 6.558 | 1.51028× | 12/12 |
| 3D P2 CT | 768 | 44.542 | 20.350 | 2.18802× | 12/12 |
| 3D P2 CT | 4,097 | 185.228 | 50.098 | 3.69761× | 12/12 |

Each pair compares the same case, alternating which binary runs first.
Medians of paired ratios can differ from ratios of median times.

| Whole Alfvén step | Direct ms | Guarded ms | Median ratio | Wins |
|---|---:|---:|---:|---:|
| Uniform control | 0.973 | 0.975 | 1.00172× | 7/12 |
| Nested synchronized | 2.434 | 2.385 | 1.01619× | 9/12 |
| Nested subcycled | 6.723 | 6.730 | 1.00031× | 7/12 |
| Ragged synchronized | 1.689 | 1.670 | 1.01662× | 9/12 |
| Ragged subcycled | 3.100 | 3.008 | 1.00143× | 6/12 |

The consistent gain belongs to the CFL kernel. Whole-step ratios on
the subcycled meshes are near parity. The guarded and direct builds
matched exactly on all 480 probes and five Alfvén fingerprints on
each machine, including flag, timestep and transfer counts. All 19
MHD tests passed on each build. The probe selected direct maxima on
the P400 and reduced maxima on the A100 for all three shapes. The
A100 used 50, 52 and 56 registers per thread in both builds. Static
shared memory was unchanged and local bytes were zero. The guarded
probe passed Compute Sanitizer synchronization checks on both machines
and memory checks on the A100. The P400 integrated CUDA suite also
passed all 65 tests natively and under memory checking.

To check the production guard, follow the reproduction instructions above
using a fresh directory, without generating `old-body.txt`. Set
`GUARDED_SOURCE="$REPO/src/cuda_mhd.cu"` and export it before running
`run.sh`. Use `SM=80` for the A100. Set `CHECK_ONLY=1` for correctness
checks without timings. The direct fixture checks the function selection
for CFL and post-stage launches against the device properties. The
standalone Alfvén steps exercise the solver's own dispatch.

## Sagan RTX 3090

The guard now also selects the reduction for compute capability 8.6
during CFL evaluation. The device query, the stage kernel and the number
of launches are unchanged. The comparison used `0429498`, a GeForce RTX
3090, CUDA 13.1.115, native sm_86 code and one pinned physical core.
The two builds differed only in that device selection. We alternated
the order of two fresh processes per pair. The [first run](sagan.csv)
used 16 pairs of 96 kernel calls. The [repeat](sagan_repeat.csv) used
32 pairs of 192 calls. Each speedup below is the median of paired
before/after ratios. Times are separate medians in microseconds for the repeat.

| CFL check | Faces | Direct | Reduced | First run | Repeat | Repeat wins |
|---|---:|---:|---:|---:|---:|---:|
| 2D P1 CT | 769 | 7.771 | 7.397 | 1.052× | 1.050× | 32/32 |
| 2D P2 GLM | 769 | 9.339 | 8.213 | 1.139× | 1.137× | 32/32 |
| 3D P2 CT | 768 | 55.795 | 50.427 | 1.123× | 1.107× | 29/32 |
| 3D P2 CT | 4,097 | 226.525 | 178.517 | 1.320× | 1.270× | 32/32 |

Whole mixed-mesh step results were inconclusive. Paired medians were
1.006–1.040× in the first run and 0.983–1.006× in the repeat. The
uniform control measured 1.024× and 1.000×. The kernel gains held
across both runs. Each shape used the same registers (50, 52 or 56),
static shared bytes (1,728, 2,304 or 9,216) and zero local bytes.
All 480 speed and failure probes and five Alfvén state fingerprints,
time steps, CT diagnostics and transfer totals matched exactly. Both
builds passed all 19 MHD tests. Compute Sanitizer reported no errors
or hazards on the candidate probe with memcheck, synccheck and racecheck.

For this comparison use a fresh directory with this kit and the
`0429498` source as the first argument to `run.sh`. Set
`SM=86 BASELINE_SM80_ONLY=1 GUARDED_SOURCE=$REPO/src/cuda_mhd.cu`
in the environment, where `REPO` points to the updated checkout.
Set `PAIRS=16 CALLS=96` on the first run and then run
`OUT=repeat PAIRS=32 CALLS=192 python3 pairs.py` in the same directory.
Both measurements used the optional NVCC flag `-lineinfo`.
