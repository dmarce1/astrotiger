# Reusing a workspace for gray M2 and M3 transport

Use one workspace per independent sequence of steps. This example advances
M2 with disjoint host buffers. Use the same pattern for M3.

```cpp
#include "cuda_radiation.hpp"
#include "m2_transport.hpp"

astro_cuda::GrayWorkspace work;
for (int i = 0; i < steps; ++i) {
    radiation::transportM2(u, next, shape, dx, dt, chi, ratio, &work);
    u.swap(next);
}
```

The workspace is optional and movable. A caller that omits it gets the
original one-shot behavior. Each call rereads the host cells, recomputes
the stencil and returns new cells on the host. Solver state, closure fits
and host pointers are never cached. CPU calls ignore the workspace. Use
`reset()` to release it early, for example before resetting a CUDA context.

The owner retains one set of buffers after a successful step. Changing
the device ordinal, rank, cell count, latitude count or any quadrature
table byte discards the old set before allocation. Equal-volume reshapes
reuse it. CUDA exceptions and rejected fits discard the workspace. The
device reports failed fits before any grid copy back, keeping the analytic
CPU fallback available. The regular multi-step octant path continues to
run all steps with one upload of the initial state.

The [Octo-Tiger hydro implementation](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f127b42910b2b3fec2e82896d80ef66f/src/unitiger/hydro_impl/hydro_cuda_interface.cpp#L35-L159)
recycles allocations and retains device tables. [Daiß et al.](https://arxiv.org/abs/2210.06438)
combine this with GPU work aggregation. [cuSPARSE](https://docs.nvidia.com/cuda/cusparse/)
also supports explicit work buffers for repeated operations with
matching setup. Here the caller owns the full lifetime of a synchronous
operation's scratch. No global pool or thread-local cache is added.

## Reproduction

Compare baseline `ebdbb6dac0537191fede4da92675da54f4231e3c` against
`e1c33b9b93b80784f571ac76220c32c825f0d1e2`. Use a fresh scratch directory
on the allocated benchmark host. The example assumes the same dependencies
as the [split M1 build](../README.md), including a CUDA toolkit, a supported
nvcc host compiler, the C++23 project compiler and GNU linker wrapping.
Start in the repository root, set `work` to the new directory, and set
`SM`, `HPX_DIR`, `CUDAHOSTCXX` and optional `GTEST_SOURCE` as appropriate.

```sh
git archive --prefix=base/ ebdbb6d | tar -xf - -C "$work"
git archive --prefix=candidate/ e1c33b9 | tar -xf - -C "$work"
cp -R benchmark/cuda_radiation/gray "$work/compare"
cd "$work"
SM=61 JOBS=2 bash compare/build.sh
bash compare/check.sh
compute-sanitizer --tool memcheck --leak-check full --error-exitcode 1 \
    b-candidate/cuda_tests --gtest_filter='CudaRadiation.*'
PAIRS=6 ROUNDS=2 PULSE_PAIRS=6 bash compare/time.sh measurements
python3 compare/report.py measurements
```

The two builds use the same Release flags and sources for the drivers.
The focused CMake override builds just the radiation tests and support
code. The pulse driver includes the production translation unit to exercise
its private template. Linker section garbage collection excludes unrelated
drivers. All tests and timings here use one host with no inter-locality
traffic.

## Verification on MrCharlie

Quadro P400, CUDA 12.0, sm_61, default 64 latitudes, `--fmad=false`.
The baseline passed 7/7 radiation tests. The first candidate `a4ffd06`
passed 8/8 both natively and under Compute Sanitizer memcheck with zero
errors and zero bytes leaked. The timed revision `e1c33b9` added checks
for packed periodic grids and valid pointers to the low-level interface.
It repeated all eight tests, the audit and both comparisons natively.
The changed host callers passed syntax checks with CUDA dispatch disabled.
Checks cover M2 → M3 → M2 transitions, reshaping, resizing, in-place table
edits, moved and independent workspaces, rejection, retry and cold restart.
Device ordinal changes were simulated on the one GPU.

The separate allocation audit wraps CUDA runtime calls. For each rank it
injects five allocation failures and five cold copy failures, plus three
warm copy failures and one failed status reset. Each of the 28 candidate
cases left the destination and completion count unchanged, released the
device scratch and recovered exactly. The API comparison matched 14,643,200
bytes of outputs. The production pulse matched 3,152,000 bytes including
its halos and resident control runs.

### Cost per single step

| Rank | Width | Peak device bytes | Upload bytes first | Upload bytes warm | Download bytes |
|---|---:|---:|---:|---:|---:|
| M2 | 4 | 15,620 | 7,428 | 4,608 | 4,612 |
| M2 | 8 | 105,220 | 39,684 | 36,864 | 36,868 |
| M2 | 16 | 822,020 | 297,732 | 294,912 | 294,916 |
| M3 | 4 | 23,812 | 11,012 | 8,192 | 8,196 |
| M3 | 8 | 170,756 | 68,356 | 65,536 | 65,540 |
| M3 | 16 | 1,346,308 | 527,108 | 524,288 | 524,292 |

Both versions request the same peak device payload per step. For *N* cells
this is 200*N* + 2,820 bytes for M2 and 328*N* + 2,820 bytes for M3.
Each warmed workspace retains that payload plus a 2,816-byte host table
copy and descriptors. Multiple live workspaces add independently. The
audit counts requested device allocations, excluding allocator rounding,
module storage and the CUDA context.

Each baseline call makes five allocations and five frees. The first
candidate call makes five allocations and defers the frees until release.
Warm steps allocate and free nothing. Three uploads become one. The
angular table stays on the GPU and a device memset clears the status
word. Both versions download the status and the full grid in two calls.

### Production dispatch

In automatic mode the GPU threshold is 4,096 cells. Widths 27–30 have a
14³ or 15³ reflected octant, below that threshold. Including one halo per
side gives a 16³ or 17³ grid above threshold. The periodic pulse accepts
host data each step in this case, and keeps its own workspace for the loop.
At width 27 the three-step M2 and M3 pulses each cut uploads from nine
to five, saving 5,640 bytes. The six downloads were unchanged. At width
31 both versions selected the resident path with three uploads and two
downloads for the entire pulse, whether advancing one or three steps.
The resident path does not allocate an additional workspace.

### Timing protocol

The host timer surrounds each synchronous call to the public transport
function, including validation, transfers and CPU dispatch. Input edits
and binary output lie outside this interval. Each first sample follows
context warmup with a new workspace. Each warm sample averages 24 steps
for 4³ isotropic data, 16 for 16³ isotropic, six for 4³ anisotropic and
two for 8³ anisotropic. This separates the cheap isotropic case from
nontrivial angular inversions. The driver changes a cell in place each
step and alternates scattering rates. It rejects unexpected CPU fallback.
The separate pulse timer includes initialization, halo filling, all steps
and workspace teardown. The pulse advances the previous step's result.

Six paired processes alternate baseline-first and reuse-first order.
The API driver takes two independent rounds per process, giving 12 paired
samples per case. The pulse has six pairs. Each row in the CSV repeats
its process wall time and peak RSS, which count once per version and pair.
The speedup is the ratio of the two medians. The wins column counts
paired samples with lower time for reuse.

### Exclusive Quadro P400 results

[Single steps](mrcharlie.csv) and [whole pulses](mrcharlie_pulse.csv)
ran on MrCharlie on 2026-12-26 from 22:09:20 to 22:10:15 CST with the
global, GPU and core-pair locks. CPU 18 and sibling 42 were idle during
preflight, the system was 99.84% idle and GPU utilization was zero.
Processes were pinned to CPU 18. Times are median microseconds per API
call. Reuse won all 12 warm comparisons in each row.

| Rank | Input | Grid | First baseline | First reuse | Warm baseline | Warm reuse | Warm speedup |
|---|---|---:|---:|---:|---:|---:|---:|
| M2 | Isotropic | 4³ | 331.236 | 250.835 | 300.010 | 112.456 | 2.6678× |
| M2 | Isotropic | 16³ | 5,129.499 | 5,033.351 | 5,105.239 | 4,895.807 | 1.0428× |
| M2 | Anisotropic | 4³ | 13,316.076 | 13,224.504 | 13,291.689 | 13,085.129 | 1.0158× |
| M2 | Anisotropic | 8³ | 104,609.296 | 104,499.451 | 104,603.288 | 104,364.474 | 1.0023× |
| M3 | Isotropic | 4³ | 366.234 | 287.158 | 337.802 | 152.539 | 2.2145× |
| M3 | Isotropic | 16³ | 6,164.504 | 6,074.828 | 6,178.119 | 5,958.798 | 1.0368× |
| M3 | Anisotropic | 4³ | 22,213.486 | 22,118.943 | 22,184.186 | 21,978.078 | 1.0094× |
| M3 | Anisotropic | 8³ | 175,608.081 | 175,516.451 | 175,611.470 | 175,370.392 | 1.0014× |

First-call wins were 94/96. Both losses were on anisotropic M3 at 8³.
First-call times include baseline frees. Reuse defers those frees to
workspace teardown outside the API timer. Warm calls saved roughly
185–241 µs. The same saving is a much smaller fraction of a step when
the entropy solve dominates. Median API driver process time including
setup and teardown fell from 2.76 s to 2.72 s. Maximum RSS went from
151,404 to 151,516 KiB.

| Rank | Pulse width | Steps | Baseline ms | Reuse ms | Speedup | Wins |
|---|---:|---:|---:|---:|---:|---:|
| M2 | 27 | 3 | 612.456 | 611.854 | 1.00098× | 6/6 |
| M3 | 27 | 3 | 1,021.202 | 1,020.230 | 1.00095× | 4/6 |
| M2 | 31 | 1 | 74.516 | 74.786 | 0.99638× | 4/6 |
| M3 | 31 | 1 | 6.797 | 6.797 | 0.99999× | 2/6 |

The three-step pulse saved about 0.1% at the median. Width 31 is a
resident control and its first call also warms up the device. The slight
median losses there do not establish a repeatable change. Median whole
pulse driver process time was 1.790 s versus 1.795 s. Maximum RSS was
151,200 versus 151,048 KiB. Neither driver shows a consistent host memory
benefit. The main benefit is repeated short transport calls that allow
intermediate host updates.
