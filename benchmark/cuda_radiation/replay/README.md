# Replaying the four stages of resident M1 scattering

The comparison uses `10135c03df3f626564d2fda716502a8ba1f756c9` and that
revision plus [the graph experiment](replay.patch). Neither version contains
the [2D endpoint shuffle](../endpoint/README.md). Physical closure,
kernel code and grid transfers are identical.

## Prior work and scope

[AMReX 26.10](https://github.com/AMReX-Codes/amrex/blob/015c14b65715b277fbc54706ebe7455b196d2254/Src/Base/AMReX_FBI.H#L740-L794)
records repeated FillBoundary work and reuses an executable graph.
Its [GPU device code](https://github.com/AMReX-Codes/amrex/blob/015c14b65715b277fbc54706ebe7455b196d2254/Src/Base/AMReX_GpuDevice.cpp#L1013-L1115)
captures the stream, instantiates the graph and launches it.
[AMReX PR 6401](https://github.com/AMReX-Codes/amrex/pull/6401) later
removed this support. The description gives no performance rationale.

[NVIDIA's V100 example](https://developer.nvidia.com/blog/cuda-graphs/)
amortizes setup over repeated short kernels. Later
[straight-line launch results](https://developer.nvidia.com/blog/constant-time-launch-for-straight-line-cuda-graphs-and-other-performance-enhancements/)
depend on GPU generation and toolkit. We found no direct precedent for
the M1 integrator used here, and measured the older Quadro P400 on
MrCharlie separately.

The ordinary single-step scattering driver has nothing to replay. The
production batch is `runDiffusion` on a 16³ grid with order three,
optical depth 10,000 and default final time 0.05. This gives eight
full steps and one shorter step. The first step uses a separate
limiter, a different input row and optional initial scale factors.
Seven identical full steps remain. The trial also covers smaller 2D
and 3D inputs and longer runs to probe launch-limited cases.

## Implementation

The trial uses the [CUDA 12 graph API](https://docs.nvidia.com/cuda/archive/12.0.0/cuda-runtime-api/group__CUDART__GRAPH.html)
to create four kernel nodes with serial dependencies. Explicit nodes
keep all launches on the existing default stream without capturing
other work. One call owns its graph, executable and buffers. No host or
device pointers outlive the call. Each node gets a copy of its stage
coefficients and the same stable device addresses. The first step
and any shortened tail use ordinary launches. At least two identical
full steps after the first are required to build the graph.

An unsupported setup returns to ordinary launches before submitting any
replays. A launch error aborts the batch. In particular a failing second
replay must never cause the first one to be repeated. A sticky failure
flag prevents host publication on physical rejection. Only a successful
download advances the stage counter.

## Reproduction

Use the [gray kit dependencies](../gray/README.md) on an allocated
CUDA 12 host with GNU patch and linker wrapping. Begin at the repository
root with a new scratch directory in `$work`, export the compiler and
HPX paths and set the GPU architecture for the test host.

```sh
git archive --prefix=main/ 10135c0 | tar -xf - -C "$work"
cp -R benchmark/cuda_radiation/gray "$work/compare"
cp -R benchmark/cuda_radiation/replay "$work/replay"
cd "$work"
export PATH="/usr/local/cuda/bin:$PATH"
TARGETS=cuda_tests SM=61 JOBS=2 bash compare/build.sh main
JOBS=2 bash replay/build.sh
bash replay/check.sh
compute-sanitizer --tool memcheck --leak-check full --error-exitcode 1 b-main/graph_audit
PAIRS=8 bash replay/time.sh timing
```

## Validation on MrCharlie

The graph build passed all eight radiation tests. In the driver, all
1,568,848 output bytes matched the direct implementation. SHA-256 was
`2fa8e5950d4558b7449baf6fbeb8d1ae94894223f2753e774e4b4222665009b0`.
Checks include one to five steps at the setup boundary, nine, 64 and
512 steps, full and shortened final steps, and zero and nonzero opacity.

A separate wrapped executable checks eight combinations of dimension
(2, 3), opacity (0, 8) and tail (full, shortened) from an initially
limited state. Each combination passed creation, third-node and
instantiation failures reporting unsupported operation, a hard second
launch failure, CFL rejection, invalid mean rejection and exact retry.
Every created graph and executable was destroyed. Compute Sanitizer
memcheck reported zero errors and zero leaked bytes on this audit.

| Nine-step case | Direct kernel submissions | Graph variant direct | Graph launches | Device kernels |
|---|---:|---:|---:|---:|
| Full tail | 37 | 5 | 8 | 37 |
| Short tail | 37 | 9 | 7 | 37 |

The table excludes setup and teardown API calls. In all cases there are
two uploads (basis and grid) and two downloads (status and grid).
At 16³ the uploads total 1,325,320 bytes and downloads 1,310,724 bytes.
Neither version communicates between localities.

The device payload in the 16³ diffusion call is 6,600,972 bytes for
five rows, scales, basis and status, before runtime overhead. The small
audit cases reported 2,017,984,512 device bytes free both before graph
creation and after the first launch. This coarse observation cannot
resolve small internal graph allocations. The compiler's register counts
stayed at 70 and 100 for 2D and 3D, with 1,768 and 6,088 bytes of shared
memory per block respectively, and zero spills. Kernel instructions
are unchanged at the source level. No dynamic instruction count was
measured.

## Timing method

A steady host clock surrounds the full public call, including packing,
allocation, setup, submissions, synchronization, downloads, unpacking
and teardown. Each call begins with fresh initial data. Initialization
and verification are outside the interval. A one-step warmup initializes
the device for each process. It is recorded separately and excluded
from performance claims. Nine-step 5² calls average six repetitions,
64-step 5² calls average three, and all other cases use one call per
process. Matched processes alternate which binary runs first.

## MrCharlie timings

Eight alternating process pairs ran on 2026-12-27 CST on the Quadro P400
with the benchmark pinned to CPU 9. Both siblings (9 and 33) and the GPU were
reserved. Other jobs shared the host. During the preflight the node was 51.5% busy,
CPU 9 was 0.8% busy and CPU 33 was 0.0% busy. This is a shared-host pilot.
The two times in each row are medians in microseconds. The speedup is the
median of matched control/candidate ratios. Wins count the pairs where the
candidate took less time. [Raw measurements](mrcharlie.csv) include process RSS.

| Grid | Depth | Steps | Tail | Direct | Graph | Speedup | Wins |
|---|---:|---:|---|---:|---:|---:|---:|
| 5² | 0 | 9 | short | 4102.403 | 4128.197 | 0.99486× | 0/8 |
| 5² | 0 | 64 | full | 27404.553 | 27438.664 | 1.00091× | 6/8 |
| 5² | 0 | 512 | short | 216672.112 | 216236.333 | 1.00234× | 8/8 |
| 16² | 0 | 64 | full | 245511.833 | 245634.481 | 0.99971× | 3/8 |
| 5³ | 0 | 64 | short | 330127.481 | 330133.071 | 1.00016× | 5/8 |
| 5² | 8 | 9 | short | 4138.847 | 4176.836 | 0.99264× | 0/8 |
| 5² | 8 | 64 | full | 27587.659 | 27550.122 | 1.00102× | 6/8 |
| 5² | 8 | 512 | short | 218046.662 | 217560.499 | 1.00230× | 8/8 |
| 16² | 8 | 64 | full | 246584.489 | 246581.297 | 0.99953× | 3/8 |
| 5³ | 8 | 64 | short | 330934.548 | 330873.553 | 1.00005× | 6/8 |
| 16³ | 10000 | 9 | short | 1493559.235 | 1492974.100 | 0.99993× | 2/8 |

Median process wall time was 3.485 s for direct and 3.485 s for graph.
Peak host RSS was 158,828 and 159,336 KiB, respectively.

The run covered 03:33:07–03:34:03 CST. The table excludes the one-step
warmup. The 16³ production diffusion call won only two of eight pairs.
Its paired ratios ranged from 0.99957× to 1.00106×. At 5² both nine-step
cases lost every pair. Both 512-step cases won all pairs by about 0.23%
at the median, too little to justify graph setup for the production run.
The solver keeps direct launches. The patch stays here for reproduction.
