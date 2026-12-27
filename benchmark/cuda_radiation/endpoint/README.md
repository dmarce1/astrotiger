# Reusing 2D M1 endpoint fluxes within a warp

This experiment compares `38ea64ffe7352779ef78f2263f193077292b21be`
with the same source plus [one patch](shuffle.patch). The DG operator is
unchanged from the review revision `bebcd17`. This control includes the
[gray workspace](../gray/README.md) and [split M1 cache](../README.md).

## Method

[CosmicTiger's L2L warp kernel](https://github.com/dmarce1/cosmictiger/blob/52e94b5cbd866284a9c89fb8ace1f7f48e74f11d/src/gravity/kernels/cartesian_tracefree_l2l_warp_scalar.cu#L441-L469)
fetches Taylor coefficients from the lanes that hold them.
[Lin and Grover](https://developer.nvidia.com/blog/using-cuda-warp-level-primitives/)
explain the participation rules for synchronized shuffles.
[Fuhry and Krivodonova](https://www.math.uwaterloo.ca/~lgk/dg_cuda.pdf)
compare per-element and per-edge work for nonlinear DG on GPUs. I found
no direct precedent for reusing the local M1 wave at a DG face this way.

In each direction, 16 lanes evaluate the volume flux. Eight face lanes
then select a producer with `b.endpoint[d][side][q]` and fetch three
flux components and two wave speeds. All 32 lanes execute the five
double shuffles. Unused destinations read lane zero. The neighbor is
still evaluated at its opposite face. Low faces place the neighbor on
the left of HLL and high faces place it on the right. The resident CFL
check still observes all volume nodes. The 64-node 3D case spans two
warps and keeps its original calculation in this comparison.
The [3D follow-up](../endpoint_3d/README.md) measures two alternatives.

### Compiler evidence

Quadro P400, CUDA 12.0, sm_61, Release, `--fmad=false`. Counts in the
last three columns are static PTX instructions in the entry body.
They exclude out-of-line callees. Actual execution counts depend on
predicates, branches and loops.

| 2D kernel | Version | Registers/thread | Shared bytes/block | sqrt.rn.f64 | div.rn.f64 | shfl.sync.idx |
|---|---|---:|---:|---:|---:|---:|
| Split | Control | 72 | 1,616 | 18 | 30 | 0 |
| Split | Shuffle | 79 | 1,616 | 16 | 24 | 20 |
| Resident | Control | 70 | 1,768 | 24 | 36 | 0 |
| Resident | Shuffle | 76 | 1,768 | 16 | 24 | 20 |

The control split path needs only the volume flux. Its unused speed
calculation disappears. The shuffle path needs both speeds at the
volume nodes, limiting its savings. No kernel spilled. Stack sizes
were zero in 2D and 64 bytes per thread in 3D. The 3D split and
resident kernels stayed at 102 and 100 registers, respectively, with
5,760 and 6,088 shared bytes per block and zero indexed shuffles.

## Reproduction

Start from the repository root with a fresh scratch directory in
`$work`. Use the [gray build dependencies](../gray/README.md), GNU
patch and a compatible CUDA toolkit on the allocated host. Set the
device architecture and compiler paths for the machine.

```sh
git archive --prefix=main/ 38ea64f | tar -xf - -C "$work"
cp -R benchmark/cuda_radiation/gray "$work/compare"
cp -R benchmark/cuda_radiation/endpoint "$work/endpoint"
cd "$work"
export PATH="/usr/local/cuda/bin:$PATH"
TARGETS=cuda_tests SM=61 JOBS=2 bash compare/build.sh main
JOBS=2 bash endpoint/build.sh
bash endpoint/check.sh
filter='CudaRadiation.M1ModalDerivativeThinAndThick:CudaRadiation.ResidentScatteringAcrossStagesAndSteps:CudaRadiation.BernsteinConeLimiterScalesStateAndSourceOnDevice:CudaRadiation.ResidentScatteringPreservesInvalidMeanAndCflRetries'
for tool in memcheck synccheck racecheck; do
    args=()
    if [[ $tool == memcheck ]]; then args+=(--leak-check full); fi
    compute-sanitizer --tool "$tool" "${args[@]}" --error-exitcode 1 \
        b-main/test_shuffle --gtest_filter="$filter"
done
PAIRS=10 bash endpoint/time.sh timing
```

Both builds use the same test and driver objects. The CUDA probe includes
the selected production file to access its internal kernels. The focused
build also links the ordinary CUDA archive for the backend. Only the
probe supplies the radiation definitions.

### Measurements

- CUDA events measure one warmed 2D kernel averaged over 24 launches
  at 16² and four at 64². The split kernel computes the derivative.
  The resident kernel constructs stage one from an already limited
  row zero, including the speed check and limiter. Each launch reads
  unchanged input. No host transfers occur inside these intervals.
- A steady host clock measures stage preparation and a complete warm
  split derivative, averaged over 12 calls at 16² and four at 64².
  The resident sample is one complete three-step call per process,
  including allocation, initial limiting, 12 stages, transfers and
  teardown. Its last step uses half the nominal interval. Both paths
  warm up once before measurement.
- The driver initializes asymmetric smooth data on a periodic grid.
  Optical depths are 0 and 8. Every sample checks stage and transfer
  counts to detect unexpected fallback. The binary comparison also
  exercises 5³, which is excluded from timing. The binary contains
  all returned fields and modes plus the isolated 2D stage output and
  increment history.
- Pairs alternate which executable runs first. Process wall time and
  peak RSS include setup and teardown. The same process statistics
  repeat in every CSV row for that variant and pair. This single-host
  workload exchanges no messages between localities.

## MrCharlie correctness and traffic

Both executables passed all eight CUDA radiation tests. The four selected
M1 tests passed under each of Compute Sanitizer memcheck, synccheck and
racecheck on the shuffle build. There were zero errors, leaks and race
hazards. Tests include the optically thick case at depth 10,000, comparison
against CPU results, Bernstein limiting, CFL rejection and unchanged state
after rejection of an invalid mean.

The driver dumps matched in all 11,016,832 bytes, including 3D controls.
The SHA-256 for both was
`e90bb003439f080b4ff7f3647f168a2f3fa1244825c84defa5204c0bc5d6f2e7`.
Both versions had these transfers per public call for both depths.

| Grid | Split upload, 1 call | Resident upload, 2 calls | Either download, 2 calls |
|---|---:|---:|---:|
| 16² | 36,864 B | 39,080 B | 36,868 B |
| 64² | 589,824 B | 592,040 B | 589,828 B |
| 5³ | 40,000 B | 54,600 B | 40,004 B |

The patch changes no allocation sizes. In 2D an unlimited derivative uses
two 144-byte rows and an 8-byte scale per cell. A resident run has five
rows per cell plus one 8-byte scale for nonzero scattering. Either path
adds a 2,216-byte basis and four-byte status. The split cache is dropped
before allocating resident rows. At 64² the largest requested device
payload in the production calls is 2,984,108 bytes. This count excludes
the context, modules and allocator rounding.

Rebuilding on `10135c03df3f626564d2fda716502a8ba1f756c9` with 462 verified
source inputs reproduced all outputs and transfer counts above. The
production build, control probe and shuffle probe each passed all eight
CUDA radiation tests. Register counts and shared memory were unchanged
from the first comparison.

## MrCharlie timings

Ten alternating process pairs ran on 2026-12-27 CST on the Quadro P400
with the benchmark pinned to CPU 9. Both siblings (9 and 33) and the GPU were
reserved. Other jobs shared the host. During the preflight the node was 50.1% busy,
CPU 9 was 0.0% busy and CPU 33 was 0.8% busy. This is a shared-host pilot.
The two times in each row are medians in microseconds. The speedup is the
median of matched control/candidate ratios. Wins count the pairs where the
candidate took less time. [Raw measurements](mrcharlie.csv) include process RSS.

| Scope | Path | Grid | Depth | Original | Shuffle | Speedup | Wins |
|---|---|---:|---:|---:|---:|---:|---:|
| kernel | split | 16² | 0 | 780.331 | 759.808 | 1.02752× | 10/10 |
| kernel | resident | 16² | 0 | 959.552 | 808.256 | 1.18654× | 10/10 |
| call | split | 16² | 0 | 889.837 | 865.036 | 1.02763× | 10/10 |
| call | resident | 16² | 0 | 11925.667 | 10085.140 | 1.18240× | 10/10 |
| kernel | split | 64² | 0 | 12196.480 | 11845.248 | 1.02951× | 10/10 |
| kernel | resident | 64² | 0 | 15079.040 | 12616.704 | 1.19517× | 10/10 |
| call | split | 64² | 0 | 13465.876 | 13094.309 | 1.02780× | 10/10 |
| call | resident | 64² | 0 | 183262.723 | 153673.060 | 1.19265× | 10/10 |
| kernel | split | 16² | 8 | 781.035 | 760.256 | 1.02777× | 10/10 |
| kernel | resident | 16² | 8 | 962.859 | 814.763 | 1.18102× | 10/10 |
| call | split | 16² | 8 | 887.372 | 864.178 | 1.02622× | 10/10 |
| call | resident | 16² | 8 | 11969.146 | 10198.622 | 1.17578× | 10/10 |
| kernel | split | 64² | 8 | 12197.632 | 11851.008 | 1.02932× | 10/10 |
| kernel | resident | 64² | 8 | 15136.144 | 12668.288 | 1.19496× | 10/10 |
| call | split | 64² | 8 | 13446.537 | 13107.391 | 1.02658× | 10/10 |
| call | resident | 64² | 8 | 184193.017 | 154562.303 | 1.19164× | 10/10 |

Median process wall time was 1.480 s for original and 1.310 s for shuffle.
Peak host RSS was 152,404 and 152,388 KiB, respectively.

The run covered 03:32:36–03:33:04 CST. The 2D shuffle was faster for all
80 kernel pairs and all 80 whole-call pairs. Resident calls gained the
most, with paired speedups from 1.176× to 1.193×. For split calls the
range was 1.026× to 1.028×. Both orders of execution favored the shuffle
at each size and depth. These measurements isolate the shuffle on the
stated revision, before the separate M1 arithmetic change in `820ba66`.

## Combined verification

The production change retains the 2D shuffle. The final check on
MrCharlie used the CUDA radiation sources, compact-grid interface,
host transport object and tests from `557b224` with this patch. That
revision includes `820ba66`. The focused build reused the remaining
host support objects from the strict `9bb387c` comparison. An initially
stale host transport object used the former grid layout and failed a
gray fallback test. Recompiling it with the new interface resolved
that failure. All eight tests then passed twice, including packed and
padded octants, CPU parity and rejection checks.

Two complete M1 dumps of 11,016,832 bytes each matched both the strict
control and the arithmetic-only build. Both transfer ledgers also
matched. The SHA-256 for the output with these newer host inputs was
`c6ee5cea1465a84ca25b9fb905ed700f13ba3fff033a4058c2fb947c291e2f34`.
The combined 2D split and resident kernels used 79 and 76 registers.
The 3D kernels used 102 and 98. None spilled. This integration check
measured correctness only. The table above isolates the endpoint
change using matched builds of the earlier revision.
