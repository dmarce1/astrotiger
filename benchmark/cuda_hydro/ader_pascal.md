# Subcycled ADER on the Quadro P400 and A100

On MrCharlie the P400 took 21–24% less time across nine mesh sizes with
the same data transfers. For 40,960 leaves the median fell from 4,180
to 3,160 ms over four advances, faster than the earlier 3,917 ms with
host corrections. The 24-core CPU was still much faster at 109 ms.

The A100 ran four advances at 655,360 leaves in 366.3 ms against
525.4 ms for the 64-core CPU, a 1.43× speedup. Its control took
366.7 ms. Eight follow-up runs at that size varied in both directions.
There was no consistent slowdown at the four retested sizes. The results
do not establish that every size or GPU has identical performance.

Both GPU builds produced byte-identical outputs at all 22 sizes, with
matching transfer counts and bytes in every round. The largest scaled
difference from the corresponding CPU solution was 2.40e-15 or less.
The [full ADER table](ader_pascal.csv) includes both CPU timings, paired
speedup ranges, transfer counts, errors and individual phase medians.

## Why residency slowed down the P400

In the [earlier full-node run](ader_entropy.md), device-side corrections
reduced host traffic from 120,411,048 to 22,195,932 bytes for 40,960 leaves.
Four advances nevertheless took 4,167.1 ms, up from 3,916.6 ms.

We replayed the two paths with [CUDA events](https://developer.nvidia.com/blog/how-implement-performance-metrics-cuda-cc/)
on the Quadro P400. These measurements used one host core on a shared
machine with exclusive access to the GPU. They isolate device work.
Use the separate 24-core sweep below to evaluate elapsed time.

| Work over four advances | Previous host corrections | Resident corrections |
| --- | ---: | ---: |
| Predictor and volume | 1,951.7 ms | 1,948.3 ms |
| ADER faces | 993.4 ms | 992.3 ms |
| Limiter | 893.1 ms | 893.0 ms |
| Entropy update | — | 230.0 ms |
| CFL scan and maximum | — | 73.1 ms |
| Moment collection, projection and restoration | — | 10.0 ms |
| Sum of instrumented device intervals | 3,876.0 ms | 4,188.1 ms |

The entries are means of two profiles at the largest P400 size. Dashes
indicate work on the host. The sum also includes smaller device operations.
It excludes CPU scheduling and some copies. Subtracting that sum from a
separate wall-time run would mix different CPU placements.

The entropy kernel gathers neighbors, recovers internal energy at 16
points, evaluates the power law where needed and projects the result.
The CFL pass evaluates all 16 points again. These two passes account for
about 303 ms of the 312 ms increase in measured GPU time. The savings
from moving fewer bytes and avoiding CPU corrections were too small on
the 24-core node to pay for this work.

## Method

The workload is periodic, two-dimensional, order-three Euler flow.
One half of the area is refined by two on each axis. Width N gives
5N²/2 leaves. Each timed sample starts cold, takes four coarse steps
with two fine ticks each and publishes the final state to the host.
The warm path sends no modes to the device and returns a wave bound and
an acceptance flag totaling 12 bytes per interval.

We retained the [previous benchmark inputs](ader_entropy.md) to isolate
the change. They use the frozen driver from `1d7c55a` with the common
endpoint and finite-rate fixes. The three hydro CUDA files in the
control match `0759331` byte for byte. The two executables share CPU
code, strict floating-point flags and all non-hydro GPU kernels. The
production integration was checked separately on the updated branch.

Each node used a single GPU and one HPX worker per physical core for
the CPU reference, with native SIMD where available. CPU and GPU runs
were serial. The measurement order alternated by round for each binary
and by mesh size for the two binaries. Each time is the median of three
or five samples after warm-up. **GPU gain** divides control GPU time by
optimized GPU time. **CPU/GPU** divides the CPU median from the optimized
run by its GPU median. Values above one favor the GPU.

Outside the timed rounds the driver compared all five fields and all
six modes per leaf to the corresponding CPU solution. It rejected
nonfinite values or a scaled difference greater than 1e-8. A separate
byte comparison between the two GPU outputs also covered signed zeros.

## Changes on compute capability 6.1

The 2D rule has 16 quadrature points. Each half of a warp can evaluate
one cell during entropy synchronization and the CFL scan. The two halves
load separate coefficients, reduce within 16 lanes and vote on updates
independently. An odd trailing cell is read twice but written once.
An unchanged cell retains its original entropy coefficients.

For local 2D ADER we give each half-warp a different face. Masked
faces still participate in the block barriers. The stride between
directions is the active cell count, including masked entries. Imported
faces, extra mass outputs and mixture transport keep the single-face
launch. This adds no device allocation or host transfer. The paired
face block stages two sets of traces in shared memory.

The native SM61 2D predictor specializes the ten graded modes. It omits
factors of one, pads each of five shared sample rows by one double
(40 bytes per block) and reuses the initial spatial flux at four
time points. The first Picard iterate has no time dependence in this
case. We still apply every quadrature weight in the original order.
Later sweeps use the time-dependent state. We kept strict floating
point flags, the limiter and the 3D rotation path. The host selects
paired launches only on devices reporting 6.1. The predictor
specialization depends on the CUDA compilation target, so a different
virtual architecture can select the generic evaluation.

### Prior work

[Modave, St-Cyr and Warburton](https://arxiv.org/abs/1602.07997)
measured how the mapping from DG nodes to threads affects low-order
kernels. [GiMMiK](https://www.doc.ic.ac.uk/teaching/distinguished-projects/2014/b.wozniak.pdf)
specializes small fixed operators. Here only the index map is fixed.
The solver supplies the basis values. NVIDIA documents
[warp shuffle widths](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html)
and [shared-memory padding](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html).
[Zanotti and Dumbser](https://pmc.ncbi.nlm.nih.gov/articles/PMC6512000/)
discuss predictor initialization after Eq. 44. We found no direct
precedent for this specific four-point first-sweep reuse in OctoII.

### Breakdown on the P400

These CUDA event readings are from the first trial at 40,960 leaves on
an exclusive P400 with one host core. The [event log](ader_pascal_events.csv) also
includes the earlier shared-host runs. The full-node measurements use
uninstrumented binaries.

| Four advances | Resident control, ms | Optimized, ms |
| --- | ---: | ---: |
| Predictor and volume | 1,948.0 | 1,622.8 |
| ADER faces | 991.7 | 453.4 |
| Limiter | 893.2 | 893.2 |
| Entropy update | 230.1 | 115.0 |
| CFL scan and maximum | 72.2 | 37.7 |
| All instrumented intervals | 4,181.7 | 3,168.5 |

Face evaluation saved the most time. Entropy and CFL together saved
roughly 150 ms. Optimizing the predictor alone left most of these
savings unrealized.

### Why the kernels are separate

The first implementation shared a templated kernel between the original
launch and the new 16-lane groups. Although the host launched the old
configuration on the A100, the CUDA 12.9 compiler changed the generated
instructions for faces and entropy. At width 512 the trial raised the
pooled median from 369.22 to 370.77 ms. The candidate was slower in 11
of 12 rounds matched by run and round number, including both orders.
We restored the original generic face and entropy kernels and put the
paired launches in separate functions for the second trial. We used [cuobjdump](https://docs.nvidia.com/cuda/cuda-binary-utilities/)
to compare the machine instructions of the two binaries on the same GPU.

## Full-node results

### MrCharlie

| Width | Leaves | CPU ms | GPU before ms | GPU after ms | GPU time change | GPU gain | CPU/GPU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 160 | 3.981 | 17.767 | 14.070 | -20.81% | 1.263× | 0.283× |
| 12 | 360 | 6.041 | 38.676 | 29.972 | -22.51% | 1.290× | 0.202× |
| 16 | 640 | 7.837 | 67.056 | 51.710 | -22.88% | 1.297× | 0.152× |
| 24 | 1,440 | 12.046 | 149.888 | 114.750 | -23.44% | 1.306× | 0.105× |
| 32 | 2,560 | 16.339 | 264.672 | 202.068 | -23.65% | 1.310× | 0.081× |
| 48 | 5,760 | 27.447 | 593.503 | 450.951 | -24.02% | 1.316× | 0.061× |
| 64 | 10,240 | 41.657 | 1051.823 | 798.205 | -24.11% | 1.318× | 0.052× |
| 96 | 23,040 | 86.252 | 2351.487 | 1789.725 | -23.89% | 1.314× | 0.048× |
| 128 | 40,960 | 108.619 | 4180.141 | 3159.579 | -24.41% | 1.323× | 0.034× |

### Queen Bee

| Width | Leaves | CPU ms | GPU before ms | GPU after ms | GPU time change | GPU gain | CPU/GPU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 160 | 8.420 | 0.975 | 0.934 | -4.15% | 1.043× | 9.015× |
| 12 | 360 | 5.377 | 1.066 | 1.074 | +0.71% | 0.993× | 5.006× |
| 16 | 640 | 7.240 | 1.227 | 1.210 | -1.39% | 1.014× | 5.984× |
| 24 | 1,440 | 10.653 | 1.883 | 1.883 | +0.03% | 1.000× | 5.657× |
| 32 | 2,560 | 12.137 | 2.460 | 2.493 | +1.35% | 0.987× | 4.868× |
| 48 | 5,760 | 16.244 | 4.477 | 4.453 | -0.52% | 1.005× | 3.648× |
| 64 | 10,240 | 20.579 | 7.122 | 7.099 | -0.31% | 1.003× | 2.899× |
| 96 | 23,040 | 35.850 | 14.851 | 14.924 | +0.50% | 0.995× | 2.402× |
| 128 | 40,960 | 43.762 | 26.789 | 27.040 | +0.94% | 0.991× | 1.618× |
| 192 | 92,160 | 78.982 | 55.303 | 55.167 | -0.25% | 1.002× | 1.432× |
| 256 | 163,840 | 126.823 | 105.545 | 105.903 | +0.34% | 0.997× | 1.198× |
| 384 | 368,640 | 275.204 | 209.916 | 208.407 | -0.72% | 1.007× | 1.321× |
| 512 | 655,360 | 525.444 | 366.735 | 366.315 | -0.11% | 1.001× | 1.434× |

### Queen Bee repeatability

Eight additional runs reverse the order of the two executables at each
width. AB runs the control first. BA runs the candidate first. Entries
are the change in median GPU time for each run. Negative is faster.
The final column takes the median of the eight changes.

| Width | AB 1 | BA 1 | AB 2 | BA 2 | AB 3 | BA 3 | AB 4 | BA 4 | Median |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | -0.88% | +1.00% | +0.67% | +0.59% | -2.21% | -2.17% | -6.89% | -1.26% | -1.07% |
| 128 | -1.33% | -0.56% | -0.07% | -1.90% | -0.58% | +0.25% | -0.97% | -0.05% | -0.57% |
| 256 | +0.10% | -0.54% | -0.09% | +0.12% | +0.51% | -0.22% | -0.46% | +0.04% | -0.02% |
| 512 | -0.06% | +0.22% | -1.52% | +0.48% | -0.52% | +0.03% | +0.54% | +1.52% | +0.13% |

In the final build the A100 instruction words matched the control for
all four inspected 2D kernels (predictor, face, entropy and CFL). At
width 512, pooling 24 additional rounds per executable gives 367.64 ms
for the control and 368.12 ms for the candidate (+0.13%). The per-run
changes ranged from −1.52% to +1.52%. At width 256 the pooled change
was +0.07%. The largest single slowdown in the full A100 sweep was
1.35% at width 32, where the eight additional runs favored the candidate
in five cases. Each trial compared its binaries on the same node.
The first trial used qbd518 and the final one used qbd522, so differences
between the absolute timings of those two trials cannot be attributed
solely to the code change.

## Integration checks

A separate application build on MrCharlie used the updated sources on
`8232650` and the same three CUDA files as the benchmark. The 151 source
and header dependencies of this build remained unchanged through
`df2c7b9` outside the scoped edits. The 49 focused
tests passed. The 16 ADER tests passed on each of three HPX runs.
The basis test checks the ten graded modes and the unit factors.
Refining a periodic corner creates 19 leaves, an odd last slot, two
coarse–fine directions and a fine-only second tick. That case passed
Compute Sanitizer memcheck, synccheck and racecheck. Memcheck also
covered five resident ADER cases. All 21 compilation commands passed
the floating-point policy check.

The benchmark excludes distributed communication and uses the same CPU
code for both GPU versions. These results apply to this 2D single-fluid
problem and the tested hardware. The checks on other configurations
exercise correctness only.
