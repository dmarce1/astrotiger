# Subcycled ADER on Queen Bee

At 655,360 leaves the A100 took **17.0% less wall time** after specializing
the planar predictor and pairing independent planar work. In four matched
process pairs the medians were 360.28 and 299.14 ms. Every pair favored
the change by 1.201–1.211×. The smallest case went from 0.955 to
0.964 ms, a 9 µs cost. The other eight matched sizes improved.

## Why the ratio falls

The 160-leaf mesh has just ten patches. Its 64-worker CPU reference spends
much of its time scheduling and waiting for short patch tasks. Changing
only the worker count from 64 to eight cut CPU time from 14.33 to
1.97 ms. The GPU stayed near 0.95 ms. At 163,840 leaves, 160 patches
gave the workers more work per task. The same CPU change increased time
from 139.67 to 404.36 ms. The small-grid speedup depends heavily on the
CPU configuration.

Across the full sweep the CPU time per leaf fell from 91.72 to 0.823 µs
and the GPU time per leaf fell from 6.01 to 0.453 µs. CPU throughput
increased 111× while GPU throughput increased 13×. Once the GPU is busy,
the cost of the prediction and face work scales nearly with the number
of cells. The three largest speedups span 1.59–1.81×.

## Full-node results

One GPU versus one HPX worker per physical core, native SIMD for the
vectorized CPU loops. Speedup is median CPU time divided by median GPU
time. Ratios above one favor CUDA. Times in the table are milliseconds
on Queen Bee (64 cores, A100 80 GB PCIe). The last column is MrCharlie
(24 cores, Quadro P400). An em dash means the case was outside the P400
sweep. The [measurements](ader_ampere.csv) include both nodes, the range
of individual round ratios, transfer volumes and the separate matched
optimization study.

| Base width | Leaves | Patches | CPU | A100 | Queen Bee | MrCharlie |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 160 | 10 | 14.68 | 0.96 | 15.25× | 0.295× |
| 12 | 360 | 24 | 15.28 | 1.06 | 14.35× | 0.203× |
| 16 | 640 | 40 | 15.67 | 1.20 | 13.05× | 0.147× |
| 24 | 1,440 | 90 | 10.47 | 1.79 | 5.83× | 0.105× |
| 32 | 2,560 | 80 | 13.59 | 2.30 | 5.90× | 0.079× |
| 48 | 5,760 | 120 | 20.24 | 4.16 | 4.86× | 0.065× |
| 64 | 10,240 | 160 | 33.29 | 6.23 | 5.34× | 0.052× |
| 96 | 23,040 | 360 | 40.79 | 12.94 | 3.15× | 0.049× |
| 128 | 40,960 | 160 | 47.27 | 22.62 | 2.09× | 0.035× |
| 192 | 92,160 | 160 | 84.45 | 46.25 | 1.83× | — |
| 256 | 163,840 | 160 | 142.57 | 89.70 | 1.59× | — |
| 384 | 368,640 | 160 | 302.75 | 169.22 | 1.79× | — |
| 512 | 655,360 | 160 | 539.13 | 297.09 | 1.81× | — |

The full-node sweep and the matched tests are independent samples.
Every sample starts with host state, advances four coarse intervals
(two fine ticks each) and publishes the final state. The two-dimensional
periodic Euler mesh refines half the domain by two, giving 5N²/2 leaves.
We used five fields, six P2 modes, double precision and strict arithmetic.
The CPU and GPU alternated order after warm-up, with three or five rounds
per size. Run-to-run variation is especially visible in small CPU cases.

## Where the time went

Mean milliseconds over two separately instrumented runs at 655,360 leaves.
Device intervals use CUDA events. The wall times for individual steps
include synchronization and host work. The step measurements overlap
the kernel measurements and must be read separately.

| Device work over four intervals | Original | Optimized |
|---|---:|---:|
| Predictor and volume | 139.50 | 108.43 |
| Local ADER faces | 49.96 | 22.40 |
| Entropy | 8.84 | 6.63 |
| Nodal CFL scan | 3.91 | 2.99 |
| Limiter | 39.17 | 39.18 |

Prediction and faces saved about 59 ms together. The first coarse step
still takes about 122 ms, each subsequent step about 49 ms and final host
publication about 30 ms. The four-step sample moves 181,156,572 bytes to
the GPU and 157,286,448 bytes back in 12 uploads and nine downloads,
unchanged from the control. A longer resident run would amortize setup
and publication differently.

## Implementation and validation

We extended the [SM61 implementation](ader_pascal.md) to the SM80 target.
The predictor uses the fixed ten-mode basis map, pads shared rows by one
double per field (40 extra bytes per block) and evaluates time-independent
fluxes once per spatial node in the first sweep. The four time entries
still participate in the original ordered projection. The device selects
two independent 16-lane cells or faces per warp on compute capabilities
6.1 and 8.0. Imported faces and auxiliary mass projections keep their
general launch. No new global buffer or transfer is needed.

This follows the node-level mapping studied by
[Modave, St-Cyr and Warburton](https://arxiv.org/abs/1602.07997) and
NVIDIA's guidance on [shared memory](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html)
and [warp participation](https://developer.nvidia.com/blog/using-cuda-warp-level-primitives/).
Those sources do not measure this nonlinear ADER solver.

The full driver used the [existing benchmark protocol](ader_pascal.md)
with the current subcycled ADER workload built separately from
`fae2fb65` plus this patch. We ran MrCharlie first and then Queen Bee.
For the A100 change alone we linked the original and new hydro CUDA
objects against identical host objects. We alternated the binary order
across four pairs at each of nine sizes. All 36 comparisons matched
byte for byte in the validation pass, with identical transfer counts
and bytes across timed rounds. The largest scaled CPU/GPU difference
in the full ADER sweep was 2.40e−15 or less. The two SM61 builds had
identical encoded hydro instructions. The predictor specialization is
selected by the CUDA compilation target, so an image reused on a later
device can retain that predictor. The paired launches use the runtime
compute capability.

After reconciling with `3adda136`, both machines passed all 31 focused
tests, including the inactive half-warp CFL regression. The two builds
used the same 141 project inputs. On the A100 the integrated solver
reproduced the measured build's state byte for byte at base widths
8, 64, 128 and 512. An extra P400 width-64 replay on the integrated
build reached the job time limit after the tests passed. The measured
P400 build had already passed the full sweep including that width.
