# Local ADER subcycling on a full CPU node and one GPU

The GPU gets faster per cell as the mesh grows. The CPU gets faster per
cell more quickly. For example, increasing the base width from 48 to
512 on Queen Bee reduced the original CPU cost from 2.70 to 0.72 µs
per leaf over four advances. The corresponding GPU cost fell from 2.19
to 1.47 µs. With the new predictor and host packing, the latter fell to
0.88 µs at width 512. A fine tick still returns its endpoint for host
entropy correction, and the last tick also needs a moment projection.

| Machine | Base width | Leaves | Control GPU ms | Updated GPU ms | Full CPU ms¹ | GPU gain | CPU / GPU¹ |
|---|---:|---:|---:|---:|---:|---:|---:|
| MrCharlie | 48 | 5,760 | 596.54 | 560.59 | 26.46 | 1.064× | 0.047× |
| MrCharlie | 128 | 40,960 | 4,191.61 | 3,925.98 | 109.04 | 1.068× | 0.028× |
| Queen Bee | 48 | 5,760 | 12.63 | 11.47 | 16.61 | 1.102× | 1.448× |
| Queen Bee | 96 | 23,040 | 41.52 | 30.99 | 36.93 | 1.340× | 1.192× |
| Queen Bee | 128 | 40,960 | 76.89 | 46.67 | 43.68 | 1.647× | 0.936× |
| Queen Bee | 256 | 163,840 | 321.86 | 158.55 | 127.09 | 2.030× | 0.802× |
| Queen Bee | 512 | 655,360 | 964.22 | 573.66 | 519.73 | 1.681× | 0.906× |

¹ These two columns use the CPU median measured alongside the updated
GPU. GPU gain divides the control GPU median by the updated one. The
CPU reference algorithm stayed the same. Its measured times vary,
especially on the smallest meshes. Use the [22 matched cases](ader_subcycle.csv)
for both sets of timings, paired-ratio dispersion, phase measurements
and traffic. The A100's smallest case changed from 1.609 to 1.615 ms,
within the observed variability. Its CPU median changed from 14.04 to
6.45 ms. That point illustrates why the CPU/GPU ratio alone can give
a misleading impression of how a GPU optimization performed.

## Sources of cost

The old predictor gave a single lane all time coefficients for one
field. The new version scales each source coefficient once and gathers
contributions in graded order with a lane per output. Each patch keeps
its own ordered drift and limiter sums. On large prefixes, patches now
build bit masks in parallel and a prefix sum over patch counts assigns
output ranges. This keeps the packet compact without atomic appends.
The previous endpoint buffer can hold both masks and short packets.
Each new coarse step checks all fields, as does any restart without a
valid mirror. Interior ticks only need to compare entropy.

At width 512 on the A100 the median time in the subcycle call fell from
819 to 468 ms. This includes packing, device work, communication with
the GPU, drift and unpacking. The separate collection of limiter
results fell from 46.0 to 5.3 ms. Phases are individually timed on the
host and independently aggregated. Their medians need not add to the
median total. The same 15 uploads and 8 downloads moved 538,724,464
bytes to the device and 1,396,768,800 bytes back in both builds. The
changes save work around those transfers. They do not remove the cost
of publishing endpoints. The measurements do not isolate PCIe time.

## Protocol

The comparison freezes AstroTiger at `d4fd188` for both machines.
The candidate adds the mechanical CUDA hydro split from `14ddddf`
and these ADER changes. Both executables use strict floating point,
one HPX worker per physical core, a bound controller and identical
patch scheduling. The comparison ran on 24 Xeon Gold 5118 cores with
a Quadro P400, then 64 Xeon Platinum 8358 cores with one A100 80 GB
PCIe. Both CPU targets have eight native double lanes. Serial sections
and small patches can leave workers or lanes idle.

Half the periodic square is refined once. The patch height is the
larger of 8 and eight times floor(N/64). The patch width is the smaller
of this height and twice max(1, floor(N/16)). Clip at level boundaries.
Use density 1 + 0.03 sin(2π(x + y)), velocity (0.1, −0.075) and pressure 1.
Each time sample begins from the same state. Time four ADER advances at
0.001/N each with two fine ticks per advance. Include host processing,
limiting, transfers, and moment restoration. Exclude grid setup and the
initial copy. Alternate control and candidate process order by size,
and CPU and GPU order by round. Discard one warm-up after validation.
Use three rounds if either warm-up exceeds 20 ms and five otherwise.
The 10th and 90th percentiles describe variation among individual paired
ratios in one run. They are not confidence limits on the median.

All 22 control and candidate GPU validation runs agreed in their final
state fingerprints on each host. The largest scaled CPU/GPU discrepancy
was 2.40 × 10⁻¹⁵ or less. These timings cover the single-fluid ideal-gas
path. Distributed meshes, mixtures and WENO have separate dispatch.

Related work includes the local space-time prediction used by
[ExaHyPE](https://arxiv.org/abs/2605.17132), Blelloch's
[prefix sums](https://www.cs.cmu.edu/afs/cs.cmu.edu/project/scandal/public/papers/CMU-CS-90-190.html)
and [lifetime-based reuse of temporary storage](https://blog.tensorflow.org/2020/10/optimizing-tensorflow-lite-runtime.html).
