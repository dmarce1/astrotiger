# Comparing BFP, float and double

This historical comparison predates per-sample CPU warmup. Use the
[corrected five-way results](hybrid.md) for MrCharlie CPU timings.
The CUDA measurements use a separate timing path.

[All 448 comparisons in CSV](formats.csv) · [CPU benchmark](../../benchmark/bfp/formats.cpp) · [GPU benchmark](../../benchmark/bfp/formats.cu) · [Inputs and timing order](../../benchmark/bfp/formats.hpp)

**Float was the fastest format on average on all four processors.** On the
A100, BFP took about 35% less time than double at widths 64 and 100 and
beat double in all ten arithmetic operations at both widths. It still took
18–20% more time than float at those widths. For width 32 on the A100,
BFP beat double on all four two-array operations and lost on all six
scalar operations.

On both Xeons, native arrays won most of the comparisons. The only
arithmetic wins for BFP over double came from scalar division, starting
at width 64 on MrCharlie and 16 on Queen Bee. BFP computes one normalized
reciprocal and multiplies the mantissas. The native benchmarks use the
C++ division operator with default precision rules. A workload that
permits replacing native division with a precomputed reciprocal could
give different results.

## Arithmetic

The first three numeric columns show geometric mean **nanoseconds per
value** for the ten arithmetic operations, each weighted equally. Ratios
are BFP time divided by native time. Below 1 means BFP took less time.
The last row weights all 80 operation/width pairs equally. These means
summarize the mix tested here. For a specific workload, use the
per-operation measurements in the CSV.

### MrCharlie · Xeon Gold 5118

| Width | Float | Double | BFP | BFP / float | BFP / double |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.4319 | 0.7893 | 19.24 | 44.54× | 24.37× |
| 3 | 0.3632 | 0.8798 | 9.472 | 26.08× | 10.77× |
| 7 | 0.3809 | 0.8102 | 6.668 | 17.51× | 8.23× |
| 16 | 0.3973 | 0.8416 | 2.730 | 6.87× | 3.24× |
| 32 | 0.4008 | 0.8438 | 1.929 | 4.81× | 2.29× |
| 37 | 0.4207 | 0.7707 | 2.275 | 5.41× | 2.95× |
| 64 | 0.4096 | 0.8583 | 1.427 | 3.48× | 1.66× |
| 100 | 0.4071 | 0.8172 | 1.419 | 3.49× | 1.74× |
| All | 0.4009 | 0.8257 | 3.620 | 9.03× | 4.38× |

### Queen Bee · Xeon Platinum 8358

| Width | Float | Double | BFP | BFP / float | BFP / double |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1774 | 0.4437 | 7.000 | 39.47× | 15.78× |
| 3 | 0.1391 | 0.4738 | 5.747 | 41.31× | 12.13× |
| 7 | 0.1491 | 0.4231 | 2.090 | 14.02× | 4.94× |
| 16 | 0.1484 | 0.4224 | 0.8136 | 5.48× | 1.93× |
| 32 | 0.1490 | 0.4238 | 0.6212 | 4.17× | 1.47× |
| 37 | 0.1573 | 0.3224 | 0.8276 | 5.26× | 2.57× |
| 64 | 0.1498 | 0.4245 | 0.5505 | 3.67× | 1.30× |
| 100 | 0.1473 | 0.3979 | 0.5660 | 3.84× | 1.42× |
| All | 0.1518 | 0.4142 | 1.349 | 8.88× | 3.26× |

### MrCharlie · Quadro P400

| Width | Float | Double | BFP | BFP / float | BFP / double |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.3973 | 0.7478 | 0.8327 | 2.10× | 1.11× |
| 3 | 0.3973 | 0.7477 | 1.246 | 3.14× | 1.67× |
| 7 | 0.3973 | 0.7475 | 1.088 | 2.74× | 1.46× |
| 16 | 0.3973 | 0.7475 | 1.138 | 2.86× | 1.52× |
| 32 | 0.3973 | 0.7468 | 1.167 | 2.94× | 1.56× |
| 37 | 0.3969 | 0.7461 | 1.454 | 3.66× | 1.95× |
| 64 | 0.3968 | 0.7461 | 0.8437 | 2.13× | 1.13× |
| 100 | 0.3969 | 0.7462 | 1.057 | 2.66× | 1.42× |
| All | 0.3971 | 0.7470 | 1.087 | 2.74× | 1.45× |

### Queen Bee · A100 80 GB PCIe

| Width | Float | Double | BFP | BFP / float | BFP / double |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.006567 | 0.01198 | 0.01058 | 1.61× | 0.88× |
| 3 | 0.006459 | 0.01191 | 0.01942 | 3.01× | 1.63× |
| 7 | 0.006479 | 0.01191 | 0.01456 | 2.25× | 1.22× |
| 16 | 0.006482 | 0.01191 | 0.01349 | 2.08× | 1.13× |
| 32 | 0.006492 | 0.01191 | 0.01324 | 2.04× | 1.11× |
| 37 | 0.006496 | 0.01192 | 0.01174 | 1.81× | 0.99× |
| 64 | 0.006550 | 0.01197 | 0.007850 | 1.20× | 0.66× |
| 100 | 0.006551 | 0.01197 | 0.007752 | 1.18× | 0.65× |
| All | 0.006509 | 0.01194 | 0.01182 | 1.82× | 0.99× |

## Conversions

The following geometric means cover 32 conversion cases per processor,
four operations at each width. Names beginning with `pack` read a
float or double array into the tested format. Names beginning with
`unpack` write the specified array type from that format. Each operation
writes a separate destination, so a matching native type is a copy.
Code that already has a reference to the desired array can omit such a
copy. The arithmetic timings above exclude conversions.

| Processor | Float | Double | BFP | BFP / float | BFP / double |
| ---: | ---: | ---: | ---: | ---: | ---: |
| MrCharlie · Xeon Gold 5118 | 0.3308 | 0.4549 | 1.664 | 5.03× | 3.66× |
| Queen Bee · Xeon Platinum 8358 | 0.09754 | 0.1671 | 0.5096 | 5.23× | 3.05× |
| MrCharlie · Quadro P400 | 0.3540 | 0.4936 | 0.5635 | 1.59× | 1.14× |
| Queen Bee · A100 80 GB PCIe | 0.006799 | 0.009201 | 0.008806 | 1.30× | 0.96× |

## What the comparison measures

- Each format receives the same two seeded arrays of signed dyadic values.
  Magnitudes lie in [0.5, 1) and [0.0625, 0.125). These inputs are exactly
  representable in all three formats. Their limited dynamic range keeps
  denominators nonzero. Results can have different rounding errors.
- The six scalar operations multiply and divide by the same fixed
  `double` (−1.3123456789), `float` (1.625), and `int` (−37) in each
  format. The four two-array operations are elementwise add, subtract,
  multiply and divide. The output uses the tested format. A float
  operand and double scalar evaluate in double before rounding back to
  float, following normal C++ promotions. No fast-math flags were used.
- Native arrays use flat loops or one CUDA thread per value, with no
  artificial block reduction. BFP normalizes each result block.
  Native widths therefore affect the element count only through the
  rounding down to a whole number of blocks. On the tested CPUs BFP
  stores `4*N + 4` bytes per block including padding. On CUDA it uses
  `4*N + 2` bytes across two arrays. Float and double use `4*N` and
  `8*N` bytes respectively.
- All tests use one warmup followed by nine samples per format in
  rotating order. The reported time for a run is the median. The design
  follows the rationale for [interleaving benchmark repetitions](https://github.com/google/benchmark/blob/main/docs/random_interleaving.md).
- Each CPU case uses the largest whole number of blocks up to 4,096
  values. Calibration targets 3 ms per sample with a compiler memory
  barrier after each pass. The results use the median across three
  invocations pinned to one logical CPU. MrCharlie was shared with
  other work (CPU 40, GCC 13.3). Queen Bee used CPU 0 in an allocated
  compute job (GCC 11.4). Both builds targeted the native CPU with
  AVX-512 enabled. Small differences can reflect scheduling and cache
  effects.
- Each GPU case uses the largest whole number of blocks up to 4,194,304
  values. [CUDA events](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html#timing)
  time eight launches per sample with data resident on the device.
  The P400 used SM 6.1 with CUDA 12.0 and GCC 8. The A100 used SM 8.0
  with CUDA 12.2 and GCC 11.4 in Queen Bee job 1292581. Different array
  sizes in bytes can give different cache reuse across formats.
  GPU times exclude allocation and host transfers. CPU and GPU batch
  sizes differ, so these are within-processor comparisons.
- All three outputs passed numerical checks against a host reference
  after each case. Every CPU value and the corresponding prefix of
  each GPU result were checked. Tolerances for float, double, and BFP
  are 1e−7, 1e−15 and 1e−9 respectively, scaled by the larger of one
  and the absolute reference value. The error checks cover the stated inputs.

## Reproduction

Use the following commands on an AVX-512 CPU and substitute an available
logical CPU for `CPU`. Run the executable three times and take each cell's
median for the reported CPU procedure.

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoii_bfp.XXXXXXXX)
g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 -Iinclude benchmark/bfp/formats.cpp -o "$build/bfp_formats"
taskset -c "$CPU" "$build/bfp_formats"
```

For an A100 use the following commands with a supported host compiler.
For the P400 substitute `sm_61` and select GCC 8 on MrCharlie.

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoii_bfp_cuda.XXXXXXXX)
nvcc -std=c++17 -O3 -arch=sm_80 -Iinclude benchmark/bfp/formats.cu -o "$build/bfp_formats_cuda"
"$build/bfp_formats_cuda"
```

CMake also provides `bfp_formats` and, with `BFP_CUDA=ON`,
`bfp_formats_cuda`. The earlier [BFP-only experiments](results.md) used
different inputs and timing order. All ratios here use new measurements
with the same harness for the three formats.
