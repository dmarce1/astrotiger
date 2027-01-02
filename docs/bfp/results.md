# BFP benchmark results

## CPU on MrCharlie

This historical SIMD comparison predates per-sample CPU warmup. See the
[current five-way benchmark](hybrid.md) for the corrected format comparison.

The table gives the geometric mean of the 14 individual speedups at each
width. Each ratio is scalar elapsed time divided by SIMD elapsed time for
the same operation. Values above 1 indicate a speedup. The
[full CPU measurements](mrcharlie.csv) are in nanoseconds per value.

| Mantissas | AVX2 vs scalar | AVX-512 vs scalar | AVX-512 wins out of 14 |
| ---: | ---: | ---: | ---: |
| 1 | 1.08× | 1.02× | 9 |
| 3 | 0.98× | 0.96× | 5 |
| 7 | 1.16× | 1.29× | 14 |
| 16 | 1.74× | 2.02× | 14 |
| 32 | 2.50× | 3.43× | 14 |
| 37 | 2.46× | 3.18× | 14 |
| 64 | 3.54× | 4.59× | 14 |
| 100 | 3.52× | 4.98× | 14 |

For 32 lanes the following are the measured costs per value.

| Operation | Scalar (ns) | AVX2 (ns) | AVX-512 (ns) |
| :--- | ---: | ---: | ---: |
| `pack_f32` | 5.767 | 1.561 | 1.440 |
| `pack_f64` | 5.153 | 2.817 | 1.956 |
| `unpack_f32` | 2.463 | 0.469 | 0.309 |
| `unpack_f64` | 3.203 | 0.680 | 0.494 |
| `mul_f64` | 6.739 | 3.107 | 2.233 |
| `div_f64` | 6.626 | 3.195 | 2.251 |
| `mul_f32` | 6.792 | 3.107 | 2.272 |
| `div_f32` | 6.648 | 3.151 | 2.331 |
| `mul_i32` | 6.582 | 3.072 | 2.212 |
| `div_i32` | 6.472 | 3.200 | 2.247 |
| `add_block` | 9.282 | 4.181 | 2.903 |
| `sub_block` | 9.071 | 4.147 | 2.925 |
| `mul_block` | 7.864 | 3.696 | 2.482 |
| `div_block` | 10.403 | 4.373 | 3.648 |

The throughput benefit grows as more lanes share the normalization work.
For width 3 the scalar build was faster on average. Small differences can
reflect CPU contention. Width 7 and above improved for every operation in
this run. During tuning, moving zero-denominator checks out of the block
division loop enabled vectorization. Masked AVX-512 operations handle
remainders of 4–7 lanes on AVX-512VL CPUs.

### How the CPU comparison was run

- Intel Xeon Gold 5118, GCC 13.3, one thread pinned to logical CPU 32.
  The machine was shared and the sibling hardware thread was busy.
  Measurements include that contention. The benchmark lock serialized
  participating benchmarks.
- All builds used `-std=c++17 -O3 -march=native`. The scalar baseline added
  `-DBFP_SCALAR -fno-tree-vectorize`, AVX2 added
  `-mno-avx512f -mprefer-vector-width=256`, and AVX-512 added
  `-mprefer-vector-width=512`. The baseline is the same BFP algorithm.
- Each case processes `floor(4096 / N)` blocks per pass, with seeded data,
  warmup, automatic calibration and a compiler barrier after each pass.
  Each executable reports a median of seven wall-clock samples targeting
  4 ms each. The CSV reports the median across six executions of each
  build. The starting build rotated each round. These are cache-resident
  CPU measurements.
- Run `bash benchmark/bfp/compare.sh` to build, test, and produce one CSV per mode.
  See [the CPU benchmark](../../benchmark/bfp/host.cpp) for the workloads.

### Host validation

All three builds, CMake Release with CTest, and a separate GCC build using
`-fsanitize=address,undefined,float-cast-overflow` passed. Tests use 250
random pairs for each width and each of float and double, for 4,000 pairs.
The reference evaluates arithmetic on the represented operands in long
double with a tolerance of 0.50001 output quantization steps. Tests also
cover zero, cancellation, ties, rounding carry, subnormals, nonfinite input,
invalid divisors, integer extrema and exponent boundaries.

## CUDA validation

The GPU test compares mantissas and exponents exactly against the C++ host
implementation and checks the bytes of the decoded arrays. Each operation
uses 257 blocks per width. The tests include zero denominators, subnormals,
large values, rounding boundaries and a batch ending partway through a CUDA
thread block. The independent long-double accuracy tests run on the CPU.

The [CUDA benchmark](../../tests/bfp/device.cu) processes roughly 4,194,304 values
per launch, rounded down to whole blocks. Each timing is the median of seven
CUDA event samples, with eight launches per sample following a warmup.
All buffers reside on the device. Times exclude allocation and host transfers.
These workloads differ from the CPU benchmark in batch size and data
distribution, so comparing the two directly does not give an end-to-end
speedup.

### MrCharlie

All eight widths passed on a Quadro P400 (SM 6.1, CUDA 12.0, GCC 8).
This exercises the warp shuffle fallback. See the
[112 kernel timings](mrcharlie_cuda.csv). For example, at width 32 the
double-scalar multiply measured 1.045 ns per value and the
corresponding divide measured 1.045 ns per value.
The CUDA toolkit on this host needed an explicit host compiler.
The tested CMake options were `-DBFP_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=61
-DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-8 -DCMAKE_BUILD_TYPE=Release`.
NVIDIA Compute Sanitizer reported zero errors on the P400 in both
`memcheck` and `synccheck` modes.

### Queen Bee

Job 1292523 completed successfully on one NVIDIA A100 80 GB PCIe (SM 8.0,
CUDA 12.2.128, GCC 11.4). This exercises the hardware warp maximum.
All eight widths passed the same bitwise comparisons. The
[112 A100 timings](queenbee_cuda.csv) report nanoseconds per value.
The table converts selected timings to **billions of values per second**.
It measures throughput with device-resident arrays, including any cache
reuse from repeated launches.

| Width | Pack double | Unpack double | Multiply by double | Divide by double |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 99.8 | 108.1 | 104.8 | 104.7 |
| 3 | 59.4 | 116.8 | 52.6 | 52.6 |
| 7 | 84.3 | 119.5 | 70.5 | 70.7 |
| 16 | 84.4 | 119.0 | 78.4 | 78.4 |
| 32 | 83.9 | 119.8 | 78.5 | 78.6 |
| 37 | 86.9 | 118.6 | 91.2 | 91.1 |
| 64 | 117.6 | 119.7 | 143.6 | 143.9 |
| 100 | 111.1 | 117.9 | 148.8 | 148.9 |

The compute job compiled and ran the device code with the following commands
after loading GCC and CUDA.

```sh
nvcc -std=c++17 -O3 -arch=sm_80 -ccbin "$(which g++)" -Iinclude tests/device.cu -o gpu
./gpu
./gpu --bench
```
