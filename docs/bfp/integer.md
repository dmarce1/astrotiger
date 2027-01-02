# Integer SIMD versus binary64 intermediates on MrCharlie

[All 80 timings](integer.csv) · [Hardware counters](integer_counters.csv) · [Original benchmark](https://github.com/dmarce1/bfp/blob/de2e4014752ddb48139760420a1ba7f029ed1284/bench/integer.cpp) · [Exact tests](../../tests/bfp/integer.cpp)

These historical results use commit `de2e401` and predate per-sample CPU
warmup. The [corrected five-way comparison](hybrid.md) also covers the
hybrid policy and the four array conversions.

**Integer SIMD improved block addition, subtraction and multiplication at every
tested width.** The gains at width 64 were 15%, 18% and 22% less elapsed time,
respectively. Block division took 3.22 times as long. With all ten operations
weighted equally at all eight widths, the integer implementation took 35%
more time overall. The original backend remains the default.

## Why native arrays win

The Gold 5118 processes 16 floats or eight doubles per AVX-512 register.
Independent array operations can load, compute and store without waiting
for adjacent lanes. The BFP implementation must first align exponents for
addition, or form wide products for multiplication. It then finds the largest
magnitude across the block, selects one output exponent, rounds each lane and
narrows the results to 32 bits. The maximum reduction introduces a dependency
across lanes. The cost per value is especially high for small blocks.

The original implementation also converts between integers and doubles.
Disassembly confirmed packed conversion instructions. Integer arithmetic
removes these conversions from the arithmetic kernels, but intermediate sums
and products still need 64-bit lanes. Rounding to nearest with ties to even
takes several integer operations. The stored mantissas occupy 32 bits in both
versions.

At width 64 the addition profile retired about **0.51 instructions per value**
for float, **0.88** for double, **4.18** for the original BFP and **4.51** for
integer BFP. For block division those counts were 0.51, 0.88, 4.07 and 9.52.
These are instructions per result, including vector instructions. Instruction
counts and elapsed time can move differently because of execution latency,
throughput and dependencies. Profiles and elapsed-time measurements ran separately.

## Timings

Nanoseconds per value, lower is better. The last column is the original BFP
time divided by the integer BFP time. Values above 1 favor integer BFP.
The first table uses a geometric mean across scalar multiply and divide with
three scalar types, plus four two-array operations. Conversions are unchanged
and excluded.

| Width | Float | Double | BFP binary64 | BFP integer | Integer speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.2909 | 0.6440 | 11.63 | 17.10 | 0.68× |
| 3 | 0.2648 | 0.6506 | 8.128 | 8.927 | 0.91× |
| 7 | 0.2644 | 0.6520 | 4.260 | 4.713 | 0.90× |
| 16 | 0.2910 | 0.6472 | 1.474 | 1.976 | 0.75× |
| 32 | 0.2916 | 0.6479 | 1.057 | 1.772 | 0.60× |
| 37 | 0.2477 | 0.6494 | 1.173 | 1.803 | 0.65× |
| 64 | 0.2854 | 0.6463 | 0.9516 | 1.228 | 0.78× |
| 100 | 0.2835 | 0.6573 | 0.9556 | 1.322 | 0.72× |
| overall | 0.2770 | 0.6493 | 2.255 | 3.044 | 0.74× |

### Width 64 by operation

| Operation | Float | Double | BFP binary64 | BFP integer | Integer speedup |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `mul_f64` | 0.330 | 0.479 | 0.707 | 1.120 | 0.63× |
| `div_f64` | 0.877 | 0.876 | 0.698 | 1.097 | 0.64× |
| `mul_f32` | 0.150 | 0.478 | 0.706 | 0.768 | 0.92× |
| `div_f32` | 0.274 | 0.876 | 0.699 | 1.110 | 0.63× |
| `mul_i32` | 0.150 | 0.471 | 0.704 | 0.756 | 0.93× |
| `div_i32` | 0.274 | 0.876 | 0.702 | 1.114 | 0.63× |
| `add_block` | 0.296 | 0.583 | 1.473 | 1.250 | 1.18× |
| `sub_block` | 0.302 | 0.589 | 1.452 | 1.195 | 1.21× |
| `mul_block` | 0.296 | 0.582 | 1.385 | 1.074 | 1.29× |
| `div_block` | 0.277 | 0.876 | 1.708 | 5.502 | 0.31× |

## Implementation

`bfp::integer_block<N>` uses the same mantissa and exponent fields as the
default block. The arithmetic path operates on integers, including decoding
float and double scalar bits. Array input and output still use the existing
conversion routines. The integer policy can differ from the original near
ties and for integer scalars beyond the exact binary64 range.

- **Add and subtract.** Align at the finer exponent with a left shift. When
  the exponent gap is at least 32, each smaller mantissa contributes strictly
  less than half an output unit. Handle canonical zero separately.
- **Multiply.** Form full signed 32 × 32 → 64 products using `vpmuldq`.
  Both addition and multiplication reduce the absolute peak, account for a
  possible rounding carry and pack with signed shifts, parity and rounding bias.
- **Scalar factors.** Remove powers of two and use a short multiply for small
  significands. For wider coefficients and scalar reciprocals, two partial
  products retain the high portion of the exact product. A near-tie test
  sends ambiguous blocks to an exact 128-bit integer calculation.
- **Block division.** A scalar integer divide per lane initially took about
  14 ns/value at width 64. The final vector path normalizes the divisors,
  seeds a reciprocal from a 512-byte table, and uses two fixed-point Newton
  steps with downward rounding. For normalized divisors the initial relative
  error is below 1/256. For each step its bound becomes the previous bound
  squared plus 2.01 × 2⁻³¹. After two steps, the quotient estimate is low
  by less than three units for a quotient below 2³¹. Two masked corrections
  recover the exact quotient and remainder, then the remainder resolves
  nearest-even rounding. Rare carry and exponent-limit cases, short blocks
  and unsupported architectures use the integer fallback.

The widened intermediates and maximum reduction follow the approach in
[Kohl, McCormick and Tamstorf, Algorithm 1](https://arxiv.org/pdf/2307.00124#page=7).
[XMOS XMath](https://www.xmos.com/documentation/XM-014926-PC/pdf/xcore_math_programming_guide.pdf#page=45)
describes headroom and alignment in 32-bit BFP. [SEGGER's fixed-point
division note](https://blog.segger.com/algorithms-for-division-part-4-using-newtons-method/)
describes reciprocal refinement followed by quotient correction. The
normalization, rounding and AVX-512 implementation are specific to this format.

## Measurement and validation

MrCharlie, Xeon Gold 5118, GCC 13.3, one thread pinned to logical CPU 15
with both sibling locks held. The host was shared. A separate lock serialized
participating benchmarks. Each case used `floor(4096/N)` complete blocks.
The four implementations received the same [exactly representable input
arrays and scalar constants](../../benchmark/bfp/formats.hpp), with one warmup followed by eight
samples in rotating order. Each sample targeted 2 ms. The CSV gives the
median across three runs of the within-run median. Small margins can vary.
The scalar factors are compile-time constants, so the compiler can reuse
coefficient calculations across blocks.

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoii_bfp.XXXXXXXX)
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -Iinclude benchmark/bfp/integer.cpp -o "$build/ibench"
taskset -c 15 "$build/ibench"
taskset -c 15 perf stat -r 3 -e instructions:u,cycles:u "$build/ibench" --profile integer add_block
```

The profile accepts `float`, `double`, `old` and `integer` and each operation
name in the table above. Each invocation processes 4,096 passes of 4,096
values at width 64. Counters cover the entire process, including initialization.
For the tested integer addition, multiplication, division and double-scalar
kernels the packed 512-bit double arithmetic count was 1,024 in each run,
accounted for by packing the two input arrays once. Original BFP addition
recorded 8,389,632 including the same setup.

The CMake targets are `bfp_integer_bench` and `bfp_integer_test`. The latter
uses Boost.Multiprecision headers for a test-only independent rational
reference. Checks cover all eight widths, cancellation, signed ties,
exponent limits, scalar extremes and all 128 reciprocal seed bins. Host and
integer CTest passed, as did the integer tests with SIMD disabled and in a
separate AddressSanitizer/UndefinedBehaviorSanitizer build. The existing CUDA
test also compiled on MrCharlie. This experiment changes only CPU arithmetic.
