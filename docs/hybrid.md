# Hybrid block floating point on MrCharlie

[All 112 cases](hybrid.csv) · [Width 64 hardware counters](hybrid_counters.csv) · [Benchmark source](../bench/integer.cpp) · [Hybrid tests](../tests/hybrid.cpp)

**Hybrid had the lowest geometric mean arithmetic time of the three BFP
implementations at every width.** Across 80 arithmetic cases it took 12.6%
less time than the original and 34.8% less than integer BFP. It took 3.04×
as long as double and 7.23× as long as float. At width 64 those gaps narrowed
to 1.30× and 2.87×.

## Which kernels run

`bfp::hybrid_block<N>` has the same representation, size and operators as
`bfp::block<N>`. The operator selects a kernel at compile time. There is no
per-block mode flag, conversion between block types or runtime dispatch.

| Operation | Hybrid kernel | Rounding |
| --- | --- | --- |
| Block add, subtract and multiply | Widened integer arithmetic and shifts, with AVX-512 where available | Nearest even on the exact result of the represented inputs |
| Block divide | Binary64 quotient per lane | Binary64 intermediate then block quantization |
| Scalar multiply and divide | Binary64 scaling, with a normalized reciprocal for division | Binary64 intermediate then block quantization |
| Pack and unpack | Shared conversion code | Same as the original type |

The split follows the [earlier integer measurements](integer.md).
[XMOS XMath](https://www.xmos.com/documentation/XM-014926-PC/pdf/xcore_math_programming_guide.pdf#page=160)
uses operation-specific shifts and headroom. [Kohl, McCormick and Tamstorf,
Algorithm 1](https://arxiv.org/pdf/2307.00124#page=7) describe widened
intermediates and normalization. We found no close precedent for this
particular assignment of integer and binary64 kernels.

The precision difference can be visible. Take a mantissa of 2³¹ − 1 at
exponent zero and multiply by 2³⁰ + 2. The block multiplier gives mantissa
2³⁰ + 1 at exponent 31. The scalar multiplier gives 2³⁰ + 2 at the same
exponent because binary64 rounds an intermediate to a halfway point.
Use `integer_block<N>` for exact arithmetic rounding throughout, including
division and scalar operations. The original type remains the default.

## Arithmetic by width

Times are **nanoseconds per value**. Lower is better. Each row is the
geometric mean across ten arithmetic operations. The last two columns are
speedups, so values above 1 favor hybrid. All widths and operations carry
equal weight in the overall geometric mean.

| Width | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.2756 | 0.6337 | 12.0962 | 16.2507 | 10.1978 | 1.186× | 1.594× |
| 3 | 0.2450 | 0.5939 | 7.5630 | 8.4903 | 5.2945 | 1.428× | 1.604× |
| 7 | 0.2623 | 0.6429 | 4.2110 | 4.6955 | 3.8407 | 1.096× | 1.223× |
| 16 | 0.2828 | 0.6454 | 1.3688 | 1.9763 | 1.2554 | 1.090× | 1.574× |
| 32 | 0.2860 | 0.6438 | 1.0515 | 1.7222 | 1.0067 | 1.045× | 1.711× |
| 37 | 0.2376 | 0.6436 | 1.1758 | 1.7882 | 1.0375 | 1.133× | 1.724× |
| 64 | 0.2911 | 0.6434 | 0.9301 | 1.1829 | 0.8341 | 1.115× | 1.418× |
| 100 | 0.2593 | 0.6385 | 0.9267 | 1.2617 | 0.8460 | 1.095× | 1.491× |
| All | 0.2668 | 0.6354 | 2.2065 | 2.9595 | 1.9292 | 1.144× | 1.534× |

## Arithmetic by operation

The table averages across the eight widths. The suffix on scalar operations
indicates the scalar type. Block operations on native arrays are elementwise.

| Operation | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `mul_f64` | 0.3052 | 0.4620 | 1.9857 | 3.0089 | 1.6878 | 1.176× | 1.783× |
| `div_f64` | 0.8952 | 0.8730 | 1.5626 | 3.6828 | 1.5373 | 1.016× | 2.396× |
| `mul_f32` | 0.1158 | 0.4623 | 1.9878 | 1.9698 | 1.6913 | 1.175× | 1.165× |
| `div_f32` | 0.2798 | 0.8644 | 1.5501 | 3.6539 | 1.5290 | 1.014× | 2.390× |
| `mul_i32` | 0.1136 | 0.4654 | 2.0080 | 1.8783 | 1.7055 | 1.177× | 1.101× |
| `div_i32` | 0.2833 | 0.8645 | 1.5888 | 2.9710 | 1.5589 | 1.019× | 1.906× |
| `add_block` | 0.2880 | 0.5797 | 3.1115 | 2.4709 | 2.3793 | 1.308× | 1.038× |
| `sub_block` | 0.2846 | 0.5773 | 3.1419 | 2.5072 | 2.4180 | 1.299× | 1.037× |
| `mul_block` | 0.2874 | 0.5756 | 2.8002 | 2.2210 | 2.1469 | 1.304× | 1.035× |
| `div_block` | 0.2724 | 0.8595 | 3.2767 | 8.4166 | 3.2407 | 1.011× | 2.597× |

Hybrid beat the original in 23 of the 24 block add, subtract and multiply
cases. The exception was width 1 multiplication, which took 13.64 ns per
value versus 13.11 ns. For division by a scalar, hybrid beat native double
for all three scalar types at every tested width from 16 through 100.
The BFP kernel can reuse a reciprocal. Native division retains ordinary C++
division semantics under the tested compiler flags.

## Width 64 in detail

| Operation | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0960 | 0.3877 | 0.7103 | 0.5548 | 0.7095 | 1.001× | 0.782× |
| `pack_f64` | 0.3150 | 0.3780 | 0.7809 | 0.7735 | 0.7748 | 1.008× | 0.998× |
| `unpack_f32` | 0.0976 | 0.3114 | 0.1411 | 0.1439 | 0.1592 | 0.886× | 0.904× |
| `unpack_f64` | 0.3998 | 0.3352 | 0.5274 | 0.5176 | 0.5215 | 1.011× | 0.992× |
| `mul_f64` | 0.3247 | 0.4761 | 0.6267 | 1.0182 | 0.6079 | 1.031× | 1.675× |
| `div_f64` | 0.9700 | 0.8765 | 0.7029 | 1.1026 | 0.7067 | 0.995× | 1.560× |
| `mul_f32` | 0.1404 | 0.4713 | 0.6477 | 0.7234 | 0.6463 | 1.002× | 1.119× |
| `div_f32` | 0.3031 | 0.8769 | 0.7144 | 1.0955 | 0.7058 | 1.012× | 1.552× |
| `mul_i32` | 0.1465 | 0.4750 | 0.6553 | 0.6905 | 0.6383 | 1.027× | 1.082× |
| `div_i32` | 0.3023 | 0.8776 | 0.7129 | 1.0880 | 0.7139 | 0.999× | 1.524× |
| `add_block` | 0.2923 | 0.5735 | 1.4822 | 1.1690 | 1.0536 | 1.407× | 1.110× |
| `sub_block` | 0.2994 | 0.5781 | 1.4540 | 1.1701 | 1.0535 | 1.380× | 1.111× |
| `mul_block` | 0.3031 | 0.5823 | 1.3803 | 1.0656 | 0.9634 | 1.433× | 1.106× |
| `div_block` | 0.2776 | 0.8764 | 1.7104 | 5.5081 | 1.7064 | 1.002× | 3.228× |

At width 64, hybrid and integer block addition both retired about 4.51
instructions per value. For block division, hybrid and the original each
retired about 4.07, while integer division retired 9.52. The same choice of
kernel is visible for double scalar multiplication at 2.18 instructions for
hybrid and the original versus 5.55 for integer BFP. These are whole-process
user-mode counts divided by the 16,777,216 values in each profile, including
one-time input setup in the numerator. Profiles ran separately from timings.

## Conversion by operation

These four operations are excluded from the arithmetic summaries. For native
arrays, a same-format conversion is a copy. For BFP the operations call
`load` and `store`. All three BFP types use the same source for conversions.

| Operation | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0680 | 0.3739 | 1.5654 | 1.4015 | 1.4679 | 1.066× | 0.955× |
| `pack_f64` | 0.3006 | 0.3670 | 2.0947 | 2.0471 | 2.0241 | 1.035× | 1.011× |
| `unpack_f32` | 0.0813 | 0.3101 | 0.3973 | 0.3561 | 0.3620 | 1.098× | 0.984× |
| `unpack_f64` | 0.3621 | 0.3301 | 0.6316 | 0.5953 | 0.5905 | 1.070× | 1.008× |

## Run-to-run behavior and limits

Each row here summarizes 80 arithmetic cases from one complete invocation.

| Run | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.2689 | 0.6400 | 2.2440 | 3.0170 | 1.9614 | 1.144× | 1.538× |
| 2 | 0.2651 | 0.6279 | 2.1863 | 2.9439 | 1.9204 | 1.138× | 1.533× |
| 3 | 0.2631 | 0.6266 | 2.2070 | 2.9615 | 1.9231 | 1.148× | 1.540× |

The same source kernel can have different timings in separate template
instantiations. For example, width 3 multiplication by a double used the
binary64 path for both original and hybrid, yet took 9.04 and 4.48 ns per
value respectively. The measurements do not isolate the cause. Excluding
width 3 leaves hybrid 1.108× faster than the original across 70 cases.

As a cross-check, one can take the measured integer times for the three
integer operations and the original times for the other seven. This
**estimate** gives 2.060 ns per value, or 1.071× versus the original
and 1.437× versus integer BFP. The tables report the actual hybrid runs.
The 1.144× measured gain over the original includes effects beyond the
choice of arithmetic. Small differences may change with compiler, layout
and competing work on this shared machine.

## Reproduction and tests

MrCharlie, Intel Xeon Gold 5118, GCC 13.3.0, one thread pinned to logical
CPU 22, holding the CPU 22 and 46 sibling locks. The cooperating benchmark
lock serialized timings. Other work ran on the host. Each case used
`floor(4096/N)` whole blocks, a small cache-resident workload. The same
[deterministic inputs and constants](../bench/formats.hpp) were used for
all formats. Input values are exactly representable in each. Scalar factors
are compile-time constants, and native float operations with a double
scalar follow the usual C++ promotions.

Each format warmed up and calibrated to about 2 ms per sample. Ten samples
per case rotated the five formats through each position twice. The CSV
takes the median of three run medians for each format and case. Every run
checked each output value against a long double reference outside timing.
The benchmark aborts on failure.

```sh
g++ -O3 -DNDEBUG -std=c++17 -Iinclude -march=native -mprefer-vector-width=512 bench/integer.cpp -o hbench
for i in 1 2 3; do taskset -c 22 ./hbench > "cpu$i.csv"; done
taskset -c 22 perf stat -e instructions:u,cycles:u ./hbench --profile hybrid add_block
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=ON -DCMAKE_CXX_FLAGS=-mprefer-vector-width=512
cmake --build build --target bfp_test bfp_hybrid_test bfp_integer_test
ctest --test-dir build --output-on-failure
```

The CMake benchmark target is `bfp_integer_bench`. The width 64 profile
accepts `float`, `double`, `old`, `integer` or `hybrid` and one arithmetic
operation name. The integer reference test uses Boost.Multiprecision headers.

All three release suites passed. The hybrid suite also passed with explicit
SIMD and compiler vectorization disabled, and in an AddressSanitizer,
UndefinedBehaviorSanitizer and float-cast-overflow build. It checks exact
mantissas and exponents against the selected backend, near-tie cases,
compound operators, conversions, exponent limits and errors for all eight
widths. The existing CUDA test compiled on MrCharlie. The hybrid type is CPU-only.
