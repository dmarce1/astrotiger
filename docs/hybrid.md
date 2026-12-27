# Hybrid block floating point on MrCharlie

[All 112 cases](hybrid.csv) · [Width 64 hardware counters](hybrid_counters.csv) · [Benchmark source](../bench/integer.cpp) · [Hybrid tests](../tests/hybrid.cpp)

**With every kernel warmed before each sample, integer and hybrid BFP
took essentially the same time for block addition, subtraction and
multiplication.** The geometric means over those 24 cases were 2.1495
and 2.1507 ns per value respectively, a 0.06% difference.

Across all 80 arithmetic cases, hybrid took **4.4% less time than original
BFP and 39.0% less than integer BFP**. The original was slightly ahead at
widths 16 and 32. Hybrid had the lowest BFP mean at the other six widths.
Native float and double were faster on average at every width.

## Timing correction

The [previous comparison](https://github.com/dmarce1/bfp/blob/dfb2090b1570dcd64776a42d35d3b0967f0a5c5e/docs/hybrid.md)
rotated the starting format but usually ran integer BFP immediately after
binary64 BFP, then hybrid. At width 64, swapping those two positions reversed
the apparent advantage for addition and multiplication. Their normalized
assembly matched. Performance counters showed that the first integer kernel
spent part of each short sample at a reduced clock frequency after the
preceding AVX-512 workload. This effect is consistent with
[Gottschlag and colleagues' observations](https://os.itec.kit.edu/downloads/gottschlag_2018_avx_induced_frequecy_reduction.pdf#page=1).

The [CPU timer](../bench/cpu_timer.hpp) now runs the same calibrated batch
on the same buffers for at least 6 ms immediately before **every** sample.
It discards that work and reports only the next batch. The five-way
benchmark rotates the starting format in both forward and reverse
order so each format occupies each position twice. These measurements
describe sustained throughput on a shared host. Short mixed workloads
may still experience frequency transitions.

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
| 1 | 0.2531 | 0.5742 | 9.9418 | 14.9388 | 9.7048 | 1.024× | 1.539× |
| 3 | 0.2343 | 0.5700 | 5.5662 | 9.8862 | 5.1859 | 1.073× | 1.906× |
| 7 | 0.2370 | 0.5794 | 3.6142 | 5.1355 | 3.4630 | 1.044× | 1.483× |
| 16 | 0.2669 | 0.6088 | 1.2084 | 2.3201 | 1.2117 | 0.997× | 1.915× |
| 32 | 0.2552 | 0.5774 | 0.8420 | 1.6455 | 0.8605 | 0.978× | 1.912× |
| 37 | 0.2106 | 0.5732 | 0.9996 | 1.5624 | 0.9274 | 1.078× | 1.685× |
| 64 | 0.2558 | 0.5843 | 0.8597 | 1.1349 | 0.7860 | 1.094× | 1.444× |
| 100 | 0.2302 | 0.5740 | 0.8369 | 1.0345 | 0.7719 | 1.084× | 1.340× |
| All | 0.2423 | 0.5800 | 1.8650 | 2.9218 | 1.7832 | 1.046× | 1.639× |

## Arithmetic by operation

The table averages across the eight widths. The suffix on scalar operations
indicates the scalar type. Block operations on native arrays are elementwise.

| Operation | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `mul_f64` | 0.2805 | 0.4176 | 1.5305 | 2.8359 | 1.5484 | 0.988× | 1.832× |
| `div_f64` | 0.7894 | 0.7972 | 1.4170 | 4.8094 | 1.4153 | 1.001× | 3.398× |
| `mul_f32` | 0.1036 | 0.4147 | 1.5073 | 1.8924 | 1.5144 | 0.995× | 1.250× |
| `div_f32` | 0.2441 | 0.7842 | 1.3928 | 4.8312 | 1.4208 | 0.980× | 3.400× |
| `mul_i32` | 0.1058 | 0.4210 | 1.5329 | 1.7144 | 1.5633 | 0.981× | 1.097× |
| `div_i32` | 0.2485 | 0.7878 | 1.4069 | 2.6710 | 1.4198 | 0.991× | 1.881× |
| `add_block` | 0.2646 | 0.5314 | 2.6964 | 2.2285 | 2.2357 | 1.206× | 0.997× |
| `sub_block` | 0.2649 | 0.5251 | 2.6989 | 2.2411 | 2.2429 | 1.203× | 0.999× |
| `mul_block` | 0.2607 | 0.5212 | 2.2785 | 1.9885 | 1.9839 | 1.148× | 1.002× |
| `div_block` | 0.2591 | 0.8259 | 3.1263 | 7.9974 | 3.1230 | 1.001× | 2.561× |

Across widths, the hybrid and integer geometric means for addition,
subtraction and multiplication differed by at most 0.33% for each operation.
The largest advantage over integer BFP came from division. For block
division, integer BFP took 2.56× as long as hybrid. For scalar division
the hybrid reuses a normalized reciprocal and beats double in 14 of 24
cases. Native division uses ordinary C++ semantics under the tested flags.

## Width 64 in detail

| Operation | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0785 | 0.3395 | 0.7265 | 0.7187 | 0.6486 | 1.120× | 1.108× |
| `pack_f64` | 0.2738 | 0.2965 | 0.6966 | 0.6947 | 0.6880 | 1.012× | 1.010× |
| `unpack_f32` | 0.0780 | 0.2740 | 0.1226 | 0.1229 | 0.1389 | 0.883× | 0.885× |
| `unpack_f64` | 0.3487 | 0.2641 | 0.4630 | 0.4558 | 0.4727 | 0.979× | 0.964× |
| `mul_f64` | 0.2865 | 0.4155 | 0.6005 | 0.9195 | 0.6373 | 0.942× | 1.443× |
| `div_f64` | 0.7752 | 0.7749 | 0.6264 | 1.5057 | 0.6247 | 1.003× | 2.410× |
| `mul_f32` | 0.1373 | 0.4234 | 0.6035 | 0.6382 | 0.6405 | 0.942× | 0.996× |
| `div_f32` | 0.2423 | 0.8467 | 0.6751 | 1.6349 | 0.6871 | 0.982× | 2.379× |
| `mul_i32` | 0.1227 | 0.4246 | 0.6000 | 0.6046 | 0.6393 | 0.939× | 0.946× |
| `div_i32` | 0.2422 | 0.7751 | 0.6264 | 0.8875 | 0.6232 | 1.005× | 1.424× |
| `add_block` | 0.2708 | 0.5232 | 1.3143 | 0.9762 | 0.9302 | 1.413× | 1.049× |
| `sub_block` | 0.2746 | 0.5234 | 1.3827 | 0.9797 | 0.9715 | 1.423× | 1.008× |
| `mul_block` | 0.2705 | 0.5091 | 1.2359 | 0.8700 | 0.8522 | 1.450× | 1.021× |
| `div_block` | 0.2713 | 0.8759 | 1.7049 | 5.4976 | 1.6732 | 1.019× | 3.286× |

At width 64, hybrid and integer block addition both retired about 4.51
instructions per value. For block division, hybrid and the original each
retired about 4.07, while integer division retired 9.52. The same choice of
kernel is visible for double scalar multiplication at 2.18 instructions for
hybrid and the original versus 6.23 for integer BFP. These are whole-process
user-mode counts divided by the 16,777,216 values in each profile, including
one-time input setup in the numerator. Profiles ran separately from timings.

## Conversion by operation

These four operations are excluded from the arithmetic summaries. For native
arrays, a same-format conversion is a copy. For BFP the operations call
`load` and `store`. All three BFP types use the same source for conversions.

| Operation | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0614 | 0.3456 | 1.3843 | 1.2952 | 1.3687 | 1.011× | 0.946× |
| `pack_f64` | 0.2733 | 0.2930 | 1.8271 | 1.8143 | 1.7931 | 1.019× | 1.012× |
| `unpack_f32` | 0.0669 | 0.2770 | 0.3019 | 0.3634 | 0.2972 | 1.016× | 1.223× |
| `unpack_f64` | 0.3237 | 0.2746 | 0.5909 | 0.6352 | 0.5837 | 1.012× | 1.088× |

## Run-to-run behavior and limits

Each row here summarizes 80 arithmetic cases from one complete invocation.

| Run | Float | Double | BFP original | BFP integer | BFP hybrid | Original / hybrid | Integer / hybrid |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.2562 | 0.6131 | 1.9352 | 3.0376 | 1.8470 | 1.048× | 1.645× |
| 2 | 0.2419 | 0.5734 | 1.8412 | 2.8607 | 1.7556 | 1.049× | 1.629× |
| 3 | 0.2424 | 0.5800 | 1.8951 | 2.9533 | 1.8058 | 1.049× | 1.635× |

Individual cases can still vary. At width 64 the three addition runs took
0.9315, 0.9762 and 1.0307 ns/value for integer, and 0.9302, 0.9288 and
0.9335 for hybrid. For multiplication the faster implementation changed
between runs. The remaining differences in individual cells do not
establish a faster algorithm for these shared kernels. Some conversion
results also differ even though the three BFP types share the source.

## Reproduction and tests

MrCharlie, Intel Xeon Gold 5118, GCC 13.3.0, one thread pinned to logical
CPU 17 with sibling locks 17 and 41 held. A shared benchmark lock serialized
cooperating timing jobs. Other work ran on the host. Each case used
`floor(4096/N)` whole blocks, a small cache-resident workload. The same
[deterministic inputs and constants](../bench/formats.hpp) were used for
all formats. Input values are exactly representable in each. Scalar factors
are compile-time constants, and native float operations with a double
scalar follow the usual C++ promotions.

Calibration targets a 2 ms measured batch. Each executable invocation
reports the median of ten warmed samples for each case and format.
The [CSV](hybrid.csv) reports the per-cell median of three invocations.
The timing tables except the run-by-run table use those cell medians.
Each invocation checked every result against a long double reference
outside the timed region. The [aggregation script](../bench/median.py)
checks for missing or duplicate cases and nonfinite or nonpositive timings.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=ON -DCMAKE_CXX_FLAGS=-mprefer-vector-width=512
cmake --build build
ctest --test-dir build --output-on-failure
for i in 1 2 3; do taskset -c 17 ./build/bfp_integer_bench > "cpu$i.csv"; done
python3 bench/median.py cpu1.csv cpu2.csv cpu3.csv > median.csv
taskset -c 17 perf stat -e instructions:u,cycles:u ./build/bfp_integer_bench --profile hybrid add_block
```

Use an available CPU on the machine running the benchmark. The width 64
profile accepts `float`, `double`, `old`, `integer` or `hybrid` and one
arithmetic operation name. Each profile has a fixed 4,096 passes of 4,096
values and is separate from the elapsed-time benchmark.

The host, hybrid and integer release suites passed on MrCharlie. The
standalone and three-format CPU benchmarks each completed all 112 cases
with the same warmup helper. The [timer regression test](../tests/cpu_timer.cpp)
passed on Sagan. It uses simulated batch durations to check that each
sample starts a new warmup and discards the right batches. The integer
reference test uses Boost.Multiprecision headers.
