# Five CPU formats on MrCharlie

27 December 2026 · [AVX2](hybrid_avx2.csv) · [AVX-512VL, 256 bits](hybrid_avx512vl.csv) · [AVX-512, 512 bits](hybrid.csv) · [Benchmark](../bench/integer.cpp)

**With matching page offsets, float arithmetic took 0.26% longer with
AVX-512VL than with AVX2.** Full-width AVX-512 had the lowest arithmetic
mean for float and all three BFP formats. Hybrid BFP was fastest among
the BFP formats at 1.4009 ns/value with AVX-512, about 19% less time than
hybrid with either 256-bit build. Double was fastest with AVX-512VL,
within 0.4% of AVX2.

Times are **nanoseconds per value**. Lower is better. Each CSV has the same 112 width and operation pairs for all five formats. The three builds together cover 1,680 timings. Each cell is the median of ten warmed samples from one full invocation per build. The tables give geometric means of those cell medians with equal weight for each width and operation.

## Arithmetic across all eight widths

Ten arithmetic operations per width give 80 cases per format.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1545 | 0.1549 | 0.1330 |
| Double | 0.3296 | 0.3286 | 0.3397 |
| Original BFP | 1.6386 | 1.8294 | 1.4313 |
| Integer BFP | 3.9493 | 2.7836 | 2.2122 |
| Hybrid BFP | 1.7260 | 1.7265 | 1.4009 |

## Block arithmetic

The 32 cases here cover elementwise addition, subtraction, multiplication and division.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1398 | 0.1408 | 0.1393 |
| Double | 0.3152 | 0.3151 | 0.3202 |
| Original BFP | 2.5542 | 2.4320 | 2.0196 |
| Integer BFP | 4.1177 | 3.0324 | 2.4331 |
| Hybrid BFP | 2.8692 | 2.1987 | 1.9146 |

Across the four float block operations AVX-512VL took 0.76% longer than
AVX2. The earlier large gap did not recur. For integer and hybrid BFP, the
three shared kernels (add, subtract and multiply) agreed within 0.5% in
each build when averaged over all 24 cases.

## Scalar arithmetic

The 48 cases here cover multiplication and division by a double, float or integer.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1652 | 0.1651 | 0.1290 |
| Double | 0.3396 | 0.3378 | 0.3533 |
| Original BFP | 1.2189 | 1.5131 | 1.1377 |
| Integer BFP | 3.8408 | 2.6292 | 2.0762 |
| Hybrid BFP | 1.2300 | 1.4695 | 1.1375 |

## Conversions

The 32 conversion cases cover packing and unpacking arrays of floats and doubles. The arithmetic tables exclude them.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1165 | 0.1045 | 0.0708 |
| Double | 0.1733 | 0.1719 | 0.1687 |
| Original BFP | 0.6917 | 0.6837 | 0.6473 |
| Integer BFP | 0.6935 | 0.6754 | 0.6314 |
| Hybrid BFP | 0.7114 | 0.6737 | 0.6497 |

## What changed

Previously the allocator could place the output a short distance ahead of
an input modulo 4,096. For example, the two float inputs and output started
at offsets 768, 784 and 800 in a width 64 trace. A 32-byte store and the
next iteration's first load then have identical low 12 address bits.
[Intel's optimization manual](https://cdrdv2-public.intel.com/814198/248966-Optimization-Reference-Manual-V1-049.pdf#page=492)
describes the possible false dependence. This placement affected both
256-bit builds. It does not explain why only one slowed down in an earlier
run, a difference that disappeared on repetition.

The [benchmark allocator](../bench/buffer.hpp) places **every array base
at offset zero modulo 4,096**. The two source pairs, the two inputs and
output for each format, and the five destinations for each of two unpack
operations give 29 checks at each width. The data within each array are
still contiguous. Block size, stride and library support for unaligned
inputs are unchanged. The standalone profiles use the same allocation
path. The checks run in release builds, outside the timed loops.

The [earlier comparison](https://github.com/dmarce1/bfp/blob/073a3f946cc9ec1dd806b2e8d0d1c9d14ebba10a/docs/hybrid.md)
introduced per-sample warmup to limit carryover from AVX frequency
transitions. The [timer](../bench/cpu_timer.hpp) still repeats the exact
calibrated batch for at least 6 ms immediately before measuring a batch
targeting 2 ms. The five formats each occupy each position twice across
five forward and five reverse rotations.

## Workload and interpretation

MrCharlie is an Intel Xeon Gold 5118 system with 4 KiB base pages. Each
invocation ran one thread pinned to logical CPU 18, reserving its sibling
42 and holding the global timing lock. Other teams paused their jobs on
the machine. Host and sibling activity below use differences in Linux
`/proc/stat` across each invocation. The host average includes the test.

At width N each block array contains `floor(4096/N)` complete blocks.
Native arrays hold `N * floor(4096/N)` values. This measures repeated passes over a small working
set. These results need not carry over to different offsets, streaming
arrays or short, mixed workloads. [Inputs](../bench/formats.hpp) are
deterministic and exactly representable in all five formats. Native
arithmetic uses normal C++ promotions. The scalar factors are compile-time
constants. Native same-format conversions are copies. BFP conversions
use `load` and `store`. Each invocation checks every result against a
long double reference after timing.

## Arithmetic by width

### AVX2

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1537 | 0.3297 | 8.8738 | 13.3612 | 8.4480 |
| 3 | 0.1553 | 0.3302 | 5.0500 | 8.6959 | 4.7015 |
| 7 | 0.1551 | 0.3295 | 2.5084 | 4.7631 | 2.5595 |
| 16 | 0.1538 | 0.3301 | 1.1464 | 3.2224 | 1.2373 |
| 32 | 0.1544 | 0.3317 | 0.8763 | 2.6248 | 0.9727 |
| 37 | 0.1555 | 0.3283 | 0.9656 | 2.6883 | 1.0972 |
| 64 | 0.1545 | 0.3301 | 0.6862 | 2.1475 | 0.7748 |
| 100 | 0.1538 | 0.3273 | 0.6948 | 2.1898 | 0.7573 |

### AVX-512VL

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1549 | 0.3328 | 14.0950 | 12.8065 | 11.5279 |
| 3 | 0.1549 | 0.3285 | 6.4603 | 8.4062 | 5.9025 |
| 7 | 0.1552 | 0.3284 | 2.8797 | 4.0721 | 2.8436 |
| 16 | 0.1544 | 0.3285 | 1.0530 | 2.2146 | 1.0707 |
| 32 | 0.1555 | 0.3259 | 0.9407 | 1.6267 | 0.8225 |
| 37 | 0.1556 | 0.3290 | 1.2058 | 1.6666 | 1.1680 |
| 64 | 0.1551 | 0.3262 | 0.6323 | 1.2089 | 0.6391 |
| 100 | 0.1538 | 0.3292 | 0.6335 | 1.1329 | 0.6207 |

### AVX-512

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1318 | 0.3391 | 8.8137 | 12.7154 | 8.4798 |
| 3 | 0.1345 | 0.3400 | 5.0051 | 7.3252 | 4.6648 |
| 7 | 0.1341 | 0.3411 | 2.9211 | 3.6300 | 2.8231 |
| 16 | 0.1323 | 0.3383 | 0.9336 | 1.4438 | 0.9174 |
| 32 | 0.1323 | 0.3384 | 0.6812 | 1.2937 | 0.6978 |
| 37 | 0.1352 | 0.3395 | 0.7792 | 1.2969 | 0.7592 |
| 64 | 0.1319 | 0.3384 | 0.5319 | 0.8292 | 0.5208 |
| 100 | 0.1321 | 0.3427 | 0.5185 | 0.8446 | 0.5249 |

## Time by operation

All eight widths contribute to each row. The suffix gives the type of the scalar or the array being converted.

### AVX2

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0806 | 0.1925 | 1.2213 | 1.1762 | 1.2236 |
| `pack_f64` | 0.1477 | 0.1762 | 1.8840 | 1.8798 | 1.8881 |
| `unpack_f32` | 0.0805 | 0.1492 | 0.2323 | 0.2439 | 0.2590 |
| `unpack_f64` | 0.1923 | 0.1783 | 0.4283 | 0.4288 | 0.4281 |
| `mul_f64` | 0.2514 | 0.1837 | 1.2728 | 4.3693 | 1.2874 |
| `div_f64` | 0.6289 | 0.6284 | 1.1697 | 5.6343 | 1.1740 |
| `mul_f32` | 0.0577 | 0.1832 | 1.2671 | 2.3896 | 1.2858 |
| `div_f32` | 0.1968 | 0.6284 | 1.1736 | 6.0990 | 1.1870 |
| `mul_i32` | 0.0576 | 0.1836 | 1.2675 | 2.0715 | 1.2835 |
| `div_i32` | 0.1967 | 0.6285 | 1.1686 | 4.3195 | 1.1695 |
| `add_block` | 0.1253 | 0.2505 | 2.5669 | 2.9830 | 2.9834 |
| `sub_block` | 0.1245 | 0.2497 | 2.5614 | 3.0723 | 3.0846 |
| `mul_block` | 0.1244 | 0.2512 | 2.3103 | 2.6317 | 2.6290 |
| `div_block` | 0.1967 | 0.6284 | 2.8021 | 11.9197 | 2.8010 |

### AVX-512VL

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0806 | 0.1920 | 1.3905 | 1.3507 | 1.3950 |
| `pack_f64` | 0.1468 | 0.1758 | 1.6781 | 1.6485 | 1.6831 |
| `unpack_f32` | 0.0523 | 0.1475 | 0.2591 | 0.2594 | 0.2398 |
| `unpack_f64` | 0.1928 | 0.1753 | 0.3614 | 0.3603 | 0.3660 |
| `mul_f64` | 0.2518 | 0.1820 | 1.6554 | 2.6578 | 1.5179 |
| `div_f64` | 0.6289 | 0.6284 | 1.4241 | 3.8903 | 1.4270 |
| `mul_f32` | 0.0576 | 0.1812 | 1.6504 | 1.7198 | 1.5092 |
| `div_f32` | 0.1967 | 0.6283 | 1.4254 | 4.3274 | 1.4255 |
| `mul_i32` | 0.0574 | 0.1816 | 1.5125 | 1.6491 | 1.5105 |
| `div_i32` | 0.1967 | 0.6284 | 1.4308 | 2.6031 | 1.4306 |
| `add_block` | 0.1263 | 0.2521 | 2.3881 | 2.1328 | 2.1254 |
| `sub_block` | 0.1256 | 0.2506 | 2.3852 | 2.1581 | 2.1534 |
| `mul_block` | 0.1260 | 0.2485 | 2.2096 | 1.8509 | 1.8347 |
| `div_block` | 0.1967 | 0.6284 | 2.7796 | 9.9248 | 2.7834 |

### AVX-512

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0337 | 0.1838 | 1.1506 | 1.1221 | 1.1507 |
| `pack_f64` | 0.1354 | 0.1807 | 1.4573 | 1.4327 | 1.4600 |
| `unpack_f32` | 0.0305 | 0.1358 | 0.2411 | 0.2489 | 0.2409 |
| `unpack_f64` | 0.1808 | 0.1797 | 0.4344 | 0.3971 | 0.4401 |
| `mul_f64` | 0.1386 | 0.1926 | 1.1833 | 2.2709 | 1.1867 |
| `div_f64` | 0.6498 | 0.6492 | 1.1010 | 2.7052 | 1.0919 |
| `mul_f32` | 0.0352 | 0.1918 | 1.1829 | 1.5565 | 1.1838 |
| `div_f32` | 0.2036 | 0.6491 | 1.0824 | 2.6960 | 1.0776 |
| `mul_i32` | 0.0351 | 0.1925 | 1.1793 | 1.4063 | 1.1884 |
| `div_i32` | 0.2035 | 0.6490 | 1.1022 | 2.2095 | 1.1031 |
| `add_block` | 0.1228 | 0.2538 | 1.9648 | 1.8150 | 1.8122 |
| `sub_block` | 0.1225 | 0.2530 | 1.9561 | 1.8348 | 1.8323 |
| `mul_block` | 0.1229 | 0.2524 | 1.7172 | 1.6235 | 1.6219 |
| `div_block` | 0.2035 | 0.6490 | 2.5208 | 6.4823 | 2.4949 |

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

## Run order and machine activity

Each row summarizes the 80 arithmetic cases from one invocation. Busy percentages include kernel time and count I/O wait as non-idle. The three builds ran in the order shown. The [median script](../bench/median.py) checks the complete set of cases and rejects duplicate, nonfinite and nonpositive measurements.

| Round and build | Host busy | Sibling busy | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1 · AVX2](hybrid_avx2.csv) | 2.3% | 0.04% | 0.1545 | 0.3296 | 1.6386 | 3.9493 | 1.7260 |
| [1 · AVX-512VL](hybrid_avx512vl.csv) | 2.3% | 0.04% | 0.1549 | 0.3286 | 1.8294 | 2.7836 | 1.7265 |
| [1 · AVX-512](hybrid.csv) | 2.4% | 0.02% | 0.1330 | 0.3397 | 1.4313 | 2.2122 | 1.4009 |

This was one coordinated round. Rotating the formats inside each run
balances their order, but the three executables ran in a fixed sequence.
Small differences may reflect run-to-run variation. The preceding runs
also differed in host activity, so their timing changes cannot be
attributed solely to alignment.

## Width 64 hardware counters

The [standalone profiles](hybrid_counters.csv) cover all 150 arithmetic combinations at width 64. The table pairs the separate whole-process profiles for float block multiplication with the full benchmark timing. Event counts are per 1,000 output values. Each process includes initialization, 4,096 passes over 4,096 values and shutdown. Small nonzero counts can come from setup.

| Build | ns/value | 4 KiB aliases | Split loads | Split stores |
| --- | ---: | ---: | ---: | ---: |
| AVX2 | 0.1247 | 0.7105 | 0.2003 | 0.0663 |
| AVX-512VL | 0.1268 | 0.4313 | 0.2001 | 0.0662 |
| AVX-512 | 0.1206 | 0.2009 | 0.1996 | 0.0663 |

All three float multiply profiles recorded fewer than one partial address
alias per 1,000 values. Matching the base offsets still allows split
accesses inside BFP arrays. For example, a width 64 block occupies 260
bytes, so successive blocks start at different offsets within a cache line.

On this processor the three raw user-mode events below count partial address aliases, retired split loads and retired split stores, respectively.

```sh
taskset -c 18 perf stat -e cycles:u,instructions:u,r0107:u,r41d0:u,r42d0:u \
    build/vl/bfp_integer_bench --profile float mul_block
```

## Reproduction

[Measured source](https://github.com/dmarce1/bfp/tree/58b5abac3139c3d4845b91afb4df70144733c45a)
built on MrCharlie with GCC 13.3.0, C++17 and CMake Release (`-O3 -DNDEBUG`),
explicitly targeting Skylake Xeon. Executables were checked with objdump
and run on MrCharlie. Use a CPU with the required AVX-512 features and an
available physical core. The integer reference tests need Boost.Multiprecision.

```bash
set -eu
export CXX=g++
cpu=18
for isa in avx2 vl avx512; do
    flags="-march=skylake-avx512"
    vl=OFF
    case "$isa" in
        avx2) flags+=" -mno-avx512f -mprefer-vector-width=256" ;;
        vl) vl=ON ;;
        avx512) flags+=" -mprefer-vector-width=512" ;;
    esac
    dir=build/$isa
    cmake -S . -B "$dir" -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=OFF \
        -DCMAKE_CXX_FLAGS="$flags" -DBFP_AVX512VL256="$vl"
    cmake --build "$dir" --parallel 1 --target bfp_integer_bench bfp_test \
        bfp_cpu_timer_test bfp_hybrid_test bfp_integer_test
    ctest --test-dir "$dir" --output-on-failure
done

for isa in avx2 vl avx512; do
    taskset -c "$cpu" "build/$isa/bfp_integer_bench" > "${isa}_1.csv"
    python3 bench/median.py "${isa}_1.csv" > "$isa.csv"
done
```

The VL option defines `BFP_AVX512VL256` and adds
`-mprefer-vector-width=256 -mmove-max=256 -mstore-max=256` on GCC.
A compiler width preference alone leaves explicit 512-bit intrinsics in
place. The VL build uses four 64-bit lanes for widened integer operations,
compared with eight for full-width AVX-512. Both have masked tails.
The following counts are static instruction lines from
`objdump -w -d -M intel` on each benchmark executable. They include setup,
validation and all instantiated widths.

| Build | EVEX prefix | ZMM operand | `vplzcntq` | `vpabsq` |
| --- | ---: | ---: | ---: | ---: |
| AVX2 | 0 | 0 | 0 | 0 |
| AVX-512VL | 11,151 | 0 | 13 | 522 |
| AVX-512 | 26,849 | 22,089 | 24 | 477 |

The host arithmetic, warmup timer, buffer layout, hybrid and exact integer
tests passed for each build on MrCharlie. To check the allocation alone,
run `build/vl/bfp_integer_bench --check-layout`. This uses the same
constructors and destination arrays as the timed run.

<details>
<summary>SHA-256 of the measured executables</summary>

```text
647443e48dcf1fe4ac68d14551e8db754c65bba2b02cc93ee7b37acc555e355f  avx2/bfp_integer_bench
40ed9a9876ebab86b807f7cb02fea7e77360d3ee97da5696e8a70a66cc7e3528  vl/bfp_integer_bench
461c861bb3c606630e97f8df8fdc3a07260de7281118b51a721f2948807c0265  avx512/bfp_integer_bench
```

</details>
