# Five CPU formats on MrCharlie with up to 4,096 values per array

These measurements used the 4,096-value benchmark at `58b5aba`. See the
[1,024-value comparison](l1/README.md) for the current CPU benchmark.

27 December 2026 · [AVX2](hybrid_avx2.csv) · [AVX-512VL, 256 bits](hybrid_avx512vl.csv) · [AVX-512, 512 bits](hybrid.csv) · [Benchmark](https://github.com/dmarce1/bfp/blob/58b5abac3139c3d4845b91afb4df70144733c45a/bench/integer.cpp) · [Nine runs](runs/)

**Full-width AVX-512 had the lowest arithmetic time for float and each BFP
format in all three rounds.** Hybrid BFP averaged 1.4012 ns/value on AVX-512.
That saves 18.2% of the time taken by AVX2 and 18.9% of the time taken by
AVX-512VL. For double, AVX-512VL had the lowest three-run mean, within 0.4%
of AVX2.

Times are **nanoseconds per value**, with lower values better. Each of the three builds covers 112 width and operation pairs for five formats. Each run reports the median of ten warmed samples per cell. The three summary CSVs give the median of the three run medians for each of the 1,680 cells. Each summary table uses an equally weighted geometric mean of those cell medians unless labeled by run.

## Arithmetic across all eight widths

Ten arithmetic operations per width give 80 cases per format.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1544 | 0.1546 | 0.1334 |
| Double | 0.3294 | 0.3282 | 0.3390 |
| Original BFP | 1.6363 | 1.8303 | 1.4337 |
| Integer BFP | 3.9508 | 2.7732 | 2.1953 |
| Hybrid BFP | 1.7122 | 1.7274 | 1.4012 |

## Block arithmetic

The 32 cases here cover elementwise addition, subtraction, multiplication and division.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1401 | 0.1401 | 0.1414 |
| Double | 0.3150 | 0.3144 | 0.3187 |
| Original BFP | 2.5456 | 2.4299 | 2.0232 |
| Integer BFP | 4.1126 | 3.0183 | 2.4378 |
| Hybrid BFP | 2.8569 | 2.2013 | 1.9096 |

AVX2 and AVX-512VL differ by just 0.03% for float block arithmetic
and 0.12% across all float arithmetic. The earlier large slowdown did
not recur. Across the 24 cases where integer and hybrid BFP share a
kernel (add, subtract and multiply), their geometric means were within
0.8% of each other in every build.

## Scalar arithmetic

The 48 cases here cover multiplication and division by a double, float or integer.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1647 | 0.1650 | 0.1283 |
| Double | 0.3393 | 0.3377 | 0.3532 |
| Original BFP | 1.2188 | 1.5153 | 1.1396 |
| Integer BFP | 3.8465 | 2.6209 | 2.0472 |
| Hybrid BFP | 1.2171 | 1.4696 | 1.1399 |

## Conversions

The 32 conversion cases cover packing and unpacking arrays of floats and doubles. The arithmetic tables exclude them.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1165 | 0.1059 | 0.0716 |
| Double | 0.1731 | 0.1720 | 0.1679 |
| Original BFP | 0.6916 | 0.6843 | 0.6473 |
| Integer BFP | 0.6977 | 0.6758 | 0.6315 |
| Hybrid BFP | 0.7145 | 0.6742 | 0.6504 |

## What changed

Previously the allocator could place the output a short distance ahead of
an input modulo 4,096. For example, the two float inputs and output started
at offsets 768, 784 and 800 in a width 64 trace. A 32-byte store and the
next iteration's first load then have identical low 12 address bits.
[Intel's optimization manual](https://cdrdv2-public.intel.com/814198/248966-Optimization-Reference-Manual-V1-049.pdf#page=492)
describes the possible false dependence. This placement affected both
256-bit builds. It does not explain why only one slowed down in an earlier
run, a difference that disappeared on repetition.

The [benchmark allocator](../../benchmark/bfp/buffer.hpp) places **every array base
at offset zero modulo 4,096**. The two source pairs, the two inputs and
output for each format, and the five destinations for each of two unpack
operations give 29 checks at each width. The data within each array are
still contiguous. Block size, stride and library support for unaligned
inputs are unchanged. The standalone profiles use the same allocation
path. The checks run in release builds, outside the timed loops.

The [earlier comparison](https://github.com/dmarce1/bfp/blob/073a3f946cc9ec1dd806b2e8d0d1c9d14ebba10a/docs/hybrid.md)
introduced per-sample warmup to limit carryover from AVX frequency
transitions. The [timer](../../benchmark/bfp/cpu_timer.hpp) still repeats the exact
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
arrays or short, mixed workloads. [Inputs](../../benchmark/bfp/formats.hpp) are
deterministic and exactly representable in all five formats. Native
arithmetic uses normal C++ promotions. The scalar factors are compile-time
constants. Native same-format conversions are copies. BFP conversions
use `load` and `store`. Each invocation checks every result against a
long double reference after timing.

## Arithmetic by width

### AVX2

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1540 | 0.3305 | 8.8689 | 13.3629 | 8.4487 |
| 3 | 0.1550 | 0.3296 | 5.0504 | 8.6985 | 4.6974 |
| 7 | 0.1545 | 0.3297 | 2.5120 | 4.7656 | 2.5617 |
| 16 | 0.1546 | 0.3297 | 1.1406 | 3.2303 | 1.2370 |
| 32 | 0.1544 | 0.3295 | 0.8743 | 2.6242 | 0.9556 |
| 37 | 0.1548 | 0.3283 | 0.9660 | 2.6606 | 1.0610 |
| 64 | 0.1541 | 0.3296 | 0.6813 | 2.1733 | 0.7640 |
| 100 | 0.1536 | 0.3280 | 0.6961 | 2.1863 | 0.7582 |

### AVX-512VL

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1548 | 0.3306 | 14.0941 | 12.7479 | 11.5262 |
| 3 | 0.1548 | 0.3280 | 6.4610 | 8.4029 | 5.9030 |
| 7 | 0.1546 | 0.3286 | 2.8826 | 4.0764 | 2.8440 |
| 16 | 0.1537 | 0.3289 | 1.0560 | 2.2027 | 1.0691 |
| 32 | 0.1551 | 0.3262 | 0.9417 | 1.6229 | 0.8240 |
| 37 | 0.1551 | 0.3279 | 1.2092 | 1.6532 | 1.1754 |
| 64 | 0.1547 | 0.3273 | 0.6296 | 1.1953 | 0.6396 |
| 100 | 0.1538 | 0.3279 | 0.6338 | 1.1340 | 0.6186 |

### AVX-512

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1324 | 0.3412 | 8.8086 | 12.7505 | 8.4792 |
| 3 | 0.1340 | 0.3383 | 5.0059 | 7.3255 | 4.6644 |
| 7 | 0.1345 | 0.3397 | 2.9385 | 3.4839 | 2.8224 |
| 16 | 0.1328 | 0.3371 | 0.9340 | 1.4480 | 0.9201 |
| 32 | 0.1337 | 0.3378 | 0.6862 | 1.2928 | 0.6963 |
| 37 | 0.1352 | 0.3376 | 0.7794 | 1.3022 | 0.7655 |
| 64 | 0.1329 | 0.3381 | 0.5311 | 0.8054 | 0.5204 |
| 100 | 0.1316 | 0.3421 | 0.5194 | 0.8444 | 0.5216 |

## Time by operation

All eight widths contribute to each row. The suffix gives the type of the scalar or the array being converted.

### AVX2

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0805 | 0.1928 | 1.2202 | 1.1813 | 1.2226 |
| `pack_f64` | 0.1478 | 0.1768 | 1.8772 | 1.8803 | 1.8850 |
| `unpack_f32` | 0.0804 | 0.1482 | 0.2333 | 0.2481 | 0.2636 |
| `unpack_f64` | 0.1922 | 0.1777 | 0.4281 | 0.4299 | 0.4289 |
| `mul_f64` | 0.2507 | 0.1835 | 1.2702 | 4.3894 | 1.2685 |
| `div_f64` | 0.6289 | 0.6284 | 1.1731 | 5.6423 | 1.1666 |
| `mul_f32` | 0.0572 | 0.1829 | 1.2688 | 2.3900 | 1.2699 |
| `div_f32` | 0.1967 | 0.6283 | 1.1733 | 6.1011 | 1.1734 |
| `mul_i32` | 0.0571 | 0.1833 | 1.2663 | 2.0739 | 1.2699 |
| `div_i32` | 0.1967 | 0.6284 | 1.1668 | 4.3246 | 1.1610 |
| `add_block` | 0.1256 | 0.2505 | 2.5619 | 2.9852 | 2.9764 |
| `sub_block` | 0.1248 | 0.2497 | 2.5494 | 3.0674 | 3.0656 |
| `mul_block` | 0.1250 | 0.2504 | 2.2931 | 2.6218 | 2.6143 |
| `div_block` | 0.1967 | 0.6284 | 2.8040 | 11.9153 | 2.7925 |

### AVX-512VL

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0806 | 0.1929 | 1.3915 | 1.3510 | 1.3948 |
| `pack_f64` | 0.1471 | 0.1752 | 1.6851 | 1.6444 | 1.6886 |
| `unpack_f32` | 0.0551 | 0.1472 | 0.2585 | 0.2605 | 0.2395 |
| `unpack_f64` | 0.1925 | 0.1759 | 0.3617 | 0.3604 | 0.3664 |
| `mul_f64` | 0.2521 | 0.1817 | 1.6574 | 2.6542 | 1.5182 |
| `div_f64` | 0.6288 | 0.6284 | 1.4263 | 3.8830 | 1.4291 |
| `mul_f32` | 0.0574 | 0.1814 | 1.6536 | 1.7160 | 1.5106 |
| `div_f32` | 0.1967 | 0.6283 | 1.4269 | 4.3141 | 1.4208 |
| `mul_i32` | 0.0574 | 0.1813 | 1.5144 | 1.6389 | 1.5111 |
| `div_i32` | 0.1967 | 0.6284 | 1.4328 | 2.5920 | 1.4316 |
| `add_block` | 0.1256 | 0.2502 | 2.3886 | 2.1241 | 2.1281 |
| `sub_block` | 0.1250 | 0.2500 | 2.3784 | 2.1487 | 2.1523 |
| `mul_block` | 0.1247 | 0.2487 | 2.2071 | 1.8357 | 1.8404 |
| `div_block` | 0.1967 | 0.6284 | 2.7803 | 9.9062 | 2.7856 |

### AVX-512

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0341 | 0.1840 | 1.1451 | 1.1167 | 1.1448 |
| `pack_f64` | 0.1352 | 0.1794 | 1.4489 | 1.4289 | 1.4640 |
| `unpack_f32` | 0.0311 | 0.1342 | 0.2406 | 0.2478 | 0.2406 |
| `unpack_f64` | 0.1829 | 0.1793 | 0.4396 | 0.4021 | 0.4439 |
| `mul_f64` | 0.1364 | 0.1927 | 1.1865 | 2.2564 | 1.1870 |
| `div_f64` | 0.6497 | 0.6490 | 1.1021 | 2.6944 | 1.0951 |
| `mul_f32` | 0.0351 | 0.1924 | 1.1829 | 1.4692 | 1.1895 |
| `div_f32` | 0.2035 | 0.6490 | 1.0855 | 2.6865 | 1.0823 |
| `mul_i32` | 0.0346 | 0.1916 | 1.1807 | 1.3943 | 1.1885 |
| `div_i32` | 0.2035 | 0.6489 | 1.1049 | 2.2003 | 1.1029 |
| `add_block` | 0.1263 | 0.2514 | 1.9716 | 1.8156 | 1.8029 |
| `sub_block` | 0.1245 | 0.2519 | 1.9629 | 1.8364 | 1.8284 |
| `mul_block` | 0.1250 | 0.2511 | 1.7171 | 1.6347 | 1.6165 |
| `div_block` | 0.2035 | 0.6490 | 2.5215 | 6.4800 | 2.4953 |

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

Each build ran first, second and third once on CPU 18. Round 1 is the [original aligned measurement](https://github.com/dmarce1/bfp/tree/beeb9fa309040e9e528f20b765bcc6d653161ac1/docs). The two additional rounds used the same executables, verified against the SHA-256 values below. The [median script](../../benchmark/bfp/median.py) rejects incomplete or duplicate cases and nonfinite or nonpositive timings.

Each row links to one raw CSV and summarizes its 80 arithmetic cases. The first two numbers in each link give the round and position. Host and sibling activity include kernel time and count I/O wait as non-idle.

| Round, position and build | Host busy | Sibling busy | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1.1 · AVX2](runs/avx2_1.csv) | 2.3% | 0.04% | 0.1545 | 0.3296 | 1.6386 | 3.9493 | 1.7260 |
| [1.2 · AVX-512VL](runs/vl_1.csv) | 2.3% | 0.04% | 0.1549 | 0.3286 | 1.8294 | 2.7836 | 1.7265 |
| [1.3 · AVX-512](runs/avx512_1.csv) | 2.4% | 0.02% | 0.1330 | 0.3397 | 1.4313 | 2.2122 | 1.4009 |
| [2.1 · AVX-512VL](runs/vl_2.csv) | 2.3% | 0.04% | 0.1547 | 0.3291 | 1.8280 | 2.7682 | 1.7252 |
| [2.2 · AVX-512](runs/avx512_2.csv) | 2.3% | 0.06% | 0.1335 | 0.3370 | 1.4329 | 2.1984 | 1.4026 |
| [2.3 · AVX2](runs/avx2_2.csv) | 2.3% | 0.08% | 0.1546 | 0.3282 | 1.6343 | 3.9485 | 1.7101 |
| [3.1 · AVX-512](runs/avx512_3.csv) | 2.3% | 0.04% | 0.1348 | 0.3395 | 1.4367 | 2.1916 | 1.4002 |
| [3.2 · AVX2](runs/avx2_3.csv) | 2.3% | 0.02% | 0.1540 | 0.3311 | 1.6432 | 3.9736 | 1.7203 |
| [3.3 · AVX-512VL](runs/vl_3.csv) | 2.3% | 0.02% | 0.1537 | 0.3281 | 1.8294 | 2.7728 | 1.7266 |

The geometric mean for AVX-512 hybrid BFP arithmetic ranged from 1.4002 to
1.4026 ns/value across the three rounds. The ordering of the two
256-bit builds for float and double changed between rounds. Treat
their small differences as inconclusive. The cyclic rotation balances
position, but each build still follows the same predecessor whenever
it runs second or third.

## Width 64 hardware counters

The [standalone profiles](hybrid_counters.csv) were collected after round 1 only. They cover all 150 arithmetic combinations at width 64. The time column below is the three-run median for float block multiplication in the full benchmark. The three event columns are from the separate round 1 profiles, in counts per 1,000 output values. Each process includes initialization, 4,096 passes over 4,096 values and shutdown. Small nonzero counts can come from setup.

| Build | ns/value | 4 KiB aliases | Split loads | Split stores |
| --- | ---: | ---: | ---: | ---: |
| AVX2 | 0.1247 | 0.7105 | 0.2003 | 0.0663 |
| AVX-512VL | 0.1265 | 0.4313 | 0.2001 | 0.0662 |
| AVX-512 | 0.1239 | 0.2009 | 0.1996 | 0.0663 |

All three float multiply profiles recorded fewer than one partial address
alias per 1,000 values. Matching the base offsets still allows split
accesses inside BFP arrays. For example, a width 64 block occupies 260
bytes, so successive blocks start at different offsets within a cache line.

On this processor the three raw user-mode events below count partial address aliases, retired split loads and retired split stores, respectively.

```sh
taskset -c 18 perf stat -e cycles:u,instructions:u,r0107:u,r41d0:u,r42d0:u \
    "$build/vl/bfp_integer_bench" --profile float mul_block
```

## Reproduction

To recompute the published medians from the raw CSVs without rerunning
the benchmarks, use these commands from the repository root.

```bash
python3 benchmark/bfp/median.py docs/bfp/runs/avx2_{1,2,3}.csv | cmp - docs/bfp/hybrid_avx2.csv
python3 benchmark/bfp/median.py docs/bfp/runs/vl_{1,2,3}.csv | cmp - docs/bfp/hybrid_avx512vl.csv
python3 benchmark/bfp/median.py docs/bfp/runs/avx512_{1,2,3}.csv | cmp - docs/bfp/hybrid.csv
```

[Measured source](https://github.com/dmarce1/bfp/tree/58b5abac3139c3d4845b91afb4df70144733c45a)
built on MrCharlie with GCC 13.3.0, C++17 and CMake Release (`-O3 -DNDEBUG`),
explicitly targeting Skylake Xeon. Executables were checked with objdump
and run on MrCharlie. Use a CPU with the required AVX-512 features and an
available physical core. The integer reference tests need Boost.Multiprecision.

```bash
set -eu
export CXX=g++
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoii_bfp_hybrid.XXXXXXXX)
cpu=18
for isa in avx2 vl avx512; do
    flags="-march=skylake-avx512"
    vl=OFF
    case "$isa" in
        avx2) flags+=" -mno-avx512f -mprefer-vector-width=256" ;;
        vl) vl=ON ;;
        avx512) flags+=" -mprefer-vector-width=512" ;;
    esac
    dir="$build/$isa"
    cmake -S benchmark/bfp -B "$dir" -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=OFF \
        -DCMAKE_CXX_FLAGS="$flags" -DBFP_AVX512VL256="$vl"
    cmake --build "$dir" --parallel 1 --target bfp_integer_bench bfp_test \
        bfp_cpu_timer_test bfp_hybrid_test bfp_integer_test
    ctest --test-dir "$dir" --output-on-failure
done

order=(avx2 vl avx512)
for r in 1 2 3; do
    for isa in "${order[@]}"; do
        taskset -c "$cpu" "$build/$isa/bfp_integer_bench" > "${isa}_$r.csv"
    done
    order=("${order[1]}" "${order[2]}" "${order[0]}")
done
for isa in avx2 vl avx512; do
    python3 benchmark/bfp/median.py "${isa}_"[123].csv > "$isa.csv"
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
run `"$build/vl/bfp_integer_bench" --check-layout`. This uses the same
constructors and destination arrays as the timed run.

<details>
<summary>SHA-256 of the measured executables</summary>

```text
647443e48dcf1fe4ac68d14551e8db754c65bba2b02cc93ee7b37acc555e355f  avx2/bfp_integer_bench
40ed9a9876ebab86b807f7cb02fea7e77360d3ee97da5696e8a70a66cc7e3528  vl/bfp_integer_bench
461c861bb3c606630e97f8df8fdc3a07260de7281118b51a721f2948807c0265  avx512/bfp_integer_bench
```

</details>
