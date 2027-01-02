# MrCharlie benchmarks with up to 1,024 values per array

27 December 2026 · [AVX2](avx2.csv) · [AVX-512VL, 256 bits](vl.csv) · [AVX-512, 512 bits](avx512.csv) · [Nine raw runs](runs/) · [Five-way benchmark](../../../benchmark/bfp/integer.cpp)

**Full-width AVX-512 had the lowest overall arithmetic time for all five formats in every round.** Reducing the array size reversed the result for double. At 4,096 values AVX-512 took 2.9% more time than AVX2. At 1,024 values it took 37.9% less time than AVX2 and 34.7% less than AVX-512VL. Hybrid BFP was the fastest BFP policy overall on AVX-512 at 1.3963 ns per value.

For both float and double, AVX-512 won all 48 addition, subtraction and multiplication cases. It won none of the 32 division cases for either type. Double division took 3.4% more time than AVX2, close to the 3.3% penalty at 4,096 values. This run measured elapsed time without recording clock or cache counters.

All times are **nanoseconds per value**. Lower is better. The table entries are geometric means of per-case medians. Each width and operation has equal weight. The linked CSVs give all 112 individual cases per format and build.

## Arithmetic

The 80 arithmetic cases per format cover six scalar operations and four elementwise block operations at each width.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1347 | 0.1351 | 0.0943 |
| Double | 0.2815 | 0.2673 | 0.1747 |
| Original BFP | 1.6353 | 1.8238 | 1.4388 |
| Integer BFP | 3.8396 | 2.7051 | 2.1362 |
| Hybrid BFP | 1.7072 | 1.7200 | 1.3963 |

## Change from 4,096 to 1,024 values

Percentage change in arithmetic time relative to the [4,096-value medians](../hybrid.md) for the same build. Negative values mean less time.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | -12.7% | -12.6% | -29.3% |
| Double | -14.5% | -18.5% | -48.5% |
| Original BFP | -0.1% | -0.4% | +0.4% |
| Integer BFP | -2.8% | -2.5% | -2.7% |
| Hybrid BFP | -0.3% | -0.4% | -0.4% |

At the full length, the two inputs and one output of a double block operation take 24 KiB, down from 96 KiB. Three float arrays take 12 KiB, down from 48 KiB. A scalar operation uses one fewer input. MrCharlie has a 32 KiB L1 data cache per core. These sizes describe the arrays active during one kernel. The change in length also changes trip counts and some vector tails, so timing alone cannot isolate the cache contribution.

## Native arithmetic by operation group

This splits the 80 cases into 24 scalar multiplies, 24 block adds, subtracts and multiplies, and 32 scalar and block divisions. The last column compares AVX-512 with AVX2.

| Type and group | AVX2 | AVX-512VL | AVX-512 | AVX-512 vs AVX2 |
| --- | ---: | ---: | ---: | ---: |
| Float · Scalar multiply | 0.1023 | 0.1025 | 0.0538 | -47.4% |
| Float · Block add, subtract, multiply | 0.0722 | 0.0726 | 0.0396 | -45.2% |
| Float · Divide | 0.2645 | 0.2645 | 0.2750 | +4.0% |
| Double · Scalar multiply | 0.1728 | 0.1725 | 0.0689 | -60.1% |
| Double · Block add, subtract, multiply | 0.1569 | 0.1324 | 0.0767 | -51.1% |
| Double · Divide | 0.6290 | 0.6291 | 0.6504 | +3.4% |

## Block arithmetic

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.0929 | 0.0933 | 0.0598 |
| Double | 0.2220 | 0.1955 | 0.1309 |
| Original BFP | 2.5240 | 2.3997 | 2.0047 |
| Integer BFP | 4.0348 | 2.9712 | 2.3801 |
| Hybrid BFP | 2.8083 | 2.1674 | 1.8732 |

## Scalar arithmetic

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1727 | 0.1728 | 0.1277 |
| Double | 0.3297 | 0.3294 | 0.2117 |
| Original BFP | 1.2245 | 1.5189 | 1.1534 |
| Integer BFP | 3.7148 | 2.5411 | 1.9876 |
| Hybrid BFP | 1.2252 | 1.4743 | 1.1478 |

## Conversions

These 32 cases cover packing and unpacking float and double arrays. The arithmetic summaries exclude conversions.

| Format | AVX2 | AVX-512VL | AVX-512 |
| --- | ---: | ---: | ---: |
| Float | 0.1064 | 0.0927 | 0.0429 |
| Double | 0.1481 | 0.1256 | 0.0764 |
| Original BFP | 0.6579 | 0.6527 | 0.5915 |
| Integer BFP | 0.6622 | 0.6409 | 0.5720 |
| Hybrid BFP | 0.6801 | 0.6432 | 0.5904 |

## Lengths and timing

For width `N`, every format processes `N * floor(1024 / N)` values. Timing divides by the actual count. Native arrays use the same length as their BFP counterparts. The benchmark leaves out the partial block at the end.

| Width | Blocks | Values per array | Bytes in three double arrays |
| --- | ---: | ---: | ---: |
| 1 | 1024 | 1024 | 24576 |
| 3 | 341 | 1023 | 24552 |
| 7 | 146 | 1022 | 24528 |
| 16 | 64 | 1024 | 24576 |
| 32 | 32 | 1024 | 24576 |
| 37 | 27 | 999 | 23976 |
| 64 | 16 | 1024 | 24576 |
| 100 | 10 | 1000 | 24000 |

The [input generator](../../../benchmark/bfp/formats.hpp) uses the same seed and scalar operands as the larger benchmark. Each buffer starts at offset zero in a 4 KiB page. Each sample gets at least 6 ms of [warm-up](../../../benchmark/bfp/cpu_timer.hpp) on the same kernel after calibration. The five formats rotate in both directions. Each invocation reports the median of ten samples for each case, and [median.py](../../../benchmark/bfp/median.py) takes the median of three invocations separately for each build, format, width and operation. All outputs are checked against a long double reference after timing.

## Run order

Each row links to a raw CSV in execution order and gives the geometric mean over the 80 arithmetic cases for that invocation. Each build ran first, second and third once. The last two columns show CPU activity from `/proc/stat` during the invocation. Host activity includes the benchmark.

| Round and position · build | Float | Double | Original BFP | Integer BFP | Hybrid BFP | Host busy | Sibling busy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1.1 · AVX2](runs/avx2_1.csv) | 0.1348 | 0.2816 | 1.6320 | 3.8369 | 1.7020 | 2.29% | 0.02% |
| [1.2 · AVX-512VL](runs/vl_1.csv) | 0.1350 | 0.2674 | 1.8217 | 2.7039 | 1.7185 | 2.29% | 0.00% |
| [1.3 · AVX-512](runs/avx512_1.csv) | 0.0943 | 0.1746 | 1.4481 | 2.1388 | 1.3980 | 2.29% | 0.02% |
| [2.1 · AVX-512VL](runs/vl_2.csv) | 0.1350 | 0.2674 | 1.8236 | 2.7071 | 1.7208 | 2.30% | 0.02% |
| [2.2 · AVX-512](runs/avx512_2.csv) | 0.0943 | 0.1747 | 1.4291 | 2.1359 | 1.3978 | 2.30% | 0.02% |
| [2.3 · AVX2](runs/avx2_2.csv) | 0.1347 | 0.2814 | 1.6352 | 3.8368 | 1.7070 | 2.28% | 0.00% |
| [3.1 · AVX-512](runs/avx512_3.csv) | 0.0947 | 0.1746 | 1.4371 | 2.1374 | 1.3963 | 2.29% | 0.00% |
| [3.2 · AVX2](runs/avx2_3.csv) | 0.1349 | 0.2815 | 1.6374 | 3.8501 | 1.7125 | 2.29% | 0.02% |
| [3.3 · AVX-512VL](runs/vl_3.csv) | 0.1351 | 0.2673 | 1.8343 | 2.7094 | 1.7214 | 2.30% | 0.02% |

## Arithmetic by block width

### AVX2

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1339 | 0.2811 | 8.8661 | 11.5244 | 8.2625 |
| 3 | 0.1360 | 0.2820 | 5.0463 | 8.5182 | 4.6744 |
| 7 | 0.1358 | 0.2813 | 2.5026 | 4.7491 | 2.5537 |
| 16 | 0.1339 | 0.2812 | 1.1350 | 3.2142 | 1.2283 |
| 32 | 0.1341 | 0.2813 | 0.8785 | 2.5892 | 0.9627 |
| 37 | 0.1365 | 0.2820 | 0.9682 | 2.6530 | 1.0756 |
| 64 | 0.1338 | 0.2813 | 0.6844 | 2.1335 | 0.7663 |
| 100 | 0.1340 | 0.2816 | 0.6913 | 2.1511 | 0.7508 |

### AVX-512VL

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1341 | 0.2672 | 14.0073 | 10.9800 | 11.3403 |
| 3 | 0.1369 | 0.2678 | 6.4480 | 8.3019 | 5.8911 |
| 7 | 0.1364 | 0.2673 | 2.8546 | 4.0606 | 2.8193 |
| 16 | 0.1338 | 0.2670 | 1.0477 | 2.1890 | 1.0648 |
| 32 | 0.1341 | 0.2670 | 0.9437 | 1.6178 | 0.8346 |
| 37 | 0.1371 | 0.2681 | 1.2128 | 1.6399 | 1.1748 |
| 64 | 0.1341 | 0.2670 | 0.6360 | 1.1928 | 0.6425 |
| 100 | 0.1342 | 0.2672 | 0.6227 | 1.1184 | 0.6062 |

### AVX-512

| Width | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.0929 | 0.1741 | 8.8046 | 10.9657 | 8.3057 |
| 3 | 0.0966 | 0.1757 | 5.0018 | 7.2275 | 4.6390 |
| 7 | 0.0962 | 0.1753 | 2.9484 | 3.4650 | 2.8134 |
| 16 | 0.0929 | 0.1740 | 0.9295 | 1.4354 | 0.9195 |
| 32 | 0.0930 | 0.1739 | 0.7040 | 1.2850 | 0.7030 |
| 37 | 0.0986 | 0.1762 | 0.8008 | 1.3012 | 0.7691 |
| 64 | 0.0930 | 0.1740 | 0.5294 | 0.7984 | 0.5233 |
| 100 | 0.0911 | 0.1743 | 0.5100 | 0.8240 | 0.5122 |

## Individual operations across widths

### AVX2

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0867 | 0.1337 | 1.2385 | 1.1973 | 1.2431 |
| `pack_f64` | 0.1318 | 0.1652 | 1.8653 | 1.8671 | 1.8692 |
| `unpack_f32` | 0.0862 | 0.1315 | 0.2212 | 0.2347 | 0.2512 |
| `unpack_f64` | 0.1304 | 0.1656 | 0.3666 | 0.3665 | 0.3665 |
| `mul_f64` | 0.2525 | 0.1728 | 1.2796 | 4.2834 | 1.2761 |
| `div_f64` | 0.6309 | 0.6290 | 1.1784 | 5.4942 | 1.1757 |
| `mul_f32` | 0.0651 | 0.1728 | 1.2725 | 2.2236 | 1.2762 |
| `div_f32` | 0.1979 | 0.6290 | 1.1790 | 5.9666 | 1.1791 |
| `mul_i32` | 0.0652 | 0.1729 | 1.2705 | 1.9903 | 1.2773 |
| `div_i32` | 0.1979 | 0.6291 | 1.1727 | 4.2286 | 1.1728 |
| `add_block` | 0.0713 | 0.1706 | 2.5348 | 2.9406 | 2.9381 |
| `sub_block` | 0.0726 | 0.1704 | 2.5176 | 3.0182 | 3.0160 |
| `mul_block` | 0.0726 | 0.1330 | 2.2832 | 2.5646 | 2.5144 |
| `div_block` | 0.1980 | 0.6290 | 2.7852 | 11.6435 | 2.7916 |

### AVX-512VL

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0867 | 0.1333 | 1.4129 | 1.3632 | 1.4222 |
| `pack_f64` | 0.1322 | 0.0862 | 1.6677 | 1.6224 | 1.6611 |
| `unpack_f32` | 0.0486 | 0.1312 | 0.2494 | 0.2481 | 0.2312 |
| `unpack_f64` | 0.1326 | 0.1652 | 0.3088 | 0.3075 | 0.3133 |
| `mul_f64` | 0.2542 | 0.1728 | 1.6596 | 2.6092 | 1.5196 |
| `div_f64` | 0.6309 | 0.6290 | 1.4292 | 3.7967 | 1.4334 |
| `mul_f32` | 0.0651 | 0.1729 | 1.6541 | 1.6314 | 1.5157 |
| `div_f32` | 0.1979 | 0.6291 | 1.4332 | 4.2124 | 1.4308 |
| `mul_i32` | 0.0651 | 0.1718 | 1.5199 | 1.5597 | 1.5142 |
| `div_i32` | 0.1979 | 0.6290 | 1.4370 | 2.5359 | 1.4355 |
| `add_block` | 0.0726 | 0.1324 | 2.3542 | 2.1063 | 2.1083 |
| `sub_block` | 0.0726 | 0.1324 | 2.3497 | 2.1274 | 2.1231 |
| `mul_block` | 0.0726 | 0.1324 | 2.1691 | 1.7952 | 1.7842 |
| `div_block` | 0.1979 | 0.6290 | 2.7638 | 9.6885 | 2.7634 |

### AVX-512

| Operation | Float | Double | Original BFP | Integer BFP | Hybrid BFP |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0273 | 0.1128 | 1.1856 | 1.1336 | 1.1690 |
| `pack_f64` | 0.0680 | 0.0890 | 1.4181 | 1.3850 | 1.4101 |
| `unpack_f32` | 0.0262 | 0.0675 | 0.2349 | 0.2403 | 0.2346 |
| `unpack_f64` | 0.0693 | 0.0503 | 0.3099 | 0.2837 | 0.3143 |
| `mul_f64` | 0.1338 | 0.0689 | 1.1977 | 2.2072 | 1.1973 |
| `div_f64` | 0.6532 | 0.6503 | 1.1179 | 2.6261 | 1.1047 |
| `mul_f32` | 0.0369 | 0.0689 | 1.1973 | 1.4035 | 1.1894 |
| `div_f32` | 0.2061 | 0.6504 | 1.1002 | 2.6387 | 1.0960 |
| `mul_i32` | 0.0316 | 0.0690 | 1.1952 | 1.3354 | 1.1933 |
| `div_i32` | 0.2061 | 0.6504 | 1.1172 | 2.1508 | 1.1116 |
| `add_block` | 0.0362 | 0.0764 | 1.9626 | 1.7898 | 1.7830 |
| `sub_block` | 0.0373 | 0.0764 | 1.9341 | 1.8097 | 1.8064 |
| `mul_block` | 0.0460 | 0.0773 | 1.7083 | 1.5608 | 1.5419 |
| `div_block` | 0.2061 | 0.6504 | 2.4905 | 6.3477 | 2.4794 |

## Build and verification

MrCharlie, Intel Xeon Gold 5118. Every invocation ran on CPU 18 while holding the timing lock and reserving the physical core with its sibling CPU 42. GCC 13.3.0 built the benchmark from `84c33cc` in CMake Release mode. The host, timer, layout, hybrid and exact integer tests all passed on each build. The disassembly counts below cover the whole executable, including initialization and validation.

| Build | EVEX prefix | ZMM operand | YMM operand | `vplzcntq` |
| --- | ---: | ---: | ---: | ---: |
| AVX2 | 0 | 0 | 60809 | 0 |
| AVX-512VL | 11151 | 0 | 47796 | 13 |
| AVX-512 | 26849 | 22089 | 23677 | 24 |

Use the [same build commands and rotation](../hybrid.md#reproduction) with the 1,024-value source at `84c33cc`. The published 4,096-value reference used source `58b5aba`. To regenerate the three median files from the repository root, run the following commands.

```sh
for mode in avx2 vl avx512; do
    python3 benchmark/bfp/median.py docs/bfp/l1/runs/"${mode}_"[123].csv > "docs/bfp/l1/$mode.csv"
done
```
