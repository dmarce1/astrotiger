# Direct hybrid output and independent SIMD maxima on MrCharlie

27 December 2026 · [AVX2](avx2.csv) · [AVX-512VL, 256 bits](vl.csv) · [AVX-512, 512 bits](avx512.csv) · [Nine raw runs](runs/) · [Benchmark](../../../benchmark/bfp/integer.cpp)

**Full-width AVX-512 gave the lowest overall optimized hybrid arithmetic time at 1.4495 ns/value.** The 256-bit AVX-512VL build had the largest relative improvement at 1.293×. All three improved the geometric mean across the ten arithmetic operations at each width. Some individual width and operation pairs regressed.

The CPU was shared. Host utilization ranged from 43.6% to 54.7% and the reserved sibling was at least 98.4% idle in every run. Use the prior hybrid measured alongside the optimized implementation for this comparison. Absolute times can differ from the earlier, quieter 1,024-value study.

All times are **nanoseconds per value**. Lower is better. Speedup divides the prior hybrid time by the optimized time. Negative time changes indicate savings. Each timing in the three summary CSVs is the per-case median across three invocations. The tables use equal-weight geometric means of those medians.

## Arithmetic across all eight widths

| Build | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 0.1669 | 0.2920 | 2.0834 | 1.7903 | 1.164× | -14.07% |
| AVX-512VL | 0.1598 | 0.3094 | 2.0170 | 1.5605 | 1.293× | -22.63% |
| AVX-512 | 0.1397 | 0.2735 | 1.7448 | 1.4495 | 1.204× | -16.92% |

## Where the speedup varies

The table shows the largest increase in elapsed time among the 80 arithmetic cases for each build. These three regressions appeared in all three runs. The raw data retain every case.

| Build | Cases improved | Width | Operation | Prior hybrid | Optimized hybrid | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 68/80 | 7 | `mul_block` | 2.6400 | 3.0560 | +15.76% |
| AVX-512VL | 75/80 | 37 | `add_block` | 1.3661 | 1.7578 | +28.67% |
| AVX-512 | 69/80 | 100 | `mul_block` | 0.6499 | 0.8143 | +25.30% |

At width 64, AVX-512 hybrid arithmetic fell from 0.6917 to 0.5842 ns/value. The optimized time is 2.14 times the double time and 4.33 times the float time at that width. Width 100 improved by 8.0% overall despite slower block addition, subtraction and multiplication.

## Conversions

| Build | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 0.1063 | 0.1449 | 0.7801 | 0.6942 | 1.124× | -11.01% |
| AVX-512VL | 0.0929 | 0.1449 | 0.7393 | 0.6380 | 1.159× | -13.71% |
| AVX-512 | 0.0668 | 0.0948 | 0.7655 | 0.6418 | 1.193× | -16.16% |

## Operation groups

The 80 arithmetic cases include 48 scalar operations and 32 block operations. The 32 conversion cases are separate. Unpacking uses the existing store implementation and serves as an unchanged control.

### AVX2

| Group | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Scalar multiply and divide | 0.2227 | 0.3134 | 1.6040 | 1.3136 | 1.221× | -18.10% |
| Block arithmetic | 0.1082 | 0.2626 | 3.0842 | 2.8484 | 1.083× | -7.64% |
| Block add and subtract | 0.0857 | 0.1814 | 3.3232 | 3.1593 | 1.052× | -4.93% |
| Block multiply | 0.0853 | 0.2079 | 2.5520 | 2.2816 | 1.119× | -10.60% |
| Block divide | 0.2189 | 0.6955 | 3.2105 | 2.8906 | 1.111× | -9.97% |
| Pack arrays | 0.0921 | 0.1715 | 1.8464 | 1.3966 | 1.322× | -24.36% |
| Unpack arrays | 0.1227 | 0.1225 | 0.3296 | 0.3450 | 0.955× | +4.70% |

### AVX-512VL

| Group | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Scalar multiply and divide | 0.1986 | 0.3771 | 1.7976 | 1.2648 | 1.421× | -29.64% |
| Block arithmetic | 0.1154 | 0.2301 | 2.3973 | 2.1386 | 1.121× | -10.79% |
| Block add and subtract | 0.0969 | 0.1589 | 2.3640 | 2.1584 | 1.095× | -8.70% |
| Block multiply | 0.0862 | 0.1596 | 1.8585 | 1.6295 | 1.141× | -12.32% |
| Block divide | 0.2189 | 0.6954 | 3.1797 | 2.7556 | 1.154× | -13.34% |
| Pack arrays | 0.0921 | 0.1239 | 1.8184 | 1.2770 | 1.424× | -29.78% |
| Unpack arrays | 0.0936 | 0.1695 | 0.3006 | 0.3188 | 0.943× | +6.04% |

### AVX-512

| Group | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Scalar multiply and divide | 0.1873 | 0.3281 | 1.4998 | 1.2061 | 1.244× | -19.58% |
| Block arithmetic | 0.0900 | 0.2081 | 2.1894 | 1.9099 | 1.146× | -12.76% |
| Block add and subtract | 0.0670 | 0.1389 | 2.1144 | 1.8758 | 1.127× | -11.28% |
| Block multiply | 0.0592 | 0.1250 | 1.6885 | 1.4263 | 1.184× | -15.53% |
| Block divide | 0.2463 | 0.7772 | 3.0437 | 2.6511 | 1.148× | -12.90% |
| Pack arrays | 0.0575 | 0.1105 | 1.6452 | 1.2628 | 1.303× | -23.25% |
| Unpack arrays | 0.0776 | 0.0813 | 0.3562 | 0.3262 | 1.092× | -8.42% |

## Arithmetic by width

Each row includes all ten arithmetic operations for that width.

### AVX2

| Width | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1660 | 0.2917 | 9.5669 | 8.0668 | 1.186× | -15.68% |
| 3 | 0.1680 | 0.2924 | 5.3226 | 4.2018 | 1.267× | -21.06% |
| 7 | 0.1682 | 0.2923 | 2.8440 | 2.7741 | 1.025× | -2.46% |
| 16 | 0.1660 | 0.2916 | 2.1578 | 1.4316 | 1.507× | -33.66% |
| 32 | 0.1660 | 0.2917 | 1.1177 | 1.1127 | 1.004× | -0.45% |
| 37 | 0.1684 | 0.2928 | 1.2659 | 1.0853 | 1.166× | -14.27% |
| 64 | 0.1660 | 0.2917 | 0.9143 | 0.8213 | 1.113× | -10.17% |
| 100 | 0.1661 | 0.2918 | 0.8781 | 0.7904 | 1.111× | -9.98% |

### AVX-512VL

| Width | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1589 | 0.3090 | 12.4257 | 9.0149 | 1.378× | -27.45% |
| 3 | 0.1615 | 0.3094 | 6.5382 | 3.7117 | 1.762× | -43.23% |
| 7 | 0.1614 | 0.3112 | 3.2027 | 2.1323 | 1.502× | -33.42% |
| 16 | 0.1589 | 0.3090 | 1.4132 | 1.1378 | 1.242× | -19.49% |
| 32 | 0.1590 | 0.3091 | 0.9887 | 0.9449 | 1.046× | -4.43% |
| 37 | 0.1616 | 0.3098 | 1.3893 | 1.0426 | 1.333× | -24.96% |
| 64 | 0.1589 | 0.3089 | 0.7588 | 0.6754 | 1.123× | -10.99% |
| 100 | 0.1587 | 0.3092 | 0.7147 | 0.6511 | 1.098× | -8.90% |

### AVX-512

| Width | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1348 | 0.2725 | 9.4202 | 7.5696 | 1.244× | -19.65% |
| 3 | 0.1438 | 0.2746 | 5.2507 | 4.3024 | 1.220× | -18.06% |
| 7 | 0.1461 | 0.2747 | 3.4219 | 2.1998 | 1.556× | -35.71% |
| 16 | 0.1348 | 0.2724 | 1.2586 | 1.0274 | 1.225× | -18.37% |
| 32 | 0.1366 | 0.2727 | 0.8561 | 0.7615 | 1.124× | -11.05% |
| 37 | 0.1468 | 0.2755 | 0.9324 | 0.8861 | 1.052× | -4.96% |
| 64 | 0.1349 | 0.2726 | 0.6917 | 0.5842 | 1.184× | -15.55% |
| 100 | 0.1402 | 0.2728 | 0.7302 | 0.6717 | 1.087× | -8.01% |

## Individual operations across widths

### AVX2

| Operation | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0539 | 0.1609 | 1.6014 | 1.3021 | 1.230× | -18.69% |
| `pack_f64` | 0.1575 | 0.1827 | 2.1288 | 1.4980 | 1.421× | -29.63% |
| `unpack_f32` | 0.0953 | 0.1574 | 0.2832 | 0.3061 | 0.925× | +8.06% |
| `unpack_f64` | 0.1581 | 0.0953 | 0.3835 | 0.3890 | 0.986× | +1.44% |
| `mul_f64` | 0.3048 | 0.1412 | 1.6054 | 1.3339 | 1.204× | -16.91% |
| `div_f64` | 0.7007 | 0.6957 | 1.6067 | 1.2905 | 1.245× | -19.68% |
| `mul_f32` | 0.1092 | 0.1412 | 1.6073 | 1.3373 | 1.202× | -16.80% |
| `div_f32` | 0.2189 | 0.6955 | 1.6011 | 1.2951 | 1.236× | -19.11% |
| `mul_i32` | 0.1092 | 0.1412 | 1.6015 | 1.3314 | 1.203× | -16.87% |
| `div_i32` | 0.2189 | 0.6955 | 1.6018 | 1.2944 | 1.237× | -19.19% |
| `add_block` | 0.0861 | 0.1582 | 3.2782 | 3.1550 | 1.039× | -3.76% |
| `sub_block` | 0.0853 | 0.2079 | 3.3688 | 3.1637 | 1.065× | -6.09% |
| `mul_block` | 0.0853 | 0.2079 | 2.5520 | 2.2816 | 1.119× | -10.60% |
| `div_block` | 0.2189 | 0.6955 | 3.2105 | 2.8906 | 1.111× | -9.97% |

### AVX-512VL

| Operation | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0538 | 0.1609 | 1.7414 | 1.2345 | 1.411× | -29.11% |
| `pack_f64` | 0.1577 | 0.0954 | 1.8988 | 1.3209 | 1.438× | -30.44% |
| `unpack_f32` | 0.0552 | 0.1572 | 0.2524 | 0.2830 | 0.892× | +12.14% |
| `unpack_f64` | 0.1587 | 0.1827 | 0.3581 | 0.3590 | 0.997× | +0.27% |
| `mul_f64` | 0.3035 | 0.2045 | 1.9018 | 1.2617 | 1.507× | -33.66% |
| `div_f64` | 0.6977 | 0.6955 | 1.7620 | 1.2680 | 1.390× | -28.04% |
| `mul_f32` | 0.0778 | 0.2045 | 1.9001 | 1.2600 | 1.508× | -33.69% |
| `div_f32` | 0.2189 | 0.6956 | 1.7394 | 1.2707 | 1.369× | -26.95% |
| `mul_i32` | 0.0778 | 0.2043 | 1.7476 | 1.2616 | 1.385× | -27.81% |
| `div_i32` | 0.2189 | 0.6955 | 1.7433 | 1.2671 | 1.376× | -27.31% |
| `add_block` | 0.1091 | 0.1594 | 2.3344 | 2.1532 | 1.084× | -7.76% |
| `sub_block` | 0.0861 | 0.1583 | 2.3941 | 2.1636 | 1.107× | -9.63% |
| `mul_block` | 0.0862 | 0.1596 | 1.8585 | 1.6295 | 1.141× | -12.32% |
| `div_block` | 0.2189 | 0.6954 | 3.1797 | 2.7556 | 1.154× | -13.34% |

### AVX-512

| Operation | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0298 | 0.1147 | 1.6276 | 1.2709 | 1.281× | -21.92% |
| `pack_f64` | 0.1110 | 0.1064 | 1.6630 | 1.2547 | 1.325× | -24.55% |
| `unpack_f32` | 0.0528 | 0.1100 | 0.3189 | 0.2968 | 1.074× | -6.93% |
| `unpack_f64` | 0.1139 | 0.0601 | 0.3978 | 0.3585 | 1.110× | -9.90% |
| `mul_f64` | 0.2199 | 0.1543 | 1.5220 | 1.2196 | 1.248× | -19.87% |
| `div_f64` | 0.7806 | 0.7771 | 1.4753 | 1.1845 | 1.246× | -19.71% |
| `mul_f32` | 0.0757 | 0.1545 | 1.5296 | 1.2170 | 1.257× | -20.44% |
| `div_f32` | 0.2463 | 0.7772 | 1.4766 | 1.2171 | 1.213× | -17.57% |
| `mul_i32` | 0.0547 | 0.1115 | 1.5191 | 1.2208 | 1.244× | -19.63% |
| `div_i32` | 0.2463 | 0.7770 | 1.4773 | 1.1782 | 1.254× | -20.25% |
| `add_block` | 0.0595 | 0.1538 | 2.1051 | 1.8682 | 1.127× | -11.25% |
| `sub_block` | 0.0755 | 0.1256 | 2.1237 | 1.8835 | 1.128× | -11.31% |
| `mul_block` | 0.0592 | 0.1250 | 1.6885 | 1.4263 | 1.184× | -15.53% |
| `div_block` | 0.2463 | 0.7772 | 3.0437 | 2.6511 | 1.148× | -12.90% |

## Run order and CPU activity

Each row gives the geometric mean of the 80 arithmetic cases in one invocation. Host busy includes the benchmark. Sibling busy is the fraction of time CPU 44 was non-idle during that invocation, measured from `/proc/stat`. Other jobs could use other cores.

| Round and position | Float | Double | Prior hybrid | Optimized hybrid | Speedup | Host busy | Sibling busy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1.1 · AVX2](runs/avx2_1.csv) | 0.1678 | 0.2922 | 2.0849 | 1.7885 | 1.166× | 43.6% | 0.66% |
| [1.2 · AVX-512VL](runs/vl_1.csv) | 0.1607 | 0.3113 | 2.0277 | 1.5676 | 1.293× | 46.4% | 0.09% |
| [1.3 · AVX-512](runs/avx512_1.csv) | 0.1414 | 0.2745 | 1.7478 | 1.4612 | 1.196× | 45.8% | 0.34% |
| [2.1 · AVX-512VL](runs/vl_2.csv) | 0.1604 | 0.3109 | 2.0242 | 1.5638 | 1.294× | 46.3% | 0.21% |
| [2.2 · AVX-512](runs/avx512_2.csv) | 0.1400 | 0.2761 | 1.7667 | 1.4635 | 1.207× | 50.6% | 0.40% |
| [2.3 · AVX2](runs/avx2_2.csv) | 0.1677 | 0.2926 | 2.1294 | 1.7926 | 1.188× | 54.7% | 1.59% |
| [3.1 · AVX-512](runs/avx512_3.csv) | 0.1397 | 0.2740 | 1.7482 | 1.4473 | 1.208× | 52.7% | 0.58% |
| [3.2 · AVX2](runs/avx2_3.csv) | 0.1671 | 0.2920 | 2.0813 | 1.7909 | 1.162× | 52.8% | 0.09% |
| [3.3 · AVX-512VL](runs/vl_3.csv) | 0.1586 | 0.3069 | 1.9958 | 1.5406 | 1.295× | 51.2% | 0.48% |

## What changed

The baseline uses the hybrid headers from [2d4d9bd](https://github.com/dmarce1/bfp/tree/2d4d9bdd698b43a7368c7ced382890ac2546ebeb/include/bfp), with only the namespace renamed. The optimized source is `2faa674`. Both versions use the same inputs, compiler flags and timer within each executable.

- [Direct destinations](../../../include/bfp/bfp.hpp) compute into an existing block. The benchmark calls `out.assign_product(a, s)` and the corresponding block, division, addition, subtraction and packing methods. Compound assignments also use these kernels. Existing value-returning operators remain available. A compiler can still materialize a temporary when assigning a returned value to existing storage.
- [Peak reductions](../../../include/bfp/detail.hpp) split full vectors among up to four independent maxima and combine them with a balanced reduction. Integer magnitudes and sign-cleared floating point encodings preserve the original order-independent peak and nonfinite input checks.
- [Widened add, subtract and multiply](../../../include/bfp/integer.hpp) use independent partial maxima while generating the exact intermediate lanes. The AVX2 path now explicitly vectorizes this part as well. The intermediate values remain available until the shared shift is known. The final rounding pass writes to the destination. Block division still uses binary64 quotients and repacks them.
- These changes were measured together. The comparison cannot independently price the effect of each change. [Eigen's discussion of aliasing](https://libeigen.gitlab.io/eigen/docs-nightly/TopicLazyEvaluation.html) and [LLVM's discussion of unrolling reductions](https://releases.llvm.org/23.1.0/docs/Vectorizers.html) describe the underlying techniques.

## Measurement

MrCharlie, Xeon Gold 5118, GCC 13.3.0, CMake Release, one thread on CPU 20 with sibling 44 reserved. Each width uses `N × floor(1024 / N)` values for all four formats, matching the [1,024-value study](../l1/README.md). The active lengths are 1,024, 1,023, 1,022, 1,024, 1,024, 999, 1,024 and 1,000. Arrays start at offset zero in 4 KiB pages.

The benchmark calibrates outside the samples and warms the same kernel for at least 6 ms before each timing. Each of the four formats goes first once in each direction. Eight samples give one median per case in a run. The three build orders put each build first, second and third once. [The median script](../../../benchmark/bfp/median.py) validates all 112 width and operation pairs, checks each time is finite and positive and takes the middle run value independently for each cell. This gives 1,344 medians across the three builds and four formats.

After timing, the benchmark compares results against a long-double reference. It also requires identical mantissas and exponents for both hybrid implementations and equal unpacked arrays. [Tests](../../../tests/bfp/hybrid.cpp) cover negative maxima at every lane, aliasing either or both inputs, rounding, overflow, underflow and exceptions.

## Generated code at width 64

The AVX-512 benchmark contains both kernels. In `mul_f32`, the prior implementation stores eight 32-byte vectors to a stack object at offsets `97c5–9830`, then reads them back and copies them to the destination at `95db–9658`. The new kernel writes the eight vectors directly to the output at `4ddc4–4de74`. These are corresponding first stores from the two paths, with the first reload and final store shown for the baseline.

```asm
97bf   vcvtpd2dq ymm10,zmm10
97c5   vmovdqu   YMMWORD PTR [rbp-0x140],ymm10
95db   vmovdqu   ymm5,YMMWORD PTR [rbp-0x140]
9604   vmovdqu   YMMWORD PTR [rax],ymm5

4ddbe  vcvtpd2dq ymm1,zmm1
4ddc4  vmovdqu   YMMWORD PTR [rbx],ymm1
```

For block addition, the baseline updated `zmm0` eight times in succession with `vpmaxuq` at `b9a1–bb0d`. The new reduction pairs eight vectors into four independent maxima and then merges the four results. This takes three dependent levels before the horizontal reduction. The following list omits unrelated instructions.

```asm
83d0  vpmaxuq zmm0,zmm0,zmm3
83fd  vpmaxuq zmm2,zmm2,zmm3
8411  vpmaxuq zmm0,zmm0,zmm2
843e  vpmaxuq zmm1,zmm1,zmm3
846b  vpmaxuq zmm3,zmm6,zmm3
8471  vpmaxuq zmm1,zmm1,zmm3
8477  vpmaxuq zmm0,zmm0,zmm1
```

## Build checks

The counts below come from disassembling the entire comparison executable. Each build passed the host arithmetic, timer, four-format layout, hybrid and exact-integer tests.

| Build | EVEX instructions | Lines with ZMM | Lines with YMM |
| --- | ---: | ---: | ---: |
| AVX-512 | 18280 | 14694 | 14064 |
| AVX-512VL | 6979 | 0 | 29672 |
| AVX2 | 0 | 0 | 32400 |

## Reproduction

Run at the repository root with the baseline commit available locally, Boost.Multiprecision headers installed and a free physical core on a compatible x86 host. The optional baseline target leaves the normal five-format build available.

```bash
set -euo pipefail
export CXX=g++
cpu=20
export TMPDIR=/var/tmp
dir=$(mktemp -d /var/tmp/octoii_bfp_direct.XXXXXXXX)
bash benchmark/bfp/freeze_hybrid.sh "$dir/frozen"
for isa in avx2 vl avx512; do
    flags="-march=skylake-avx512"
    vl=OFF
    case "$isa" in
        avx2) flags+=" -mno-avx512f -mprefer-vector-width=256" ;;
        vl) vl=ON ;;
        avx512) flags+=" -mprefer-vector-width=512" ;;
    esac
    cmake -S benchmark/bfp -B "$dir/$isa" -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=OFF \
        -DBFP_BASELINE_DIR="$dir/frozen" -DCMAKE_CXX_FLAGS="$flags" -DBFP_AVX512VL256="$vl"
    cmake --build "$dir/$isa" --parallel 1 --target bfp_hybrid_bench bfp_test \
        bfp_cpu_timer_test bfp_hybrid_test bfp_integer_test
    ctest --test-dir "$dir/$isa" --output-on-failure -E '^benchmark_layout$'
done
order=(avx2 vl avx512)
for r in 1 2 3; do
    for isa in "${order[@]}"; do
        taskset -c "$cpu" "$dir/$isa/bfp_hybrid_bench" > "$dir/${isa}_$r.csv"
    done
    order=("${order[1]}" "${order[2]}" "${order[0]}")
done
for isa in avx2 vl avx512; do
    python3 benchmark/bfp/median.py --hybrid "$dir/${isa}_"[123].csv > "$dir/$isa.csv"
done
```

The CTest filter omits the separate five-format executable's layout test. The four-format `hybrid_layout` test is included.
