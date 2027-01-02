# Inlining SIMD maximum reductions on MrCharlie

28 December 2026 · [AVX2](avx2.csv) · [AVX-512VL, 256 bits](vl.csv) · [AVX-512, 512 bits](avx512.csv) · [Nine raw runs](runs/) · [Benchmark](../../../benchmark/bfp/integer.cpp)

**AVX-512 block multiplication at width 100 took 4.01% less time than the frozen hybrid.** It finished faster in all three rounds. In the [previous comparison](../direct/README.md#where-the-speedup-varies) the optimized version took 25.30% longer than the same baseline. At this width, AVX-512 block addition and subtraction still took 14.23% and 15.02% longer in the new comparison.

Full-width AVX-512 gave the fastest hybrid arithmetic at 1.2555 ns/value. AVX-512VL gave the largest relative speedup at 1.296×. The inline hybrid won 224 of 240 arithmetic cases by median time.

All times are **nanoseconds per value**. Lower is better. The frozen hybrid is the implementation at `2d4d9bd`. The inline hybrid is `928c14a`. The four formats ran together. Each summary CSV contains the median of three rotated runs for each cell. The tables use geometric means when aggregating cells. A negative time change indicates that the inline hybrid ran faster than the frozen hybrid.

## Arithmetic across all eight widths

| Build | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 0.1554 | 0.2722 | 1.8733 | 1.6681 | 1.123× | -10.95% |
| AVX-512VL | 0.1531 | 0.2417 | 1.7919 | 1.3832 | 1.296× | -22.81% |
| AVX-512 | 0.0979 | 0.1930 | 1.5084 | 1.2555 | 1.201× | -16.77% |

## Width-100 block multiplication

| Build | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 0.0778 | 0.1862 | 1.5769 | 1.3938 | 1.131× | -11.62% |
| AVX-512VL | 0.0920 | 0.1342 | 0.7259 | 0.7036 | 1.032× | -3.08% |
| AVX-512 | 0.0431 | 0.0928 | 0.5775 | 0.5543 | 1.042× | -4.01% |

The first column shows the round and the position of AVX-512 within that round.

| Round · position | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [1 · 3](runs/avx512_1.csv) | 0.0356 | 0.0767 | 0.5364 | 0.5190 | 1.034× | -3.25% |
| [2 · 2](runs/avx512_2.csv) | 0.0591 | 0.1239 | 0.6823 | 0.6659 | 1.025× | -2.40% |
| [3 · 1](runs/avx512_3.csv) | 0.0431 | 0.0928 | 0.5775 | 0.5543 | 1.042× | -4.01% |

## Change from the previous study

The previous optimized hybrid (`2faa674`) was measured on CPU 20. These measurements used CPU 14. Host load and clock rates can vary. The table reports the arithmetic time for each study and the change in speedup relative to the frozen hybrid measured in the same executable. The two optimized implementations ran in separate studies, so changes between them can also reflect the measurement conditions.

| Build | Previous optimized | Inline | Previous speedup | New speedup | Relative speedup change |
| --- | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 1.7903 | 1.6681 | 1.164× | 1.123× | -3.50% |
| AVX-512VL | 1.5605 | 1.3832 | 1.293× | 1.296× | +0.23% |
| AVX-512 | 1.4495 | 1.2555 | 1.204× | 1.201× | -0.19% |

## Where the results vary

Counts compare the inline and frozen hybrids across the 80 arithmetic cases per build. The last columns show the largest median slowdown and how often it occurred in the three rounds.

| Build | Faster medians | Slower all 3 times | Worst width | Operation | Time change | Runs slower |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 76/80 | 3 | 7 | `mul_block` | +15.83% | 3/3 |
| AVX-512VL | 76/80 | 2 | 32 | `div_i32` | +3.54% | 1/3 |
| AVX-512 | 72/80 | 6 | 100 | `sub_block` | +15.02% | 3/3 |

The per-format medians can come from different rounds. For example, at width 32 on AVX-512VL the inline hybrid beat the frozen hybrid twice on integer scalar division, yet its median time was 3.54% higher.

## Conversions

| Build | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 0.0997 | 0.1363 | 0.7188 | 0.6429 | 1.118× | -10.56% |
| AVX-512VL | 0.0933 | 0.1270 | 0.6890 | 0.6033 | 1.142× | -12.45% |
| AVX-512 | 0.0516 | 0.0632 | 0.6210 | 0.5431 | 1.144× | -12.55% |

## Operation groups

The 80 arithmetic cases include 48 scalar operations and 32 block operations. The 32 conversion cases are separate. Unpacking uses the existing store implementation and serves as an unchanged control.

### AVX2

| Group | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Scalar multiply and divide | 0.2089 | 0.2946 | 1.3771 | 1.2251 | 1.124× | -11.04% |
| Block arithmetic | 0.0996 | 0.2417 | 2.9720 | 2.6502 | 1.121× | -10.83% |
| Block add and subtract | 0.0772 | 0.1639 | 3.2500 | 2.8662 | 1.134× | -11.81% |
| Block multiply | 0.0782 | 0.1885 | 2.4701 | 2.2034 | 1.121× | -10.80% |
| Block divide | 0.2115 | 0.6735 | 2.9901 | 2.7251 | 1.097× | -8.86% |
| Pack arrays | 0.0865 | 0.1603 | 1.7256 | 1.3265 | 1.301× | -23.13% |
| Unpack arrays | 0.1148 | 0.1159 | 0.2994 | 0.3116 | 0.961× | +4.06% |

### AVX-512VL

| Group | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Scalar multiply and divide | 0.1965 | 0.2768 | 1.5847 | 1.1279 | 1.405× | -28.82% |
| Block arithmetic | 0.1053 | 0.1973 | 2.1546 | 1.8783 | 1.147× | -12.82% |
| Block add and subtract | 0.0817 | 0.1336 | 2.1405 | 1.8986 | 1.127× | -11.30% |
| Block multiply | 0.0916 | 0.1339 | 1.6715 | 1.4028 | 1.192× | -16.08% |
| Block divide | 0.2006 | 0.6349 | 2.8140 | 2.4617 | 1.143× | -12.52% |
| Pack arrays | 0.1077 | 0.1512 | 1.6172 | 1.1765 | 1.375× | -27.25% |
| Unpack arrays | 0.0808 | 0.1066 | 0.2936 | 0.3093 | 0.949× | +5.38% |

### AVX-512

| Group | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Scalar multiply and divide | 0.1335 | 0.2277 | 1.2769 | 1.0377 | 1.231× | -18.73% |
| Block arithmetic | 0.0614 | 0.1507 | 1.9364 | 1.6707 | 1.159× | -13.72% |
| Block add and subtract | 0.0403 | 0.0954 | 1.8948 | 1.6576 | 1.143× | -12.52% |
| Block multiply | 0.0410 | 0.0841 | 1.4866 | 1.1925 | 1.247× | -19.78% |
| Block divide | 0.2135 | 0.6737 | 2.6344 | 2.3774 | 1.108× | -9.76% |
| Pack arrays | 0.0585 | 0.0635 | 1.4306 | 1.0700 | 1.337× | -25.21% |
| Unpack arrays | 0.0455 | 0.0629 | 0.2696 | 0.2756 | 0.978× | +2.25% |

## Arithmetic by width

Each row includes all ten arithmetic operations for that width.

### AVX2

| Width | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1555 | 0.2702 | 9.3923 | 7.8433 | 1.197× | -16.49% |
| 3 | 0.1558 | 0.2716 | 5.1597 | 4.0761 | 1.266× | -21.00% |
| 7 | 0.1558 | 0.2722 | 2.7803 | 2.6908 | 1.033× | -3.22% |
| 16 | 0.1572 | 0.2810 | 1.4011 | 1.2956 | 1.081× | -7.53% |
| 32 | 0.1538 | 0.2694 | 1.0262 | 1.0032 | 1.023× | -2.24% |
| 37 | 0.1564 | 0.2722 | 1.1688 | 1.0272 | 1.138× | -12.12% |
| 64 | 0.1542 | 0.2695 | 0.8335 | 0.7341 | 1.135× | -11.93% |
| 100 | 0.1541 | 0.2714 | 0.8034 | 0.7110 | 1.130× | -11.51% |

### AVX-512VL

| Width | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1515 | 0.2395 | 11.1835 | 8.3971 | 1.332× | -24.92% |
| 3 | 0.1555 | 0.2446 | 5.9909 | 3.4184 | 1.753× | -42.94% |
| 7 | 0.1528 | 0.2394 | 2.8886 | 1.9238 | 1.501× | -33.40% |
| 16 | 0.1515 | 0.2394 | 1.2864 | 1.0417 | 1.235× | -19.03% |
| 32 | 0.1512 | 0.2410 | 0.8600 | 0.8208 | 1.048× | -4.56% |
| 37 | 0.1546 | 0.2421 | 1.1971 | 0.8517 | 1.406× | -28.85% |
| 64 | 0.1556 | 0.2459 | 0.6718 | 0.5955 | 1.128× | -11.36% |
| 100 | 0.1519 | 0.2421 | 0.6172 | 0.5594 | 1.103× | -9.37% |

### AVX-512

| Width | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.0879 | 0.1783 | 8.5094 | 6.7656 | 1.258× | -20.49% |
| 3 | 0.0958 | 0.1795 | 4.7515 | 3.8308 | 1.240× | -19.38% |
| 7 | 0.0985 | 0.1924 | 2.9510 | 1.8772 | 1.572× | -36.39% |
| 16 | 0.0890 | 0.1808 | 1.0170 | 0.8704 | 1.168× | -14.41% |
| 32 | 0.0967 | 0.1979 | 0.7679 | 0.6603 | 1.163× | -14.02% |
| 37 | 0.1112 | 0.2071 | 0.8349 | 0.7946 | 1.051× | -4.82% |
| 64 | 0.1011 | 0.2054 | 0.5848 | 0.5240 | 1.116× | -10.40% |
| 100 | 0.1048 | 0.2056 | 0.5889 | 0.5302 | 1.111× | -9.97% |

## Individual operations across widths

### AVX2

| Operation | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0522 | 0.1455 | 1.4862 | 1.2241 | 1.214× | -17.64% |
| `pack_f64` | 0.1435 | 0.1767 | 2.0036 | 1.4374 | 1.394× | -28.26% |
| `unpack_f32` | 0.0922 | 0.1454 | 0.2492 | 0.2685 | 0.928× | +7.76% |
| `unpack_f64` | 0.1430 | 0.0925 | 0.3598 | 0.3616 | 0.995× | +0.50% |
| `mul_f64` | 0.2733 | 0.1288 | 1.3800 | 1.2243 | 1.127× | -11.29% |
| `div_f64` | 0.6772 | 0.6762 | 1.3753 | 1.2305 | 1.118× | -10.53% |
| `mul_f32` | 0.0988 | 0.1269 | 1.3736 | 1.2186 | 1.127× | -11.28% |
| `div_f32` | 0.2123 | 0.6754 | 1.3727 | 1.2209 | 1.124× | -11.06% |
| `mul_i32` | 0.1002 | 0.1295 | 1.3742 | 1.2305 | 1.117× | -10.46% |
| `div_i32` | 0.2135 | 0.6766 | 1.3868 | 1.2260 | 1.131× | -11.60% |
| `add_block` | 0.0772 | 0.1420 | 3.1924 | 2.8633 | 1.115× | -10.31% |
| `sub_block` | 0.0772 | 0.1891 | 3.3087 | 2.8691 | 1.153× | -13.29% |
| `mul_block` | 0.0782 | 0.1885 | 2.4701 | 2.2034 | 1.121× | -10.80% |
| `div_block` | 0.2115 | 0.6735 | 2.9901 | 2.7251 | 1.097× | -8.86% |

### AVX-512VL

| Operation | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0875 | 0.1369 | 1.5516 | 1.1522 | 1.347× | -25.74% |
| `pack_f64` | 0.1326 | 0.1670 | 1.6856 | 1.2013 | 1.403× | -28.73% |
| `unpack_f32` | 0.0490 | 0.1317 | 0.2371 | 0.2362 | 1.004× | -0.37% |
| `unpack_f64` | 0.1335 | 0.0863 | 0.3635 | 0.4051 | 0.897× | +11.45% |
| `mul_f64` | 0.2644 | 0.1219 | 1.6969 | 1.1345 | 1.496× | -33.14% |
| `div_f64` | 0.6361 | 0.6348 | 1.5278 | 1.1210 | 1.363× | -26.63% |
| `mul_f32` | 0.0921 | 0.1193 | 1.6762 | 1.1187 | 1.498× | -33.26% |
| `div_f32` | 0.2013 | 0.6403 | 1.5521 | 1.1401 | 1.361× | -26.54% |
| `mul_i32` | 0.0923 | 0.1194 | 1.5359 | 1.1195 | 1.372× | -27.11% |
| `div_i32` | 0.1997 | 0.6362 | 1.5287 | 1.1338 | 1.348× | -25.83% |
| `add_block` | 0.0725 | 0.1328 | 2.1228 | 1.9025 | 1.116× | -10.38% |
| `sub_block` | 0.0922 | 0.1343 | 2.1585 | 1.8948 | 1.139× | -12.22% |
| `mul_block` | 0.0916 | 0.1339 | 1.6715 | 1.4028 | 1.192× | -16.08% |
| `div_block` | 0.2006 | 0.6349 | 2.8140 | 2.4617 | 1.143× | -12.52% |

### AVX-512

| Operation | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0454 | 0.0777 | 1.4153 | 1.0581 | 1.338× | -25.24% |
| `pack_f64` | 0.0754 | 0.0520 | 1.4461 | 1.0820 | 1.336× | -25.18% |
| `unpack_f32` | 0.0267 | 0.0751 | 0.2363 | 0.2508 | 0.942× | +6.13% |
| `unpack_f64` | 0.0776 | 0.0527 | 0.3075 | 0.3029 | 1.015× | -1.49% |
| `mul_f64` | 0.1503 | 0.0758 | 1.2755 | 1.0489 | 1.216× | -17.77% |
| `div_f64` | 0.6772 | 0.6738 | 1.2745 | 1.0221 | 1.247× | -19.81% |
| `mul_f32` | 0.0348 | 0.0763 | 1.2787 | 1.0460 | 1.222× | -18.20% |
| `div_f32` | 0.2136 | 0.6766 | 1.2715 | 1.0257 | 1.240× | -19.33% |
| `mul_i32` | 0.0348 | 0.0777 | 1.2837 | 1.0560 | 1.216× | -17.74% |
| `div_i32` | 0.2154 | 0.6794 | 1.2777 | 1.0282 | 1.243× | -19.53% |
| `add_block` | 0.0400 | 0.0869 | 1.8979 | 1.6538 | 1.148× | -12.86% |
| `sub_block` | 0.0406 | 0.1048 | 1.8918 | 1.6615 | 1.139× | -12.17% |
| `mul_block` | 0.0410 | 0.0841 | 1.4866 | 1.1925 | 1.247× | -19.78% |
| `div_block` | 0.2135 | 0.6737 | 2.6344 | 2.3774 | 1.108× | -9.76% |

## Run order and CPU activity

Each row gives the geometric mean of the 80 arithmetic cases in one invocation. Host busy includes the benchmark. Sibling busy is the fraction of time CPU 38 was non-idle during that invocation, measured from `/proc/stat`. Other jobs could use other cores.

| Round and position | Float | Double | Frozen hybrid | Inline hybrid | Speedup | Host busy | Sibling busy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1.1 · AVX2](runs/avx2_1.csv) | 0.1444 | 0.2524 | 1.7797 | 1.5542 | 1.145× | 2.4% | 0.03% |
| [1.2 · AVX-512VL](runs/vl_1.csv) | 0.1514 | 0.2390 | 1.7722 | 1.3638 | 1.299× | 2.3% | 0.03% |
| [1.3 · AVX-512](runs/avx512_1.csv) | 0.0910 | 0.1790 | 1.4379 | 1.1988 | 1.200× | 3.5% | 0.03% |
| [2.1 · AVX-512VL](runs/vl_2.csv) | 0.1530 | 0.2418 | 1.7910 | 1.3803 | 1.298× | 7.4% | 0.06% |
| [2.2 · AVX-512](runs/avx512_2.csv) | 0.1216 | 0.2367 | 1.6995 | 1.4272 | 1.191× | 12.6% | 0.15% |
| [2.3 · AVX2](runs/avx2_2.csv) | 0.1605 | 0.2806 | 1.8986 | 1.6942 | 1.121× | 10.5% | 0.09% |
| [3.1 · AVX-512](runs/avx512_3.csv) | 0.0984 | 0.1943 | 1.5062 | 1.2592 | 1.196× | 7.3% | 0.03% |
| [3.2 · AVX2](runs/avx2_3.csv) | 0.1587 | 0.2776 | 1.9084 | 1.7002 | 1.122× | 12.9% | 0.15% |
| [3.3 · AVX-512VL](runs/vl_3.csv) | 0.1660 | 0.2615 | 1.9132 | 1.4763 | 1.296× | 15.5% | 0.12% |

## Method

- MrCharlie, Intel Xeon Gold 5118, GCC 13.3.0, one thread pinned to logical CPU 14 with sibling 38 reserved. Other users could run on other cores.
- The [one-line change](../../../include/bfp/detail.hpp#L56) adds `[[gnu::always_inline]]` to `reduce_vectors`. The [four-format benchmark](../../../benchmark/bfp/integer.cpp) and [frozen baseline](../../../benchmark/bfp/freeze_hybrid.sh) match the [previous study](../direct/README.md). The baseline comes from `2d4d9bd` with a namespace change so that both versions can run in the same executable.
- Each operation uses the same inputs for all four formats. Buffers begin at 4 KiB page boundaries. The length is `N × floor(1024 / N)` so each case uses whole blocks. In width order the lengths are 1,024, 1,023, 1,022, 1,024, 1,024, 999, 1,024 and 1,000.
- Calibration precedes sampling. Each sample warms its kernel for at least 6 ms. Within a run each format goes first once in each direction. The benchmark takes the median of eight samples. Each build goes first, second and third once across the three rounds.
- The [median script](../../../benchmark/bfp/median.py) takes the median of three runs independently for every build, width, operation and format. That gives 1,344 medians from 4,032 timings. Each aggregate is the equal-weight geometric mean of the indicated medians. Speedup divides frozen hybrid time by inline hybrid time.
- All runs check results against a long-double reference and require identical hybrid mantissas, exponents and unpacked values. Each build also runs the host, CPU timer, four-format layout, hybrid and exact-integer tests.

## Generated code

The comparison executables contain no calls to `reduce_vectors`. The instruction columns count disassembly lines mentioning ZMM or YMM registers across the entire executable. The size columns give the text bytes reported by GNU `size` for each complete benchmark.

| Build | Reduction calls | ZMM | YMM | Previous bytes | Inline bytes | Size change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX2 | 0 | 0 | 33187 | 1,113,619 | 1,124,311 | +0.96% |
| AVX-512VL | 0 | 0 | 29952 | 1,056,069 | 1,061,101 | +0.48% |
| AVX-512 | 0 | 14711 | 14104 | 1,040,993 | 1,042,763 | +0.17% |

In the AVX-512 binary, the width-100 block multiplication timer at `0x16f90` calls `wide` at `0x16d00`. That function contains 13 `vpmuldq` instructions for twelve groups of eight and a masked group of four. The 12 vector maxima and three horizontal maxima are in the same function. The call to `finish` remains.

## Reproduction

Run at the repository root with the baseline commit available locally, Boost.Multiprecision headers installed and a free physical core on a compatible x86 host. The optional baseline target leaves the normal five-format build available.

```bash
set -euo pipefail
export CXX=g++
cpu=14
export TMPDIR=/var/tmp
dir=$(mktemp -d /var/tmp/octoii_bfp_inline.XXXXXXXX)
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
