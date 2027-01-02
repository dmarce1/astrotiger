# Handwritten AVX-512 versus Intel intrinsics on MrCharlie

28 December 2026 · [All medians](avx512.csv) · [Raw runs](runs/) · [Assembly code](../../../include/bfp/asm_wide.hpp) · [Conversion and division code](../../../include/bfp/asm_vectors.hpp)

**At width 100, assembly cut the time for block addition by 25.49%, subtraction by 25.54% and multiplication by 9.39%.** Division at this width took 10.92% longer by the ratio of the medians. The two BFP implementations traded places on division across runs.

Across all widths the intrinsics implementation remains the default. Assembly was faster in 46 of 80 arithmetic cases but took 2.62% more time overall. Width 1 was the largest loss (+63.83%), with one active lane paying the cost of masked vectors and reductions. Across the other seven widths, assembly took 4.01% less time for arithmetic. All reported totals include width 1.

All times are nanoseconds per value. Lower is better. Speedup divides intrinsics time by assembly time. A negative time change means assembly took less time. The tables use the geometric mean of the per-case three-run medians with equal weight per case.

## Performance by operation group

| Group | Float | Double | Intrinsics | Assembly | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Arithmetic | 0.0955 | 0.1835 | 1.2123 | 1.2441 | 0.974× | +2.62% |
| Scalar multiply and divide | 0.1277 | 0.2167 | 0.9910 | 0.9970 | 0.994× | +0.61% |
| Block arithmetic | 0.0618 | 0.1429 | 1.6404 | 1.7341 | 0.946× | +5.71% |
| Array conversions | 0.0489 | 0.0600 | 0.4889 | 0.4998 | 0.978× | +2.24% |
| All cases | 0.0789 | 0.1333 | 0.9352 | 0.9587 | 0.975× | +2.51% |

## Arithmetic by width

| Width | Float | Double | Intrinsics | Assembly | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.0910 | 0.1789 | 6.7910 | 11.1261 | 0.610× | +63.83% |
| 3 | 0.0968 | 0.1805 | 3.6852 | 3.7077 | 0.994× | +0.61% |
| 7 | 0.0989 | 0.1812 | 1.7932 | 1.5459 | 1.160× | -13.79% |
| 16 | 0.0913 | 0.1810 | 0.8671 | 0.8486 | 1.022× | -2.14% |
| 32 | 0.0917 | 0.1790 | 0.6339 | 0.6232 | 1.017× | -1.68% |
| 37 | 0.1010 | 0.1853 | 0.7532 | 0.7004 | 1.075× | -7.01% |
| 64 | 0.0921 | 0.1831 | 0.4906 | 0.5066 | 0.969× | +3.25% |
| 100 | 0.1021 | 0.1996 | 0.5119 | 0.4796 | 1.067× | -6.31% |

## Block operations at width 100

| Operation | Float | Double | Intrinsics | Assembly | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `add_block` | 0.0428 | 0.1154 | 0.7876 | 0.5868 | 1.342× | -25.49% |
| `sub_block` | 0.0550 | 0.0933 | 0.7869 | 0.5860 | 1.343× | -25.54% |
| `mul_block` | 0.0428 | 0.0927 | 0.5552 | 0.5030 | 1.104× | -9.39% |
| `div_block` | 0.2169 | 0.6941 | 1.1858 | 1.3153 | 0.902× | +10.92% |

## Individual operations across all eight widths

| Operation | Float | Double | Intrinsics | Assembly | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `pack_f32` | 0.0445 | 0.0734 | 0.9085 | 0.9703 | 0.936× | +6.80% |
| `pack_f64` | 0.0683 | 0.0505 | 1.0671 | 1.0727 | 0.995× | +0.53% |
| `unpack_f32` | 0.0259 | 0.0681 | 0.2283 | 0.2070 | 1.103× | -9.33% |
| `unpack_f64` | 0.0729 | 0.0514 | 0.2581 | 0.2897 | 0.891× | +12.25% |
| `mul_f64` | 0.1359 | 0.0691 | 1.0067 | 0.9985 | 1.008× | -0.81% |
| `div_f64` | 0.6612 | 0.6569 | 0.9458 | 0.9645 | 0.981× | +1.98% |
| `mul_f32` | 0.0341 | 0.0741 | 1.0451 | 1.0297 | 1.015× | -1.48% |
| `div_f32` | 0.2091 | 0.6580 | 0.9689 | 0.9885 | 0.980× | +2.03% |
| `mul_i32` | 0.0324 | 0.0707 | 1.0247 | 1.0193 | 1.005× | -0.53% |
| `div_i32` | 0.2093 | 0.6622 | 0.9588 | 0.9832 | 0.975× | +2.55% |
| `add_block` | 0.0384 | 0.0974 | 1.6213 | 1.5605 | 1.039× | -3.75% |
| `sub_block` | 0.0479 | 0.0798 | 1.6398 | 1.5584 | 1.052× | -4.96% |
| `mul_block` | 0.0377 | 0.0816 | 1.1815 | 1.4412 | 0.820× | +21.98% |
| `div_block` | 0.2093 | 0.6572 | 2.3051 | 2.5801 | 0.893× | +11.93% |

## Arithmetic by run

| Run | Float | Double | Intrinsics | Assembly | Speedup | Time change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [1](runs/avx512_1.csv) | 0.1043 | 0.1988 | 1.2654 | 1.2975 | 0.975× | +2.54% |
| [2](runs/avx512_2.csv) | 0.0935 | 0.1808 | 1.1949 | 1.2282 | 0.973× | +2.79% |
| [3](runs/avx512_3.csv) | 0.0956 | 0.1832 | 1.2108 | 1.2478 | 0.970× | +3.06% |

## Consistency across runs

| Group | Cases | Faster median | Faster every run | Slower every run |
| --- | ---: | ---: | ---: | ---: |
| Arithmetic | 80 | 46 | 41 | 26 |
| Scalar multiply and divide | 48 | 27 | 23 | 14 |
| Block arithmetic | 32 | 19 | 18 | 12 |
| Array conversions | 32 | 16 | 13 | 14 |
| All cases | 112 | 62 | 54 | 40 |

## Implementation

The [assembly backend](../../../include/bfp/bfp.hpp) is opt-in. Both BFP types share the representation, public operations and exception handling. The current intrinsics implementation has the forced-inline reduction from `928c14a`. The comparison was built from `ecf490f`.

- Block addition, subtraction and multiplication keep up to 16 groups of eight widened results in ZMM registers until the maximum and rounded shared exponent are known. The width-100 multiply disassembly contains 13 `vpmuldq` instructions. The final four lanes are masked. The output may alias either input.
- Array packing, unpacking, peak reduction, scaling and division use explicit GNU extended assembly for the vector operations. C++ supplies template expansion, scalar control, exponent handling and exceptional paths. Block division still uses temporary double quotients. The [GCC operand constraints](https://gcc.gnu.org/onlinedocs/gcc/Extended-Asm.html) express register and memory dependencies. [LIBXSMM](https://libxsmm.github.io/libxsmm/documentation/libxsmm_be.html) describes a related approach to specializing kernels and assigning registers.
- The [comparison tests](../../../tests/bfp/assembly.cpp) exercise random signed values, ties, exponent gaps, exception behavior and aliases at all eight widths. Linux guard pages follow arrays and blocks to catch unmasked accesses. All five selected CTests passed, including the dedicated assembly layout test.

## Measurements

MrCharlie, Intel Xeon Gold 5118, CPU 19 pinned with sibling 43 reserved, GCC 13.3.0. Each of three full invocations uses the same four-format [timer](../../../benchmark/bfp/integer.cpp). Within every case, all four formats start once in each direction. Each sample gets at least 6 ms of warmup. The inner median uses eight samples. The final median takes the middle of three invocations independently for each of 448 cells. All cases check a long-double reference, and both BFP kernels must match exactly in mantissas, exponents and unpacked values.

Arrays start on 4 KiB page boundaries. Each width uses `N × floor(1024 / N)` values across all formats, including 1,000 at width 100. The host was shared. Use timings from the same executable for comparisons.

## Portability checks

After adding the optional [experimental SIMD fallback](../../../include/bfp/simd_vectors.hpp) in `782e019`, I rebuilt the four-format target and verified that the entire executable matched the timed binary byte for byte. Both have SHA-256 `1d361c3a87ca39b86a9caa85bb044982b84088ecb39e96c589dd3249ab7652c8`.

The comparison suite passed on MrCharlie for the experimental SIMD implementation with AVX disabled (`-march=x86-64 -mno-avx`) and with AVX-512 enabled. The automatic fallback with AVX disabled, the plain C++ scalar build and the AVX-512 assembly path also passed. The final tests include exponent carry, cancellation and ties at the underflow limit. These are x86-64 correctness checks. The timing tables cover only the four formats listed.

## Reproduction

On a compatible x86-64 system with an available physical core, run from the repository root. Adjust the pinned CPU to the local allocation.

```bash
set -euo pipefail
cpu=19
export TMPDIR=/var/tmp
dir=$(mktemp -d /var/tmp/octoii_bfp_assembly.XXXXXXXX)
cmake -S benchmark/bfp -B "$dir" -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=OFF \
    -DBFP_ASM_BENCH=ON -DCMAKE_CXX_FLAGS="-march=skylake-avx512 -mprefer-vector-width=512"
cmake --build "$dir" -j1 --target bfp_asm_test bfp_asm_bench bfp_hybrid_test bfp_test bfp_cpu_timer_test
ctest --test-dir "$dir" -R '^(assembly|asm_layout|host|cpu_timer|hybrid)$' --output-on-failure
for run in 1 2 3; do
    taskset -c "$cpu" "$dir/bfp_asm_bench" > "$dir/avx512_$run.csv"
done
python3 benchmark/bfp/median.py --asm "$dir"/avx512_[123].csv > "$dir/avx512.csv"
```
