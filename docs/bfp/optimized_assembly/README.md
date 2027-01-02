# Optimized AVX-512 assembly on MrCharlie

28 December 2026 · [All 112 cases](avx512.csv) · [Three raw runs](runs/) · [Earlier four-format comparison](../assembly/README.md)

**Arithmetic took 15.28% less time than the original assembly and 10.45% less than the Intel intrinsics implementation.** The optimized backend won 71 of 80 arithmetic cases against the original assembly and 64 against intrinsics. The geometric mean arithmetic time fell at every tested width against both baselines. Excluding width 1, the reductions were 11.37% and 11.66%, respectively.

All tables use **nanoseconds per value**. Lower is better. Changes are relative to the indicated baseline. Aggregates give each width and operation equal weight in a geometric mean.

## Where performance changed

- Width 7 block division fell from 3.2306 to 2.1365 ns/value. Disassembly of the timed executable shows a masked divide followed by a full-width temporary store. The original version also masked the store.
- At width 100 the optimized backend beat both baselines in all ten arithmetic medians. Its largest gains against intrinsics were 25.52% for addition and 26.74% for subtraction. Most of that advantage was already present in the original assembly.
- The width 64 float pack and width 100 double unpack times were almost identical between assembly versions. The compiler inlined both earlier problem sites in this build, even in the frozen source. Timing differences across executable layouts can be substantial.
- The largest regression against the original assembly was width 32 double unpack, up 11.67% and slower in all three runs. Width 32 float unpack rose 9.18%, with mixed results across runs. Against intrinsics, width 64 float unpack remained 37.70% slower and width 3 multiplication remained 36.30% slower. Widths 1 and 3 both use scalar integer multiplication in the optimized backend. The old intrinsics and optimized implementations have different inlining and code layout even when they use the same arithmetic.
- Across all 112 cases the optimized backend beat the earlier assembly in all three trials for 83 cases and lost all three for 15. Against intrinsics those counts were 85 and 14. The per-case medians include the mixed outcomes as well.

## Validation on the target

All eight CTests passed. Separate backend checks passed for full AVX-512, AVX-512 with BMI2 disabled, and x86-64 without AVX using both the plain C++ and experimental SIMD fallbacks. The benchmark executable SHA-256 was `86a791ce5c9dfc447da39dc91eb922356db446603afa8dd7699fee62444b4bfc` before and after timing. Processor 37 was at least 99.94% idle during every run. The three invocations started at 16:57:40, 16:57:58 and 16:58:16 CST, finishing at 16:58:34. All 336 reported medians were independently checked against the three raw CSVs.

## All widths

| Group | Cases | Intrinsics | Original ASM | Optimized | vs intrinsics | vs original ASM | Wins vs intrinsics | Wins vs original ASM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Conversions | 32 | 0.5283 | 0.4819 | 0.4399 | -16.74% | -8.72% | 24 | 21 |
| Scalar arithmetic | 48 | 1.0187 | 1.0846 | 0.9156 | -10.11% | -15.58% | 36 | 44 |
| Block arithmetic | 32 | 1.6188 | 1.6921 | 1.4414 | -10.96% | -14.82% | 28 | 27 |
| Arithmetic | 80 | 1.2260 | 1.2958 | 1.0978 | -10.45% | -15.28% | 64 | 71 |
| All cases | 112 | 0.9639 | 0.9768 | 0.8454 | -12.30% | -13.45% | 88 | 92 |

## Arithmetic by width

| Width | Cases | Intrinsics | Original ASM | Optimized | vs intrinsics | vs original ASM | Wins vs intrinsics | Wins vs original ASM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 7.2231 | 11.5072 | 7.1101 | -1.56% | -38.21% | 5 | 10 |
| 3 | 10 | 3.8581 | 3.8125 | 3.4633 | -10.23% | -9.16% | 8 | 8 |
| 7 | 10 | 1.8395 | 1.5647 | 1.4550 | -20.90% | -7.01% | 10 | 8 |
| 16 | 10 | 0.9594 | 0.9898 | 0.7923 | -17.42% | -19.96% | 10 | 9 |
| 32 | 10 | 0.6372 | 0.7233 | 0.6117 | -4.00% | -15.42% | 4 | 8 |
| 37 | 10 | 0.7239 | 0.7247 | 0.6220 | -14.07% | -14.16% | 10 | 10 |
| 64 | 10 | 0.4891 | 0.5010 | 0.4791 | -2.05% | -4.37% | 7 | 8 |
| 100 | 10 | 0.4601 | 0.4455 | 0.4078 | -11.37% | -8.47% | 10 | 10 |

## Each operation across all widths

| Operation | Cases | Intrinsics | Original ASM | Optimized | vs intrinsics | vs original ASM | Wins vs intrinsics | Wins vs original ASM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `pack_f32` | 8 | 1.0284 | 0.9697 | 0.9557 | -7.08% | -1.44% | 6 | 6 |
| `pack_f64` | 8 | 1.0891 | 1.0599 | 0.9819 | -9.84% | -7.36% | 7 | 4 |
| `unpack_f32` | 8 | 0.2227 | 0.2050 | 0.1763 | -20.82% | -13.98% | 5 | 7 |
| `unpack_f64` | 8 | 0.3124 | 0.2560 | 0.2263 | -27.56% | -11.61% | 6 | 4 |
| `mul_f64` | 8 | 1.0014 | 1.0441 | 0.9150 | -8.63% | -12.37% | 6 | 8 |
| `div_f64` | 8 | 1.0392 | 1.1019 | 0.9159 | -11.87% | -16.88% | 5 | 8 |
| `mul_f32` | 8 | 1.0025 | 1.0835 | 0.9200 | -8.24% | -15.09% | 6 | 6 |
| `div_f32` | 8 | 1.0333 | 1.0958 | 0.9151 | -11.44% | -16.49% | 7 | 6 |
| `mul_i32` | 8 | 1.0048 | 1.0855 | 0.9150 | -8.94% | -15.71% | 6 | 8 |
| `div_i32` | 8 | 1.0314 | 1.0978 | 0.9128 | -11.50% | -16.85% | 6 | 8 |
| `add_block` | 8 | 1.6029 | 1.5438 | 1.3507 | -15.73% | -12.50% | 8 | 6 |
| `sub_block` | 8 | 1.6183 | 1.5402 | 1.3520 | -16.45% | -12.22% | 8 | 6 |
| `mul_block` | 8 | 1.2152 | 1.4176 | 1.2039 | -0.93% | -15.08% | 6 | 8 |
| `div_block` | 8 | 2.1786 | 2.4325 | 1.9631 | -9.89% | -19.30% | 6 | 7 |

## Selected medians

| Width | Operation | Intrinsics | Original ASM | Optimized | vs intrinsics | vs original ASM |
|---:|---|---:|---:|---:|---:|---:|
| 1 | `mul_block` | 5.4257 | 13.1204 | 6.4874 | +19.57% | -50.55% |
| 3 | `mul_block` | 2.4290 | 4.2062 | 3.3106 | +36.30% | -21.29% |
| 7 | `div_block` | 2.8641 | 3.2306 | 2.1365 | -25.41% | -33.87% |
| 16 | `mul_block` | 0.9367 | 1.0623 | 0.9010 | -3.81% | -15.18% |
| 32 | `mul_block` | 0.8525 | 0.7857 | 0.7564 | -11.27% | -3.72% |
| 64 | `pack_f32` | 0.3728 | 0.3702 | 0.3697 | -0.82% | -0.12% |
| 64 | `div_f64` | 0.3680 | 0.3989 | 0.3692 | +0.33% | -7.44% |
| 100 | `unpack_f64` | 0.1022 | 0.1002 | 0.1002 | -1.99% | -0.01% |
| 100 | `add_block` | 0.7333 | 0.5482 | 0.5462 | -25.52% | -0.37% |
| 100 | `sub_block` | 0.7442 | 0.5480 | 0.5452 | -26.74% | -0.51% |
| 100 | `mul_block` | 0.5176 | 0.4717 | 0.4626 | -10.63% | -1.94% |
| 100 | `div_block` | 1.0927 | 1.0895 | 1.0379 | -5.02% | -4.74% |

## Arithmetic by run

| Run | Intrinsics | Original ASM | Optimized | vs intrinsics | vs original ASM |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.2319 | 1.2973 | 1.1001 | -10.70% | -15.20% |
| 2 | 1.2243 | 1.2948 | 1.0986 | -10.27% | -15.15% |
| 3 | 1.2244 | 1.3095 | 1.0974 | -10.37% | -16.19% |

1. [Intrinsics → original assembly → optimized](runs/avx512_1.csv)
2. [Original assembly → optimized → intrinsics](runs/avx512_2.csv)
3. [Optimized → intrinsics → original assembly](runs/avx512_3.csv)

## Implementation

The benchmark at `32e1ab6` freezes both earlier implementations at [`3dddcdf`](../../../benchmark/bfp/freeze_assembly.sh) in namespace `original`. All three implementations call the [same destination and timing code](../../../benchmark/bfp/cpu_field.hpp). The optimized column uses `bfp::asm_hybrid_block<N>` with compile-time dispatch.

- **Small widths.** Width 1 uses the C++ hybrid paths. Widths 2 and 3 keep handwritten float conversions and scalar scaling. Double conversions and block arithmetic use the C++ paths at those widths. This avoids a masked eight-lane product followed by a horizontal maximum for one to three values.
- **Inlining.** Force the vector chunk lambdas and the surrounding store, arithmetic and scaling wrappers inline in the full-width build. [GCC documents how the estimated length of an assembly statement influences inlining](https://gcc.gnu.org/onlinedocs/gcc/Size-of-an-asm.html). In particular, the old width-64 float pack made eight calls to a quantization lambda. Only the enclosing expansion had been marked for inlining. In the new three-way executable, GCC already inlined that lambda and the width-100 double unpack store in the original assembly baseline. These results compare the two source versions compiled together. The previous four-format executable had different call sites. The scalar arguments in this benchmark are compile-time constants, so gains from folding reciprocals may be smaller with runtime factors.
- **Block division.** On the assembly path, round the private quotient array up to eight doubles. Inactive division lanes remain masked and zeroed. Store the full final vector into that array and pack only the original lanes. This allows store forwarding on the immediate reload, as discussed in [Intel’s optimization manual, section 18.4](https://cdrdv2-public.intel.com/814198/248966-Optimization-Reference-Manual-V1-049.pdf#page=613). The temporary needs at most 56 additional bytes. Public block sizes and input and output bounds are unchanged.
- **Normalization.** Use `shrx` and `shlx` when BMI2 is enabled. Keep shifts through CL on other AVX-512 targets. The handwritten code is GNU extended inline assembly in [asm_wide.hpp](../../../include/bfp/asm_wide.hpp) and [asm_vectors.hpp](../../../include/bfp/asm_vectors.hpp).

## Measurement and validation

MrCharlie, Intel Xeon Gold 5118, GCC 13.3.0. One CPU thread pinned to logical processor 13 with its sibling 37 reserved. The three runs used the same executable and an exclusive benchmark lock. The buffers start at matching 4 KiB page offsets. For width N each array holds `floor(1024 / N) * N` values in complete blocks.

Each invocation measures all 112 cases. The first order for each case rotates across the three invocations. Each case then covers all six permutations of the implementations, so every implementation is measured twice at each position. Each timed batch is calibrated to about 2 ms and preceded by at least 6 ms of warmup of that same kernel. The per-run value is the median of six samples. The final value is the median of the three per-run values for that implementation, width and operation.

Times are nanoseconds per value. Aggregates are equal-weight geometric means. Percentage changes compare the optimized time to the indicated baseline. A negative change means lower time. Win counts compare per-case medians. Close differences are sensitive to frequency, layout and run variation.

An untimed check and each timed run compare the mantissas and exponents or unpacked arrays exactly across all three backends. They also compare the common result to long-double arithmetic. Additional tests cover aliases, zero denominators, overflow, underflow, rounding, guard pages and untimed boundary widths 2, 4, 8 and 9.

## Reproduction

From the repository root with the baseline commit available, select a free physical core and reserve its sibling. The CPU below is the one used on MrCharlie.

```bash
set -euo pipefail
cpu=13
export TMPDIR=/var/tmp
dir=$(mktemp -d /var/tmp/octoii_bfp_optimized_assembly.XXXXXXXX)
bash benchmark/bfp/freeze_assembly.sh "$dir/frozen"
cmake -S benchmark/bfp -B "$dir" -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=OFF -DBFP_ASM_BENCH=ON \
    -DBFP_ASM_BASELINE_DIR="$dir/frozen" \
    -DCMAKE_CXX_FLAGS="-march=skylake-avx512 -mprefer-vector-width=512"
cmake --build "$dir" -j1 --target bfp_asm_compare bfp_asm_test
ctest --test-dir "$dir" -R '^(asm_compare|assembly)$' --output-on-failure
for start in 0 1 2; do
    taskset -c "$cpu" "$dir/bfp_asm_compare" "$start" > "$dir/avx512_$((start+1)).csv"
done
python3 benchmark/bfp/median.py --asm-compare "$dir"/avx512_{1,2,3}.csv > "$dir/avx512.csv"
```
