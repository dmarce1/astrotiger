# Unpacking two blocks of doubles per iteration

29 December 2026 · [Medians](avx512.csv) · [Run 1](runs/avx512_1.csv) · [Run 2](runs/avx512_2.csv) · [Run 3](runs/avx512_3.csv)

**At width 32, two-block unrolling cut time per value by 17.10% against current assembly and 9.35% against intrinsics.** The unrolled loop beat both in all three rotations at this width.

The unrolled loop had the lowest median at all six widths using explicit assembly. Across those widths the geometric mean time fell 8.71% against assembly and 15.36% against intrinsics. Including the two C++ fallback widths gives reductions of 6.82% and 11.96%. Each width has equal weight in these geometric means of time ratios.

## Results on MrCharlie

Times are medians in **nanoseconds per value**. Negative changes favor unrolling. The last column shows the smallest and largest within-run changes against assembly, which can differ from the change between medians.

| Width | Blocks | Intrinsics | Assembly | Unrolled | vs assembly | vs intrinsics | Run range vs assembly |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1024 | 1.29991 | 1.27295 | 1.27433 | +0.11% | -1.97% | +0.11% to +0.41% |
| 3 | 341 | 0.74911 | 0.76486 | 0.75033 | -1.90% | +0.16% | -4.19% to -1.68% |
| 7 | 146 | 0.51333 | 0.41668 | 0.35220 | -15.47% | -31.39% | -15.47% to -12.32% |
| 16 | 64 | 0.46109 | 0.33075 | 0.32664 | -1.24% | -29.16% | -3.57% to -1.24% |
| 32 | 32 | 0.21633 | 0.23656 | 0.19610 | -17.10% | -9.35% | -18.85% to -13.81% |
| 37 | 27 | 0.21313 | 0.20621 | 0.19978 | -3.12% | -6.26% | -6.95% to +0.22% |
| 64 | 16 | 0.16489 | 0.17124 | 0.15639 | -8.68% | -5.16% | -10.85% to -7.97% |
| 100 | 10 | 0.16703 | 0.16579 | 0.15676 | -5.45% | -6.15% | -5.45% to -2.80% |

Width 37 had one slight loss against assembly. Width 1 was effectively flat. At width 3 unrolling beat the assembly column but finished within 0.2% of the intrinsics median. Small differences at these widths give little reason to specialize their fallback loops.

## Width 32 in the executable

GCC 13.3 emitted four `vcvtdq2pd`, `vmulpd` and `vmovdqu32` groups per block for each assembly variant. The original loop advances by 132 input bytes and 256 output bytes at offsets `0xbba9` and `0xbbb0`. The unrolled loop advances by 264 and 512 bytes at `0x8401` and `0x8408`. It executes eight vector groups per pair and tests for a final block after the paired loop. A 1,024-value pass now takes 16 main-loop iterations instead of 32.

The number of vector conversions per value stays the same. Loop control and code placement both change. These runs measure the combined effect. They do not establish whether unrolling removed the branch misses seen in the earlier executable.

## Validation and host

The benchmark at `bb0658c` uses the library from `87bab9f`. Both `cpu_timer` and `unpack_compare` passed on MrCharlie. Disassembly confirmed that all 24 timers call the same loop for warmup and measurement. Independent checks of the sorted per-run values reproduced all 24 medians. The executable SHA-256 before and after the runs was `500a9e442531f5a38266784dbfb00d81219aa6164283dba949549c7eddb997da`.

All three runs took place from 02:50:48 to 02:50:52 CST on the shared Xeon Gold 5118 host, pinned to CPU 23. Its reserved sibling CPU 47 recorded 100% idle ticks throughout each invocation. The host overall was about 62% idle. Other cores were active, so absolute times can differ from earlier exclusive measurements.

## What changed

The [field loop](../../../benchmark/bfp/cpu_field.hpp) calls the existing double store for two adjacent blocks per iteration. Each call reads its own signed exponent. The original loop handles a remaining odd block. Widths 3 and 37 exercise that tail in the timed runs. No extra staging array is needed. The library API and default loops are unchanged.

The [three-way driver](../../../benchmark/bfp/asm_compare.cpp) instantiates the current `hybrid_block<N>` and `asm_hybrid_block<N>` from the same headers as the unrolled assembly column. At widths 1 and 3 the assembly backend delegates double unpacking to C++. Widths 7 through 100 in this table exercise explicit AVX-512 assembly. The intrinsics column uses the existing hybrid C++ source, including compiler vectorization for double unpacking.

I chose a factor of two to halve the steady-state loop branches while limiting code growth. [Intel's Optimization Reference Manual](https://cdrdv2-public.intel.com/814198/248966-Optimization-Reference-Manual-V1-049.pdf#page=109) and [Agner Fog's assembly guide](https://www.agner.org/optimize/optimizing_assembly.pdf#page=97) discuss both effects. Neither predicts a particular speedup for this BFP layout.

## Measurement

Each pass unpacks `floor(1024 / N)` complete blocks into doubles. All arrays begin at offset zero within a 4 KiB page. All three variants use the same deterministic input sequence and run in one executable. Compare the columns within this experiment. The [previous full matrix](../optimized_assembly/README.md) used a different binary layout, which can affect branch prediction.

The [timer](../../../benchmark/bfp/cpu_timer.hpp) calibrates each kernel to approximately 2 ms and warms that same batch for at least 6 ms before each timed sample. The driver keeps the pass loop out of line for all three variants. Every invocation samples all six permutations once per width and takes the middle-pair average for each variant. The three invocations start with intrinsics, assembly and unrolled assembly in turn. Each reported cell is the median of the three invocation results. Percentages use the unrounded medians.

Each invocation checks exact agreement with the original dyadic inputs and across all three outputs. The untimed check also tests zero through three blocks at every width and checks for writes past the output.

## Reproduce

On a full-width AVX-512 host with an idle physical core, set `cpu` to its primary logical processor and keep its sibling idle.

```bash
export TMPDIR=/var/tmp
dir=$(mktemp -d /var/tmp/octoii_bfp_unpack.XXXXXXXX)
cmake -S benchmark/bfp -B "$dir" -DCMAKE_BUILD_TYPE=Release -DBFP_UNPACK_BENCH=ON \
  -DCMAKE_CXX_FLAGS="-march=skylake-avx512 -mprefer-vector-width=512"
cmake --build "$dir" -j1 --target bfp_unpack_bench bfp_cpu_timer_test
ctest --test-dir "$dir" -R '^(unpack_compare|cpu_timer)$' --output-on-failure
for i in 0 1 2; do
  taskset -c "$cpu" "$dir/bfp_unpack_bench" "$i" > "run_$i.csv"
done
python3 benchmark/bfp/median.py --unpack run_0.csv run_1.csv run_2.csv
```
