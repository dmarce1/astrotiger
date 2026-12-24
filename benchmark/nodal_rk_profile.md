# Profiling nodal SSPRK(10,4) on tilted Sod

**With the current HLLC solver, optimized SSPRK(10,4) at 72² took 1.141 s against 1.810 s for 64² ADER on MrCharlie.** That gives a 1.59× speedup, or 36.9% less time. The original SSPRK implementation already beat this ADER target. The optimization itself saved 17.1% at fixed 72².

**At the earlier, tighter accuracy target the result was a tie.** The 79² SSPRK median fell from 1.967 to 1.599 s, close to 1.611 s for the previous 64² ADER executable. Each solver won three rounds. SSPRK used 3.8% more CPU cycles and the wall-time order varied. There is no clear speed advantage at that target.

![Error targets and time distributions with the current and earlier HLLC implementations](results/nodal_rk_profile_mrcharlie.png)

The left panel shows the largest relative error difference across density, pressure and both Gauss rules. A value at or below zero meets all four targets. Circles around points mark the first qualifying widths. Each timing group on the right uses its own ADER reference.

| HLLC | Method | Steps | Median s | Range s | Gcycles | Density L¹ | Pressure L¹ |
|---|---|---:|---:|---:|---:|---:|---:|
| Current | ADER 64² | 59 | 1.8095 | 1.729–2.312 | 4.914 | 0.00513172 | 0.00397492 |
| Current | Original SSPRK 72² | 16 | 1.3774 | 1.346–1.643 | 3.841 | 0.00502247 | 0.00384933 |
| Current | Optimized SSPRK 72² | 16 | 1.1412 | 1.106–1.334 | 3.139 | 0.00502250 | 0.00384993 |
| Earlier | ADER 64² | 58 | 1.6114 | 1.530–1.745 | 4.352 | 0.00458775 | 0.00340339 |
| Earlier | Original SSPRK 79² | 18 | 1.9672 | 1.949–2.112 | 5.557 | 0.00457226 | 0.00340096 |
| Earlier | Optimized SSPRK 79² | 18 | 1.5993 | 1.574–1.923 | 4.516 | 0.00456938 | 0.00339684 |

The [confirmation runs](results/nodal_rk_profile_confirm_mrcharlie.csv) above measured both HLLC versions together. Errors use the 12 × 12 rule. Gcycles are median billions of user-mode CPU cycles for the entire process. Current optimized SSPRK beat current ADER in all six rounds. At 72² it used 18.3% fewer cycles than the original SSPRK implementation.

## Timing controls

Both passes ran on MrCharlie, Xeon Gold 5118 CPU 5 with sibling 29 reserved idle, under the shared benchmark lock. Each pass included one warmup per case (cycle 0) and six measured rounds with every case in each order position once. Wall time covers evolution, including timestep selection, detection, limiting and fallbacks. Setup, sampling and final error evaluation are excluded. All timed outputs matched their corresponding sampled runs.

In the [first pass](results/nodal_rk_profile_timing_mrcharlie.csv), which used only current HLLC, elapsed times varied substantially. Medians were 1.272 s for optimized SSPRK, 1.474 s for original SSPRK and 1.896 s for ADER in the optimized build. Original-build ADER took 2.062 s. Optimized SSPRK won all six rounds against ADER, with a 1.49× ratio of medians.

Three separate [perf stat repetitions](results/nodal_rk_profile_counters_mrcharlie.csv) per current case showed 4.402 → 3.771 billion instructions (−14.3%) and 3.858 → 3.192 billion cycles (−17.3%) for SSPRK. ADER retired 5.041 billion instructions over 4.926 billion cycles. The confirmation pass measured counters alongside every timed run. Generic cache misses varied widely, so the measured storage saving is calculated from grid sizes.

## What counted as equal accuracy

The [driver](nodal_bounds_cfl.cpp) evolved the periodic 45° Sod problem to t = 0.06 with Q3 LGL elements, HLLC element faces, LLF subcell faces and cubic density bounds. SSPRK(10,4) used full-step CFL 3/7 once, then 1.2 (Euler substep CFL 0.2). ADER used full-step CFL 0.28 throughout, with flux correction at each of two FV substeps. Both shortened the last step. There were no retries.

I used the first SSPRK width at or above 64 that matched or improved both density and pressure L¹ errors of 64² ADER. The [interior check](nodal_samples.hpp) reconstructs the solution at 12 × 12 Gauss points per element and integrates the absolute errors against the exact solution. A second 24 × 24 rule must also pass at the final time. All sampled post-step states must have positive density, raw pressure and entropy tracer.

The [current sweep](results/nodal_rk_profile_sweep_mrcharlie.csv) covers every width from 64 through 80, plus 83 and 88. Both SSPRK builds first matched at **72²**. At 71² the optimized build missed the 12 × 12 density target by 0.16% despite passing the denser check. At 72² it improved on ADER by 2.13% in density and 3.14% in pressure. The 24 × 24 improvements were 2.53% and 3.50%. These are interior errors. The Lobatto pressure error at 72² was higher than ADER's.

**CFL 1.2 depends on the mesh.** Both current SSPRK builds rejected widths 65, 69, 73 and 77 for nonpositive FV pressure at stage 5 of step 2. All other tested widths completed. At 72² the optimized run had minimum FV pressure 0.068815, minimum corrected stage pressure 0.055864, minimum post-step interior pressure 0.082504 and zero positivity rescalings. At 64² ADER had respective minima 0.042704, 0.027868 and 0.027835, 128 rescalings and 2,048 local predictor fallbacks. The maximum absolute integral drift across completed runs was below 7 × 10⁻¹⁶. Finite sampling cannot establish positivity everywhere inside an element.

## What changed since the ADER profile

Commit `b0ca724` added transverse shock handling to HLLC after the [earlier ADER comparison](nodal_ader_profile.md). At fixed 64² and CFL 0.28 the ADER errors increased from 0.00458775 and 0.00340339 to 0.00513172 and 0.00397492. The current comparison therefore has a less demanding target and a smaller matching SSPRK grid. The same solver change also affects SSPRK.

The [earlier HLLC control](results/nodal_rk_profile_prior_sweep_mrcharlie.csv) used the exact executable from the previous study (`prior_orig`, nodal sources at `4d96dfb`) and a temporary build with the new RK row schedule and flux reuse on the pre-mitigation merge (`prior_fast`, `0927edc`). Both omit the transverse shock flags. The merge also changed the rounding of the HLLC star pressure and made the internal flux configurable. It still uses LLF here. ADER’s four interior errors agree between these binaries to within 2 × 10⁻¹⁵. The 72² pair with current HLLC isolates the cost of the RK changes.

The earlier HLLC sweep covered every optimized SSPRK width from 64 through 83 and width 88. All completed. Both Gauss rules first matched at 79², reproducing the earlier required width. Current production code retains the transverse shock treatment.

## Profile and implementation

Three [phase measurements](results/nodal_rk_profile_phases_mrcharlie.csv) of the original 72² solver put 50.6% of the evolution in FV prediction and 47.0% in DG flux correction. HLLC shock detection took 2.2% and the speed scan 0.3%. These are normalized medians of intervals measured with a steady clock. A separate 79² cycle sample highlighted face solves, element loads and LLF fluxes.

The [optimized path](../include/nodal_simd.hpp) applies to 2D Q3 SSPRK(10,4) with internal LLF and either HLLC or LLF element faces. The remaining paths retain their algorithms.

1. Solve each positive element face once and share it with its neighbor. This halves the number of exterior point solves from 16 to 8 per element per stage. Both sides use the same transverse shock flag.
2. Compute the [physical flux and wave speed](../include/euler_state.hpp) together. Use each of the 24 internal LLF fluxes for the FV update and for the difference subtracted from the DG target. Store those 24 differences and the 8 shared exterior values in two 16-node buffers. The limiter still uses the low-order neighbors, cubic allowance, positivity rescaling and SSPRK convex combinations.
3. Compute surfaces, predictions and corrections in row order. Keep three rows for the periodic seam and rotate three more. Retain each predicted density until both neighbors consume it. The HLLC shock detector reuses the prediction buffer before each stage. At 72², allocated double grid storage fell from **12.66 to 10.28 MiB** (18.75% less), excluding flags, stack and allocator overhead.

This schedule uses SIMD across elements and interleaves work on cells and faces, techniques discussed by [Kronbichler and Kormann](https://arxiv.org/abs/1711.03590). The six-row storage and the two buffers depend on this specific 2D Q3 subcell algorithm.

## Validation and reproduction

All 40 nodal tests passed on MrCharlie, including the [periodic tiling regression](../tests/test_nodal_hydro.cpp) comparing five scalar cells per row with a repeated 20-cell row containing SIMD packs and a tail. The existing transverse contact test now captures its mesh size explicitly for GCC 13. An additional one-step HLLC Sod check passed with AddressSanitizer, UndefinedBehaviorSanitizer and libstdc++ assertions on 17 widths from 1 through 161. The last case exercises the point where shock detection needs more scratch space than six rows.

With the project's nodal test setting `-ffp-contract=off`, the original and optimized implementations gave identical timesteps and 27,120,000 identical field values over five steps on smooth flow and tilted Sod at full CFL 0.36. This covered both exterior fluxes and widths 1–25, 72 and 79. The complete 72² and 79² HLLC Sod runs with the usual startup and CFL 1.2 also agreed exactly at every step with contraction disabled.

The timed release builds allow contraction. At 72² both took 16 steps. Their 12 × 12 density and pressure errors differed by less than 0.02% each. At 79² the current optimized run took 17 steps and the original 18, so their time ratio also reflects a change in step count. The current ADER outputs were identical in both builds.

Build on Sagan from `b0ca724` for `original` and from the updated nodal tree for `fast`. Both use GCC 13.4 and the standalone driver without HPX.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 \
    -mprefer-vector-width=512 -Iinclude -Ibenchmark -static -s \
    benchmark/nodal_bounds_cfl.cpp -o fast
```

Run on MrCharlie. Repeat with the other builds. Omit `sample24` when measuring runtime.

```sh
./fast cubic 0.28 0.28 ader_each 2 --cells=64 sample24
for n in $(seq 64 80) 83 88
do
    ./fast cubic 0.42857142857142855 1.2 rk10 1 --cells="$n" sample24
done
taskset -c 5 ./fast cubic 0.28 0.28 ader_each 2 --cells=64
taskset -c 5 perf stat -e cycles:u,instructions:u,cache-misses:u \
    ./fast cubic 0.42857142857142855 1.2 rk10 1 --cells=72
```
