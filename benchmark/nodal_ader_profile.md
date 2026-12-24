# Nodal ADER at matched tilted Sod accuracy on MrCharlie

**The optimized 64² ADER run took 1.525 s, 21.4% less time than SSPRK(10,4) at 79² (1.940 s).** That gives a 1.27× speedup at the first mesh meeting both error targets. ADER took 19.7% less time than its original implementation in this run. Even its slowest measured run took less time than the fastest 79² run of either SSPRK build.

## Accuracy and timing

The [resolution sweep](results/nodal_ader_profile_sweep_mrcharlie.csv) repeats the [equal-accuracy experiment](nodal_ader_rk_equal.md) on the periodic 45° Sod problem through t = 0.06. Both methods used Q3 LGL elements, HLLC element faces, LLF internal subcell faces and cubic density bounds. ADER used fixed full-step CFL 0.28 and corrected each of two FV substeps. SSPRK used full-step CFL 3/7 for startup and 1.2 thereafter. Both shortened the last step to hit the end time. Neither used retries.

A match requires both quadrature-weighted L¹ errors against the exact solution to be at or below ADER's. Every integer SSPRK width from 64 through 96 was checked. Both the 12 × 12 Gauss rule and the independent 24 × 24 final check first matched at 79². The rebuilt SSPRK run there had 0.34% lower density error and 0.07% lower pressure error on the 12 × 12 rule. Width 83 also matched both Lobatto errors. Width 88 was the first match with complete eight-element SIMD packs. Width 80 missed the pressure target.

| Method | Steps | Median s | Range s | Density L¹ | Pressure L¹ | Min interior p |
|---|---:|---:|---:|---:|---:|---:|
| Optimized ADER 64² | 58 | 1.5251 | 1.5177–1.6568 | 0.00458775 | 0.00340339 | 0.03184 |
| Original ADER 64² | 58 | 1.8985 | 1.8857–1.9097 | 0.00458775 | 0.00340339 | 0.03184 |
| SSPRK 79² | 18 | 1.9398 | 1.9308–1.9768 | 0.00457226 | 0.00340096 | 0.08697 |
| Original SSPRK 79² | 18 | 1.9482 | 1.9355–1.9988 | 0.00457066 | 0.00339766 | 0.08691 |
| SSPRK 83² | 18 | 1.9860 | 1.9786–2.0158 | 0.00439359 | 0.00329488 | 0.08710 |
| SSPRK 88² | 19 | 2.2236 | 2.2049–2.2632 | 0.00413769 | 0.00321235 | 0.08519 |

The first table uses 12 × 12 Gauss points per element. The minimum spans the reconstructed states after every full step. The second table gives denser final errors, minimum raw pressures at the FV and corrected stages, and counts of element positivity rescalings.

| Method | 24² density L¹ | 24² pressure L¹ | Min FV p | Min stage p | Rescalings |
|---|---:|---:|---:|---:|---:|
| Optimized ADER 64² | 0.00461124 | 0.00342673 | 0.057961 | 0.027374 | 0 |
| SSPRK 79² | 0.00457552 | 0.00340333 | 0.059701 | 0.013913 | 316 |

Density, raw pressure and entropy tracer stayed positive at the checked stages and sampled points. Finite sampling cannot prove positivity everywhere in each polynomial. Maximum integral drift was below 7 × 10⁻¹⁶ across all cases. Both ADER builds recorded 2,048 element predictor fallbacks over 58 steps. Their four interior errors agree to within 2 × 10⁻¹⁵. The release builds give slightly different limiter counts and SSPRK errors. Both SSPRK builds meet the targets at 79².

## What changed

The [original phase measurements](results/nodal_ader_profile_phases_mrcharlie.csv) use three runs with a steady clock around the main loops. Shares are normalized medians. Flux correction including DG targets took 38.1%, the local ADER predictor 31.2%, the FV update 15.9%, element face fluxes 14.1% and the wave-speed scan 0.7%.

The [optimized path](../include/nodal_simd.hpp) applies to 2D Q3 ADER with two separately corrected FV substeps.

1. Accumulate the two half-step averages from each set of temporal samples in one pass. Each direction now evaluates 64 volume fluxes per element per step instead of 128. One HLLC solve per face point and Gauss time still serves both neighbors.
2. Once both incident surface fluxes are available, use the three remaining time slices to store the 24 internal DG targets for each half. Subtract the actual internal FV flux as each substep advances. Both density budgets and positivity checks still run independently at each substep.
3. Process neighboring rows in sequence. Keep the first five scratch rows for the periodic boundary and rotate five more for the active rows. Each FV reference stays in place until both adjacent rows have consumed its density. Two full state grids plus six ten-row buffers use **7.34 MiB**, down from **22.50 MiB** for nine full grids at 64². These figures count allocated solver grid data, excluding stack and allocator overhead.

[Hardware counter medians](results/nodal_ader_profile_counters_mrcharlie.csv) come from three separate Linux perf stat runs per case. These cover each complete process in user mode, including setup and error evaluation. Cache misses refer to the generic hardware event on this processor.

| Method | Billion cycles | Billion instructions | Cache misses |
|---|---:|---:|---:|
| Optimized ADER 64² | 4.333 | 4.583 | 127,233 |
| Original ADER 64² | 5.432 | 4.794 | 33,032,364 |
| SSPRK 79² | 5.550 | 6.957 | 2,844,881 |

## Reproduction

The [timings](results/nodal_ader_profile_timing_mrcharlie.csv) use one warmup (cycle 0) and six measured runs. Each case occupied each position once. MrCharlie ran the serial executable under the shared benchmark lock on Xeon Gold 5118 CPU 5 with sibling 29 reserved idle. The reported times include evolution, timestep selection, limiting and fallbacks. Initialization, sampling and final error evaluation are excluded. The earlier study found SSPRK ahead (2.040 s versus 2.426 s). That ordering did not reproduce in the current controls. Both original solver modes were timed again in the same sequence as the optimized solver, so the 19.7% saving uses the current ADER baseline.

Build on Sagan with GCC 13.4. The original build uses commit `96fb0d2`. The fast build includes the row buffer and paired flux averages. Both use the standalone driver without HPX.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 \
    -mprefer-vector-width=512 -Iinclude -Ibenchmark -static -s \
    benchmark/nodal_bounds_cfl.cpp -o fast
```

Run on MrCharlie. Use `sample24` for accuracy alone. Omit it for all timings and counters.

```sh
./fast cubic 0.28 0.28 ader_each 2 --cells=64 sample24
for n in $(seq 64 96)
do
    ./fast cubic 0.42857142857142855 1.2 rk10 1 --cells="$n" sample24
done
taskset -c 5 ./fast cubic 0.28 0.28 ader_each 2 --cells=64
taskset -c 5 ./fast cubic 0.42857142857142855 1.2 rk10 1 --cells=79
taskset -c 5 perf stat -e cycles:u,instructions:u,cache-misses:u \
    ./fast cubic 0.28 0.28 ader_each 2 --cells=64
```

With floating-point contraction disabled, a separate direct comparison against the original solver found identical timesteps and all 8,840,000 field values over five steps on widths 1–25, for LLF and HLLC surfaces, smooth flow (CFL 0.22) and tilted Sod (CFL 0.06). The [periodic-copy test](../tests/test_nodal_hydro.cpp) checks row reuse and SIMD tails against a seven-element periodic tile.
