# Cubic nodal ADER and SSPRK(10,4) on tilted Sod

**For ADER, I would start at 1/7 and then use 0.21.** This finished without a predictor fallback. At that same CFL schedule, ADER was 2.69× as fast as SSPRK(10,4), with smaller density and pressure errors. Letting SSPRK take its usual larger steps changed the result. At 3/7 → 1.2 it ran 2.61× as fast as ADER. The ADER run had 9.2% less density error and 9.6% less pressure error on the evolved nodes.

## How far ADER went

Each arrow separates the first full-step CFL from the subsequent target. The sweep included a uniform grid from 0.180 to 0.260 at 0.001 spacing for fixed CFL and for a 1/7 startup, coarse probes through 1, a search over the first step, and local refinement to 0.000001. The table reports the **largest sampled successes**. These data cannot give a general stability bound.

| ADER schedule | No predictor fallback | Positive evolution allowing predictor fallback |
|---|---:|---:|
| Fixed | 0.191009 | 0.238197 |
| First step at 1/7 | 1/7 → 0.216383 | 1/7 → 0.229936 |
| Individually tuned start | 0.1746 → 0.220056 | 0.1662 → 0.241048 |

An ADER predictor failure means a space-time iterate at one of the Lobatto nodes and Gauss times was inadmissible. The solver then uses the original spatial polynomial at all four times for that element during this step. Each affected element counts once per step. An invalid low-order finite-volume (FV) reference stops the run before flux correction. The code checks density, raw pressure from total energy, and entropy tracer in that reference, the corrected updates and the accepted states. The recorded minima at RK stages 5 and 10 use the blended state. The solver separately checks the states before blending.

* With fixed CFL, 0.191010 triggered 128 fallbacks. The first sampled failure was 0.230, followed by passes at 0.231–0.233. At 0.238197 the minimum FV pressure fell to 9.79 × 10⁻⁶ and 2,304 element-steps needed fallback. At 0.238198 the FV pressure check failed after 43 accepted steps.
* With the first step at 1/7, the 0.001 grid stayed free of fallbacks through 0.214. The 0.215 run needed fallback, then 0.216 passed without it. The first failure in the finer search was 0.2288. The run at 0.229936 passed but 0.229937 failed after 24 steps.
* With a first step at 0.1746, increasing the target from 0.220056 to 0.220057 triggered 128 fallbacks. With a first step at 0.1662, 0.241016 failed and 0.241017 passed. That pass needed 3,200 fallbacks in 286,720 element-steps (1.12%). It took 70 steps, one more than 0.241000 with the same startup. The wave speeds change with the solution.

![ADER predictor fallbacks and density L1 errors for two startup choices on the uniform 0.001 scan](results/nodal_cubic_ader_mrcharlie.png)

The plot shows only the uniform scan. The [previous sensor study](nodal_ader_cfl.md) found the same fixed no-fallback maximum, 0.191009. The sensor reached 1/7 → 0.2238 with no fallbacks, while cubic reached 1/7 → 0.216383. The two startup searches sampled different pairs.

## Accuracy and performance on MrCharlie

Both schemes used the same cubic limiter and HLLC solver. The [serial timings](results/nodal_cubic_ader_timing_mrcharlie.csv) used one Xeon Gold 5118 hardware thread pinned to CPU 5 under the shared benchmark lock, with sibling 29 reserved idle. The comparison used a single GCC 13 executable without HPX. After one discarded warmup per case, each of the ten cases ran six times in three pairs of forward and reverse order, rotating the starting position between pairs. Two compiler processes on CPUs 12 and 14 were visible when warmup began. The timer covers the evolution loop, excluding initialization, exact-solution evaluation and interior checks.

Both estimates of L¹ error compare density and pressure with the analytic Sod solution. LGL uses the evolved nodes and their quadrature weights. Gauss reconstructs the conserved variables at 12 × 12 interior points per element. RK10 denotes SSPRK(10,4).

| Method and full CFL | Steps | LGL ρ | LGL p | Gauss ρ | Gauss p | Median s | Range s | ms/step |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ADER 1/7 → 0.21 | 77 | 0.005269 | 0.003960 | 0.005107 | 0.003998 | 2.3267 | 2.316–2.412 | 30.22 |
| RK10 1/7 → 0.21 | 77 | 0.005532 | 0.004368 | 0.005291 | 0.004305 | 6.2569 | 6.203–6.433 | 81.26 |
| ADER 0.191009 | 84 | 0.005261 | 0.003928 | 0.005088 | 0.003978 | 2.5012 | 2.490–2.519 | 29.78 |
| ADER 0.1746 → 0.220056 | 74 | 0.005491 | 0.003921 | 0.005387 | 0.004018 | 2.1402 | 2.109–2.186 | 28.92 |
| ADER 0.238197 | 69 | 0.006219 | 0.004021 | 0.006083 | 0.004117 | 1.9082 | 1.906–1.922 | 27.66 |
| ADER 0.1662 → 0.241017 | 70 | 0.006149 | 0.004231 | 0.006031 | 0.004366 | 1.9722 | 1.935–2.102 | 28.17 |
| RK10 3/7 → 6/7 | 19 | 0.005388 | 0.004176 | 0.005233 | 0.004179 | 1.3404 | 1.334–1.422 | 70.55 |
| RK10 3/7 → 1.2 | 14 | 0.005800 | 0.004382 | 0.005575 | 0.004318 | 0.8920 | 0.882–0.924 | 63.72 |
| RK10 3/7 → 1.3 | 13 | 0.006172 | 0.004654 | 0.005983 | 0.004600 | 0.8063 | 0.789–0.866 | 62.02 |
| RK10 3/7 → 1.502244 | 12 | 0.008281 | 0.004852 | 0.008171 | 0.004864 | 0.6728 | 0.669–0.736 | 56.07 |

* **Matched CFL.** At 1/7 → 0.21 both methods took 77 full steps. ADER cut the LGL density and pressure errors by 4.8% and 9.3%. The Gauss errors fell by 3.5% and 7.1%. Its final interior pressure minimum was lower, 0.0797 versus 0.0913.
* **Larger RK steps.** At 3/7 → 6/7, RK10 took 19 steps. ADER at 1/7 → 0.21 took 1.74× as long for 2.2% and 5.2% smaller LGL errors. Against 3/7 → 1.2, ADER cost 30.2 ms per step versus 63.7 ms but needed 77 steps versus 14. One ADER update cost less than ten RK stages. Its full-step FV reference constrained how far it could advance.
* **Near the limit.** Fixed ADER at 0.238197 was the quickest ADER schedule in the main comparison. It still took 2.14× as long as RK10 at 3/7 → 1.2, with 7.2% more density error and 8.2% less pressure error. Among the RK10 runs the [previously observed](nodal_bounds_cfl.md) 3/7 → 1.502244 limit left very little pressure margin. Raising it to 1.502245 again failed the FV pressure check in stage 6 of step 2.

### Comparison at the largest sampled ADER CFL

The final refinement identified an isolated pass at 0.1662 → 0.241048. The supplemental run used the same CPU and timer, with one discarded warmup and six interleaved repetitions per case. The three cases rotated through each position twice. The timing file distinguishes the two series with `main` and `extra`. An SSH interruption delayed retrieval of the supplemental file. All 78 timing rows across both series reproduced their independent numerical checks.

| Method and full CFL | Steps | LGL ρ | LGL p | Gauss ρ | Gauss p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|
| ADER 0.1662 → 0.241048 | 70 | 0.006183 | 0.004278 | 0.006256 | 0.004514 | 1.9492 | 1.917–2.065 |
| RK10 3/7 → 1.3 | 13 | 0.006172 | 0.004654 | 0.005983 | 0.004600 | 0.8089 | 0.791–0.827 |
| RK10 3/7 → 1.502244 | 12 | 0.008281 | 0.004852 | 0.008171 | 0.004864 | 0.6815 | 0.672–0.696 |

RK10 at 1.3 was **2.41× as fast** at nearly the same nodal density error. ADER had 0.18% more LGL density error and 8.1% less LGL pressure error. On the interior Gauss grid ADER had 4.6% more density error and 1.9% less pressure error. RK10 at 1.502244 was 2.86× as fast as ADER, at the cost of larger errors in both fields.

## Positivity checks

The [independent samples](results/nodal_cubic_ader_samples_mrcharlie.csv) evaluate the reconstructed density, raw pressure and tracer in every element at initialization and after every accepted full step. The table gives pressure minima for the FV reference, accepted nodal stages, and interior Gauss points over the run, excluding initialization. The last column uses only the final time. The exact minimum pressure is 0.1. Sampling cannot guarantee positivity everywhere in the spatial or space-time polynomial.

| Method and full CFL | Fallbacks | FV p | Stage p | Gauss p | Final Gauss p |
|---|---:|---:|---:|---:|---:|
| ADER 1/7 → 0.21 | 0 | 0.062749 | 0.041294 | 0.049796 | 0.079709 |
| RK10 1/7 → 0.21 | 0 | 0.08985 | 0.071926 | 0.068898 | 0.091296 |
| ADER 0.191009 | 0 | 0.067524 | 0.034152 | 0.043681 | 0.078874 |
| ADER 0.1746 → 0.220056 | 0 | 0.065007 | 0.036123 | 0.039773 | 0.075924 |
| ADER 0.238197 | 2304 | 9.7873e-06 | 0.027216 | 0.038983 | 0.073644 |
| ADER 0.1662 → 0.241017 | 3200 | 0.015428 | 0.011788 | 0.019904 | 0.073233 |
| ADER 0.1662 → 0.241048 | 3840 | 0.011879 | 0.011790 | 0.018816 | 0.069359 |
| RK10 3/7 → 6/7 | 0 | 0.074026 | 0.055019 | 0.067612 | 0.088606 |
| RK10 3/7 → 1.2 | 0 | 0.068581 | 0.039799 | 0.085191 | 0.088726 |
| RK10 3/7 → 1.3 | 0 | 0.022921 | 0.039808 | 0.082349 | 0.09098 |
| RK10 3/7 → 1.502244 | 0 | 7.3393e-08 | 0.047474 | 0.085198 | 0.087947 |

Among 1,017 distinct ADER runs with GCC 13, 476 reached the end time and 135 did so without a single predictor fallback. Maximum absolute drift of any conserved integral was 2.23 × 10⁻¹⁶ or less. All 541 failures came from the FV reference, with 516 on pressure, 14 on density and 11 on tracer. The adaptive search deliberately concentrated on transitions, so these counts do not estimate failure probabilities.

The [GCC 15 cross-check](results/nodal_cubic_ader_gcc15_mrcharlie.csv) matched all 36 selected outcomes, accepted step counts and fallback counts. All 25 completed runs in the separate Gauss checks retained positive sampled density, raw pressure and tracer. Both compilers passed 0.1662 → 0.241048. At 0.241047 and 0.241049 with the same first step, both rejected the FV pressure after 47 accepted steps. The successful case needed fallback on 3,840 of 286,720 element-steps (1.34%).

## Problem and reproduction

The [SIMD solver](../include/nodal_simd.hpp) at `e9107af` already applies the [cubic density bounds](nodal_bounds.md) to both integrators. This experiment selects the time integrator in the [benchmark](nodal_bounds_cfl.cpp) and adds a cubic ADER [regression test](../tests/test_nodal_hydro.cpp). The operator tree `include/dg` is `8b980f10`. All 29 nodal tests passed on MrCharlie.

The periodic 45° Sod tube uses 64 × 64 elements, 4 × 4 Legendre–Gauss–Lobatto nodes per element, γ = 5/3, and the same [cut-fraction initialization](nodal_sod.hpp) for every run. Both schemes use HLLC on element boundaries and LLF on internal subcell faces for the low-order reference. They advance to t = 0.06 without retries, shortening the last step. The full-step CFL is

$$C = \frac{\Delta t}{h} \sum_d \max_i (|v_{i,d}| + c_i).$$

The wave speeds come from the start of each step. The [ADER predictor](../include/nodal_ader.hpp) uses three Picard sweeps and four Gauss times. ADER advances its low-order reference over Δt. SSPRK(10,4) makes ten updates of size Δt/6 with convex combinations at stages 5 and 10. Thus RK10 at full CFL 1.2 uses CFL 0.2 in each forward Euler update. Specifying either method on the command line always takes full-step CFLs. Omitting the integrator selects RK10.

Sagan built the standalone executables with GCC 13.4 and GCC 15.2. For example, build with GCC 13, then run the resulting binary on MrCharlie.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 \
  -mprefer-vector-width=512 -Iinclude -Ibenchmark -static -s \
  benchmark/nodal_bounds_cfl.cpp -o probe

./probe cubic 0.14285714285714285 0.21 ader
./probe cubic 0.14285714285714285 0.21 rk10
./probe cubic 0.42857142857142855 1.2 rk10
./probe cubic 0.1746 0.220056 ader sample
./probe cubic 0.1662 0.241048 ader sample
```

The [sweep CSV](results/nodal_cubic_ader_sweep_mrcharlie.csv) contains the exact input pairs. In a failed run, steps, elapsed simulation time and fallback count refer only to completed steps. The `sample` option enables the independent interior checks and suppresses timing. Parallel numerical runs and the GCC 15 cross-check were excluded from all wall-time comparisons.
