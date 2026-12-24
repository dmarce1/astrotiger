# Internal HLLC versus LLF on tilted Sod

**MrCharlie · 64² elements · Q₃ LGL · SSPRK(10,4) · final time 0.06**

**I would keep internal LLF as the default for tilted Sod.** With a 3/7 first step and a 1.20 target, the median time rose from 0.849 s to 1.158 s with internal HLLC. HLLC finished more of the difficult CFL trials and improved the density error at this setting, but the pressure error grew. Even after raising the target separately for each solver, the saved steps did not cover HLLC’s extra cost.

## What changed

Both runs use HLLC at element boundaries. Only the internal finite-volume flux changes. LLF remains the default internal flux. The HLLC variant uses the existing Euler HLLC Riemann solver, including its HLLE safeguard, in the predictor and in the recomputed DG-minus-FV correction. Both variants recompute the low flux to avoid an additional grid-sized face buffer. The shock sensor, face density budgets, element-wide positivity factor, dual-energy settings, and high-order DG operator are unchanged.

The experiment uses the standard periodic 45° Sod tube with γ = 5/3, left (ρ, p) = (1, 1), right (0.125, 0.1), zero initial velocity and no gravity. The initial conserved variables use the exact cut fraction for each quadrature-weighted subcell.

## Same CFL and same number of steps

All errors are absolute, quadrature-weighted L1 differences from the analytic solution. The primary table samples the reconstructed conserved variables at 12 × 12 interior Gauss points per element and computes pressure from the raw thermal energy. The table under “Nodal errors and timing variation” gives the corresponding nodal results. Runtime is the median evolution time over ten measured passes on a single core.

| Schedule | Flux | Steps | Gauss ρ L1 | Gauss p L1 | Median (s) |
|:--|:--|--:|--:|--:|--:|
| 0.80 fixed | LLF | 20 | 0.005464 | 0.004354 | 1.164 |
| 0.80 fixed | HLLC | 20 | 0.005702 | 0.004813 | 1.604 |
| 3/7 → 6/7 | LLF | 19 | 0.005440 | 0.004320 | 1.105 |
| 3/7 → 6/7 | HLLC | 19 | 0.005593 | 0.004735 | 1.554 |
| 3/7 → 1.20 | LLF | 14 | 0.005903 | 0.004678 | 0.849 |
| 3/7 → 1.20 | HLLC | 14 | 0.005682 | 0.004867 | 1.158 |

At 3/7 → 1.20 the pressure and density results go in different directions. Relative to LLF, internal HLLC reduces the Gauss density error by 3.73% and increases the Gauss pressure error by 4.04%. At the two lower matched schedules LLF gives smaller errors in both variables. The nominal CFL uses each solver’s own evolving wave speeds. Individual step lengths can differ.

**Limiter behavior at 3/7 → 1.20.** Of 13,762,560 internal face evaluations, LLF limited 604,164 and HLLC limited 735,904. The mean FV contribution rose from 2.07% to 3.34%. Element-wide rescaling fell from 128 events to zero, and minimum nodal stage pressure rose from 0.01945 to 0.08025. The corresponding minima in the FV predictor were 0.08173 and 0.08025. These measurements distinguish the pressure margin from integrated accuracy.

## Largest sampled CFL

The full-step Courant number is C = Δt Σₐ maxᵢ(|vᵢ,ₐ| + cᵢ) / h. Each forward Euler update in SSPRK(10,4) uses Δt/6. Wave speeds at the beginning of each full step set the step size for all ten stages. An arrow indicates a different first full step, followed by the target CFL. The final step is shortened to reach the requested time.

| Internal flux | First CFL | Highest passing target | Next tested failure | Steps | Min predictor p |
|:--|--:|--:|--:|--:|--:|
| LLF | Fixed | 0.8269128 | 0.8269129 | 19 | 1.90 × 10⁻⁸ |
| HLLC | Fixed | 0.9614389 | 0.9614390 | 17 | 3.30 × 10⁻⁸ |
| LLF | 3/7 | 1.400917 | 1.400918 | 13 | 4.64 × 10⁻⁵ |
| HLLC | 3/7 | 1.604002 | 1.604003 | 11 | 0.005483 |
| LLF | 0.553 | 1.5182 | 1.5183 | 12 | 0.0008193 |
| HLLC | 0.694 | 1.6151 | 1.6152 | 11 | 0.003376 |

The sweep paired both fluxes at 2,112 unique first-step/target combinations, giving 4,224 trials. There were 214 fixed choices, 340 with a 3/7 start and 1,558 other schedules per solver. LLF finished 162 and HLLC finished 863, including every LLF success. The grid deliberately favors difficult cases near each cutoff, so the counts describe only this sweep.

**These are observed maxima.** The target scan is sparse away from the highest passing values. The limits depend on the problem, mesh, compiler and end time. With a 3/7 start, LLF failed at 1.36 and HLLC failed at 1.54, yet both passed some higher targets. The [earlier LLF sweep](nodal_rk10_cfl.md) also found a failure at 1.317 with a 3/7 start. With the tuned HLLC start, 1.6149 failed, 1.6150 and 1.6151 passed, and 1.6152 failed. The last digits identify individual runs and give little guidance on a safe operating margin.

The new LLF results agree with the earlier sweep on all 424 shared schedules. For the 102 shared successes, the step counts agree exactly and both nodal errors agree to within 10⁻¹¹.

## Cost and accuracy at each solver’s maximum

These schedules use different time steps. The comparison includes both the cost per step and the steps saved by increasing the CFL.

| Schedule | Flux | Steps | Gauss ρ L1 | Gauss p L1 | Median (s) |
|:--|:--|--:|--:|--:|--:|
| Fixed max | LLF | 19 | 0.005517 | 0.004426 | 1.148 |
| Fixed max | HLLC | 17 | 0.005515 | 0.004631 | 1.376 |
| 3/7 start max | LLF | 13 | 0.007019 | 0.005007 | 0.757 |
| 3/7 start max | HLLC | 11 | 0.006399 | 0.006417 | 0.867 |
| Tuned max | LLF | 12 | 0.008222 | 0.005222 | 0.715 |
| Tuned max | HLLC | 11 | 0.005735 | 0.005235 | 0.898 |

With a 3/7 start, HLLC raised the highest passing target by 14.5% and saved two steps. Median time per step rose 35.4%, so the total time rose 14.6%. Density error fell 8.8% while pressure error grew 28.2%. When the first step was tuned separately, HLLC saved one step, took 25.6% longer and gave 30.25% less density error with a 0.25% increase in pressure error. At fixed CFL from the start, the observed limit rose by 16.3% with HLLC. Both fixed maxima had very little pressure margin.

At equal CFL, LLF was faster in all 30 paired measurements across the three schedules. Timing varied on the shared host. The ranges below show the full spread of the ten measurements for each case. Each timed run reproduced the sweep’s step count, nodal errors, pressure minima and limiter counts at the precision logged.

## Nodal errors and timing variation

| Schedule | Flux | Nodal ρ L1 | Nodal p L1 | Median ms/step | Range (s) | Final min Gauss p |
|:--|:--|--:|--:|--:|--:|--:|
| 0.80 fixed | LLF | 0.005645 | 0.004299 | 58.19 | 1.148–1.517 | 0.08851 |
| 0.80 fixed | HLLC | 0.005808 | 0.004755 | 80.19 | 1.588–1.814 | 0.08842 |
| 3/7 → 6/7 | LLF | 0.005590 | 0.004276 | 58.16 | 1.080–1.476 | 0.08888 |
| 3/7 → 6/7 | HLLC | 0.005706 | 0.004617 | 81.80 | 1.519–1.916 | 0.08822 |
| 3/7 → 1.20 | LLF | 0.006065 | 0.004637 | 60.61 | 0.793–1.176 | 0.09120 |
| 3/7 → 1.20 | HLLC | 0.005798 | 0.004798 | 82.69 | 1.096–2.024 | 0.09164 |
| Fixed max | LLF | 0.005686 | 0.004362 | 60.40 | 1.089–1.321 | 0.08839 |
| Fixed max | HLLC | 0.005659 | 0.004589 | 80.96 | 1.328–1.740 | 0.09128 |
| 3/7 start max | LLF | 0.007237 | 0.005046 | 58.23 | 0.725–0.898 | 0.09151 |
| 3/7 start max | HLLC | 0.006578 | 0.006658 | 78.84 | 0.850–1.022 | 0.09437 |
| Tuned max | LLF | 0.008382 | 0.005256 | 59.60 | 0.671–0.926 | 0.09045 |
| Tuned max | HLLC | 0.005819 | 0.005160 | 81.65 | 0.844–1.395 | 0.09320 |

A run stops at the first inadmissible predictor or stage, without a retry, clipping or pressure floor. The solver checks for positive density, raw thermal pressure and entropy tracer. The maximum absolute drift in any conserved integral among all successful sweep runs was 2.23 × 10⁻¹⁶ or smaller. The separate sampler checked all 12 benchmark cases after each accepted step and found positive reconstructed density, raw pressure and tracer at every sampled point. This does not guarantee positivity everywhere inside the polynomial. The HLLC solver can fall back to HLLE locally. The logged predictor fallback count excludes these local substitutions.

## Reproduction

The base was AstroTiger `nodal` at `4426244`. The standalone drivers were built on Sagan with GCC 13.4, C++23, `-O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512`. All comparison runs were on MrCharlie, a Xeon Gold 5118. The CFL sweep used CPUs 2–11. The serial measurements used CPU 5, leaving sibling 29 unassigned by this experiment. Cases rotated through the run order and the flux order within each pair alternated. Two warm-up passes preceded ten measured passes for each case. The solver timer includes time step selection and updates, and excludes initialization, analytic diagnostics and process launch. Parallel sweep times are excluded from the timing statistics.

From the checkout root the following commands reproduce the matched 3/7 → 1.20 cases and the independent interior check. Each executable takes the target first, then the startup value, both divided by six. The sweep and summary use full-step CFLs.

```sh
for driver in nodal_sod nodal_ader_samples
do
    g++-13 -std=c++23 -O3 -DNDEBUG -march=skylake-avx512 \
        -mprefer-vector-width=512 -Iinclude benchmark/$driver.cpp -o "$driver"
done
taskset -c 5 ./nodal_sod 4 64 fct_simd_hllc_rk10 2 0.06 0.19999999999999998 0.07142857142857142
taskset -c 5 ./nodal_sod 4 64 fct_simd_all_hllc_rk10 2 0.06 0.19999999999999998 0.07142857142857142
taskset -c 5 ./nodal_ader_samples rk10 0.19999999999999998 0.07142857142857142
taskset -c 5 ./nodal_ader_samples rk10_all_hllc 0.19999999999999998 0.07142857142857142
```

All 27 nodal tests passed on MrCharlie with GCC 13 and locally with GCC 15, using the test target’s `-ffp-contract=off` flag for scalar/SIMD comparisons. A new stationary subcell contact test includes vector packs and a scalar tail.

[Park and Chan, §4.4](https://arxiv.org/html/2612.05951v1#S4.SS4) use HLLC for surface and internal FV fluxes in a DGSEM setting. [Rueda-Ramírez, Pazner and Gassner, §5.2.3](https://arxiv.org/html/2202.00576v2#S5.SS2.SSS3) compare LLF and HLLE subcell schemes. I found no prior controlled comparison of LLF and HLLC with just this internal flux changed.

[Paired CFL trials](results/nodal_subcell_hllc_sweep_mrcharlie.csv) · [Serial timings](results/nodal_subcell_hllc_timings_mrcharlie.csv) · [Interior checks](results/nodal_subcell_hllc_samples_mrcharlie.csv)
