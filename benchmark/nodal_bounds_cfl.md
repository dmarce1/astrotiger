# Cubic bounds and the density sensor on tilted Sod

**With the usual first step at CFL 3/7, both limiters completed all 116 targets from 1.200 to 1.315 spaced by 0.001.** Cubic failed at 1.316 and the sensor at 1.317. The cubic rule also reached isolated higher targets. Its highest pass with this startup was 1.502244 compared with 1.400917 for the sensor.

At matched CFL 1.30, cubic reduced density and pressure errors by about 7.5% each, with 5.2% more wall time. For these initial data I would choose 3/7 → 1.30 for a shorter cubic run or 3/7 → 1.20 for smaller errors and more distance from the first sampled failure. At the highest settings found by tuning both CFLs, each solver took 12 steps and their timing ranges overlapped.

## Positivity limits

These are the highest sampled passes in 4,443 GCC 13 trials on MrCharlie. The table gives one example startup where several startups tied. The arrows separate the first step from the subsequent full-step CFL.

| Schedule | Original sensor | Cubic | Sensor steps | Cubic steps |
|---|---:|---:|---:|---:|
| Fixed from the start | 0.8269128 | 0.8269893 | 19 | 19 |
| Usual startup | 3/7 → 1.400917 | 3/7 → 1.502244 | 13 | 12 |
| Tuned startup | 0.5527 → 1.51835 | 0.29855 → 1.51979 | 12 | 12 |

* **Fixed CFL.** Both methods failed on nonpositive FV predictor pressure in stage 3 of step 1 when the target was increased by 0.0000001. The original sharp initial jump places almost the same restriction on both.
* **Usual startup.** Cubic failed at 1.502245 on predictor pressure in stage 6 of step 2. Even at 1.502244 its minimum predictor pressure was only 7.34 × 10⁻⁸. The sensor failed at 1.400918 on predictor pressure in stage 3 of step 5. On the uniform 351-point scan, cubic passed 176 targets and the sensor passed 165. After the first failure cubic still passed 60 points and the sensor 48.
* **Tuned startup.** The cubic target 1.51979 failed on either side at 1.51978 and 1.51980 with startup 0.29855. The sensor target 1.51835 likewise failed at both 1.51834 and 1.51836 with startup 0.5527. A [GCC 15 cross-check](results/nodal_bounds_cfl_gcc15_mrcharlie.csv) reproduced 25 of 26 common pass/fail decisions. The exception was cubic 0.29855 → 1.51979, which lost predictor pressure at stage 4 of step 10. None of these isolated results establishes a safe CFL bound.

![Passes and L1 errors by target CFL after a first step at 3/7](results/nodal_bounds_cfl_mrcharlie.png)

Gray marks failed trials. Dots show the final absolute Lobatto errors only for successful runs. The plot uses the 0.001 scan and omits the finer searches around individual passes.

## Accuracy and performance

The [serial measurements](results/nodal_bounds_cfl_timing_mrcharlie.csv) used one Xeon Gold 5118 hardware thread on MrCharlie CPU 5, with sibling 29 reserved idle. The 10 cases ran once each to warm up, then in 10 rotating cycles so each occupied every position once. The timer covers evolution only. The sweep and interior checks were run separately. No HPX workers were used. LGL and Gauss denote the two quadrature estimates of density and pressure L¹ error.

| Limiter | CFL | Steps | LGL ρ | LGL p | Gauss ρ | Gauss p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sensor | 3/7 → 1.2 | 14 | 0.006065 | 0.004637 | 0.005903 | 0.004678 | 0.7834 | 0.758–0.921 |
| Cubic | 3/7 → 1.2 | 14 | 0.005800 | 0.004382 | 0.005575 | 0.004318 | 0.8851 | 0.870–1.075 |
| Sensor | 3/7 → 1.3 | 14 | 0.006672 | 0.005038 | 0.006422 | 0.004939 | 0.7604 | 0.744–0.915 |
| Cubic | 3/7 → 1.3 | 13 | 0.006172 | 0.004654 | 0.005983 | 0.004600 | 0.7996 | 0.788–0.968 |
| Sensor | 0.8269128 | 19 | 0.005686 | 0.004362 | 0.005517 | 0.004426 | 1.0418 | 1.032–1.234 |
| Cubic | 0.8269893 | 19 | 0.005327 | 0.004117 | 0.005148 | 0.004133 | 1.2501 | 1.230–1.524 |
| Sensor | 3/7 → 1.400917 | 13 | 0.007237 | 0.005046 | 0.007019 | 0.005007 | 0.7034 | 0.695–0.847 |
| Cubic | 3/7 → 1.502244 | 12 | 0.008281 | 0.004852 | 0.008171 | 0.004864 | 0.6802 | 0.671–0.828 |
| Sensor | 0.5527 → 1.51835 | 12 | 0.008089 | 0.005149 | 0.007920 | 0.005134 | 0.6684 | 0.636–0.793 |
| Cubic | 0.29855 → 1.51979 | 12 | 0.008394 | 0.004968 | 0.008275 | 0.004936 | 0.6778 | 0.661–0.814 |

* At 1.20 cubic reduced the Lobatto density and pressure errors by 4.37% and 5.50%. The interior Gauss improvements were 5.54% and 7.70%. The sensor ran faster in all ten cycles, with 13.0% more median time for cubic. The cubic limiter reduced 36.86% of internal face updates versus 4.39% for the sensor. Both still performed 14 steps.
* At 1.30 cubic needed one fewer step. It took 61.5 ms per step, compared with 54.3 ms for the sensor. Its median total time was 5.2% longer. The 7.49% density and 7.63% pressure error reductions were accompanied by greater final pressure undershoot. The exact minimum is 0.1.
* At the two usual-startup maxima, cubic finished one step earlier and took 3.3% less median time. Its density error increased 14.4% while pressure error decreased 3.8% relative to the sensor at its own maximum. With individually tuned startups the CFL difference shrank to 0.095%. Cubic took 1.4% more median time, with 3.8% higher density error and 3.5% lower pressure error. Timing ranges across runs overlap. Percentages compare unrounded medians and errors.

## Positivity diagnostics

All 911 completed sweep cases had positive nodal density, raw pressure and tracer at the checked states. Maximum absolute drift of any conserved integral was below 2.23 × 10⁻¹⁶. All 3,532 failures occurred in the low-order predictor. The sensor rejected 1,504 on pressure, 148 on tracer and 107 on density. Cubic rejected 1,521 on pressure, 94 on tracer and 158 on density. The two adaptive searches sampled different neighborhoods, so these counts cannot rank robustness.

All ten GCC 13 schedules below also stayed positive at every Gauss sample. The first three pressure columns give the minimum over the run for the FV predictor, accepted RK stages and sampled interiors after complete steps. The last two pressure columns give spatial minima at the final time. The GCC 15 column reports the separate nodal pass/fail check.

| Limiter | CFL | Min FV p | Min stage p | Min Gauss p | Final LGL min p | Final Gauss min p | GCC 15 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Sensor | 3/7 → 1.2 | 0.081725 | 0.019453 | 0.084663 | 0.096999 | 0.091204 | pass |
| Cubic | 3/7 → 1.2 | 0.068581 | 0.039799 | 0.085191 | 0.09506 | 0.088726 | pass |
| Sensor | 3/7 → 1.3 | 0.079339 | 0.068013 | 0.084663 | 0.098765 | 0.0947 | pass |
| Cubic | 3/7 → 1.3 | 0.022921 | 0.039808 | 0.082349 | 0.095145 | 0.09098 | pass |
| Sensor | 0.8269128 | 1.8996e-08 | 0.029633 | 0.076572 | 0.099875 | 0.088393 | pass |
| Cubic | 0.8269893 | 2.8114e-08 | 0.029605 | 0.078701 | 0.099884 | 0.087921 | pass |
| Sensor | 3/7 → 1.400917 | 4.6377e-05 | 0.052579 | 0.084663 | 0.098483 | 0.091511 | pass |
| Cubic | 3/7 → 1.502244 | 7.3393e-08 | 0.047474 | 0.085198 | 0.091441 | 0.087947 | pass |
| Sensor | 0.5527 → 1.51835 | 0.00021949 | 0.068522 | 0.079752 | 0.09827 | 0.090314 | pass |
| Cubic | 0.29855 → 1.51979 | 0.0020797 | 0.014571 | 0.084297 | 0.091967 | 0.087877 | fail |

## Reproduction and interpretation

Sagan built the standalone [probe](nodal_bounds_cfl.cpp) from the same source for both limiters. The solver is the [cubic-bounds experiment](nodal_bounds.md) at `ee10ec7`, with the same `include/dg` tree `8b980f10`. Both variants use 64 × 64 Q3 elements, 4 × 4 Gauss–Lobatto nodes, HLLC at element boundaries, internal LLF subcell fluxes and SSPRK(10,4). The initial state uses the same [diagonal area fractions](nodal_sod.hpp) and periodic 45° Sod problem, with $\gamma=5/3$ and final time 0.06.

Here $C=\Delta t\sum_a\max_i(|v_{i,a}|+c_i)/h$ is the full-step CFL. Wave speeds are recomputed at the start of every full step. The driver divides both inputs by six for the forward Euler updates, and shortens the last step to finish exactly at 0.06. A pair $s\to C$ means one full step at $s$, then $C$ on every remaining step. A fixed schedule uses $s=C$. There is no retry or adjustment following a rejected stage.

The [CFL sweep](results/nodal_bounds_cfl_sweep_mrcharlie.csv) includes every distinct GCC 13 trial in the completed search. Each row records the full inputs, the first failure if any, and the number and time of accepted steps. For exact replay the CSV stores the original double for 3/7 (0.42857142857142855), restoring the last digit omitted in the 16-digit probe output. The fixed-CFL sweep included coarse probes through 6 and local refinement down to $10^{-7}$. With the 3/7 startup the search covered 1.200 through 1.550 in increments of 0.001, then refined around the highest passes down to $10^{-6}$. The joint search included 41 evenly spaced startup values from 0.04 to 0.84 plus six extra starts. Targets were 1.32 to 1.70 in increments of 0.02, plus 1.8, 1.9 and 2.0. Subsequent passes refined selected neighborhoods and sampled both policies around the highest pairs. The original sensor's earlier 0.553 → 1.5182 result was included as a control. The search is finite and the success sets have gaps.

At every stage the solver checks positive density, raw thermal pressure $(\gamma-1)(E-|m|^2/(2\rho))$ and entropy tracer in the low-order reference, corrected forward Euler state and stage state. The recorded stage minima use the blended states at stages 5 and 10. The pre-blend updates are checked separately. A failed reference state rejects the stage before the current flux correction runs. Earlier corrections change the inputs of later stages, which can give different limits with the same low-order formula.

In [separate interior checks](results/nodal_bounds_cfl_samples_mrcharlie.csv), the [sampler](nodal_samples.hpp) evaluates the reconstructed conserved variables on a 12 × 12 Gauss grid per element at initialization and after each accepted step. Reported minima exclude initialization. Sampling does not establish positivity between all nodes or at all intermediate times. Both error estimates integrate absolute differences against the analytic Sod solution. The Lobatto rule samples the solution at the evolved nodes. The Gauss rule samples interior values of the reconstruction.

Build the standalone target `nodal_bounds_cfl` or use the direct build below. The primary compiler was GCC 13.4.0 and the second was GCC 15.2.0 with the same flags. The arguments are density policy, first full CFL, subsequent full CFL, then optionally `sample` to enable interior checks. Numerical rejection is recorded in the CSV status column.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512 \
  -Iinclude -static -s benchmark/nodal_bounds_cfl.cpp -o probe
taskset -c 5 ./probe cubic 0.42857142857142855 1.2
taskset -c 5 ./probe sensor 0.42857142857142855 1.2 sample
```
