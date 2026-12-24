# Correcting the ADER flux at every FV substep

**Two corrections improved the tilted Sod solution at full CFL 0.30.** With the first step at 1/7, ADER gave 42.6% lower density error and 29.6% lower pressure error than the previous one-correction algorithm. It took 1.42× as long. Both solvers used two FV substeps. These are interior Gauss errors against the exact solution.

At the same CFL schedule the new ADER path gave 10.2% lower density error and 16.7% lower pressure error than SSPRK(10,4) and took 0.50× as long. SSPRK could take much larger steps. At 3/7 → 1.2 it finished in 0.916 s, compared with 2.191 s for ADER at 1/7 → 0.30. ADER retained 15.4% lower density error and 18.2% lower pressure error at those settings.

The smallest density and pressure errors among the timed cases came from two corrections at a fixed CFL of 0.28. That case gave 17.7% lower density error and 21.2% lower pressure error than SSPRK at 3/7 → 1.2 and cost 2.64× as much. For a run that cannot tolerate a failed predictor, two corrections at 1/7 → 0.24 also passed without fallback.

## How far the CFL reached

Each entry below is the largest observed full-step CFL satisfying the specified checks. Parentheses give the FV substep count. “No fallback” requires every ADER predictor iterate to remain admissible and the FV and corrected nodal states to remain positive. “Interior” allows local predictor fallback and additionally requires positive density, raw pressure and tracer at the sampled Gauss points. “Nodal only” permits fallback and checks every FV and corrected nodal state.

| Startup | No fallback | Interior | Nodal only |
|---|---:|---:|---:|
| Fixed | 0.19052 (2) | 0.35 (8) | 0.4604 (5) |
| First step at 1/7 | 1/7 → 0.2588 (12) | 1/7 → 0.35 (12) | 1/7 → 0.4112 (8) |
| All startups | 0.15 → 0.28518 (4) | 0.19 → 0.4 (4) | 0.19 → 0.5088 (6) |

The [sweep](results/nodal_ader_substep_sweep_mrcharlie.csv) covered 704 distinct schedules with 2–8, 12 and 16 substeps, including selected targets up to CFL 1. Of these, 262 completed, 71 without a single fallback. The FV reference rejected 438 trials on pressure and four on density. Maximum absolute drift of any conserved integral was below 4.5 × 10⁻¹⁶. Of the 62 nodally positive cases at CFL ≥ 0.34, 6 passed the additional interior checks.

* **Largest nodal pass.** At 0.19 → 0.5088, six corrections kept nodal pressure at or above 0.006462. The pressure reconstruction first failed at step 6 and reached -0.012548. Final interior pressure had recovered to a minimum of 0.0348. Checking only the final solution would miss the failure.
* **Largest interior pass.** At 0.19 → 0.4, four corrections gave a minimum interior pressure of 0.0065057. Fixed CFL 0.40 with four corrections failed the interior test. At fixed CFL 0.342 with two corrections the interior pressure went negative, yet 0.345 passed. At 0.15 → 0.28519 the predictor required 128 fallbacks, while 0.15 → 0.28518 required none. With six substeps at 0.19 → 0.5089 the FV reference lost pressure positivity on substep 6 of full step 18. These are isolated sampled limits, with no guarantee at intermediate CFLs, at unsampled locations, or inside the subintervals.
* **Sensitivity.** The [GCC 15 reruns](results/nodal_ader_substep_gcc15_mrcharlie.csv) matched the completion status and step count of all 16 selected GCC 13 runs. Two fallback counts differed, 7,064 versus 7,067 at 1/7 → 0.4112, and 8,571 versus 8,572 at 0.19 → 0.5088. A failure marked “predictor” in the status column comes from an FV reference substep. The separate fallback counter refers to the element-local ADER predictor.

![Interior pressure and density error for completed, sampled ADER cases](results/nodal_ader_substep_mrcharlie.png)

## Time to solution and accuracy

The [timings](results/nodal_ader_substep_timing_mrcharlie.csv) give wall time for evolution only on MrCharlie, one Xeon Gold 5118 hardware thread on CPU 5 with sibling 29 left idle. A single GCC 13 executable ran one warmup per case and four measurements in two forward/reverse pairs with rotated starting order. Error evaluation, including all interior sampling, ran separately. Every timed case reproduced its sampled run’s nodal results at the reported precision.

The number after ADER gives the FV substep count. “Each” applies FCT at every substep. “Once” is the earlier single correction. An arrow separates the startup CFL from the subsequent target. LGL uses Lobatto nodes and Gauss uses 12 × 12 interior points in each element. All errors are L¹ at t = 0.06. The row marked † failed interior positivity during evolution.

| Update, substeps | Full CFL | Steps | LGL ρ | LGL p | Gauss ρ | Gauss p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ADER each, 2 | 1/7 → 0.24 | 67 | 0.005153 | 0.003845 | 0.005081 | 0.004009 | 2.9849 | 2.9706–3.0801 |
| ADER each, 2 | 0.28 | 58 | 0.004695 | 0.003297 | 0.004588 | 0.003403 | 2.4217 | 2.4056–2.4543 |
| ADER each, 4 | 0.15 → 0.28518 | 57 | 0.005296 | 0.004013 | 0.005207 | 0.004155 | 3.4608 | 3.3767–3.4905 |
| ADER each, 2 | 1/7 → 0.3 | 55 | 0.004792 | 0.003378 | 0.004717 | 0.003534 | 2.1906 | 2.1658–2.2057 |
| ADER each, 2 | 0.345 | 49 | 0.005411 | 0.003843 | 0.005096 | 0.003534 | 1.8430 | 1.8359–1.8706 |
| ADER each, 4 | 0.19 → 0.4 | 44 | 0.005396 | 0.004324 | 0.005082 | 0.003951 | 2.4775 | 2.4319–2.4884 |
| ADER each, 6 † | 0.19 → 0.5088 | 38 | 0.006450 | 0.005382 | 0.006307 | 0.005424 | 2.5681 | 2.5364–2.6485 |
| ADER once, 2 | 1/7 → 0.3 | 54 | 0.008277 | 0.004908 | 0.008222 | 0.005022 | 1.5475 | 1.4872–1.5791 |
| SSPRK(10,4) | 1/7 → 0.3 | 54 | 0.005475 | 0.004290 | 0.005251 | 0.004245 | 4.3591 | 4.3067–4.3932 |
| SSPRK(10,4) | 3/7 → 1.2 | 14 | 0.005800 | 0.004382 | 0.005575 | 0.004318 | 0.9163 | 0.9114–0.9288 |
| SSPRK(10,4) | 3/7 → 1.3 | 13 | 0.006172 | 0.004654 | 0.005982 | 0.004600 | 0.8200 | 0.8151–0.8411 |

### Effect of changing the update

Each comparison gives the change in the two Gauss errors and the ratio of median elapsed times, first method divided by the second. A time ratio below one means the first method finished sooner.

| ADER each, substeps | Compared with | Δ density | Δ pressure | Time ratio |
|---|---|---:|---:|---:|
| 2 at 1/7 → 0.3 | ADER once, 2 at 1/7 → 0.3 | -42.6% | -29.6% | 1.42× |
| 2 at 1/7 → 0.3 | SSPRK(10,4) at 1/7 → 0.3 | -10.2% | -16.7% | 0.50× |
| 2 at 1/7 → 0.3 | SSPRK(10,4) at 3/7 → 1.2 | -15.4% | -18.2% | 2.39× |
| 2 at 0.28 | SSPRK(10,4) at 3/7 → 1.2 | -17.7% | -21.2% | 2.64× |
| 2 at 0.345 | SSPRK(10,4) at 3/7 → 1.2 | -8.6% | -18.1% | 2.01× |
| 4 at 0.15 → 0.28518 | SSPRK(10,4) at 3/7 → 1.2 | -6.6% | -3.8% | 3.78× |
| 4 at 0.19 → 0.4 | SSPRK(10,4) at 3/7 → 1.2 | -8.9% | -8.5% | 2.70× |

### Positivity margins

The [independent checks](results/nodal_ader_substep_samples_mrcharlie.csv) include every successful ADER substep-correction trial at CFL ≥ 0.34 and selected lower targets. The table shows the minimum raw pressure after FV updates, at corrected nodes, and at interior Gauss points after full steps. The last column gives the minimum interior pressure at the final time only. The exact minimum is 0.1.

| Update, substeps | Full CFL | Fallbacks | Rescales | FV p | Corrected p | Interior p | Final interior p |
|---|---:|---:|---:|---:|---:|---:|---:|
| ADER each, 2 | 1/7 → 0.24 | 0 | 0 | 0.072933 | 0.044579 | 0.04782 | 0.076872 |
| ADER each, 2 | 0.28 | 2,048 | 0 | 0.057961 | 0.027374 | 0.031842 | 0.075872 |
| ADER each, 4 | 0.15 → 0.28518 | 0 | 0 | 0.074132 | 0.05639 | 0.052438 | 0.075103 |
| ADER each, 2 | 1/7 → 0.3 | 2,304 | 0 | 0.044712 | 0.012365 | 0.039227 | 0.07274 |
| ADER each, 2 | 0.345 | 6,784 | 768 | 0.02332 | 0.002332 | 0.0092734 | 0.081378 |
| ADER each, 4 | 0.19 → 0.4 | 6,272 | 1,280 | 0.010824 | 0.0034914 | 0.0065057 | 0.084117 |
| ADER each, 6 † | 0.19 → 0.5088 | 8,572 | 3,944 | 0.0099204 | 0.006462 | -0.012548 | 0.0348 |
| ADER once, 2 | 1/7 → 0.3 | 640 | 128 | 0.069249 | 0.025727 | 0.045744 | 0.080177 |
| SSPRK(10,4) | 1/7 → 0.3 | 0 | 0 | 0.089295 | 0.071856 | 0.068898 | 0.091377 |
| SSPRK(10,4) | 3/7 → 1.2 | 0 | 128 | 0.068581 | 0.039799 | 0.085191 | 0.088726 |
| SSPRK(10,4) | 3/7 → 1.3 | 0 | 128 | 0.022921 | 0.039808 | 0.082349 | 0.090728 |

Fallbacks count element-steps that needed ADER predictor protection. Rescales count element updates where the final positivity factor was below one, after density limiting. With substep correction there are 4,096 × steps × substeps such updates. SSPRK(10,4) has ten Euler updates per full step.

## What happens during a substep

The [SIMD solver](../include/nodal_simd.hpp) makes one element-local ADER prediction for the entire step. It evaluates the HLLC flux at each element face point at each of the four Gauss times. A single copy of the flux serves both neighboring elements. At substep $s$ of $m$, the [time weights](../include/nodal_ader.hpp) average the Lagrange interpolant of the **flux** on the corresponding interval. On the unit time interval with basis functions $\ell_j$,

$$
w_{sj} = m\int_{s/m}^{(s+1)/m}\ell_j(\tau)\,d\tau, \qquad
\overline F_s = \sum_j w_{sj} F(q_j).
$$

Some weights are negative. Their row sum is one and their column means recover the original full-step Gauss weights. This gives the same integrated high-order target as the one-step method, up to roundoff. The [tests](../tests/test_nodal_hydro.cpp) check the time moments through degree three, agreement of unlimited smooth updates, equality of the element means after a limited shock step, conservation across a SIMD tail and rollback after a later substep fails.

Each substep starts with the preceding corrected state $U_s$. It computes an FV reference over $\Delta t/m$ using fresh internal LLF fluxes $L_f(U_s)$ and the interval HLLC surface flux. The [limiter](../include/nodal_hydro.hpp) then applies the internal flux

$$
F_{f,s} = L_f(U_s) + \lambda_{K,s}\theta_{f,s}
    \left(\overline H_{f,s} - L_f(U_s)\right).
$$

Here $\overline H_{f,s}$ is the internal DG flux obtained from the interval average of the volume fluxes. The cubic allowance uses $U_s$. The density bounds use the frozen FV reference at this substep, including neighbors across elements. A single face coefficient acts on all conserved components with opposite transfers on its two sides. The final element coefficient enforces density, raw pressure and tracer floors. If the reference fails at any substep, the full step is rejected. No retries or step-size reductions were used.

Compared with the [earlier sweep](nodal_fv_subcycles.md), the largest fallback-free pass rose from 0.27616 to 0.28518. The largest nodal pass fell from 0.5642 to 0.5088. Both the correction frequency and the way fluxes are distributed across substeps changed, so this comparison measures their combined effect.

The new path refreshes the density budgets and applies the correction $m$ times. The earlier [single correction](nodal_fv_subcycles.md) used one full-step boundary average, accumulated internal FV fluxes over $m$ substeps, and applied the limiter once at the end. In the new path the saved first predictor slice and cached surface flux samples cost $D+1$ additional state arrays, 7.5 MiB in this experiment, independent of $m$. Other integrators do not allocate them. Internal volume fluxes are evaluated from the saved predictor in each substep.

[Dumbser et al.](https://arxiv.org/abs/1406.7416) recompute troubled elements on a finite-volume subgrid. [Babbar and Chen](https://arxiv.org/abs/2502.07517) combine time-averaged compact Runge–Kutta fluxes with subcell blending and admissibility checks. I found no exact precedent for this combination of one ADER predictor, subinterval averages of the Gauss flux interpolant and repeated cubic-bound flux correction.

## Reproduction

The periodic 45° tilted Sod test uses 64 × 64 elements, Q3 with 4 × 4 Lobatto nodes, $\gamma=5/3$, HLLC element interfaces, internal LLF, sensor-free cubic density bounds, [cut-fraction initialization](nodal_sod.hpp) and $t=0.06$. The [benchmark](nodal_bounds_cfl.cpp) uses the exact solution for both errors. The full-step CFL is $C=(\Delta t/h)\sum_d\max_i(|v_{i,d}|+c_i)$, evaluated at step start. The last step is shortened to the specified end time. SSPRK(10,4) uses $C/6$ for each Euler update. ADER always uses the full $C$ for its local predictor. In a failed predictor element the solver keeps its initial spatial polynomial at all Gauss times for that step.

Build on Sagan and run the standalone binary on MrCharlie. The measured binary uses GCC 13.4, the same DG headers as the previous experiment (operator tree `8b980f10` on `d8d9f80`), and no HPX. GCC 15.2 supplied the secondary numerical check. The sweep binary and timing binary differ in CLI range validation for `ader_each` and source formatting. Every tested ADER CFL is at most one.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 \
  -mprefer-vector-width=512 -Iinclude -Ibenchmark -static -s \
  benchmark/nodal_bounds_cfl.cpp -o probe

./probe cubic 0.14285714285714285 0.30 ader_each 2
./probe cubic 0.14285714285714285 0.30 ader_each 2 sample
./probe cubic 0.14285714285714285 0.30 ader 2
./probe cubic 0.14285714285714285 0.30 rk10
./probe cubic 0.42857142857142855 1.20 rk10
```

The optional `sample` argument adds [12 × 12 Gauss checks](nodal_samples.hpp) after each full step. The C++ option is `nodal::AderCorrection::substep` as the fifth argument to `SimdHydro`. The default remains `fullStep`, and at $m=1$ both options take the same path.

All 35 nodal tests passed on MrCharlie using the project’s test setting of `-ffp-contract=off`. The first manual test build omitted this flag and exceeded the scalar/SIMD agreement tolerance. The new rollback test uses eight substeps to trigger a late rejection because the original twelve-substep stress case now succeeds with per-substep correction. Both the test target and the benchmark also built through CMake on Sagan.
