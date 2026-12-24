# Subcycling the FV reference in nodal ADER

**The highest sampled CFL rose from 0.241048 to 0.5642 with predictor fallback, and from 0.220056 to 0.27616 without it.** The fastest subcycled ADER run used three FV substeps and a full CFL of 0.48 after a 0.17 first step. It took 0.952 s, close to SSPRK(10,4) at 3/7 → 1.2 (0.915 s), but had 2.38× its density error and 2.29× its pressure error. I would keep SSPRK at 3/7 → 1.2 for this shock problem.

## Positivity

The [sweep](results/nodal_fv_subcycles_sweep_mrcharlie.csv) used 1,090 distinct combinations of substep count, startup CFL and subsequent target on MrCharlie. Of those, 714 finished and 126 finished without a single predictor fallback. There were 372 FV pressure failures and four FV density failures. Maximum absolute drift of any conserved integral across successful runs was below 6.7 × 10⁻¹⁶.

An ADER predictor fallback means a Picard iterate failed the admissibility test at a space-time node. For this step, the solver replaces the predictor in that element with its initial spatial polynomial. The solver still requires strictly positive density, raw thermal pressure and entropy tracer at every FV substep and after the limited update. The first two columns below describe how the first step was chosen and the largest sampled target that avoided all predictor failures. The final column allows local fallbacks. Parentheses give the FV substep count.

| Startup | No predictor fallback | Positive accepted steps with fallback allowed |
|---|---:|---:|
| Fixed CFL | 0.19009 (2) | 0.4882 (24) |
| First step at 1/7 | 1/7 → 0.2756 (3) | 1/7 → 0.4852 (24) |
| Tuned first step | 0.15 → 0.27616 (4) | 0.17 → 0.5642 (24) |

* **No fallbacks.** For a first step at 0.15 and four substeps, raising the target from 0.27616 to 0.27617 triggered 128 fallbacks. With three substeps after 1/7, 0.2756 was clean and 0.2757 triggered 128 fallbacks. The fixed-CFL search was coarser near its first fallback.
* **Largest pass.** At 0.17 → 0.5642, ADER took 32 steps with 8,320 fallbacks in 131,072 element-steps (6.35%). Minimum pressure was 0.01694 in the FV reference, 0.02529 at the updated nodes, and 0.05077 in the interior samples. At 0.56421 the FV pressure failed on substep 22 of step 21. At fixed 0.4883 it failed on substep 20 of step 3. At 1/7 → 0.4853 it failed on substep 24 of step 5.
* **Sensitivity.** These are the largest observed passes in a finite search. With three substeps after 1/7, 0.42 failed but 0.44 and 0.47 passed. The [GCC 15 checks](results/nodal_fv_subcycles_gcc15_mrcharlie.csv) reproduced the status, accepted step count and fallback count for all 34 selected GCC 13 cases.

![Positivity and nodal density error by FV substep count and full-step CFL](results/nodal_fv_subcycles_mrcharlie.png)

The figure shows only the common 0.01 grid from 0.21 through 0.50 after a 1/7 first step. The [previous single-step FV study](nodal_cubic_ader.md) reached 0.220056 without fallbacks and 0.241048 allowing fallbacks after tuning the startup. The subcycled search raised these by 25.5% and 134% respectively. Increasing the number of substeps does not shorten the high-order predictor interval. The frozen exterior flux can still drain a boundary subcell.

## Time to solution and accuracy

The [timings](results/nodal_fv_subcycles_timing_mrcharlie.csv) are evolution-only wall times on one Xeon Gold 5118 thread on MrCharlie CPU 5. Its sibling, 29, was reserved idle. All 13 cases used a single executable. After one discarded warmup per case, each ran six times in three forward/reverse pairs with rotated starting order. Measurements exclude initialization and exact-solution evaluation. RK10 denotes SSPRK(10,4). The number after ADER gives the FV substep count.

Both L¹ estimates use the analytic tilted Sod solution at t = 0.06. LGL uses the evolved Lobatto nodes. Gauss samples the reconstructed conserved variables at 12 × 12 interior points in every element. The [interior checks](results/nodal_fv_subcycles_samples_mrcharlie.csv) ran separately.

| Method, FV substeps | Full CFL | Steps | LGL ρ | LGL p | Gauss ρ | Gauss p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ADER, 1 | 1/7 → 0.21 | 77 | 0.005269 | 0.003960 | 0.005107 | 0.003998 | 2.3434 | 2.318–2.390 |
| ADER, 2 | 1/7 → 0.21 | 77 | 0.005722 | 0.003940 | 0.005526 | 0.004035 | 2.5234 | 2.510–2.693 |
| ADER, 3 | 1/7 → 0.25 | 64 | 0.006841 | 0.004390 | 0.006603 | 0.004429 | 1.7622 | 1.742–1.860 |
| ADER, 4 | 0.15 → 0.27616 | 58 | 0.007902 | 0.005060 | 0.007689 | 0.005057 | 1.9828 | 1.960–2.031 |
| ADER, 2 | 1/7 → 0.35 | 48 | 0.010492 | 0.006618 | 0.010594 | 0.006790 | 1.3695 | 1.353–1.498 |
| ADER, 3 | 1/7 → 0.4 | 42 | 0.011889 | 0.008500 | 0.011901 | 0.008519 | 1.1213 | 1.091–1.163 |
| ADER, 3 | 0.17 → 0.48 | 36 | 0.013807 | 0.010026 | 0.013955 | 0.010272 | 0.9524 | 0.934–0.976 |
| ADER, 6 | 0.18 → 0.54 | 34 | 0.014901 | 0.012432 | 0.014748 | 0.012116 | 0.9755 | 0.965–1.004 |
| ADER, 24 | 0.17 → 0.5642 | 32 | 0.016463 | 0.013858 | 0.016489 | 0.013683 | 1.3595 | 1.348–1.433 |
| RK10 | 1/7 → 0.4 | 41 | 0.005451 | 0.004254 | 0.005234 | 0.004215 | 3.1153 | 3.087–3.172 |
| RK10 | 3/7 → 1.2 | 14 | 0.005800 | 0.004382 | 0.005575 | 0.004318 | 0.9150 | 0.906–0.961 |
| RK10 | 3/7 → 1.3 | 13 | 0.006172 | 0.004654 | 0.005982 | 0.004600 | 0.8155 | 0.807–0.847 |
| RK10 | 3/7 → 1.502244 | 12 | 0.008282 | 0.004862 | 0.008174 | 0.004879 | 0.6810 | 0.679–0.713 |

* **Equal CFL schedule.** At 1/7 → 0.4, ADER with three substeps ran 2.78× as fast as RK10. It took 42 full steps compared with 41 since the wave speed depends on the evolving state. Its nodal density and pressure errors were 2.18× and 2.00× the RK10 values.
* **Near equal density error.** At 1/7 → 0.21, two FV substeps gave 1.3% less density error and 10.1% less pressure error than RK10 at 3/7 → 1.2. ADER took 2.76× as long. At that same ADER schedule the single FV step was quicker and gave less density error.
* **Largest CFL.** Using 24 substeps saved four full steps relative to three substeps at 0.17 → 0.48 but increased wall time by 43%. It took 768 FV substeps during evolution, compared with 108. Both error estimates increased. At 0.48 the ADER and RK10 (1.2) timing ranges overlap.
* **Without predictor fallback.** Among the subcycled ADER schedules timed, 1/7 → 0.25 with three substeps was fastest without fallback. It took 1.93× as long as RK10 at 3/7 → 1.2, with 18% more density error and 0.18% more pressure error. More substeps can change both the reference state and the limiter's density budgets even when the high-order predictor succeeds.

All 78 timings reproduced the corresponding separately sampled runs at the reported precision. The RK10 controls were rerun in the same binary. Small differences from the earlier build remain near the RK10 limit, including a 0.21% change in nodal pressure error at 1.502244. The RK10 update formula is unchanged.

## Pressure minima and predictor fallbacks

All 28 sampled cases had positive reconstructed density, raw pressure and tracer at the sampled points. The [sampler](nodal_samples.hpp) evaluates the initial data and every completed step. Sampling cannot prove pointwise positivity throughout the polynomial or at all intermediate times. The table excludes initialization. The columns give the minima in the low-order update, accepted nodal stages and interior Gauss samples, then the minimum interior pressure at the final time. A first failed sample of −1 means no failure. The exact minimum pressure is 0.1.

| Method, FV substeps | Full CFL | Fallbacks | FV p | Stage p | Gauss p | Final Gauss p | First failed sample |
|---|---:|---:|---:|---:|---:|---:|---:|
| ADER, 1 | 1/7 → 0.21 | 0 | 0.062749 | 0.041294 | 0.049796 | 0.079709 | -1 |
| ADER, 2 | 1/7 → 0.21 | 0 | 0.079079 | 0.064362 | 0.062379 | 0.08215 | -1 |
| ADER, 3 | 1/7 → 0.25 | 0 | 0.076496 | 0.069589 | 0.065177 | 0.085223 | -1 |
| ADER, 4 | 0.15 → 0.27616 | 0 | 0.07204 | 0.07204 | 0.063813 | 0.090267 | -1 |
| ADER, 2 | 1/7 → 0.35 | 2688 | 0.035561 | 0.033198 | 0.047456 | 0.078265 | -1 |
| ADER, 3 | 1/7 → 0.4 | 4352 | 0.067225 | 0.022921 | 0.036977 | 0.093026 | -1 |
| ADER, 3 | 0.17 → 0.48 | 5632 | 0.053404 | 0.024915 | 0.054661 | 0.079999 | -1 |
| ADER, 6 | 0.18 → 0.54 | 7424 | 0.020278 | 0.026138 | 0.042512 | 0.0995 | -1 |
| ADER, 24 | 0.17 → 0.5642 | 8320 | 0.01694 | 0.025285 | 0.050773 | 0.093269 | -1 |
| RK10 | 1/7 → 0.4 | 0 | 0.088995 | 0.067345 | 0.068898 | 0.09104 | -1 |
| RK10 | 3/7 → 1.2 | 0 | 0.068581 | 0.039799 | 0.085191 | 0.088726 | -1 |
| RK10 | 3/7 → 1.3 | 0 | 0.022921 | 0.039808 | 0.082349 | 0.090728 | -1 |
| RK10 | 3/7 → 1.502244 | 0 | 7.3393e-08 | 0.047474 | 0.085198 | 0.08825 | -1 |

## What changed

This experiment keeps the [cubic density bounds](nodal_bounds.md) and the [fourth-order ADER predictor](../include/nodal_ader.hpp). The [SIMD solver](../include/nodal_simd.hpp) makes a single prediction for the full step. It computes one time-averaged HLLC flux per element face point using four Gauss times. Both elements use that flux throughout the step.

For $m$ equal FV substeps, begin with $V^0=U^n$. Advance all spatial directions together by $\Delta t/m$, holding those exterior fluxes fixed and recomputing the internal LLF fluxes $L_f(V^s)$ from the current subcell states. Check density, raw thermal pressure and the entropy tracer after every substep. A failed check rejects the entire step and leaves the last accepted state intact. In the sweep CSV, “stage” on a subcycled ADER rejection identifies the FV substep.

Freeze $V^m$ as the low-order reference for the [flux correction](../include/nodal_hydro.hpp). If $H_f$ is the ADER time-averaged internal DG flux, apply the usual limiter once to

$$
A_f = H_f - \frac{1}{m} \sum_{s=0}^{m-1} L_f(V^s).
$$

The correction uses the full $\Delta t$. With no limiting it cancels the accumulated internal FV transfer, recovering the original ADER update. Subtracting only the initial LLF flux would leave a spurious residual. Even a spatially constant element can develop gradients after the first FV substep if a neighbor has a different state.

The implementation stores the positive-side face fluxes in the existing FV buffer and uses the ADER time slices for the accumulated differences after consuming the predictor. The scratch space for substeps is local to an element pack. No extra grid is allocated. This layout supports $N\geq\max(2,D)$, where $N$ is the number of Lobatto nodes per direction and $D$ is the dimension. The single-step path is the default. It evaluates shared HLLC faces from both sides, so the measured cost difference includes the saving from evaluating each face once in the subcycled path.

[Dumbser et al. (2014)](https://arxiv.org/abs/1406.7416) choose $2p+1$ subcells per dimension to match the DG and FV time steps when recomputing troubled elements. [Rueda-Ramírez, Pazner and Gassner (2022)](https://arxiv.org/abs/2202.00576) describe compatible low-order subcell schemes and flux blending on Lobatto grids. I found no exact precedent for subcycling only the internal LLF reference with a frozen full-step ADER boundary flux and one cubic-bound correction.

## Reproduction

The periodic 45° Sod problem uses 64 × 64 elements, 4 × 4 LGL nodes per element, γ = 5/3 and the [same cut-fraction initialization](nodal_sod.hpp) throughout. The full-step CFL is $C=(\Delta t/h)\sum_d\max_i(|v_{i,d}|+c_i)$, evaluated at the start of the step. The last step is shortened to land at t = 0.06. No retries are allowed. The RK10 benchmark internally divides the requested full CFL by six. ADER subcycles the FV reference only, so $C/m$ describes the nominal FV substep using initial wave speeds.

The sweep used 2, 3, 4, 5, 6, 8, 10, 12, 16, 24 and 32 FV substeps. The primary grid for 2, 3, 4, 6, 8 and 12 covered fixed and 1/7 startups, including coarse probes through CFL 1. Other trials varied the first step and refined selected neighborhoods down to 0.00001. The CSV includes rejected attempts and the exact double-precision parameters. Rejected runs count fallback events and steps only up to the last accepted state. The trial distribution is adaptive, so success counts should not be interpreted as probabilities.

Sagan built the [standalone probe](nodal_bounds_cfl.cpp) with GCC 13.4 and cross-checked using GCC 15.2. The operator tree in the measurements was `8b980f10` from `3c24e9c`. All times use the GCC 13 binary. The [nodal tests](../tests/test_nodal_hydro.cpp) check conservation through a SIMD tail, cancellation of the subcycled reference in unlimited updates, nonconstant smooth advection, and rollback after a failed later FV substep. A second build checked compatibility with the newer `dg2` headers. Neither the tests nor the measured solver uses HPX.

Build on Sagan and copy the binary to MrCharlie. Arguments after the density rule are first CFL, target CFL, time integrator, FV substep count (default 1), and optionally `sample` for the separate interior check.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 \
  -mprefer-vector-width=512 -Iinclude -Ibenchmark -static -s \
  benchmark/nodal_bounds_cfl.cpp -o probe

./probe cubic 0.14285714285714285 0.21 ader 2
./probe cubic 0.15 0.27616 ader 4 sample
./probe cubic 0.17 0.5642 ader 24 sample
./probe cubic 0.42857142857142855 1.2 rk10
```
