# Nodal HLLC SSPRK(10,4) on tilted Sod

**For this tilted Sod run I would take a first step at CFL 3/7, then 1.20.** This took 14 steps and 0.752 s on MrCharlie. At the same settings cubic modal DG took 0.747 s. Nodal DG gave 50.2% less density error and 52.6% less pressure error. The highest successful target, 1.5182 after one step at 0.553, ran in 0.628 s but depended sensitively on both CFLs.

## Observed CFL limits

The [3,512-trial sweep](results/nodal_rk10_cfl_sweep_mrcharlie.csv) used the existing [SIMD nodal solver](../include/nodal_simd.hpp) with its [a posteriori subcell correction](../include/nodal_hydro.hpp). All CFLs below refer to the **full step** C = Δt Σₐ maxᵢ(|vᵢ,ₐ| + cᵢ) / h. SSPRK(10,4) applies ten forward Euler updates of size Δt/6. The arrow separates the first full step from the target for subsequent steps, with the last step shortened to reach t = 0.06. The nodal driver stops at the first inadmissible stage and never retries.

| Start | Highest sampled target that finished | Steps | Min FV predictor p | Min stage p | Nearby failure |
|---|---:|---:|---:|---:|---|
| Fixed from t = 0 | 0.8269128 | 19 | 1.90 × 10⁻⁸ | 0.02963 | 0.8269129 failed in stage 3 of the first step |
| Previous 3/7 start | 1.400917 | 13 | 4.64 × 10⁻⁵ | 0.05258 | 1.400918 failed after 4 steps |
| First step 0.553 | 1.5182 | 12 | 0.0008193 | 0.05962 | 1.5183 failed after 6 steps |

The startup matters because wave speeds for the whole step are computed at the beginning of the step. For fixed CFL the observed first failure occurred before the subcell correction could act on that stage. With a shorter first step the later failures were nonmonotonic. For example, with a 3/7 start all sampled targets from 1.20 through 1.316 passed, 1.317 failed, and 1.32 passed. Starting at 0.553, targets 1.5180 and 1.5183 failed around the passes at 1.5181 and 1.5182. The sweep sampled selected intervals densely near changes in outcome. Its maxima are empirical and specific to this initial condition, mesh, implementation and end time.

The sweep completed 402 trials. Of the rejected trials, 2,746 stopped on nonpositive pressure, 344 on tracer and 20 on density in the FV predictor. Across the successful runs maximum absolute drift in any conserved integral was below 2.23 × 10⁻¹⁶. A [GCC 15 check of 15 schedules](results/nodal_rk10_cfl_gcc15_mrcharlie.csv) reproduced 14 of the GCC 13 pass/fail decisions, including all three maxima. At 0.70 → 1.42 GCC 13 completed and GCC 15 failed in stage 2 of step 5.

## Accuracy and speed on MrCharlie

The [comparison](nodal_comparison.cpp) used the same periodic 45° Sod problem, γ = 5/3, 64² elements, and initial element means checked against exact cut fractions. All variants use HLLC at element faces. Nodal Q₃ uses 16 values per field per element and LLF for the low-order internal subcell flux. Modal P₃ uses 10 coefficients and the production characteristic moment limiter. Both cubic solvers use SSPRK(10,4). The production P₂ run with six coefficients and SSPRK(3,3) is included for context.

Reported seconds are medians and ranges for evolution only from [12 interleaved passes](results/nodal_rk10_cfl_timing_mrcharlie.csv). Each case occupied each position once. The production modal runs use the unchanged `advanceHydro` path. The additional matched-CFL modal cases scale `beginStep()` to the requested CFL and call the same ten `subStep` updates and `endStep` without retries. Both solvers use their own wave-speed estimates, so the same CFL can give different step counts. No production timestep rule was changed.

The first pair of errors uses a common 4 × 4 Lobatto rule in each cell. The second pair samples the reconstructed interiors using a common 12 × 12 Gauss rule. All are absolute quadrature-weighted L1 errors against the analytic solution.

| Solver | Full CFL | Steps | Lobatto ρ | Lobatto p | Gauss ρ | Gauss p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Modal P₂ RK3 | 1/5 | 83 | 0.012676 | 0.010390 | 0.012569 | 0.010465 | 0.947 | 0.935–1.090 |
| Modal P₃ | 6/7 | 19 | 0.012286 | 0.009889 | 0.012167 | 0.009976 | 1.012 | 0.994–1.037 |
| Nodal Q₃ | 3/7 → 6/7 | 19 | 0.005590 | 0.004276 | 0.005440 | 0.004320 | 1.024 | 1.005–1.081 |
| Nodal Q₃ | 0.8269128 | 19 | 0.005686 | 0.004362 | 0.005517 | 0.004426 | 1.027 | 1.013–1.041 |
| Nodal Q₃ | 3/7 → 1.00 | 17 | 0.005625 | 0.004250 | 0.005468 | 0.004354 | 0.913 | 0.891–0.937 |
| Nodal Q₃ | 3/7 → 1.20 | 14 | 0.006065 | 0.004637 | 0.005903 | 0.004678 | 0.752 | 0.726–0.785 |
| Modal P₃ | 3/7 → 1.20 | 14 | 0.012184 | 0.009782 | 0.012079 | 0.009872 | 0.747 | 0.729–0.786 |
| Nodal Q₃ | 3/7 → 1.30 | 14 | 0.006672 | 0.005038 | 0.006422 | 0.004939 | 0.747 | 0.722–0.807 |
| Modal P₃ | 3/7 → 1.30 | 13 | 0.012297 | 0.009854 | 0.012198 | 0.009956 | 0.694 | 0.671–0.723 |
| Nodal Q₃ | 3/7 → 1.400917 | 13 | 0.007237 | 0.005046 | 0.007019 | 0.005007 | 0.690 | 0.676–0.713 |
| Nodal Q₃ | 0.553 → 1.5182 | 12 | 0.008382 | 0.005256 | 0.008222 | 0.005222 | 0.628 | 0.614–0.671 |
| Modal P₃ | 0.553 → 1.5182 | 12 | 0.012220 | 0.009746 | 0.012126 | 0.009859 | 0.643 | 0.635–0.695 |

* Against production cubic modal DG at 6/7, nodal 3/7 → 1.20 reduced median time by 25.7%, density error by 50.6% and pressure error by 53.1%. Against the previous nodal 3/7 → 6/7 run, it traded an 8.5% increase in density error and an 8.4% increase in pressure error for 26.6% less time. Increasing the target to 1.30 still took 14 steps and increased both errors again.
* At 0.553 → 1.5182 both cubic methods took 12 steps. Nodal DG had 31.4% lower density error and 46.1% lower pressure error, with a 2.3% lower median runtime. The timing ranges overlapped. Most of the speedup over production modal DG came from allowing a larger step. Modal DG at this setting had less final pressure undershoot between nodes, with a sampled minimum of 0.09951 versus 0.09045.
* The 3/7 → 1.00 setting preserved nearly the baseline nodal accuracy in 17 steps. All quoted error changes use the Lobatto rule. The interior Gauss errors also favored nodal DG in every matched comparison.

## Positivity checks

Every successful nodal trial passed strict checks of density, raw thermal pressure and entropy tracer for every FV reference, corrected forward Euler update and RK stage. Raw pressure is (γ−1)(E−|m|²/(2ρ)) before entropy fallback. The stage minima below include the blended stages. The two pre-blend forward Euler updates at stages 5 and 10 are checked separately and excluded from those minima.

The [offline sampler](nodal_ader_samples.cpp) independently checked the reconstructed conserved variables at 12 × 12 Gauss points per element at initialization and after every accepted full step for [ten nodal schedules](results/nodal_rk10_cfl_samples_mrcharlie.csv). Every sampled density, pressure and tracer was positive. The initial minimum Gauss pressure was 0.04891. The table reports minima after initialization. The exact pressure minimum is 0.1. No final diagnostic point in the timed runs needed entropy fallback. Sampling cannot establish pointwise positivity throughout a space-time element.

| Nodal CFL | Min FV p | Min stage ρ | Min stage p | Min stage τ | Min Gauss p | Final min Gauss p |
|---|---:|---:|---:|---:|---:|---:|
| 3/7 → 6/7 | 0.083434 | 0.11739 | 0.06427 | 0.25998 | 0.07702 | 0.08888 |
| 0.8269128 | 1.8996e-8 | 0.09042 | 0.02963 | 0.22909 | 0.07657 | 0.08839 |
| 3/7 → 1.00 | 0.083434 | 0.11540 | 0.06117 | 0.25998 | 0.08183 | 0.08788 |
| 3/7 → 1.20 | 0.081725 | 0.11171 | 0.01945 | 0.25998 | 0.08466 | 0.09120 |
| 3/7 → 1.30 | 0.079339 | 0.10755 | 0.06801 | 0.25998 | 0.08466 | 0.09470 |
| 3/7 → 1.400917 | 0.000046377 | 0.11088 | 0.05258 | 0.25998 | 0.08466 | 0.09151 |
| 0.553 → 1.5182 | 0.00081933 | 0.10533 | 0.05962 | 0.26979 | 0.07976 | 0.09045 |

## Reproduction

Sagan built the binaries using GCC 13, C++23, `-O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512` and the [existing HPX 2.0 and modal DG dependencies](nodal_comparison.md#reproduction). The standalone sweep binary matched the local rebuild byte for byte. The solver source was `2b7dad4`, with the unchanged `include/dg` tree `8b980f10`. The GCC 15 cross-check used the previous CMake Release configuration. Only the comparison driver and the experiment records changed.

Run on MrCharlie after building the three targets locally for that CPU. The comparison executable reported eight native double lanes. Both HPX and the OS verified that its single worker ran on CPU 5 of a Xeon Gold 5118, leaving sibling 29 idle. Only the untimed CFL probes used parallel jobs.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 APEX_DISABLE=1
taskset -c 5 ./nodal_comparison --case=rk10_cfl --repeats=12 --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind
taskset -c 5 ./nodal_sod 4 64 fct_simd_hllc_rk10 2 0.06 0.19999999999999998 0.07142857142857142
taskset -c 5 ./nodal_ader_samples rk10 0.19999999999999998 0.07142857142857142
```

The last two commands run 3/7 → 1.20. The standalone drivers take **target then first step**, both divided by six. For any row in the sweep CSV, parse each full CFL as double, divide by six and pass the round-trip decimal representation. Failed rows record the number of accepted steps, the last accepted time as printed and the rejected stage.
