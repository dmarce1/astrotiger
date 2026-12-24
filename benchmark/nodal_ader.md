# SIMD nodal HLLC, SSPRK(10,4) and ADER on tilted Sod

**For this shock problem, cubic nodal HLLC with SSPRK(10,4) gives the best tradeoff among the HLLC variants.** At 64² it took 1.020 s, 3.3% longer than cubic modal HLLC. Its density and pressure L1 errors were 54.5% and 56.8% smaller. ADER took 3.053 s. Its small advantage on Lobatto nodes disappeared when we sampled the element interiors.

## Measured accuracy and cost

These are [ten interleaved passes](results/nodal_ader_mrcharlie.csv) on MrCharlie. Each solver ran once in each position. Each used a single worker, the same 45° periodic problem with γ = 5/3, and final time 0.06. We checked exact element means at initialization. The [driver](nodal_comparison.cpp) times evolution only. L1 errors are quadrature weighted against the exact solution on a common 4 × 4 Lobatto grid in each element. The range is the smallest and largest wall time across ten runs. Each Q₃ element has 16 values per field, each P₃ has 10 and each P₂ has six.

| Solver | Cells | Steps | Stages | ρ L1 | p L1 | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|
| Q₃ HLLC ADER | 64² | 112 | 112 | 0.005544 | 0.004232 | 3.053 | 3.037–3.088 |
| Q₃ HLLC RK10 | 64² | 19 | 190 | 0.005590 | 0.004276 | 1.020 | 1.013–1.044 |
| Q₃ HLLC RK3 | 64² | 112 | 336 | 0.005563 | 0.004233 | 1.959 | 1.949–1.999 |
| Q₃ LLF ADER | 64² | 112 | 112 | 0.005745 | 0.004275 | 2.787 | 2.758–2.887 |
| Q₃ LLF RK10 | 64² | 19 | 190 | 0.005857 | 0.004497 | 0.932 | 0.920–0.957 |
| Q₃ LLF RK3 | 64² | 112 | 336 | 0.005853 | 0.004504 | 1.823 | 1.806–1.872 |
| P₃ HLLC RK10 | 64² | 19 | 190 | 0.012286 | 0.009889 | 0.987 | 0.982–0.996 |
| P₂ HLLC RK3 | 64² | 83 | 249 | 0.012676 | 0.010390 | 0.932 | 0.925–1.071 |
| P₃ LLF RK3 | 64² | 110 | 330 | 0.013659 | 0.010837 | 1.734 | 1.724–1.759 |
| P₃ HLLC RK10 | 96² | 28 | 280 | 0.008264 | 0.006588 | 3.577 | 3.564–3.633 |

* With nodal HLLC held fixed, RK10 cut runtime by 47.9% relative to RK3. The corresponding density and pressure errors increased by 0.5% and 1.0%. Changing RK10 from LLF to HLLC increased runtime by 9.4% and reduced errors by 4.6% and 4.9%.
* Nodal HLLC ADER reduced the Lobatto errors by 0.8% and 1.0% relative to nodal HLLC RK10, at 2.99× its cost. It performed 112 flux corrections versus 190. Each ADER step also needed a local space-time solve and four time samples per face, giving 448 time samples per oriented face over the run versus 190 for RK10. The implementation computes both faces of every line, so neighbors repeat the interface calculation in both methods. The timers measure whole solvers.

The last column of the next table samples the pressure **between** the Lobatto nodes. All columns use a common 12 × 12 Gauss rule per element, evaluating the conserved polynomial before recovering pressure. The exact pressure minimum is 0.1.

| Solver | Cells | ρ L1 | p L1 | Minimum p |
|---|---:|---:|---:|---:|
| Q₃ HLLC ADER | 64² | 0.005441 | 0.004394 | 0.08023 |
| Q₃ HLLC RK10 | 64² | 0.005440 | 0.004320 | 0.08888 |
| Q₃ HLLC RK3 | 64² | 0.005402 | 0.004298 | 0.08837 |
| Q₃ LLF ADER | 64² | 0.005678 | 0.004427 | 0.08149 |
| Q₃ LLF RK10 | 64² | 0.005721 | 0.004530 | 0.09033 |
| Q₃ LLF RK3 | 64² | 0.005719 | 0.004552 | 0.08946 |
| P₃ HLLC RK10 | 64² | 0.012167 | 0.009976 | 0.09579 |
| P₂ HLLC RK3 | 64² | 0.012569 | 0.010465 | 0.09218 |
| P₃ LLF RK3 | 64² | 0.013535 | 0.010854 | 0.09007 |
| P₃ HLLC RK10 | 96² | 0.008392 | 0.006708 | 0.09897 |

In the interior, HLLC ADER and HLLC RK10 gave nearly identical density error. ADER had 1.7% more pressure error and a deeper undershoot. All final samples used resolved thermal energy. Across all 100 runs the maximum drift in the domain integrals of density, either momentum or total energy was below 1.02 × 10⁻¹⁶. The modal solver resynchronizes its entropy tracer, so the common drift metric excludes that field. Sampled positivity gives no guarantee between samples.

The [standalone checks](results/nodal_ader_diagnostics_mrcharlie.csv) record the minimum raw pressure before any tracer fallback. At CFL 1/7 the HLLC ADER update reached minima of 0.10857 in density, 0.05248 in raw pressure and 0.24276 in tracer. The minimum low-order FV predictor pressure was 0.08115. Neither ADER flux needed a space-time fallback on this problem. HLLC RK10 reached a minimum stage pressure of 0.06427. The density limiter was active in every run, while no completed run required elementwide positivity rescaling.

For a **fixed full-step CFL** throughout RK10, both fluxes completed at 0.75 and 0.78. At 0.81 HLLC completed in 20 steps and LLF failed at the initial fourth stage. Neither completed at 6/7. This sweep does not establish a CFL bound.

## Time stepping and limiter

The forward Euler CFL is Δt_FE Σₐ maxᵢ(|vᵢ,ₐ| + cᵢ) / h. The solver uses the wave speeds at the beginning of a full step. The last step is shortened to land at the final time.

* **SSPRK(3,3)** uses CFL 1/7 for Q₃ and the P₃ LLF control. Modal P₂ uses 1/5.
* **SSPRK(10,4)** uses ten forward Euler updates of size Δt/6 and the [low-storage convex combinations of Ketcheson, pseudocode 3](https://www.davidketcheson.info/assets/papers/2008_explicit_ssp.pdf#page=15). The nominal full-step CFL is 6/7 for P₃ and Q₃. At that value the initial nodal predictor rejected stage 3 for HLLC and stage 4 for LLF because the pressure was nonpositive. Both nodal runs used **3/7 for the first full step only**, then 6/7. This is an explicit choice in the comparison driver. Modal P₃ started at 6/7. Failed exploratory runs are excluded from the timings. The solver leaves the last accepted state and statistics untouched on rejection.
* **ADER** uses full-step CFL 1/7 from the start. The [element-local predictor](../include/nodal_ader.hpp) uses Lobatto nodes in space and four Gauss nodes in time, following [Dumbser et al., §§2.2–2.3, especially Eq. 14](https://arxiv.org/pdf/1406.7416#page=5). Three Picard sweeps start from the spatial polynomial held constant in time. If any time node in a lane becomes inadmissible, the predictor for that element reverts to its initial spatial polynomial at all times. We average the physical volume fluxes and the Riemann flux evaluated on pairs of traces at each Gauss time. Each neighbor evaluates the same oriented face flux. The CSV counts a single ADER corrector per step under `stages`. That count excludes the predictor sweeps.
* **Subcell correction** is applied once per RK stage or ADER step. HLLC uses the [same Euler flux](../include/euler_state.hpp) as modal DG, including its lane-local HLLE fallback. It acts on element boundaries. The FV reference and DG target share that boundary flux, including its time integral for ADER. The internal FV flux is always LLF on the initial data for the update. Each internal face uses F = Fᴸᴸᶠ + θ(Fᴰᴳ − Fᴸᴸᶠ). The [limiter](../include/nodal_hydro.hpp) uses predicted density bounds on sensor-flagged lines and pairs the positive and negative budgets as in [Pazner, §4.1.3](https://arxiv.org/pdf/2004.08503#page=12). A second factor shared by an element protects density, raw pressure and the tracer at 10% of their local FV prediction. These choices adapt [subcell limiting for DGSEM](https://arxiv.org/abs/2202.00576) to this solver. The ADER variant uses this same correction in place of the separate finite-volume recomputation in Dumbser et al.

At 64² the SIMD solver uses 2.5 MiB per full grid of five fields. RK3 retains three grids (7.5 MiB), RK10 four (10 MiB) and ADER six (15 MiB). These totals exclude per-pack temporaries. ADER reuses one time slice for the result after all neighbor reads finish. RK10 keeps the initial grid for rollback.

## Validation and reproduction

All 26 [tests](../tests/test_nodal_hydro.cpp) passed on MrCharlie with GCC 15 Release, GCC 13 Release and GCC 13 ASan/UBSan. The tests compare a full RK10 update to the modal Butcher tableau, verify stationary contacts and a rejected step, check an exact cubic predictor alongside a lane requiring fallback, and cover conservation on a 9² grid. On the smooth periodic 1D contact with ADER and HLLC at CFL 1/7 the density L1 errors at t = 0.1 were 2.26086 × 10⁻⁶, 1.31381 × 10⁻⁷ and 8.26258 × 10⁻⁹ for 16, 32 and 64 cells. The observed orders were 4.11 and 3.99.

The standalone GCC 13 build warns that the three-node scalar derivative input may be uninitialized. The predictor fills every entry before the sweep, and the warning persists with explicit zero initialization. Separate 1D HLLC ADER runs on 7, 31 and 64 elements agreed with GCC 15 in all printed errors and minima. The comparison above uses four nodes per direction.

Sagan built the benchmark with GCC 13, C++23, `-O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512`, and MrCharlie’s HPX 2.0 dependencies. The unchanged `include/dg` snapshot is from `8c27a6a` (tree `8b980f10`). The comparison used eight doubles per SIMD pack on a Xeon Gold 5118. We discarded a preliminary timing batch after discovering that HPX's `--hpx:bind=none` placed the worker on CPU 0. For the reported runs, `--hpx:print-bind` and a per-thread CPU check confirmed CPU 5. Sibling 29 was left idle.

Build on the development host targeting the execution CPU and matching its HPX dependencies.

```sh
cmake --build build --target nodal_tests nodal_sod nodal_comparison
```

Run the binaries on MrCharlie.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 APEX_DISABLE=1
taskset -c 5 ./nodal_tests
taskset -c 5 ./nodal_comparison --case=ader --repeats=10 --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind
taskset -c 5 ./nodal_sod 4 64 fct_simd_hllc_ader 2 0.06 0.14285714285714285
taskset -c 5 ./nodal_sod 4 64 fct_simd_hllc_rk10 2 0.06 0.14285714285714285 0.07142857142857142
```

`--case=hllc` selects the comparison without ADER. In the standalone driver `fct_simd` uses LLF with RK3. Append `_hllc` to change the surface flux and `_rk10` or `_ader` to change the integrator. The two CFL arguments specify the target and optional first step, both before applying the SSP coefficient.
