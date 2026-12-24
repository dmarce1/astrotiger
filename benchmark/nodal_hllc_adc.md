# HLLC-ADC on tilted Sod and planar shocks

A quarter-power ADC variant with wider normal wave speeds restored SSPRK positivity at all 19 widths and passed the stationary shock test. Its ADER errors stayed 11.6% higher in density and 19.4% higher in pressure than the original unprotected HLLC. The current switch remains the default.

The standard ADC exponent of 3 missed all three targets on MrCharlie. The 64² ADER density and pressure errors rose by 1.63% and 4.43% relative to the current shock switch. SSPRK(10,4) rejected the same four widths. Mach 7 passed the stationary shock test, but Mach 20 failed in both directions.

## Method

[Simon and Mandal, Section 6.3, Figure 12 and equations 49–50](https://arxiv.org/pdf/1803.04954#page=21) use the smallest symmetric pressure ratio on four transverse pairs touching the face. Write that minimum as r and set ω = r^α. For mass and cross momentum alone, the numerical flux is

    F = F_HLLE + ω (F_HLLC − F_HLLE).

For a y face the two entries are ρv and ρuv. The normal momentum, energy and AstroTiger entropy tracer retain their HLLC fluxes. The existing invalid-star fallback still uses HLLE for all fields. The [sensor](../include/hllc_adc.hpp) uses the pressure of each element's conservative mean. The two neighbors share the same face weight. It is recomputed at each RK stage and held fixed across both substeps of an ADER step. No transverse compression test gates the continuous ratio.

The [driver](nodal_bounds_cfl.cpp) offers three settings with the same cubic density bounds.

- `cubic` uses the production binary switch and its normal wave-speed widening.
- `cubic_adc` uses the paper's α = 3 with the original Einfeldt bounds.
- `cubic_adc_wide` is a local variant with α = ¼. For a compressing Riemann pair with pressure ratio above 2, the outer bounds include both acoustic cones. The contact remains active for valid star states. The stationary test and the moving shock check both use this same flux.

The [wave-speed study by Simon and Mandal](https://arxiv.org/abs/1803.04922) motivates testing signal speeds separately. Our widening reuses AstroTiger's existing compression rule. The paper's HLLC-SWM method changes the diffusive contribution separately.

## Tilted Sod on MrCharlie

The periodic 45° Sod tube uses γ = 5/3, Q3 Lobatto elements, SIMD HLLC surface fluxes, LLF interior subcell fluxes and a final time of 0.06. ADER uses CFL 0.28 with flux correction at each of two FV substeps. SSPRK uses full-step CFL 3/7 for startup and 1.2 thereafter, with Euler substeps at one sixth of that CFL. The last step is shortened. There are no retries.

Errors are integrated against the exact solution at 12 × 12 Gauss points per element, with an independent 24 × 24 check at the end. The target is the plain HLLC result without either carbuncle mitigation. The control here disables both at the same source revision. It agrees with the [earlier reference](results/nodal_rk_profile_prior_sweep_mrcharlie.csv) to the displayed precision.

| ADER 64² | Density L¹ | Pressure L¹ | Density L¹, 24² rule | Pressure L¹, 24² rule | Steps | Predictor fallbacks |
|---|---:|---:|---:|---:|---:|---:|
| Plain HLLC | 0.00458775 | 0.00340339 | 0.00461124 | 0.00342673 | 58 | 2,048 |
| Current switch | 0.00513172 | 0.00397492 | 0.00515445 | 0.00401075 | 59 | 2,048 |
| ADC, α = 3 | 0.00521550 | 0.00415089 | 0.00523800 | 0.00418553 | 59 | 1,536 |
| ADC, α = ¼ with widening | 0.00511915 | 0.00406458 | 0.00514112 | 0.00409349 | 57 | 896 |
| ADC, α = ½ with widening | 0.00514356 | 0.00407474 | 0.00516995 | 0.00410533 | 57 | 512 |

On this diagonal discontinuity a jump across an element face also lies in the transverse stencil of other faces. Even a 2:1 pressure ratio leaves only 1/8 of the HLLC correction in the two controlled entries at α = 3. At α = ¼ it leaves about 84%. The ADC switch can affect weak gradients and expansions that the binary compression test skips. Reducing the predictor fallback count alone did not recover the original accuracy.

## SSPRK and shock results

The [mesh sweep](results/nodal_hllc_adc_sod_mrcharlie.csv) includes every width from 64 through 80, plus 83 and 88. With the current switch or α = 3 ADC, widths **65, 69, 73 and 77** rejected the low-order FV pressure predictor at stage 5 of step 2, before that stage's antidiffusive correction. Both methods completed the other 15 widths. Plain HLLC and all five widened variants tested over the whole sweep (α = 0.01, 0.05, 0.1, ¼, ½) completed all 19 widths. Across those 19 runs at α = ¼, the smallest FV pressure was 0.056095, the smallest corrected stage pressure was 0.040330 and the smallest post-step Gauss pressure was 0.079005.

The maximum absolute drift in a conserved integral was below 7 × 10⁻¹⁶. Successful runs checked density, raw thermal pressure and entropy tracer at the solver stages and 12 × 12 interior Gauss points after each full step. The 24 × 24 final sample also had positive pressure. These checks exclude the initial discontinuous reconstruction and cannot guarantee positivity between sample points or on other grids.

The [stationary regression](../tests/test_subgrid.cpp) uses a 12² first-order mesh, Mach 7 and 20 shocks, both axes, alternating density perturbations of ±10⁻⁷ and 1,200 steps at Δt/Δx = 0.2. It checks the states on both sides and requires every interior row to agree with row zero within 10⁻⁹ in density. The [supplementary moving shock](../README.md#carbuncle-control) uses 128² first-order cells and reports the absolute difference in p/ρ^γ between two adjacent rows in the initial shock column at t = 0.4. This is a separate diagnostic without an acceptance threshold.

| Flux | Mach 7 max Δρ | Mach 20 max Δρ | Moving shock max Δ(p/ρ^γ) |
|---|---:|---:|---:|
| Current switch | 1.11 × 10⁻¹⁴ | 4.44 × 10⁻¹⁵ | 7.63 × 10⁻⁷ |
| ADC, α = 3 | 7.99 × 10⁻¹⁵ | **1.50 × 10⁻⁴** | 1.50 × 10⁻⁷ |
| ADC, α = 3 with widening | 4.00 × 10⁻¹⁵ | 6.22 × 10⁻¹⁵ | 1.44 × 10⁻⁷ |
| ADC, α = ½ with widening | 6.22 × 10⁻¹⁵ | 8.88 × 10⁻¹⁵ | 1.87 × 10⁻⁷ |
| ADC, α = ¼ with widening | 5.33 × 10⁻¹⁵ | 5.33 × 10⁻¹⁵ | 7.98 × 10⁻⁸ |
| ADC, α = 0.01 with widening | 5.31 × 10⁻¹⁰ | 1.95 × 10⁻¹⁰ | **0.470** |

## What the controls show

- With α = 3, restoring the normal wave-speed bounds alone fixes Mach 20. It still fails at 65² with SSPRK. With α = ½ and the original speeds, 65² succeeds but Mach 20 fails. This separates the two effects on these cases.
- The [38 combinations](results/nodal_hllc_adc_controls_mrcharlie.csv) vary the exponent and the maximum symmetric pressure ratio for normal widening. The column `normal_ratio` is zero with widening off, or ½, ¼, ⅛ or 1/16 for compressions with pressure jumps strictly above factors 2, 4, 8 or 16. Zero exponent is the no-ADC control. No combination that passed the stationary test recovered both plain-HLLC ADER errors.
- With widening at a factor of two, α = 0.01 came closest on ADER among the stationary passes. It missed plain HLLC by 3.24% in density and 3.90% in pressure and had large moving-shock errors. The [two-axis measurements](results/nodal_hllc_adc_shocks_mrcharlie.csv) show the cost of reducing the exponent on that problem.
- I selected α = ¼ for the opt-in widened preset. Among the widened runs with positive SSPRK and moving-shock errors at least as small as the current switch, it had the lowest ADER errors. The minimum FV pressure across the 19 widths was also higher than at α = ½ (0.0561 versus 0.0127). This selection used the same test data and does not establish robustness on other problems.

## Reproduction

The base was `eea8f93` on `nodal`. Builds used GCC 13 on Sagan with C++23, `-O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512` for the accuracy runs. Numerical checks ran on MrCharlie CPUs 8–11. The final stationary and moving shock checks used standalone first-order HyperSubgrid drivers linked against MrCharlie's MPI-only HPX 2.0.0 installation. The stationary driver also ran the paper-weight control and recorded both axes even on failure. The full HPX test suite was outside this comparison. All 44 nodal tests passed with floating-point contraction disabled.

```sh
for flux in cubic cubic_adc cubic_adc_wide
do
    ./nodal_bounds_cfl "$flux" 0.28 0.28 ader_each 2 --cells=64 sample24
    for n in $(seq 64 80) 83 88
    do
        ./nodal_bounds_cfl "$flux" 0.42857142857142855 1.2 rk10 1 --cells="$n" sample24
    done
done
```

The `plain` and `adc_wide_*` rows come from a separate parameter sweep using the same flux equations. The production default stays unchanged. To instantiate other positive exponents with the factor-of-two widening, change the power parameter in the driver's `HllcAdc<double, std::ratio<1, 4>, true>` specialization. For example, `std::ratio<1, 2>` selects α = ½.
