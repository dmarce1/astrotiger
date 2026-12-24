# Mach 20 sphere with piecewise-linear DG

Shock control suppressed grid-aligned density ridges on all four meshes. On 61³ it reduced postshock angular roughness by 18× and peak mirror asymmetry by 12×. It broadened the shock and increased the magnitude of the nose pressure error. Mirror asymmetry also increased on 49³, even with uniform initial density.

![Cell-mean density near r = 1.12 R on four meshes](results/bow_shock_dg_angles.png)

The [49³ follow-up](bow_shock_symmetry.md) traces the asymmetry to corner ordering in this benchmark's limiter and amplification at the normal HLLC pressure threshold. The results below retain the original limiter.

## Results at 16 flow times

Each pair gives original HLLC first and HLLC with shock control second. The mesh, initial perturbations, flow time, timestep and diagnostics match the [first-order finite-volume experiment](bow_shock.md). Within a DG pair only the AstroTiger flux revision changes.

| Cells | Axial density excess | Angular roughness | Standoff / R | Pressure width in cells | Nose pressure error | Peak mirror RMS |
|---|---|---|---|---|---|---|
| 25³ | +19.962% / +0.210% | 0.0204 / 0.00125 | 0.20076 / 0.20780 | 0.94 / 1.55 | −2.70% / −10.36% | 1.33e−5 / 1.43e−7 |
| 37³ | +17.022% / +0.110% | 0.0217 / 0.000691 | 0.20292 / 0.20459 | 0.99 / 1.47 | −1.10% / −7.57% | 3.08e−6 / 1.41e−7 |
| 49³ | +0.008% / +0.073% | 0.0133 / 0.000438 | 0.20254 / 0.20332 | 0.93 / 1.49 | −3.75% / −5.87% | 2.17e−5 / 1.17e−4 |
| 61³ | +0.036% / +0.061% | 0.00522 / 0.000291 | 0.20242 / 0.20256 | 1.28 / 1.47 | −3.69% / −4.64% | 1.51e−3 / 1.27e−4 |

**Grid-aligned structure.** At the radius nearest 1.12 R, compare the axial density to the mean of its four immediate angular neighbors. The 25³ and 37³ cuts show an isolated spike with original HLLC. On 49³ its axial excess is only +0.008%, yet high-density ridges follow both grid directions. A second diagnostic measures the RMS of centered angular second differences, divided by four times the RMS density, over the 15° cone out to 1.14 R. This measure responds to symmetric striping and to smooth curvature. Shock control reduced it by 16.3×, 31.4×, 30.3× and 18.0× on the four meshes in order.

**Symmetry.** The relative mirror RMS compares each density with its two transverse reflections in the central 15° cone through r = 1.35 R. Peaks use samples every 0.25 flow times after initialization. On 49³, the controlled run reached 1.17 × 10⁻⁴ at t = 13 and ended at 7.03 × 10⁻⁵. Original HLLC ended at 1.55 × 10⁻⁷. In the controlled run the layers at 1.191 R and 1.217 R, bracketing the axial pressure midpoint, accounted for 99.992% of the final squared mirror difference. Inside 1.14 R the final relative RMS was 1.52 × 10⁻⁷ and 5.17 × 10⁻⁷ respectively. The data locate the asymmetry but do not identify its cause.

On 61³ the peak mirror RMS fell from 1.51 × 10⁻³ at t = 9 to 1.27 × 10⁻⁴ at t = 2.75. The final values were 2.07 × 10⁻⁴ and 2.56 × 10⁻⁵. The original flux had a +11.74% axial spike in the [first-order 61³ run](bow_shock.md). With DG the axial excess was only +0.036%, but the density map still shows alternating bands away from the axis. The controlled 61³ pressure rise narrowed from 1.67 cells in finite volume to 1.47 cells in DG. These comparisons hold the mesh fixed. DG stores four coefficients per field and uses two stages per step.

**Pressure and shock location.** We compute pressure from the conserved cell means. The first axial cell serves as a wall proxy, compared with the [normal shock and isentropic stagnation value](https://www.grc.nasa.gov/www/k-12/airplane/normal.html) p₀ = 0.88198028. Standoff and width use the outermost 50% and 10–90% crossings between p∞ = 0.0015 and p₂ = 0.749625, linearly interpolated between cell centers. They do not measure a subcell trace. On 61³ the standoff varied by 0.000052 R and 0.000020 R respectively over the last four flow times. The shock thickness increased by 0.185 cells with control. The first-cell pressure fell from 0.84943 to 0.84107.

![Finest-grid central density cuts and mirror histories](results/bow_shock_dg.png)

## Controls

- **No perturbation, 49³.** Both runs began with zero mirror mismatch. The final roughness values were 0.0133 and 0.000438. The controlled run again peaked at 1.17 × 10⁻⁴ at t = 13 and finished at 7.03 × 10⁻⁵. The imposed disturbance is unnecessary for this asymmetry to develop.
- **Half timestep, 25³.** Halving Δt changed the original axial excess from +19.96% to +14.18% and moved its pressure midpoint from 0.20076 R to 0.19632 R. The controlled excess changed from +0.210% to +0.207%, with both midpoints at 0.20780 R. Treat the magnitude of the original spike as timestep dependent.
- **Uniform flow and smooth advection.** Replace the boundaries by the exact exterior state and use ρ = 1 + A sin(2π(x+t)), velocity (−1, 0, 0) and constant pressure. At A = 0 on 11³ the largest absolute error over all conserved fields at the volume quadrature points was 4.56 × 10⁻¹⁵ or less. At A = 0.05 both fluxes gave the same volume-weighted mean absolute density errors to the precision shown at t = 0.25.

| Limiting | 9³ | 17³ | 33³ | Observed orders |
|---|---:|---:|---:|---:|
| Positivity rescaling only | 0.0044043 | 0.0012013 | 0.00030555 | 2.04, 2.06 |
| Minmod and positivity rescaling | 0.014624 | 0.0064607 | 0.0023821 | 1.28, 1.50 |

The underlying DG discretization is second order on this smooth test. Applying the bow-shock slope limiter at every stage lowers the observed order. No order of convergence is inferred for the discontinuous solution.

## Method and scope

The [standalone driver](bow_shock_dg.cpp) uses the production Euler state and HLLC solver from [0927edc](https://github.com/dmarce1/astrotiger/commit/0927edc8879890a4f80f6f533a20b0e5edd77cc0) and [b0ca724](https://github.com/dmarce1/astrotiger/commit/b0ca724b7d545c4c4c92f6c70137dd36c60d0416). The original already has Einfeldt bounds and an invalid-star fallback. The newer version adds normal shock control and transverse flags. The body-fitted DG operator and boundaries are specific to the benchmark. This experiment does not exercise the application's periodic nodal or ADER drivers.

- Set R = U∞ = ρ∞ = 1 and γ = 5/3. Start with velocity (−1, 0, 0), zero slopes and a density disturbance of at most 10⁻⁶ from MT19937 seed 12345. Use the same physical vertices as in the finite-volume runs on [−60°, 60°]² × [1, 2.25]. The wall reflects the normal velocity. The outer boundary supplies freestream and the four sides use extrapolation. There are no symmetry planes or wake.
- Each cell carries four modal coefficients per conserved field, a volume mean and three linear terms in centered reference coordinates. The trilinear map is **x** = r **q**(ξ, η), with **q** the bilinear interpolant of the four unit directions. Its Jacobian separates into radial and angular factors. The mass inverse uses the centered angular covariance and the analytic radial variance. The weak residual uses 2³ volume and 2² face Gauss points, with one shared numerical flux per face point.
- Advance with SSPRK2 and Δt = 1/(4N). The new flux recomputes transverse flags from cell means at each stage, with local normal velocities on the logical grid and the same flag at all four face points. Normal shock control uses the pointwise traces.
- At each stage, limit each conserved slope by minmod with half the two neighboring mean differences, following [Schaal et al., §3.1, Eqs. 33–34](https://arxiv.org/pdf/1506.06140#page=5) with β = 0.5. A missing neighbor sets that directional slope to zero. Following the mean-preserving scaling approach of [Zhang and Shu](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf), shrink all slopes together if necessary to keep density and the auxiliary tracer positive and e/E above 0.001 at all eight corners. The admissible set is convex and the reference polynomial is affine. Cell means are checked independently after each stage.
- Across all twelve shock runs, the smallest cell-mean thermal fraction was 0.002765 to four significant digits. Relative mass and energy balance errors including the boundary fluxes stayed below 1.3 × 10⁻¹³ and 6.8 × 10⁻¹⁴ at the sample times. Positivity rescaling affected 0.82–1.61% of cell stages per run, in addition to minmod. The histories record the cumulative count of rescaled cell stages and the ratio of the density slope vector RMS to the density mean RMS in the nose cone. The t = 0 standoff and minimum thermal fraction are placeholders.

## Reproduction

From the repository root, use GCC with C++23 and OpenMP, NumPy, Matplotlib, and a separate scratch directory for DG. Set the thread count to the available allocation.

```sh
OMP_NUM_THREADS=1 python3 benchmark/bow_shock.py --dg /tmp/astrotiger_bow_dg_run
```

Use `--only old` and `--only new` to build and run separately, then `--only analysis` to regenerate the figures and tables. Pass `--output DIR` to change their destination. Fields are native double-precision cell means indexed by [α, β, r, field], ordered (ρu, ρv, ρw, ρ, E, τ). The 61³ pair used GCC 13.3 on MrCharlie and the other pairs used GCC 15.2 on Sagan. Each pair used the same build flags and hardware for both fluxes. Thread reductions can change the last bits of the balance diagnostics.

[Summary CSV](results/bow_shock_dg.csv) · [Histories](results/bow_shock_dg_history.csv) · [Smooth tests](results/bow_shock_dg_checks.csv) · [Runner](bow_shock.py)
