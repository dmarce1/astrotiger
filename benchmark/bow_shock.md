# Mach 20 bow shock on a spherical forebody

On the 61³ mesh, original HLLC produced a narrow, nearly symmetric density spike along the stagnation streamline. At r = 1.113 R the axial density exceeded its neighbors by 11.74%. The switch suppressed the spike, leaving an axial density 0.063% below its neighbors. It also widened the pressure rise by 0.23 radial cells and moved its midpoint 0.0072 sphere radii farther upstream.

![Central density slice, symmetry history and postshock density on the 61 cubed mesh](results/bow_shock.png)

See the [piecewise-linear DG comparison](bow_shock_dg.md) for the same meshes and HLLC revisions with SSPRK2.

## What changed

The [driver](bow_shock.cpp) uses the Euler state and Riemann solver from [0927edc](https://github.com/dmarce1/astrotiger/commit/0927edc8879890a4f80f6f533a20b0e5edd77cc0) or [b0ca724](https://github.com/dmarce1/astrotiger/commit/b0ca724b7d545c4c4c92f6c70137dd36c60d0416). The first revision is the first parent of the carbuncle merge. It already includes the Einfeldt bounds and invalid-star fallback. The second adds normal shock control and the transverse flags. No production code was changed for this experiment.

The geometry, first-order finite-volume update, boundary conditions and diagnostics are specific to this benchmark. It exercises the actual 3D scalar fluxes and shock detector independently of the periodic DG drivers. [Simon and Mandal, §9.6 and Figs. 24–25](https://arxiv.org/pdf/1803.04954#page=31) used first-order Mach 20 flow over a cylinder. This experiment uses a sphere and AstroTiger's γ = 5/3. [An example of 3D body-fitted spherical geometry, §5.5](https://link.springer.com/article/10.1007/s00193-026-01297-x) uses a multiblock hemisphere. Here one enlarged angular patch covers the nose, with no imposed symmetry planes.

## Results after 16 flow times

Each pair below lists original HLLC first and shock control second. The main sweep starts from the same seeded initial density field on each mesh for both fluxes.

| Cells | Nose standoff / R | Pressure width in cells | Nose pressure error | Peak mirror difference | Axis density excess |
|---|---|---|---|---|---|
| 25³ | 0.2392 / 0.2375 | 1.55 / 1.98 | −4.94% / −6.34% | 1.57e−7 / 1.20e−7 | −0.006% / +0.155% |
| 37³ | 0.2266 / 0.2257 | 1.60 / 1.77 | −3.63% / −4.53% | 6.14e−7 / 9.50e−8 | +0.024% / +0.091% |
| 49³ | 0.2147 / 0.2190 | 1.62 / 1.71 | −0.64% / −3.44% | 4.40e−5 / 8.75e−8 | +3.289% / +0.064% |
| 61³ | 0.2078 / 0.2150 | 1.44 / 1.67 | +4.49% / −2.70% | 5.14e−5 / 7.68e−8 | +11.735% / −0.063% |

**Control without the seed.** Repeating 49³ with perfectly uniform initial density gave axis excesses of +3.289% and +0.064%, the same to the precision shown. The spike therefore does not require an imposed disturbance on that mesh.

**Density on the axis.** In the angular cut nearest r = 1.12 R, compare the central density with the mean of its four nearest angular neighbors. A smooth axisymmetric flow can have a small nonzero difference from curvature. The isolated spike in the original solution grows sharply on the two finer grids. On 61³, the relative RMS of angular second differences in the inner postshock layer also dropped by a factor of 15.5. On 25³ and 37³ this measure was slightly higher with shock control. It includes smooth curvature.

**Symmetry.** For each of the two transverse reflections, difference the densities at corresponding cells. Divide the RMS of these differences by the RMS density. The sample covers the central 15° cone from the wall through r = 1.35 R. Peak values use samples at intervals of 0.25 flow times, excluding the initial state. The zero standoff and unit minimum thermal fraction at t = 0 are placeholders before the first step. On 61³ the starting value was 7.77 × 10⁻⁷ for both runs. A symmetric spike can survive even as the mirror difference decays.

**Pressure.** Use the first cell on the axis as a proxy for the wall. For the [normal shock followed by isentropic deceleration](https://www.grc.nasa.gov/www/k-12/airplane/normal.html), p₂ = 0.749625 and M₂² = 403/1999, giving p₀ = p₂ [1 + (γ−1) M₂²/2]^(γ/(γ−1)) = 0.88198028. The signed pressure error compares that cell with p₀. The original flux was closer on the first three grids and overshot on the finest. Standoff and width use linear interpolation of the outermost 50% and 10–90% crossings of the jump from p∞ to p₂. On the finest mesh, standoff varied by 0.00013 R and 0.00047 R respectively over the last four flow times. These are finite-time measurements.

## Experiment

- Set R = ρ∞ = U∞ = 1, p∞ = 0.0015, and velocity (−1, 0, 0). Perturb only initial density by up to 10⁻⁶ using MT19937 seed 12345. Hold inlet density fixed.
- Map uniform coordinates (α, β, r) to r times the unit vector along (1, tan α, tan β), with both angles in [−60°, 60°] and r in [1, 2.25]. Use a reflecting slip wall at the sphere, freestream outside the outer radius, and extrapolation on the four lateral boundaries. This covers the bow shock near the nose and excludes the wake.
- Rotate momentum to each face normal, solve, and rotate the momentum flux back. Accumulate each shared face once with opposite signs. The new flux uses the existing `TransverseShocks<3>` in logical coordinates with cell-local normal velocities. One layer of copied pressures separates physical cells from the detector's periodic wrap.
- Take 64 N forward Euler steps with Δt = 1/(4 N) for each N³ mesh. Advect the tracer with the other fields. All steps stayed above the dual-energy pressure threshold, with min(e/E) > 0.00447. The maximum sampled mass and total energy balance errors including boundary fluxes were below 7 × 10⁻¹⁴ relative to their respective initial totals.
- The angular roughness statistic in the CSV is the RMS centered second difference of density over both angular directions divided by four times the RMS density, for r ≤ 1.14 R within 15° of the nose. The factor of four gives unit response to an alternating mode. The results apply to this first-order test. The four meshes do not establish a converged standoff distance.

## Reproduction

From the repository root with GCC 15, NumPy, Matplotlib, and the two Git revisions available, run

```sh
python3 benchmark/bow_shock.py /tmp/astrotiger_bow_run
```

The script extracts both header trees, compiles the same source twice, and writes native double precision fields and traces under the supplied directory. The final array order is [α, β, r, field] with fields (ρu, ρv, ρw, ρ, E, τ). Use `--only old`, `--only new` and then `--only analysis` to split the work. Pass `--output DIR` to direct the reports elsewhere.

[Summary data](results/bow_shock.csv) · [Sampled histories](results/bow_shock_history.csv) · [Reproduction script](bow_shock.py)
