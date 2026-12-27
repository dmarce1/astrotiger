# Carbon Sedov blast without the Saha Coulomb correction

Both fluxes reached t = 0.1 with fewer one-sided repairs and lower final
density mismatch. HLLC lost symmetry much later and reached a larger peak.
The step counts matched the fully ionized controls exactly. All six runs
completed without a retry or a full positivity reset. Relative mass and
total energy drift stayed below 10⁻¹⁵.

## Symmetry and positivity

The error is the largest absolute difference between cell-mean densities
under reflection in x or y or exchange of the two axes. Peak uses every
limiter visit, final uses the saved field at t = 0.1.

| Flux | Carbon EOS | Steps | Peak error | Final error | Partial repairs | One-sided | Full resets |
|---|---|---:|---:|---:|---:|---:|---:|
| HLL | Fully ionized | 714 | 0.13552 | 0.09926 | 69,830 | 8,504 | 0 |
| HLL | Saha with Coulomb | 717 | 0.13761 | 0.12523 | 68,567 | 14,275 | 0 |
| HLL | Saha without Coulomb | 714 | 0.12815 | 0.05078 | 66,878 | 6,744 | 0 |
| HLLC | Fully ionized | 862 | 0.04970 | 0.04348 | 64,879 | 991 | 0 |
| HLLC | Saha with Coulomb | 863 | 0.21984 | 0.19164 | 66,394 | 8,496 | 0 |
| HLLC | Saha without Coulomb | 862 | 0.24657 | 0.12091 | 64,493 | 3,913 | 0 |

![Peak symmetry mismatch over time](symmetry.png)

Removing the correction lowered the final error by 59.4% for HLL and
36.9% for HLLC. One-sided repairs fell by 52.8% and 53.9%, respectively,
while total partial repairs fell by only 2.5% and 2.9%.

For HLLC the mismatch at step 5, stage 3 fell from 3.72 × 10⁻⁹ to
1.11 × 10⁻¹⁵. The first step with error above 0.001 shifted from 224
(t = 0.01612) to 495 (t = 0.04948). The peak moved from step 485
(t = 0.04817) to step 784 (t = 0.08892) and rose 12.2%. The final error
was largest across x = 0.5 at cells (31,13) and (32,13) near r = 0.2892.
Axis exchange had much smaller error, 0.00855. HLLC fell back to HLL at
15,745 of 84,738,048 face points (0.0186%), up from 10,629 of 84,836,352.

For HLL the first error above 0.001 shifted from step 80 to 183. The peak
fell 6.9%. The largest final difference occurred across x = 0.5 at cells
(29,48) and (34,48) near r = 0.2608. All indices are zero-based. Times
for stage events use the end of the enclosing step.

## Density profiles

![Mean radial densities and differences](density.png)

| Flux | Carbon EOS | Central bin | Bin near r = 0.15 | Peak bin |
|---|---|---:|---:|---:|
| HLL | Fully ionized | 0.012678 | 0.037101 | 3.05366 |
| HLL | Saha with Coulomb | 0.012646 | 0.036940 | 3.05630 |
| HLL | Saha without Coulomb | 0.012651 | 0.036985 | 3.05612 |
| HLLC | Fully ionized | 0.008423 | 0.039620 | 3.02002 |
| HLLC | Saha with Coulomb | 0.008414 | 0.039195 | 3.01694 |
| HLLC | Saha without Coulomb | 0.008417 | 0.039478 | 3.02295 |

The largest annular mean stayed in 18/64 ≤ r < 19/64 for all six cases.
At 9/64 ≤ r < 10/64, disabling the correction raised the mean by 0.12%
for HLL and 0.72% for HLLC. The mean absolute change across the 45 bins
was 0.000317 and 0.000495, respectively. The largest changes were −0.00368
for HLL one bin inside the peak and +0.00601 for HLLC in the peak bin.
Changing the flux with Coulomb off produced a much larger mean absolute
profile difference of 0.01257. Annular averaging can hide angular errors.

These results isolate sensitivity to removing one EOS contribution in
this benchmark. They do not establish the physical accuracy of either
model or identify the mechanism behind the later HLLC growth.

## How the comparison was made

The [original carbon study](../README.md) used a 64 × 64 periodic mesh,
P2 DG, SSPRK3, the eight-neighbor density bound and a smooth factor for
momentum and energy. This test keeps those settings, including the exact
ε = 10⁻²⋅⁵ = 0.0031622776601683794 and the same positivity search that scales
higher modes. A full reset means the search retained zero of those modes.
A partial repair retained a factor strictly between zero and one. One-sided
repairs count repaired cells for which at least one reflected or transposed
partner was untouched on the same visit.

For the two new trajectories the only source change was to skip the call to
`coulomb` in `evaluateSaha`. This removes the correction from pressure,
specific energy, entropy and their associated derivatives. HELM's built-in
fully ionized correction was already disabled inside the Saha model. The
population solve and ionization energy are unchanged. The [AMReX-Astro
HELM documentation](https://amrex-astro.github.io/Microphysics/docs/dev/eos_implementations.html#helmholtz)
also describes making the correction optional in problematic regimes.

At the earlier HLLC step 5 rejected trial, ρ = 1.0556807828804012 × 10⁻⁴
g cm⁻³ and T = 12,769.298062263177 K, the new Saha object gave
c² = +1.2689153 × 10¹¹ cm² s⁻². The previous value was −2.2340446 × 10⁹.
Both had 0.162667 free electrons per carbon nucleus. This check holds density
and temperature fixed. The new flow follows a different trajectory.

For the actual runs, the ambient code density and pressure remain 1 and
10⁻⁴, with zero velocity, ρ₀ = 10⁻⁴ g cm⁻³ and v₀ = 2 × 10⁸ cm s⁻¹.
The ambient temperature changed from 122,892 K to 117,775 K and the
ambient specific energy from 0.000643508 to 0.000644757 in code units.
The four central cells still received exactly one unit of integrated excess
energy. Conservation is measured against each run's own initial state.

## Reproduction

Use the [original sweep and carbon setup](../README.md#reproduction) with
the completed `ionstudy/` directory and the positive-scaling controls in
`positivity/`. The hydrodynamics are pinned to the original patched
`09669ab` sweep. The EOS is from `28c05ad` and the HELM dependency is
`c5ada4f`. The build uses the original compiler settings and reuses the
unmodified driver and adapter object files. Run the following from the
parent of `ionstudy/` with `repo` pointing to the AstroTiger checkout.

```bash
study="$repo/benchmark/helmholtz_comparison/density_bound/positivity/ionization"
mkdir no_coulomb
cd no_coulomb
bash "$study/no_coulomb/build.sh"
bash "$study/run.sh" carbon_saha hll
bash "$study/run.sh" carbon_saha hllc
python3 "$study/no_coulomb/comparison.py"
python3 "$study/no_coulomb/plots.py"
python3 "$study/no_coulomb/archive.py"
```

The two solvers ran in separate processes with one HPX worker each on
MrCharlie. The original four controls were reread from their archived
fields and logs. The comparison checks their reported summary statistics,
every per-step record and all 45 radial bins. Mean partial factors allow
roundoff in the NumPy reduction. Bitwise trajectory agreement with a
different compiler or CPU is not implied.

- [Summary](summary.csv) contains all six cases, with `full` for fully
  ionized carbon, `saha` for partial ionization with Coulomb and `off` for the
  two new runs.
- [History](steps.csv) records just the new steps. The earlier four are in
  the [parent history](../steps.csv). Each step includes the three stages
  and the final combination.
- [Radial profiles](profiles.csv) give all cell counts and density means.
  [Differences](differences.csv) weight each radial bin equally in the
  profile comparison and each cell equally in the grid comparison. The
  signed difference is the second case minus the first.
