# Nine gray radiation benchmarks

Append `_m1`, `_m2` or `_m3` to each name. Omitting the suffix selects M1.
Single and double illumination are separate runs of R4. Use separate output
directories for different resolutions or modes of the same problem. The final
profile is named after the canonical problem, including its suffix.

```sh
for order in m1 m2 m3; do
    ./build/astrotiger --run.problem=emitting_sphere_${order} --run.mode=opaque
    ./build/astrotiger --run.problem=su_olson_${order} --grid.cellsPerAxis=480
    ./build/astrotiger --run.problem=crossing_beams_${order} --grid.cellsPerAxis=64
done
```

| Case | Problem | Default mesh | End time | Boundary data |
| --- | --- | ---: | ---: | --- |
| R1 | `emitting_sphere` | 64 shells | 4 | regular center, vacuum exterior |
| R2 | `su_olson` | 240 | 10 | two reflecting ends |
| R3 | `crossing_beams` | 32 × 128 | 6 | bottom apertures, periodic sides, open top |
| R4 | `single_shadow`, `double_shadow` | 48 × 29 | 1.2 | left illumination, open right, transverse beam data |
| R5 | `line_source` | 16² | 1 | vacuum |
| R6 | `advected_pulse` | 128 | 4.8 × 10⁻⁵ s | periodic |
| R7 | `pressure_tube` | 128 | 3.177 × 10⁻⁶ s | fixed material and radiation at both ends |
| R8 | `radiative_acoustic` | 64 | 7.5 | periodic |
| R9 | `dusty_shell` | 96 shells | 0.125 | regular center, outward gas, vacuum radiation |

## Numerics and output

Use `--grid.cellsPerAxis=N` with N ≥ 4. R1 requires even N. R3 has 4N
rows and R4 has round(0.6N) rows. The tests use uniform first-order finite
volumes (`--grid.order=1`) and the same gray closures as the existing suite.
No adaptive mesh or restart is required. Set `--output.enabled=false` for
diagnostics only. Choose a shorter `--run.finalTime` for a quick check,
especially for R6 where a full-speed light crossing is very short.

* [Slabs and spheres](../src/literature_radiation.cpp) use the [Ensman
  fluxes](../src/benchmark_slab.hpp). The gas uses HLLC with γ = 5/3.
  Radial momentum and higher radiation moments include the spherical
  geometry terms. At a vacuum face the outgoing hemisphere is integrated
  separately for each closure. The axial CSV uses H = F/c, with E, H,
  P and (for M3) Q in the same energy-density units.
* [Two-dimensional transport](../src/radiation_plane.cpp) evolves the
  three-dimensional angular basis on an x–y mesh. The full M2 and M3
  states contain 9 and 16 components. The local Lax–Friedrichs flux
  uses one closure evaluation per cell and step for both directions.
  The CSV includes the in-plane moments. These tests set c = 1.
* `energy_residual` accounts for boundary fluxes, external sources,
  screen absorption, prescribed emitter heating and any change to the
  shell atmosphere. The conserved time-dependent quantity in a material
  problem is gas energy plus R times radiation energy, where
  R = `--radiation.clightRsla` = c/ĉ. R defaults to 1 except in R7 and R9.
  Changing R changes transients. Keep it fixed for grid comparisons.

## R1–R2. Angular and material references

**R1.** [Murchikova et al., §4.2, equations 29–30](https://arxiv.org/pdf/1701.07027#page=7)
give the intensity of an isothermal sphere in vacuum. Radius, source function
and light speed are one. The mesh extends to radius two. Absorption is 8
inside, zero outside. Select `--run.mode=opaque` for κR = 7500. Initial
shell averages integrate the analytic intensity in angle and volume.
The material is fixed and the source applies isotropic emission and
absorption implicitly. The run measures how well each model maintains
the steady field. Inspect the reference columns, volume-mean `E_L1`
and the constancy of 4πr²H outside.

The independent `surface_closure` check inserts exact face moments into
the closure with no spatial discretization. It compares P/E for M1,
Q/E for M2 and the fourth radial moment divided by E for M3 to the
corresponding `surface_exact`. In the opaque limit those targets approach
1/3, 1/4 and 1/5. This experiment has no time-dependent material cooling
or scattering, so it cannot predict an Ensman surface temperature.

**R2.** [Wibking & Krumholz, §3.2.2](https://arxiv.org/pdf/2110.01792#page=13)
use a half-slab [0,30] with c = ρ = κ = 1, initially cold material
and a unit source over 0 ≤ x < 0.5 until t = 10. Source duration and
cell coverage are integrated exactly. The fixed gas has energy T⁴ and
starts at the same 10⁻¹⁰ energy density as the radiation. Check
`integral_E + integral_material` against 5 plus the initial energy at
full light speed after source shutoff. Compare profiles with the
[transport solution](https://arxiv.org/pdf/2301.02596#page=8).
M2 and M3 permit P/E below 1/3 near the source.

## R3–R5. Planar transport

**R3.** [Jiang, Stone & Davis, §5.4](https://arxiv.org/pdf/1403.6126#page=10)
inject opposing 45° beams into a periodic strip of width 1 and height 4.
Our apertures have width 0.1 and centers 0.25 and 0.75. Use
`--run.mode=one_beam` for the first aperture alone. The reference
`E_rays` is the sum of exact translated apertures at row centers.
Measure outgoing flux and `ray_L1` with refinement. In M2/M3 pure
absorption and streaming preserve the subspace spanned by the incident
rays. Each step checks this relation before suppressing roundoff in
dependent moments. M1 evolves its own angular state through the crossing.

The injection sets the **incoming** flux. Photons returning toward the
source can leave through the lower face. This matters for M1 because its
reconstructed distribution can populate both hemispheres after the beams
cross. The two discrete directions in M2 and M3 point upward.

The [outward flux](../include/radiation_plane.hpp) factors the kinetic M1
split in [Kanno, Harada & Hanawa, equations 24–29](https://arxiv.org/pdf/1303.6805#page=8).
For the boosted isotropic intensity proportional to
$(1-\boldsymbol{\beta}\cdot n)^{-4}$, take $b$ as the component of
$\boldsymbol{\beta}$ along the outward normal and
$q=\sqrt{1-|\boldsymbol{\beta}_t|^2}$. For
$w=(1+b/q)^3/[4(3+|\boldsymbol{\beta}|^2)]$ the outgoing energy flux in
units with c = 1 is $F_+=E w(3q-b)$. The normal pressure contribution is
$2 E q^2 w$ and the tangential momentum flux is
$\boldsymbol{\beta}_t F_+$. A grazing ray has zero normal flux.
Factoring the cubic avoids cancellation when the incident field is
nearly unidirectional. The regression checks both hemispheres against
direct angular quadrature and checks that their signed sum recovers the
interior flux.

At 256 × 1024 the leading edge reaches subnormal energy densities.
Rounding a component at these amplitudes can spoil normalized moment
ratios even for an exact ray. For R3 only, if E is below the smallest
positive normal double (about 2.23 × 10⁻³⁰⁸), the driver checks that all
moments are at most that small in magnitude and resets the state to
vacuum. The energy balance includes this loss as `underflow_energy` in
domain-integrated units. Negative energies and invalid angular states
still fail.

**R4.** The [elliptical cloud](https://arxiv.org/pdf/1403.6126#page=14)
has semiaxes 0.1 and 0.06 in a 1 × 0.6 box. Its fixed opacity is
ρ² T⁻³⋅⁵ with T = 1/ρ. We use a passive absorbing screen with no thermal
re-emission and normalize the energy of each incoming ray to one.
Single illumination is horizontal with no transverse flux. Double
illumination uses ±14° at the left and one incoming direction at each
transverse edge. The escaping intensity is estimated from E and the
normal flux using the two incident directions. M1 removes it in the
local moment proportions. Compare `downstream_center_E`, integrated
absorption and the shape of the shadow.

**R5.** The [scattering line source](https://arxiv.org/pdf/1510.08171#page=25)
uses a unit isotropic impulse shared by the cells touching the origin,
unit scattering coefficient and no absorption in [−2,2]². Scattering
relaxes non-isotropic moments implicitly. `outside_front` sums energy
in cells with centers beyond ĉt. It includes broadening from initialization
and numerical diffusion. Refine before assessing causality. Resolve the
singular reference by volume integration. Full M3 angular inversion
makes this case substantially costlier than two discrete beams.

## R6–R9. Radiation hydrodynamics

**R6.** [He, Wibking & Krumholz, §§5.3–5.4](https://arxiv.org/pdf/2404.08247#page=10)
use a Gaussian temperature pulse with standard deviation 24 cm in a
1024 cm periodic tube. Gas and radiation start at the same temperature
with constant total pressure and the advective radiation flux to first
order in v/c. The default gas speed is 10⁶ cm/s and opacity is 100 cm²/g.
Select `--run.mode=dynamic` for 3 × 10⁷ cm/s and 500 cm²/g. Pair these
with `rest` and `dynamic_rest` respectively. Interpolate the moving
solution at its wrapped `x_comoving` positions onto the resting grid
and subtract the boost from v. The two moving cases have βτ near
0.1 and 14. The published resolutions are 512 and 1024 cells.
Our lower default favors execution time. At coarse resolution compare
frame dependence separately from diffusion in the static control.

**R7.** [Wibking & Krumholz, §3.3.1, equations 59–60](https://arxiv.org/pdf/2110.01792#page=14)
give the steady diffusion pressure balance on [0,128] cm. The initial
profile and fixed endpoints use a fourth-order integration of the
constant-pressure, constant-flux ODE. Absorption is 100 cm²/g and the
default reduced speed is 4.03 × 10⁸ cm/s. Inspect maximum relative
total-pressure drift and induced speed after a sound crossing.

**R8.** Following [Jiang et al., §5.6](https://arxiv.org/pdf/1403.6126#page=11),
we evolve one wavelength along the x axis and measure its complex density
amplitude. The unit wavelength is 1 cm and one time unit is 1 cm/c.
The gas satisfies p/(ρc²) = 0.01 at T = 10⁷ K. The density and particle
mass set the desired dimensionless background. The default absorption
optical depth and E/p are 0.01 and 1. The `thick` mode uses 10 and 10.
The [linear reference](../include/literature_radiation.hpp) follows the
right-going acoustic root from zero radiation energy, using the isotropic
linearization of each closure. The initial fractional amplitude is 10⁻⁶.
`phase_speed` and `damping` are predictions. The measured phase is unwrapped
to the nearest predicted period. The measured speed and damping are omitted
if the remaining amplitude falls below 10⁻⁹ of the input.

**R9.** [Skinner & Ostriker, §4.3.6, equations 106–112](https://arxiv.org/pdf/1306.0010#page=25)
and [Wibking & Krumholz, §3.3.4](https://arxiv.org/pdf/2110.01792#page=16)
give the shell acceleration test. The radial mesh extends to 4r₀ with
r₀ = 5 pc. The initial Gaussian shell has mass 5 × 10⁵ solar masses.
The central luminosity is 2 × 10⁴² erg/s. The reference speed is 2 km/s,
the time unit is r₀ divided by this speed and the default reduced light
speed is 860 times this speed. We initialize H from the enclosed Gaussian
luminosity and approximate E by H/0.95 plus the outward integral of 3χH.
The common finite-width initialization allows a radiation relaxation
transient. The gas starts in thermal equilibrium except at the atmosphere
floor. The density and pressure floors use 10⁻⁸ of the reference scales
after gas transport. Added mass and energy are reported relative to
the specified shell mass and initial combined energy. Compare the
mass-weighted speed in cm/s with `thin_speed_at_r` at the measured
mass-weighted radius. Finite shell thickness, gas pressure and transient
radiation evolution are outside this approximation.

The 96-shell run also tests M3 inversion in a strongly beamed region.
[Alldredge et al.](https://arxiv.org/abs/1306.2881) describe the conditioning
problem near the realizability boundary and use an adaptive polynomial basis.
Here the slab solver keeps its original basis. When cancellation produces a
common scale error, it normalizes the positive quadrature weights by their
sum and checks every moment ratio against the original tolerances. The
fourth moment and outgoing boundary flux use the same normalization.
The narrow-beam regression compares the 64-point result with an independent
50-digit calculation on that rule.
