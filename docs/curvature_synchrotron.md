# Pulsar curvature and synchrotron emission

[`radiation::emission`](../include/curvature_synchrotron.hpp) provides a
single-particle spectrum and an optional CPU source for independent electron
and positron moments. The source subtracts the energy lost by the kinetic
particles from the material, adds photons to the chosen bands, and returns
the lower and upper escape budgets. Existing runs are unchanged. There is
no new driver flag, persistent state, communication or automatic emission
from force-free fields.

## Run the example

From a configured OctoII build with testing enabled, set `b` to its build
directory. On Sagan use a directory under `/var/tmp`.

```sh
export TMPDIR=/var/tmp
cmake --build "$b" --parallel 1 --target curvature_synchrotron_tests pulsar_emission
ctest --test-dir "$b" -j1 -R '^PulsarEmission[.]' --output-on-failure
"$b/pulsar_emission" > spectra.csv
```

The [example](../benchmark/curvature_synchrotron/main.cpp) starts one
electron and half a positron per background ion in opposite pencils. Each
case runs for 0.1 initial cooling times in 32 steps. The two photon edges
and integrated energy per ion are in electron rest energies. The last column
is the integrated number of photons per ion. The first and last intervals
of each case give the two escaped tails. Divide finite-band output by
the bandwidth for a spectral density.

| Case | Initial γ | Radius (cm) | B (G) | Transverse input |
|---|---:|---:|---:|---:|
| Curvature | 10⁷ | 10⁸ | — | — |
| Synchrotron | 10⁴ | — | 10⁷ | sin α = 0.02 |
| Mixed | 10⁵ | 10⁷ | 10⁴ | β⊥ = 0.002 |

## Choosing one trajectory model

Use a local orthonormal inertial frame. For magnetic motion choose a
frame with vanishing electric field. Supply the physical field strength
in Gaussian gauss and a positive radius in centimeters. The same model
applies to both signs for the same trajectory parameters.

* `Orbit::curvature(radiusCm)` uses the instantaneous curvature of the
  **actual particle trajectory**. This includes any already resolved
  gyration. A smooth guiding path can approximate the trajectory when
  gyration is negligible. Positive infinity selects straight motion.
* `Orbit::synchrotron(gauss, sinPitch)` specifies the particle pitch to
  a locally uniform field. Zero field or zero pitch gives zero power.
* `Orbit::mixed(driftRadiusCm, gauss, betaPerp, phases)` specifies small
  gyrations around a smooth drift trajectory. Here β⊥ is the transverse
  velocity divided by c **relative to the drift trajectory**. The
  gyrophase is unresolved and uniformly distributed. Start with the
  default 16 phases and refine to check convergence, especially near
  cancellation of the two accelerations.

Call only one model for each particle population during a source step.
[Kelner, Prosekin & Aharonian (2015), Eqs. 40–58](https://arxiv.org/pdf/1501.04994#page=5)
derive the time-dependent trajectory curvature and average its single
spectrum over gyrophase. At fixed γ the two power contributions add
after phase averaging, while the spectral shape and photon rate generally
differ from a sum of the two limiting spectra. Adding another synchrotron
source to a measured trajectory curvature would count gyration twice.

For λ = ℏ/(mₑc), b = B/B_Q, B_Q = 4.4140052 × 10¹³ G, let
d = γ²λ/R and g = γ b s. For curvature set g = 0. For synchrotron
set d = 0 and s = sin α. For mixed motion s = β⊥. With phase φ,

```text
χ²        = (d − g)² + 4 d g sin²(φ/2)
εc        = (3/2) γ χ
L         = P/(mₑc²) = (2/3) α_f (c/λ) χ²
⟨L⟩       = (2/3) α_f (c/λ) (d² + g²)
```

The mixed model integrates from 0 to π by equal midpoint weights.
This quadrature integrates the power exactly. The critical energy
reported for a mixed orbit is the maximum over phase. In the two
limits these formulas give the Gaussian cgs powers
2e²cγ⁴/(3R²) and 2e⁴B²γ² sin²α/(3mₑ²c³).

### Domain

This is classical, incoherent, optically thin emission with β ≈ 1.
Assume a locally smooth track over a radiation formation length and
nearly constant parameters over the step. We adopt explicit numerical
bounds for the asymptotic conditions in [Eq. 55](https://arxiv.org/pdf/1501.04994#page=6)
and the [Geant4 validity discussion](https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/xray_production/InvSynFracInt.html).
Require γ ≥ 10, γs ≥ 10 for nonzero gyration, and d + g ≤ 0.01
(peak εc/γ ≤ 0.015). The γs cut is conservative for a weak perturbation
of a curved path. For a finite drift radius in the mixed prescription,
also require β⊥ ≤ 0.1, β_D = γλ/(Rb) ≤ 0.1 and a worst-phase fractional
loss per gyroperiod of at most 0.1. These bounds limit extrapolation.
They are not error guarantees. The continuous classical tail extends to
infinity without a per-photon kinematic cutoff. Use a separate treatment
for discrete cyclotron harmonics, strong quantum recoil, polarization,
self-absorption, coherent bunches or pitch evolution.

## Single-particle spectrum

```cpp
auto const path = radiation::emission::Orbit::curvature(1.e8);
std::array<double, 4> const edges{0., 10., 100., 1000.};
std::array<radiation::emission::Rate, 3> bands;
auto const result = path.spectrum(1.e7, edges, bands);
```

Here ε = hν/(mₑc²). Edges include both endpoints and may span [0, ∞].
Each rate holds power in mₑc²/s and number in photons/s per lepton.
`result.loss` is the bolometric loss rate in s⁻¹ and `below` and `above`
give rates outside the window.

For x = ε/εc let F(x) = x ∫ₓ^∞ K₅/₃(t) dt. The differential rates per
unit x are L A F(x) and L A F(x)/(εc x), where A = 9√3/(8π).
The mean photon energy is 8εc/(15√3). See the
[Geant4 spectrum and mean free path](https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/xray_production/InvSynFracInt.html)
and the [Bessel integral in DLMF 10.43.19](https://dlmf.nist.gov/10.43.E19).

For x ≤ 2, integrate the two power series for K term by term using
[DLMF 10.25.2](https://dlmf.nist.gov/10.25.E2) and
[10.27.4](https://dlmf.nist.gov/10.27.E4). For x > 2 use
[10.32.9](https://dlmf.nist.gov/10.32.E9) and interchange integrations.
Writing a = cosh u and w = cosh(5u/3), the unnormalized upper integrals
of F and F/x have integrands w exp(−ax)(1+ax)/a³ and w exp(−ax)/a²
on u ≥ 0. Both use one exponential per quadrature node. The trapezoidal
rule uses a smaller spacing as the tail narrows. Difference the nearer
tails at successive edges to retain small bands. Extremely narrow
intervals can still lose relative precision. I found no exact published
match for this paired implementation with OctoII's shell and moment layout.

## Coupling to separate leptons

Use the [separate lepton transport](separate_lepton_transport.md) layout
with free kinetic shells and physical light speed. Given an initialized
`SeparateTransport<1, 2> grid`, a cell index `i`, its original frequency
groups and background parameters, a local step is

```cpp
using radiation::emission::Cooling;
using radiation::emission::Orbit;
Cooling<2> source(grid.model(), groups);
auto const orbit = Orbit::synchrotron(1.e7, .02);
std::vector<double> emitted(groups.size());
auto const budget = source.advance(grid.photons(i), grid.gas(i), D, mu,
    grid.electrons(i), grid.positrons(i), orbit, dt, emitted);
```

* Construct one source per worker after setting the code length scale.
  Reuse it across cells with fixed grids. The constructor takes the same
  increasing upper edges in hν/kB as `FrequencyGroup`. The default lower
  edge is zero. For finite windows supply a third argument in hν/kB.
  The full transport grid spans zero to infinity. Use finite windows
  only for isolated calculations or when intentionally allowing escape.
  The source stores O(K + G) state for K shells and G photon groups,
  with no allocations during an ordinary step.
* Initialize gas with kinetic stress exactly once. Use lab density D,
  molecular weight μ, and proper duration in code units. For the
  [GR radiation convention](../GRRAD_SPECTRUM.md) remove √γ and use
  the Eulerian triad and α Δt when it is the appropriate local frame.
  Transform momentum components and restore densitization on return.
  This routine provides no metric, Lorentz or coordinate transform.
* The existing M1–M4 number moments give the distribution of particle
  directions. The closure prescribes the same curvature and pitch law
  for all directions and both signs in a shell. Photons inherit the
  tangent direction in the narrow-beam limit. Use compatible angular
  distributions, such as pencils with the supplied pitch. The mixed
  model neglects correlations between particle direction and gyrophase.
  It cannot reconstruct a pitch distribution from a finite set of moments.
* [FFE](../FFE.md) supplies electromagnetic fields in code units with
  Gaussian fields divided by √(4π). Restore physical units and transform
  to a magnetic frame before using a field strength here. An FFE current
  or field-line curvature alone does not specify particle density, energy,
  pitch or actual curvature. [Magnetic conversion](../MAGNETIC_PAIR_PRODUCTION.md)
  currently produces thermal pairs. It does not populate these kinetic
  shells. This local source implements neither a pair cascade nor a
  self-consistent magnetosphere. No field acceleration, transport,
  absorption or inverse Compton scattering is included in this step.

### Conservation and time integration

[Vurm & Poutanen (2009), Eqs. 51–54 and 105](https://arxiv.org/pdf/0807.2540#page=7)
normalize single-particle spectra to cooling and use matching electron
and photon discretizations for conservation. Here the loss is one-way.
For shell k, gap Δγ = γₖ − γₖ₋₁ and z = Δt ⟨Lₖ⟩ / Δγ with Δt in
seconds, sweep down in γ. After adding inflow from above, transfer
z/(1+z) of each signed population and its raw angular moments to k−1.
This is backward Euler with an upwind flux. It preserves each charge
count and positivity even for stiff cooling. It is first order and
diffusive. Resolve cooling, competing sources and orbit changes in time
and check convergence with shell spacing.

The lowest node satisfying `minimumGamma()` holds cooled particles and
stops emitting. Lower shells are untouched. Include at least two
supported nodes and keep this floor well below the energies of interest.
Classical upper bounds apply to the highest configured node, even if
empty. The source rejects unsupported grids before mutation. All spans
must be disjoint and contain physically admissible moments.

For number ΔN and dipole ΔH transferred per background ion, write
U = D mₑ c²/(2 μ mᵤ), pₖ = √(γₖ²−1). The gas loses U Δγ ΔN in
energy density and (U/c) Δp ΔH in momentum density. A band receives
its fraction of U Δγ times the corresponding transferred moments,
including H = F/c. The same partition includes both escaped tails.
The returned impulse density is (U/c)(Δp − Δγ) ΔH, summed over the
transfers. Account for it once in the external support. It is the
residual of mapping a massive particle onto discrete shells while
beaming photons tangentially. No field work is assumed.

`budget.energy` and `budget.photons` include escape. `below` and `above`
carry the corresponding energy density, photon count per ion and
momentum density. The optional `emitted` span accumulates in-band
photon counts per ion. These are independent spectral integrals.
The transport state stores energy moments, so subsequent rates
approximating number with a representative energy can differ on coarse
bands. Refine the band grid for downstream reactions.

## Validation and resolution limits

The [focused tests](../tests/test_curvature_synchrotron.cpp) passed 10/10
in GCC 15 Debug with UBSan and in strict Release at −O3 on Sagan. The
example CSV was byte-identical. These tests cover the local CPU source.

* Independent Gaussian cgs power checks cover both limits. The 10 GeV
  electron crossing 1 T reproduces the Geant4 reference values of 66.5 keV
  critical energy and 0.16183 m mean free path. Direct integration with
  `std::cyl_bessel_k` at 12 edges from x = 10⁻⁴ to 512 gave a maximum
  relative tail discrepancy of 4.56 × 10⁻¹³ across energy and number.
  This is agreement at sampled edges with a numerical reference.
* For d = g, ⟨χ²⟩ = 2g² and ⟨χ⟩ = 4g/π. Doubling phase resolution
  from 4 through 128 reduced the number error by at least 3.9 each time.
  The tests also exchange the signs of the two beams, check all moment
  fields through M4, and balance kinetic stress, in-band photons, both
  escapes and the external impulse. Debug exercises the negative-density
  assertion. A stiff step stops at the prescribed floor.
* For a monoenergetic initial population, let L = Aγⁿ with n = 4 for
  curvature or 2 for synchrotron. Then γ/γ₀ =
  [1 + (n − 1)t L₀/γ₀]^(−1/(n−1)). Integrating the photon rate along
  this characteristic supplies a separate number reference. At
  t L₀/γ₀ = 0.1, doubling the time and shell resolutions from 16 to
  128 reduced the relative mean γ errors from 1.51 × 10⁻⁴ to 2.06 × 10⁻⁵
  for curvature and from 3.73 × 10⁻⁴ to 4.77 × 10⁻⁵ for synchrotron.
  Curvature photon-count error fell from 0.00252 to 0.000314.
* The initial 16-step synchrotron run with floor γ₀/2 **failed** the
  10⁻¹¹ photon-count tolerance. Numerical diffusion populated the floor
  early. The relative deficit of 9.22405 × 10⁻¹⁰ matched the time-averaged
  fraction parked there, as expected for a constant number rate per
  emitting lepton. The regression retains this case and checks the missing
  count. Extending the grid to γ₀/4 at the same spacing and timestep
  reduced the relative deficit to 2.22 × 10⁻¹⁶. Check floor sensitivity
  independently of resolution before interpreting a truncated spectrum.
