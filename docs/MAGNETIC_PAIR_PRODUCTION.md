# One-photon magnetic pair production

[`magnetic_pair_production.hpp`](../include/magnetic_pair_production.hpp) supplies an
optional local CPU step for γ → e⁻ + e⁺ in a prescribed field. Call it on
the same thermal pair state as [multigroup exchange](GRRAD_SPECTRUM.md).
Existing runs have no new source, state, checkpoint fields or communication.

## Calling the source

Use one `MagneticPairProduction` per worker, created after setting the code
length scale. Construct it from a full thermal `MultigroupExchange<1>`
through `MultigroupExchange<4>`. Keep the same frequency grid and units.
For example, given an initialized solver and a cell in local lab variables,

```cpp
radiation::MagneticPairProduction conversion(solver);
radiation::MagneticPairOpacity const field({0., 0., 1.e12});
auto const fieldImpulse = conversion.advance(moments, gas, D, mu, bins, field, dt);
solver.solve(moments, gas, D, mu, gamma, dt, 1., false, bins);
```

Here the two calls illustrate first-order operator splitting for distinct
sources. Use a timestep that resolves their competition and the changes of
the field and photon directions along each path. Accumulate `fieldImpulse`
in the external field's momentum balance. The conversion step has already
updated the material. Applying that impulse to the gas would double count
momentum.

* Use a local orthonormal frame in which the electric field vanishes. Supply
  B in **gauss** in that frame and a **proper duration in code time units**.
  With GRRAD this can be the Eulerian triad if its electric field vanishes.
  Use α Δt, transform the Valencia momentum to the triad and remove √γ
  before the call. Transform and densitize the resulting increments when
  writing them back. There is no automatic transform of a motional electric
  field or of coordinate magnetic components.
* Use full light speed. Band moments are local energy densities with
  H = F/c. Gas holds lab momentum density and energy density excluding the
  conserved background rest energy, including pair rest and kinetic energies.
  D is the lab background mass density. μ is the same molecular weight as
  for the full collision solver.
* `bins` has `solver.pairModel().bins()` entries. The first counts free
  positrons per net electron. Positronium entries are untouched. The
  source assumes rapid thermalization in the common material. It does
  not approximate a nonthermal lepton spectrum or inject into kinetic
  shells. Use pair-aware thermodynamics in subsequent steps.
* The stand-alone expression `field(epsilon, n)` gives the attenuation
  coefficient in cm⁻¹ for a **unit** photon direction n and energy ε in
  units of mₑc². The operator uses the same group midpoints as the full
  exchange, including the previous finite width for the open last group.
  Refine frequency bins across sharp cutoffs.

## Rate and limits

[Timokhin & Harding (2015), §3](https://arxiv.org/abs/1504.02194)
used an asymptotic Erber opacity with a kinematic correction for the
absorption point. It overestimates absorption near the first Landau levels.
Here the smooth, polarization-averaged fit of
[Daugherty & Harding (1983), Eqs. 22 and 24](https://ntrs.nasa.gov/api/citations/19830012607/downloads/19830012607.pdf#page=24)
is evaluated as in
[Timokhin & Harding (2019), Eqs. 2–5 and Appendix B](https://arxiv.org/pdf/1803.08924#page=5).
For b = |B|/(4.414 × 10¹³ G), s = |n × B̂|, x = εs/2, χ = bx,

```text
κ = 0                                                        if b = 0 or x < 1
κ = 0.23 (α_f/λ̄_C) b s exp[−4 (1 + 0.42 x^(-2.7) b^(-0.0038))/(3χ)]   otherwise
```

λ̄_C = ℏ/(mₑc). The fit includes equality at the first threshold. The
implementation rejects b ≥ 1 and χ ≥ 1 for active rays. These bounds
limit extrapolation. The approximation can lose accuracy **within** them,
especially near threshold for b ≳ 0.1. It averages over many resonances.
[Story & Baring (2014), §2, Eqs. 5–7](https://arxiv.org/pdf/1406.2767#page=4)
describe the different polarized thresholds at εs = 2 and
1 + √(1 + 2b) and the discrete low-level rates. Use a level-resolved model
where those matter. Photon splitting, synchrotron de-excitation and
electromagnetic backreaction are outside this local source.

## Angular integration and accounting

For a pencil beam, `grrad::Angles::beam` supplies its actual direction.
For a broad distribution, use GRRAD's nonnegative [entropy reconstruction](https://arxiv.org/abs/0812.3063) and apply exp(−κ c Δt) independently at each ordinate. The optical path uses
centimeters. The runtime latitude count defaults to 16. Check angular
convergence for narrow cones and near a threshold. As in GRRAD, a moment
state outside the discrete closure domain can require a finer rule.
Conversion stages the new moments before committing, so an unsupported
ray or reconstruction failure leaves the cell unchanged.

Each lost photon creates one pair. With bₑ = mₑ/(2 μ mᵤ), a removed
energy density ΔE at representative ε adds ΔE/(ε D bₑ c²) to the free
abundance and ΔE to material energy. Both charges increase equally. Split
the lost photon momentum density Δp = ΔH/c into B̂(B̂·Δp), added to the
material, and the perpendicular remainder, returned to the external field.
The static field does no work. The pair's available invariant energy
satisfies (εs)² ≥ 4.

## Checks

[`tests/test_magnetic_pair_production.cpp`](../tests/test_magnetic_pair_production.cpp)
compares rates against the factored expression in Eqs. 2–5 using the
paper's rounded normalization. It integrates optical depth for a fixed
field strength and curvature radius 10⁷ cm over 5 × 10⁵ cm, with
sin ψ ≈ ℓ/ρ_c. [Equations 15–18](https://arxiv.org/pdf/1803.08924#page=9)
predict an escape energy of about 120 at 10¹² G (the logarithmic estimate
gives about 112) and about 41 at 10¹³ G. This checks the published fit
and its integrated behavior, without claiming accuracy against individual
quantum resonances. The tests also cover angular attenuation, reaction
bookkeeping, failure rollback and subsequent thermal annihilation.
