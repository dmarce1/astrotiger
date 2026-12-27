# Relativistic grouped transport

Use the Eulerian observer's orthonormal triad for the band moments and
the photon frequency ν. The edges in `radiation::FrequencyGroup` represent
hν/kB in code temperature units, cover zero through infinity and stay fixed.
The dynamic geometry enters twice, through both gray work and the movement
of photons between energy bands.

## Frequency transport

[Endeve et al., Appendix A, (A.8)–(A.10)](https://info.ornl.gov/sites/publications/Files/Pub52673.pdf#page=47)
write the conservative Boltzmann equation in Eulerian momentum coordinates.
Along a null ray with spatial unit vector ℓ, the coordinate rate of change of
log frequency is

```text
r = α K_ij ℓ^i ℓ^j − ℓ^i ∂_i α .
```

Multiplying the particle equation by photon energy leaves the usual gray
work term plus a flux divergence −∂ν(ν r Iν). For each band, project
max(r,0) Iν and min(r,0) Iν separately onto the angular basis. Pass the
band-integrated projections to `grrad::redshift` as two flat arrays, one
block of moments per group. The operator adds the frequency divergence to
the RHS in the same normalization. If the inputs are local moments,
multiply the resulting rates by √γ when forming the densitized update.
Do not multiply by α again.

The operator uses the upwind side of each internal frequency face for each
sign of r. A face transfer enters adjacent groups with opposite signs. Thus
summing over bands recovers the gray work for every angular component.
The finite bands use constant Iν, and the open upper band uses an
integrable ν⁻² tail fixed by its band integral. This tail is a reconstruction
assumption and may poorly represent a spectral cutoff. Resolve the spectrum
of interest with finite bands. The method does not separately enforce
discrete photon-number conservation.

For an explicit forward Euler step the frequency contribution to the
inverse step bound is `grrad::spectralFactor(groups) * max_abs_r`. Add it
to the spatial transport bound when stepping both together. For a single
gray band this contribution vanishes. The upwind bound concerns the spectral
operator alone. It does not guarantee realizability of the combined moment
and source update.

## Local interactions

[Anninos and Fragile](https://doi.org/10.3847/1538-4357/abab9c)
separate frequency shifts from the implicit material solve in multigroup
GR radiation hydrodynamics. Here `exchangeSpectrum` and `spectrumRate`
use the project's [angle-dependent full Compton kernel](README.md#fully-relativistic-angle-dependent-comptonization)
in a local orthonormal laboratory. These adapters require
`radiation::Compton::full` and use unit propagation speed. The other
multigroup modes evolve Newtonian material. Construct the solver once per
worker. Pass the same ordered set of bands to frequency transport and to
the collision solver.

* Band moments use undensitized Eulerian components, including flux in
  the triad. The gas argument is the Valencia conserved array with
  √γ factors, coordinate lower-index momentum and energy excluding the
  conserved baryon rest mass. Code units set G = c = 1. The local thermal
  conversion uses the configured length scale, kelvins and mean molecular
  weight μ.
* The solver sees the normal observer's proper duration α Δt and lab
  density D = ρ W. It handles motion relative to that observer internally.
  The shift belongs to spatial transport. Adding another moving-frame
  frequency remap would count the collision Doppler shift twice.
* `exchangeSpectrum` advances a local state by backward Euler.
  `spectrumRate` replaces the band and optional pair data with their
  coordinate-time rates and returns the densitized gas rate for an IMEX
  stage. Both use the same conservative four-momentum transfer and hold
  baryon mass fixed. The caller advances geometry and transport separately.
* For pair reactions, include the pair energy in gas τ and pass abundances
  per net electron in the kernel's order. The local solver includes their
  rest mass and pressure. Hydrodynamic transport of a pair-bearing material
  must use a matching composition-aware EOS.

## Combined finite-volume step

For a gamma-law gas without pairs, `advanceSpectral` combines spatial and
frequency transport, the Valencia update, optional dynamical gravity
and a backward Euler collision step for M1 through M4. The solver supplies
the frequency edges, so the two operators cannot silently select different
grids. Construct the solver and its scratch once per worker.

```cpp
using Solver = radiation::MultigroupExchange<2>;
Solver solver(bands, radiation::Redistribution::none, radiation::Compton::full);
std::vector<Solver::Moments> scratch(bands.size());
grrad::Transport transport(2, false);
grrad::advanceSpectral(transport, shape, dx, dt, cells, initial, next, updated,
    solver, scratch, mu, gamma);
```

The input and trial output use separate buffers. The flat radiation arrays
have the densitized cell, band and moment layout of `Transport::advance`.
Only the per-worker scratch uses local, undensitized components. All bands
contribute to the stress used by FO-CCZ4 when `fixedMetric` is false.
For transport alone, supply bands and zero gray opacities to
`advanceCoupled`. This also supports PN. Pair-bearing gas requires the
composition-aware local interface described above.
