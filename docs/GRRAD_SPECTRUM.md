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
use the project's [angle-dependent full Compton kernel](../README.md#fully-relativistic-angle-dependent-comptonization)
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
`advanceCoupled`. This also supports PN.

## Comoving thermal pairs

Use the CPU `PairCurrent` overload to evolve the gas, photons and free
pairs together. [Budnik et al., §3.1, Eqs. 28–32](https://arxiv.org/pdf/1005.0141#page=7)
evolve the positron current alongside baryon number, total energy and
momentum, and angular radiation transport in a steady relativistic shock.
Here the time-dependent Valencia update uses the same single bulk velocity
and a constant-Γ mixture, with the explicit transport and implicit source
split used for multigroup GR radiation by
[Anninos and Fragile, §3](https://arxiv.org/pdf/2007.12195#page=4).

In this section D includes the volume factor. For a singly charged
background with fixed pair-free molecular weight μ, write

```text
D = √γ ρ_b W                    n₀ = ρ_b / (2 μ mᵤ)
z = n₊ / n₀                     n₋ = (1 + z) n₀
Q = D z                         b = mₑ / (2 μ mᵤ)
p = 2 n₀ (1 + z) k_B T         w = ρ_b (1 + 2 b z) + Γ p / (Γ − 1)
E = w W² − p                    S_i = w W² v_i
τ = √γ E − D                    F^i_Q = Q (α v^i − β^i)
```

Here ρ_b is proper baryonic density, w is proper enthalpy density, and
the stored momentum is √γ S_i. One new scalar Q per cell suffices because
charge neutrality fixes n₋. Both D and Q use the same local Lax–Friedrichs
flux and wave bound. The [mixture recovery](../include/grrad_pair.hpp)
temporarily substitutes D + 2bQ and τ − 2bQ in the Γ-law inversion. This
preserves E, gives the total pressure and frozen-composition sound speed,
and returns baryonic density in `primitive.rho`. Use the original gas array
for fluxes. Geometric work and FO-CCZ4 backreaction use that same recovered
stress tensor and the summed radiation moments.

Initialize `v[i]` with positive baryonic density, contravariant Eulerian
velocity in the coordinate basis and **total** pressure. The transport
velocity is αvⁱ − βⁱ. Use nonnegative `z[i]` and the full solver and scratch
from the example above. All input and trial arrays must be disjoint.

```cpp
grrad::ThermalPairs const eos(mu, gamma);
std::vector<double> q(cells.size()), trial(cells.size());
for (std::size_t i = 0; i < cells.size(); ++i) {
    cells[i].gas = eos.fromPrimitive(cells[i].geometry, v[i], z[i]);
    q[i] = cells[i].gas[valencia::mass] * z[i];
}
for (int step = 0; step < steps; ++step) {
    grrad::advanceSpectral(transport, shape, dx, dt, cells, initial, next, updated,
        solver, scratch, grrad::PairCurrent{eos, q, trial}, fixedMetric);
    cells.swap(next);
    initial.swap(updated);
    q.swap(trial);
}
```

The first-order step transports space and frequency, optionally updates the
metric, then converts the transported Q/D to z in each new Eulerian frame.
The [full collision solve](../README.md#electronpositron-production-and-annihilation)
uses α Δt and the same temperature and velocity for Compton scattering,
creation and annihilation. It returns Q = D z with D held fixed. The
opposite radiation four-momentum increment already includes the change in
pair rest energy. Adding a separate heat or rest-mass source would count it
twice. The configured background Thomson opacity is prescribed per proper
length and independent of the evolving density. Pairs increase the Compton
opacity by the factor 1 + 2z. To isolate transport, pass `PairCurrent` in
place of `Opacity` to `advanceCoupled` with the same frequency groups.

The implicit solver commits only converged material and photon states.
Following the subcycling strategy of
[Norman et al.](https://doi.org/10.1088/0067-0049/216/1/16), a failed
iteration halves the remaining local source intervals, up to four cuts per
cell. Each accepted interval updates both matter and radiation. No extra
spatial transport, halo exchanges or collective retries are needed. Invalid
input and inadmissible states still reject the trial.

The default two-photon model conserves the periodic sum of
`2 b Q + Σ_g (√γ E_g / ε_g)` for representative photon energies
ε_g in electron rest units when true absorption, thermal emission and
frequency work are absent. More generally only the local source has
equal and opposite material and photon four-momentum increments. Metric
sources can change coordinate totals. Resolve the pair threshold and
broadened line, respect the combined CFL bound, and discard all three
trial buffers on a failed solve before retrying with a shorter step.

This interface covers positive-density M1–M4 finite-volume GRHD with
instantaneous thermalization, unit light speed and `Compton::full`.
Free three-photon reactions may be selected in the existing solver and
change the photon count budget. Bound positronium and kinetic populations
require additional fields and are rejected. Independent electron and
positron streams and [external magnetic conversion](MAGNETIC_PAIR_PRODUCTION.md)
are separate models. The latter transfers transverse momentum to the
prescribed field. This step does not apply that source or evolve the field.
The pair-free overload retains the original five material fields.

## CUDA batches

The [CUDA exchange interface](../include/grrad_cuda_exchange.hpp) accepts host
spans with the same packed cell, band, moment order as `Transport`. Unlike
the single-cell spectral interface, all input and output moments carry √γ.
Fluxes are coordinate covectors. All buffers must be disjoint. One failed
cell rejects the batch before any caller-owned state changes.

* `grrad::gpu::exchange` solves the fully implicit gray M1 step for a
  batch of `Cell` or `gpu::MagneticCell` states. Each device thread
  factors its physical spatial metric, transforms to a local laboratory,
  recovers the gamma-law fluid and solves four nonlinear equations.
  [Sądowski et al., section 3.3](https://arxiv.org/pdf/1311.5900#page=5)
  eliminate the companion four-momentum by conservation. The device uses
  the CPU solver's one-sided finite differences, line search, and the
  [GRMHD recovery](../src/grmhd.cpp) with the cold-gas cancellation treatment
  described by [Kastaun et al.](https://arxiv.org/abs/2005.01821).
  The host applies the opposite packed radiation increment to gas momentum
  and τ. Neither baryon mass nor the magnetic and cleaning fields change.
* `grrad::gpu::exchangeSpectrum` and `grrad::gpu::spectrumRate` handle
  full M1–M4 spectral exchange for a batch of `Cell` states. The device
  performs metric factorization, Valencia and angular basis conversions,
  proper-time rate conversion and the conservative gas rate.
  The [device reaction solve](GRRAD_PARALLEL.md#cuda-entropy-and-spectral-exchange)
  covers full angular Comptonization, two- and three-photon reactions,
  positronium, kinetic cooling and transported lab-frame leptons.
  Pack one `solver.pairModel().bins()` block per cell for a pair model.
  Use `PairModel::index(k, field)` for shell moments. Counts and moments
  are per background particle and their coordinate-time rates scale by α.
  Supply one solver instance per calling worker.
* Both implicit calls return the maximum iteration count across the batch.
  The rate call writes one conserved gas derivative per cell. Tests compare
  gray and magnetic updates, stiff emission into vacuum, signed gas rates,
  all four angular ranks and pair production with the CPU implementation.

## HPX localities and GPU dispatch

The [parallel exchange interface](../include/grrad_parallel_spectrum.hpp) takes
a `grrad::Parallel` domain as its first argument. Use the same global mesh,
band grid, model and timestep on every HPX locality. Each site passes only
the cells and packed radiation it owns. The example above becomes

```cpp
grrad::advanceSpectral(domain, transport, dx, dt, cells, initial, next, updated,
    solver, scratch, mu, gamma);
```

`advanceSpectral` uses the domain's coupled transport before applying
`exchangeSpectrum` locally. For source-only steps use `exchange` for
gray GRHD or GRMHD, `exchangeSpectrum` for full grouped collisions,
and `spectrumRate` for a grouped IMEX source. The three source interfaces
also accept one entry per DG node. Optional pair abundances are local to
each node. For coupled thermal pairs pass `grrad::PairCurrent{eos, q, trial}` in
place of `mu, gamma` on every site. The CPU path appends Q and its normal
flux to the existing gas trace (two extra doubles per face cell, no
additional messages). CUDA domains reject this combined pair step.
The CUDA local collision interfaces above remain available.

Source updates keep all frequency bands together on the owner. The coupled
thermal pair step exchanges only the collective success status during its
source solve. Source-only implicit solves also reduce the maximum iteration
count. Call the same collective functions in the same order on every site,
and discard trial buffers everywhere if any site reports failure.
