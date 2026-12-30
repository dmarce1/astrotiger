# Independent electron and positron transport

The [CPU grid](../include/separate_lepton_transport.hpp) transports two
independent angular distributions at M1, M2, M3 or M4. A neutral plasma
can carry a current when the charges move in opposite directions. This
mode is opt-in. Existing radiation runs still use the
[shared distribution](positronium.md) and their original state layout.

## Run a periodic pulse

From the repository root, build the standalone example with a C++23
compiler. No HPX runtime is needed for this local calculation.

```bash
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoII_leptons.XXXXXX)
sources=(src/{multigroup,constants,planck,m2_closure,m3_closure,m3_slab,m4_closure,m4_slab}.cpp)
g++ -std=c++23 -O3 -DNDEBUG -Iinclude benchmark/separate_lepton_transport.cpp \
    "${sources[@]}" -o "$build/pulse"
"$build/pulse" 4 32 6 .02 -1 .02 1 0 > "$build/beams.csv"
"$build/pulse" 2 3 1 .03 -.2 .02 .4 .01 > "$build/coupled.csv"
```

The [runner](../benchmark/separate_lepton_transport.cpp) takes the moment
order, number of cells, number of steps, peak electron abundance, electron
reduced dipole, peak positron abundance, positron reduced dipole and
background Thomson opacity per code length. The reduced dipoles lie in
[−1,1]. A negative value points toward decreasing x. Zero opacity
selects free streaming. Positive opacity also enables two-photon reactions,
thermal Compton exchange and kinetic Klein–Nishina cooling.

The common initial envelope is exp(−100(x−0.5)²) on a unit periodic slab.
Each species starts in the γ = 2 shell as a mixture of an axial pencil
and isotropic particles. The pencil fraction is the absolute reduced
dipole. The grid has γ = 1, 2, 4, photon energies 0.4, 1, 1.6 and 2.4
in units of mₑc², initially empty photon bands and c Δt / Δx = 0.8.
The stationary background has μ = 0.5, adiabatic index 4/3 and
kT = 0.5 mₑc². Its density satisfies n₀ mₑc² = 0.025 aᵣ T⁴.

The CSV contains the initial and final states. The columns n_minus and
n_plus are the kinetic numbers per background ion. Multiply charge by
e n₀ and jx, jy, jz by e n₀ c for charge and electric current densities,
where e is the positive elementary charge. Both energy densities are
in units of n₀ mₑc². Material energy excludes fixed background rest
energy and includes kinetic rest energy. The example uses full light speed.

## State and source API

Construct a [MultigroupExchange](../include/multigroup.hpp) with
`Compton::full`, `PairModel::leptonTransport = true` and an increasing
γ grid starting at 1. Use the solver's `pairModel()` for the actual rank.
Each disjoint span has `model.bins()` doubles. Index each with
`model.index(k, f)`, where f = 0 is number, 1–3 are raw number dipoles
and higher fields use the photon trace-reduced basis. The rest shell
has zero directional fields. In slab geometry all moving shells must
have axial symmetry about x for the slab closure.

```cpp
radiation::PairModel pairs{{1., 2., 4.}};
pairs.leptonTransport = true;
pairs.cooling = true;
radiation::MultigroupExchange<2> solver(bands, radiation::Redistribution::none,
    radiation::Compton::full, pairs);
auto const &model = solver.pairModel();
std::vector<double> minus(model.bins()), plus(model.bins());
for (int f = 0; f < 9; ++f) {
    minus[model.index(1, f)] = .02 * radiation::leptons::initialMoment(f, -1.);
    plus[model.index(1, f)] = .02 * radiation::leptons::initialMoment(f, 1.);
}
radiation::leptons::addKineticStress(gas, model, D, mu, minus, plus);
radiation::MultigroupStep const step(D, mu, gammaGas, dt, lightRatio);
solver.solveSeparate(photons, gas, step, true, minus, plus);
auto const current = radiation::leptons::chargeState(model, minus, plus);
```

Here gas initially holds background momentum and energy minus D c².
Add kinetic stress once before evolving. Photon moments use E, F/c and
higher energy moments. The backward Euler solve commits both signs,
photons and material after convergence. `stageRateSeparate` takes the
same arguments and returns rates in both spans and the photon array,
leaving gas unchanged. A zero diagonal gives instantaneous rates.
Keep one solver per worker. For an external face solver using
`updateTransport`, pass zero thermal pairs and, if cooling is enabled,
the shell means (N₋ + N₊)/2 because the original opacity API counts
two charges per pair.

For coupled periodic runs, `leptons::SeparateTransport<dimensions, rank>`
owns the cell data, a local exchange and two reusable single-shell buffers.
Set `gas(i)`, `photons(i)`, `electrons(i)` and `positrons(i)` in each cell.
Use `stream(step, dx)` for transport alone or `advance(step, dx)` for
streaming then local exchange. `diagnose(i)` returns the normalized
numbers, charge and current. Use valid initial moments and uniform D and μ.
The finite-volume split uses [streamRank](../include/lepton_stream.hpp)
on each shell and band, with the existing M1 pressure or M2–M4 entropy
closures. It is first order in space and time. For d dimensions and
R = c/ĉ ≥ 1 require d c Δt max(1/R, max βₖ) / Δx ≤ 1. Only photons use
the reduced speed. A grid step updates in place. If a closure or a local
solve fails, restore the grid before retrying with a smaller step.

## Charge, stress and collisions

D is the lab background density. The fully ionized background has one
singly charged ion and one thermal electron per n₀ = D/(2 μ mᵤ).
Their currents cancel. The kinetic electron block counts **excess**
electrons only. In a local orthonormal lab frame put pₖ = √(γₖ²−1),
βₖ = pₖ/γₖ and b = mₑ/(2 μ mᵤ). With H the first angular moment of
number per ion, the diagnostics and material contributions are

```text
ρq / (e n₀)  = Σₖ (N₊ₖ − N₋ₖ)
J / (e n₀ c) = Σₖ βₖ (H₊ₖ − H₋ₖ)
Sₗ / (D c)   = b Σₖ pₖ (H₊ₖ + H₋ₖ)
Eₗ / (D c²)  = b Σₖ γₖ (N₊ₖ + N₋ₖ)
```

[Okawa and Chen, Eqs. 2 and 4](https://arxiv.org/pdf/2402.19436#page=3)
use independent signed distributions and velocity-weighted current in a
pulsar gap model. [Vurm and Poutanen, §2.5](https://arxiv.org/pdf/0807.2540#page=6)
derive the coupled kinetic equations for two-photon creation and
annihilation. [Aksenov, Milgrom and Usov, §§2–3](https://arxiv.org/pdf/astro-ph/0309014#page=2)
use the equal-distribution limit in pair winds and conserve energy and
total particle count for binary collisions. I found no direct pulsar
precedent for the complete M1–M4 discretization or the fixed-bath
replacement rule below.

* The dense implicit number solve has G + 2K unknowns for G photon
  groups and K shells. A photon count is E/ε in consistent units, and
  each sign carries b N in the corresponding dimensionless count units.
  Each absorbed photon contributes half a particle to each sign through
  the same unpolarized two-body marginal. Each annihilating sign supplies
  one photon. At convergence an event creates or destroys one particle
  of each sign and transfers two photons in the opposite direction.
* A free kinetic lepton in shell k samples all opposite-sign shells j.
  The rate uses N₋ₖ N₊ⱼ and the existing fluid-frame, angle-averaged
  kernel. Each distribution supplies its own boosted density, energy and
  pressure. Relative beam correlations are unresolved. The kernel does
  not distinguish head-on from parallel pencils at fixed shell energies
  in stationary gas.
* The legacy gas has fixed thermal electron content. For annihilation
  on this bath, every lost thermal electron must be replaced by an
  excess electron. We restrict this channel to min(N₋ₖ,N₊ₖ) in each
  lab shell. Both sinks use the positron's thermal-target kernel. The
  replacement electron gives its stress to the background. This closure
  reproduces the legacy rate for identical distributions and avoids
  charging the neutral bath. **It suppresses thermal annihilation for
  unmatched positrons**, including completely disjoint kinetic spectra.
  Use a model evolving the thermal charge separately if this matters.
* Kinetic Compton scattering sees N₋ + N₊. One recoil matrix moves
  each species independently, retaining the donor angular distribution
  except for isotropic kicks from rest. Pitch-angle relaxation at
  c κₗ drives each sign toward its own isotropic moments. The material
  absorbs angular and endpoint projection residuals. Combined energy
  and momentum use material plus R times the photon contributions.

Bound states and three-photon reactions are rejected in separate mode.
[Magnetic conversion](../MAGNETIC_PAIR_PRODUCTION.md) remains a thermal
source. It cannot inject kinetic bins. Do not run both models on the
same pair content. This path has no field acceleration or feedback,
GR or CUDA evolution, stellar equilibrium, distributed grid, checkpoint
format or shared driver flags.

## Validation

[The focused tests](../tests/test_separate_lepton_transport.cpp) use
independent checks of beam streaming across a periodic seam, a transverse
3D current with reduced photon speed, pitch-angle relaxation, the
Breit–Wheeler rate and annihilation against a stationary opposite-sign
shell. They compare equal populations with shared exchange including
cooling and check asymmetric IMEX rates against the implicit update.
The conservation checks count photons with their group energies and R,
and include pair rest energy in the material.

For a standalone run with GoogleTest installed, reuse the build directory
and source array from the example above.

```bash
g++ -std=c++23 -O3 -DNDEBUG -Iinclude -ffunction-sections -fdata-sections \
    tests/test_{separate_lepton_transport,pairs,magnetic_pair_production}.cpp \
    "${sources[@]}" src/grrad_angles.cpp -pthread -Wl,--gc-sections \
    -lgtest_main -lgtest -o "$build/check"
"$build/check" --gtest_filter='SeparateLeptons/*.*'
"$build/check" --gtest_filter='-SeparateLeptons/*.*'
```

On Sagan with GCC 15.2, all 32 independent tests and 155 existing pair,
transport and magnetic tests passed both with assertions and address and
undefined-behavior sanitizers at `-O0`, and with `-O3 -DNDEBUG`. The two
example commands were repeated at each rank. All numeric CSV entries
agreed between builds.

* With 32 cells and six collisionless steps, the initial charge vanished
  in every cell and the peak current was 0.03380553 e n₀ c. An independent
  upwind recurrence using shell Courant number 0.8 √3/2 reproduced the two
  profiles to within 3.5 × 10⁻¹⁸ in abundance. This checks the discrete
  transport and wave speed. Continuum convergence remains unmeasured.
* In the three-cell coupled example, the summed number of each sign
  decreased by about 9.993 × 10⁻⁶ per background ion in cell-sum units.
  With compensated sums, the absolute changes in summed normalized charge
  and total energy were below 5.3 × 10⁻¹⁸ and 3.0 × 10⁻¹⁵ respectively.
  These are local CPU checks on short evolutions.
