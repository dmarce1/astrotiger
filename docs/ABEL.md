# Primordial chemistry and hydro

## Modern network

Enable the 12-species network with `--abel.hydro=true`. Chemistry stays
off in ordinary runs. Choose `--abel.model=abel97` explicitly for the
original nine-species calculation, including its thermal terms. The default
model when enabled is `modern`. An example with a fixed radiation field is

```sh
build/octoII --hpx:threads=1 --run.problem=sod --amr.layout=octree --grid.cellsPerAxis=4 \
  --abel.hydro=true --abel.model=modern --abel.spectrum=20:1e8 --run.finalTime=1e-5
```

The modern transport order defaults to
`H,H+,H-,H2,H2+,He,He+,He++,D,D+,HD`. Supply a permutation of these eleven
pure species with `--hydro.composition` if desired. The twelfth species is
the electron. Its density follows charge neutrality, including D⁺ and H⁻.
The default initial mixture is
`{{0.759862,H},{0.0001,H+},{0.24,He},{0.000038,D}}` by mass, giving
D/H ≈ 2.5 × 10⁻⁵ by number. An explicit `--abel.initial` replaces this
mixture. Omitted species start at zero. Version 2 checkpoints record the
modern model and shielding length. Version 1 checkpoints require
`--abel.model=abel97` and the original eight transported species.

### Reactions and rates

The implementation keeps the Abel reaction indices for the first 19
collisional channels and the nine prescribed photon channels. The modern
model adds the following reactions, with each arrow a separate channel.

| Reactants and products | Rate choice |
| --- | --- |
| D + H⁺ ⇌ D⁺ + H, D⁺ + H₂ ⇌ HD + H⁺ | [Faure et al. (2024), Table 1](https://doi.org/10.1093/mnras/stae994), D4, D3, D5 and D6 |
| D + H₂ ⇌ HD + H, D + H⁻ → HD + e⁻ | [Smith et al. (2017)](https://arxiv.org/pdf/1610.09591#page=6), k54–56 |
| D + e⁻ → D⁺ + 2e⁻, D⁺ + e⁻ → D + γ, D + γ → D⁺ + e⁻ | Hydrogenic ionization and recombination as in [Grackle 3.4.1](https://github.com/grackle-project/grackle/blob/grackle-3.4.1/src/clib/solve_rate_cool_g.F#L2150-L2199) |
| HD + γ → H + D | Solomon process, [Wolcott-Green & Haiman (2011), Eq. 7](https://arxiv.org/pdf/1009.1087#page=4) |
| H + H + M → H₂ + M, M = H, H₂ | Forrey (2013) and Cohen–Westberg, [Grackle k22 option 5 and k21](https://github.com/grackle-project/grackle/blob/grackle-3.4.1/src/clib/rate_functions.c) |
| H + M → H⁺ + e⁻ + M, M = H, He | Lenzuni et al., Grackle k57 and k58 |

Atomic H and He use the [Nyx rates, Table A1](https://academic.oup.com/view-large/54868146)
with case A recombination. The modern molecular rates use Faure et al.
for radiative attachment, H₂⁺ charge transfer and mutual neutralization,
Kreckel et al. for associative detachment, Latif et al. for radiative
association, Savin et al. for H₂ charge transfer and Trevisan & Tennyson
for electron dissociation. The H₂–H dissociation coefficient includes
direct dissociation and tunneling. See [Glover (2015)](https://arxiv.org/abs/1504.00514)
for these uncertainties and the H⁻ detachment fit. H₂⁺ dissociative
recombination uses [Hassaine et al., Eq. 10 and Table 2](https://arxiv.org/pdf/2507.14602#page=6)
for the vibrational ground state with a thermal rotational population.

The temperature bounds in [the rate evaluator](../src/abel_rates.cpp) matter.
For example, the Hassaine fit is used up to 4000 K, the Martin fit from
500 to 45000 K, and the Faure hydrogen fits from 10 to 10000 K. The code
joins fits smoothly to fallback expressions outside their intervals.
Forrey's three-body fit is extrapolated outside 300–10000 K. These choices
allow continuous integration across fit boundaries. They do not establish
physical accuracy over the full numerical temperature range.

### Energy and radiation

The two Rosenbrock stages evaluate rates and heat at their own composition
and temperature. The chemical Jacobian holds the coefficients fixed,
including shielding and density-dependent fits, and differentiates the
mass-action factors. Eight independent increments determine all twelve
changes by conserving H, He, D and charge. For example, each HD molecule
removes one H nucleus and one D nucleus from the atomic pools. Energy is
advanced at fixed volume with the hydro gamma, including the translational
contribution from all particles. Molecular rotational transitions enter
the cooling function. The ideal gas EOS still uses constant gamma.

* H₂ line cooling includes collisions with H, H₂, He, H⁺ and electrons
  at fixed 3:1 ortho/para ratio. HD uses collisions with H. The rates
  bridge the low-density and LTE limits and subtract the line emission
  evaluated at the CMB temperature, allowing either heating or cooling.
  See [Glover & Abel (2008)](https://arxiv.org/pdf/0803.1768#page=9),
  [Glover (2015), Appendix A](https://arxiv.org/pdf/1501.05960#page=13)
  and [Grackle's cooling coefficients](https://github.com/grackle-project/grackle/blob/grackle-3.4.1/src/clib/rate_functions.c#L936-L1129).
* Molecular formation deposits energy according to
  [Glover & Savin (2009)](https://arxiv.org/pdf/0809.0780#page=20) and
  [Omukai (2000)](https://arxiv.org/pdf/astro-ph/0003212#page=7).
  Three-body formation releases 4.48 eV per molecule. The exchange terms
  use 43 K and 462 K energy defects, with 419 K for neutral exchange
  from their difference. See [Galli & Palla (2002)](https://arxiv.org/pdf/astro-ph/0202329#page=4).
* Above 1.34 × 10⁻¹⁴ g cm⁻³ the model applies density-dependent H₂ line
  escape and collision-induced emission with continuum attenuation
  from [Ripamonti & Abel (2004), Eq. A1](https://arxiv.org/pdf/astro-ph/0311355#page=16).
  The emission fit is intended for dense molecular gas in approximately
  spherical collapse. Its temperature factor is capped at 10000 K here.
* `--abel.shieldingLength` gives a physical length in cm. Zero selects
  optically thin photorates. A positive length estimates local columns
  from number density times length. H₂ self-shielding follows
  [Wolcott-Green et al. (2011), Eq. 10](https://arxiv.org/pdf/1106.3523#page=7).
  HD includes self-shielding and overlap with H and H₂ using
  [Wolcott-Green & Haiman, Eqs. 8 and 11–12](https://arxiv.org/pdf/1009.1087#page=5).
  Only the Lyman–Werner dissociation rates and their associated heating
  are attenuated. HD uses the same energy per dissociation as H₂.
  This is a local column estimate with a prescribed external spectrum.

The standalone API is in [abel_modern.hpp](../include/abel_modern.hpp).
Use `abel::modern::Densities` in particles per cm³ with the original nine
indices followed by `D`, `Dp` and `HD`. Pass this state to
`abel::modern::advanceThermal` with internal energy density in erg cm⁻³.
Use `abel::modern::shieldedRates` for the coefficients in a local radiation
field and `abel::modern::thermalRates` for the signed heat budget.

## Original Abel model

[Abel, Anninos, Zhang & Norman (1997)](https://doi.org/10.1016/S1384-1076(97)00010-9)
describe low-density primordial gas, roughly below 10⁴ particles per cm³.
The [chemistry library](../include/abel.hpp) implements their full network from
[Appendix A, Tables 1–4](https://arxiv.org/pdf/astro-ph/9608040#page=24).
It tracks H, H⁺, H⁻, H₂, H₂⁺, He, He⁺, He²⁺ and electrons. All 19 two-body
channels and all nine photoreactions have separate coefficients. Both H⁻
and H₂⁺ evolve in time.

## Coupled hydro

For the original model use `--abel.hydro=true --abel.model=abel97` with Newtonian ideal-gas hydro. The switch is
off by default. This small octree Sod run has a prescribed ionizing field.

```sh
build/octoII --hpx:threads=1 --output.enabled=false \
    --run.problem=sod --amr.layout=octree --grid.cellsPerAxis=4 \
    --abel.hydro=true --abel.model=abel97 --abel.spectrum=20:1e8 --run.finalTime=1e-5
```

The source works with RK and ADER on nonrotating uniform grids and AMR.
See [self-gravity and expansion](#self-gravity-and-expansion) for 3D runs.
The gas retains the Euler
solver's constant γ. In the original model the optically thin radiation field is external and
uniform. There is no attenuation, radiative transfer feedback
or high-density three-body chemistry.

| Parameter | Abel 1997 default | Meaning |
| --- | --- | --- |
| `hydro.densityUnit` | 1e-24 | g cm⁻³ per density unit |
| `hydro.velocityUnit` | 1e6 | cm s⁻¹ per velocity unit |
| `abel.timeUnit` | 1e11 | seconds per code time |
| `abel.initial` | `{{0.7599,H},{0.0001,H+},{0.24,He}}` | uniform initial mass fractions |
| `abel.spectrum` | empty | comma-separated photon bins such as `15:1e7,60:2e6` |
| `abel.lymanWernerFlux` | 0 | specific energy flux at 12.87 eV |
| `abel.orthoParaRatio` | 3 | direct dissociation ortho/para ratio |
| `abel.redshift` | 0 | CMB redshift for Compton exchange |
| `abel.tolerance` | 1e-4 | embedded error tolerance |
| `abel.maxEnergyFraction` | 0.1 | fractional thermal energy change budget per hydro step |

The original model supplies `hydro.composition=H,H+,H-,H2,H2+,He,He+,He++`
and infers eight species. An explicit permutation is allowed. Quote a
mixture containing braces on the command line. Choose units so the
initial and evolving temperatures stay within 1–10⁸ K. A very cold
ambient gas in a blast test may require a larger velocity unit.

At each volume quadrature point, chemistry acts for half a step before
and after transport. AMR applies the split over the synchronization
interval, including the fine steps and conservative flux corrections.
Each solve holds mass and momentum fixed and computes
`T = (γ − 1) u / (k_B Σ nᵢ)` with free electrons included and thermal
energy density `u` in erg cm⁻³. The solver uses the dual-energy recovery
rule, projects the changes in partial densities, total energy and
entropy tracer, and checks charge and positivity. The first source
step can change the pressure used in the flux calculation. A failed
step restores the original gas and mixture. Each half step can use
half the energy budget. Rejection halves the proposed interval, with
a limit of 24 retries.

`abel_heat` reports the volume-integrated signed source in code units
over the current run segment. The conservation check includes this
amount. Restarts read the stored species instead of applying the
initial mixture again. The checkpoint records the source version,
units, redshift, reduced photo and heating rates, and integration
controls. Reuse the same settings to resume.

## Abel 1997 heating and cooling

`abel::environment(bins, fluxLW, orthoPara, redshift)` reduces the spectrum
once. `abel::thermalRates(n, kelvin, field)` reports each term in
erg cm⁻³ s⁻¹. Its `net()` is positive for heating. For a standalone
constant-volume parcel, `abel::advanceThermal(n, u, gamma, seconds, field)`
updates both arguments on success. The two stages use the same
chemical Jacobian factorization as the fixed-temperature solver,
with the thermal row and column omitted from the approximate Jacobian.
The explicit trapezoidal energy update uses each stage's abundances
and temperature. The error estimate includes the thermal correction
relative to the old energy. As in [Anninos et al. §3](https://arxiv.org/pdf/astro-ph/9608041#page=9),
each accepted source substep changes thermal energy by at most 10%.

* [Anninos et al. Appendix B](https://arxiv.org/pdf/astro-ph/9608041#page=19)
  supplies collisional excitation and ionization, radiative and
  dielectronic recombination, bremsstrahlung and signed Compton
  exchange with the 2.73(1 + z) K background. We follow the printed
  He abundance factors, including the singly weighted He²⁺ term in
  bremsstrahlung.
* The H₂ line term uses [Lepp & Shull Table 1](https://adsabs.harvard.edu/pdf/1983ApJ...270..578L#page=4),
  the fit named in that appendix. It bridges low and high density
  rotational and vibrational emission for collisions with H and H₂.
  The fit is extrapolated outside 100–10⁵ K.
  [Abel et al. §6.1](https://arxiv.org/pdf/astro-ph/9608040#page=17)
  discuss a newer Martin et al. fit and warn of order-of-magnitude
  differences above 10 cm⁻³. Those newer coefficients are not in
  the Abel paper.
* Low-density formation cooling uses 3.53 eV per reaction 8 and
  1.83 eV per reaction 10. We follow the text of §6.1. The displayed
  formula gives 1.38 and omits k₁₀. We also debit the threshold energies
  for charge exchange (1.83 eV for reaction 11), dissociation
  (4.476 eV for 12 and 13), and H⁻ detachment (0.755 eV for 14 and 15).
* Photoionization deposits the excess over 13.6, 24.6 and 54.4 eV
  for H, He and He⁺. [Equations (16)–(17)](https://arxiv.org/pdf/astro-ph/9608040#page=17)
  give the Solomon energy of 6.4 × 10⁻¹³ erg per dissociation
  and the excess-energy integral for direct H₂ dissociation. We
  integrate the para and ortho bands separately. Reactions 23–26
  change abundances without an additional heat prescription.

## Abel 1997 transport API

Link the CMake target `chemistry` and include `abel.hpp`. Construct the
mapping once per composition. Use exactly one pure field for each of the
eight massive species, in any order. The input span stores all cells of
the first species, then all cells of the second, and so on. Partial mass
densities must be physical g cm⁻³. Convert code units before calling.

```cpp
auto const composition = chemistry::Composition::parse("H,H+,H-,H2,H2+,He,He+,He++");
abel::Network const network(composition);
auto const k = abel::rates(300.);    // K, no incident radiation
std::array<double, 8> rho{1.4e-24, 1.4e-27, 0., 0., 0., 4.5e-25, 0., 0.};
network.advance(rho, 0, k, 1.e12);    // cell 0, seconds
auto const n = network.densities(rho, 0);
double const moleculesPerCm3 = n[abel::H2];
```

The mapping uses `chemistry::Particle::mass()` in
[atomic mass units](https://physics.nist.gov/cgi-bin/cuu/Value?u%7Csearch_for=u).
Free electrons follow charge neutrality. A negative electron count is
invalid. A failed step leaves the supplied fields unchanged.

For a standalone gas parcel, supply nine number densities in cm⁻³ directly
as `abel::Densities`, indexed by the species enum. `abel::source(n, k)`
returns dn/dt in cm⁻³ s⁻¹. `abel::advance(n, k, seconds)` returns new
number densities. These calls conserve the input net charge. Rates are
fixed for the requested interval and may be reused across cells at the
same temperature and radiation field. The caller supplies the temperature
and controls when to update rates in this fixed-rate interface.

## Abel 1997 rates and radiation

`abel::rates(kelvin, photo)` accepts 1 through 10⁸ K. The returned
`collision[i]` is kᵢ₊₁ in cm³ s⁻¹ and `photo[i]` is kᵢ₊₂₀ in s⁻¹.
The optional `abel::PhotoRates` array defaults to zero. Its entries, in
order, are H, He and He⁺ ionization, H⁻ detachment, H₂ ionization,
H₂⁺ dissociation to H + H⁺, H₂⁺ ionization to two H⁺ and an electron,
then Solomon and direct H₂ dissociation.

For an optically thin spectrum, `abel::photoRates(bins, fluxLW, orthoPara)`
computes the array using [§4, equations (7)–(12)](https://arxiv.org/pdf/astro-ph/9608040#page=9).
Supply a representative energy in eV and the angle-integrated photon
flux **already integrated over the bin** in cm⁻² s⁻¹. Each bin contributes
its flux times the cross section. Resolve thresholds and the narrow bands
of k28 when choosing bins. Supply the specific energy flux at 12.87 eV
in erg cm⁻² s⁻¹ Hz⁻¹ separately for k27, which assumes a flat local
Lyman–Werner continuum. The final argument is the H₂ ortho-to-para
number ratio used for k28. Alternatively pass preintegrated local rates
directly, including any attenuation.

Three choices resolve issues in the preprint tables.

* For k13 the Dove–Mandy factor (1 + 0.2472 T)³·⁵¹² divides the result
  outside the exponential, as in [Grackle’s case 0](https://github.com/grackle-project/grackle/blob/main/src/clib/rate_functions.c#L245-L259).
  T here is in eV. We keep Abel's rounded prefactor and evaluate the
  fit continuously below 0.3 eV.
* The hydrogenic cross sections for k20 and k22 use (νₜₕ/ν)⁴,
  consistent with [Nahar, equation (28)](https://www.mdpi.com/2218-2004/9/4/73).
  At threshold the analytic limit is 6.30 × 10⁻¹⁸/Z² cm².
* For k25 the printed polynomial in ln(ν/Hz) gives about 10⁻⁷ cm²
  near 11 eV. We use [Tegmark et al., equation (39)](https://arxiv.org/pdf/astro-ph/9603007#page=21),
  fitted to the same Stancil ground-state data, with a peak of
  7.401 × 10⁻¹⁸ cm² at 11.05 eV.

## Integration and checks

[Anninos et al., equations (10)–(12)](https://arxiv.org/pdf/astro-ph/9608041#page=5)
give the hydrogen, helium and charge constraints. We apply these to
increments, retaining the stored trace populations. Each substep uses
[Verwer et al. ROS2, equation (3.4)](https://ir.cwi.nl/pub/1252/1252D.pdf#page=5)
with γ = 1 + 1/√2. The analytic mass-action Jacobian gives one pivoted
factorization shared by both stages, 6 × 6 for Abel 1997 and 8 × 8 for the modern model. A negative stage or final
density causes a retry with a shorter step.

The optional tolerance (default 10⁻⁴) bounds the difference between
the two embedded estimates in each substep, divided by the larger of
the old and new species densities plus 10⁻¹⁰ times the largest initial
density. It is a local error control. A maximum of 100,000 attempts
bounds the work per call.

Build `octoII`, `octoII_tests` and `abel_hydro_tests`, then run
`ctest --test-dir build -R '^(Abel|Problems[.]Abel)' --output-on-failure`.
[Hydro tests](../tests/test_abel_hydro.cpp) cover pressure feedback, retries,
AMR subcycling, option serialization and checkpoint continuation.
[The chemistry tests](../tests/test_abel.cpp) check each reaction, rate
fits, photo thresholds, field ordering and analytic solutions.
Independent [SciPy Radau](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.Radau.html)
integrations provide two reference states, a fixed 300 K parcel and a
helium gas cooling from 100,000 K to 54,667.929 K over 3 × 10¹⁰ s.

## Grackle comparison

The optional [comparison test](../tests/test_abel_grackle.cpp) evolves each
parcel in OctoII and through Grackle's local C API. Use a double
precision [Grackle 3.4.1](https://github.com/grackle-project/grackle/releases/tag/grackle-3.4.1)
installation. The reference run used the release archive with SHA-256
`ad1d5f1999f6ca18c093de5d9ce277af6dbf17426f310fda27b9453aa76ee5da`,
`GRACKLE_USE_DOUBLE=ON` and `GRACKLE_USE_OPENMP=OFF`. To add this test to
a configured OctoII build, set `GRACKLE_PREFIX` to that installation.

```sh
export PKG_CONFIG_PATH="$GRACKLE_PREFIX/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
cmake -S . -B build -DBUILD_TESTING=ON -DOCTOII_GRACKLE_TESTS=ON
cmake --build build --target abel_grackle_tests
ctest --test-dir build -V -R '^Abel[.]Grackle$'
```

The four constant-volume calculations each take 128 equal external steps
with independent internal subcycling. They start at the same temperature
using each solver's EOS. The Grackle settings include primordial level 3,
radiative cooling, Forrey three-body formation, Lique H₂–H cooling, z = 0,
γ = 5/3, X = 0.76 and D/H = 2.5 × 10⁻⁵ by number. No external UV, metals,
or dust are present. The reference code units are 1.67262171 × 10⁻²⁴ g cm⁻³,
10¹⁷ cm and 10¹² s. Grackle normalizes D as a tracer, omits D⁺ from charge
balance, and accounts for H₂ heat capacity. OctoII includes D⁺ in the
electron count and both nuclei of HD in the element constraints.

Differences below are absolute differences divided by Grackle's result.
The formation columns compare the change per initial H nucleus, including
the full number of molecules produced, with no factor of two.

| Initial nH (cm⁻³), T (K), duration (yr) | Observable | OctoII | Grackle | Difference |
| --- | --- | ---: | ---: | ---: |
| 10, 2000, 10⁶ | H₂/H gain | 6.75417e-5 | 7.91079e-5 | 14.62% |
| 1000, 150, 3000 | HD/H gain | 2.00185e-7 | 2.25123e-7 | 11.08% |
| 10000, 90, 30000 | Temperature drop (K) | 18.8554 | 18.8788 | 0.124% |
| 1, 15000, 10000 | Electron loss per H | 0.0930577 | 0.0926420 | 0.449% |

Final temperatures differ by at most 2.88% and electron abundances by
at most 0.45% in these four runs. The test checks both the final abundances
and the changes shown above. The main signals have separate bounds of
20%, 20%, 1% and 2%. These are regression bounds for distinct rate sets.
Hot trace H₂/H and HD/H differ by factors of 2.26 and 2.14. Their absolute
differences are below 10⁻⁷ and 10⁻¹¹ respectively.

**Warm HD is sensitive to Grackle's code units.** In the first parcel the
final HD/H is 5.404 × 10⁻⁹ in OctoII and 1.912 × 10⁻¹⁰ in Grackle,
a factor of 28.3. Refining to 4096 external steps still gives a factor
of 28.0. Grackle 3.4.1's [k54 function](https://github.com/grackle-project/grackle/blob/grackle-3.4.1/src/clib/rate_functions.c#L640-L655)
returns the physical fit for D + H₂ → HD + H without dividing by the
[two-body code unit](https://github.com/grackle-project/grackle/blob/grackle-3.4.1/src/clib/initialize_rates.c#L243-L253).
The test retains an absolute bound of 10⁻⁸ here. It repeats the warm parcel
with a one-second time unit and the same velocity unit, so the two-body
unit is unity. Unmodified Grackle then gives HD/H = 6.186 × 10⁻⁹, within
12.7% of OctoII, checked against a 20% relative bound. Rate floors
also depend on code units, so this repeat is specific to the warm run.
In a separate diagnostic, multiplying only Grackle's k54 table by 10¹²
at the original units gave 6.145 × 10⁻⁹. The regression test leaves the
reference tables unchanged.

The comparison exercises optically thin homogeneous gas. Tests for
dense gas, shielding, hydro splitting and restart use independent
conservation and source checks within OctoII.

## Self-gravity and expansion

Both Abel networks can react during the 3D ideal-gas AMR step. For example,
this runs an expanding periodic gas with self-gravity and a prescribed
ionizing spectrum.

```sh
build/octoII --hpx:threads=1 --output.enabled=false --run.problem=sod_3d --grid.cellsPerAxis=4 --amr.levels=1 \
  --gravity.selfGravity=true --abel.hydro=true --abel.spectrum=20:1e6 \
  --hydro.densityUnit=1e-22 --hydro.velocityUnit=1e6 --abel.timeUnit=1e14 \
  --grid.scale.initial=0.75 --grid.scale.rate=5000 --run.finalTime=2.5e-5
```

Use `sod_3d` or `sedov_3d` with the periodic unit cube for live expansion.
Omit the scale options for a stationary domain, or omit gravity to run
expansion alone. A prescribed rate or the existing Friedmann clock controls
the background. The Poisson source is the density contrast of the gas.
The supplied density, velocity and time units imply a length unit of
`velocityUnit * timeUnit` and a gravitational constant of
`G_cgs * densityUnit * timeUnit^2`. Choose a background consistent with
the gas and any homogeneous components of the intended model.

Following the [supercomoving equations of Martel & Shapiro](https://academic.oup.com/mnras/article/297/2/467/988380)
and the [split sources used by Nyx](https://amrex-astro.github.io/Nyx/docs_html/NyxSplitting.html),
hydro drifts over the integral of `dt/a^2`, gravity kicks over the integral
of `dt/a`, and the two local network calls each use half the physical
step in seconds. They use the starting and ending scale factors, respectively.
Each call divides the stored partial densities by `a^3` and thermal energy
density by `a^5` before the usual code-to-cgs conversion. The returned
increments use the inverse conversions. Adiabatic cooling is already
in the hydro variables. The CMB follows `z = 1/a - 1` in place of the
fixed `abel.redshift`. The imposed spectrum and shielding length retain
their physical units, as do the rates. See also the
[Grackle unit conventions](https://grackle.readthedocs.io/en/latest/Reference.html).

For a scaled run, `abel_heat` is the signed thermal source in stored
energy units. The energy balance uses `E + a W`, where W is the binding
energy density of the comoving Poisson solution. With
`w = integral(dt/a) / integral(dt/a^2)`, the separate `expansion_work`
increment is `(w-a_start) W_start + (a_end-w) W_end`.
A rejected step discards the trial species, energy and clocks together.
Gas-only gravity with expansion uses checkpoint format 14.

### Live expansion from 2LPT

A single realization initializes both the gas and the cold particles.
For a small periodic example with local FFTW, run

```sh
build/octoII --hpx:threads=1 --run.problem=cosmology_3d --lpt.live=true \
  --grid.cellsPerAxis=4 --amr.blockSize=2 --grid.boxLength=8 \
  --grid.scale.initial=.02 --lpt.closePack=true --initial.particleCount=128 \
  --lpt.sigma8=.02 --abel.hydro=true --checkpoint.interval=1 --run.finalTime=3
```

The generator and the Friedmann clock share the flat `lpt.*` cosmology.
Elapsed time is in Mpc/c. The network derives density, velocity, time
and redshift from this frame. Either Abel model works. Omit the Abel
options for an adiabatic control. Without `--lpt.live=true` the coupled
solver keeps the initial epoch fixed and uses physical gas variables.

As in [Nyx, section 3](https://ccse.lbl.gov/Publications/almgren/nyx.pdf),
both components source the same periodic field. OctoII uses the existing
particle solver's conformal kicks, split at the physical midpoint.
The particle drift uses the full supercomoving interval. Gas transport
uses that interval divided by the comoving box length because the mesh
has unit width. The gas energy balance includes the particle kinetic
energy per comoving volume. `abel_redshift` reports the final CMB redshift.

In a live gas and particle run with Abel, a gravitational kick changes
momentum and kinetic energy locally. The remaining difference from the
potential work, and the change in binding energy when the mesh changes,
are numerical corrections. A particle's host cell can change without any
physical cooling of its gas. Charging that cell alone could remove almost
all its heat and take the next Abel call below 1 K.

OctoII now shares each correction in proportion to gas mass within each
leaf patch. For cell masses `m_i` and patch correction `Q`, the common
specific energy increment `Q / sum(m_i)` minimizes `sum(m_i * du_i^2)`
at fixed total. This prescription depends on patch size. It keeps the
patch energy budget before the usual conservative heat redistribution,
leaves the chemistry source local and retains the 1 K network limit.

With distributed 2LPT and an AMR launcher configured, enable
`OCTOII_LONG_ABEL_TESTS` to run `AmrDistributed.Live2LPT.modern`.
It compares the full `sigma8=0.78`, `t=18` history on one and two
localities and both restart directions. The short `modern_early`
control still ends at `t=2.1968`. Before the correction its restart
interval had one layout change, 204 remote particle steps and 95 owner
reassignments. With the correction both short checkpoints have the same
29 leaf patches, 182 remote particle steps and no reassignments. The full
test requires both regridding and particle crossings during drift.

To resume, keep the same live setting, cosmology, box, mesh and network
and pass `--checkpoint.restart=cosmology_3d_gravity_dm.1.chk.h5` with a
later final time. Format 15 saves the synchronized particles, gas and
partial densities, the signed expansion state and the baryon and cold
fractions. A restart skips 2LPT generation. Live expansion excludes
star formation and ROCKSTAR catalogues.
