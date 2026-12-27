# Abel primordial chemistry

[Abel, Anninos, Zhang & Norman (1997)](https://doi.org/10.1016/S1384-1076(97)00010-9)
describe low-density primordial gas, roughly below 10⁴ particles per cm³.
The [chemistry library](include/abel.hpp) implements their full network from
[Appendix A, Tables 1–4](https://arxiv.org/pdf/astro-ph/9608040#page=24).
It tracks H, H⁺, H⁻, H₂, H₂⁺, He, He⁺, He²⁺ and electrons. All 19 two-body
channels and all nine photoreactions have separate coefficients. Both H⁻
and H₂⁺ evolve in time.

## Coupled hydro

Enable `--abel.hydro=true` for Newtonian ideal-gas hydro. The switch is
off by default. This small octree Sod run has a prescribed ionizing field.

```sh
build/astrotiger --hpx:threads=1 --output.enabled=false \
    --run.problem=sod --amr.layout=octree --grid.cellsPerAxis=4 \
    --abel.hydro=true --abel.spectrum=20:1e8 --run.finalTime=1e-5
```

The source works with RK and ADER on uniform grids and AMR. Use fixed,
nonrotating coordinates without self-gravity. The gas retains the Euler
solver's constant γ. The optically thin radiation field is external and
uniform. There is no attenuation, radiative transfer feedback, cosmic
expansion or high-density three-body chemistry.

| Parameter | Coupled default | Meaning |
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

The driver supplies `hydro.composition=H,H+,H-,H2,H2+,He,He+,He++`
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

## Heating and cooling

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

## Use with transported species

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

## Rates and radiation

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
6 × 6 factorization shared by both stages. A negative stage or final
density causes a retry with a shorter step.

The optional tolerance (default 10⁻⁴) bounds the difference between
the two embedded estimates in each substep, divided by the larger of
the old and new species densities plus 10⁻¹⁰ times the largest initial
density. It is a local error control. A maximum of 100,000 attempts
bounds the work per call.

Build `astrotiger`, `astrotiger_tests` and `abel_hydro_tests`, then run
`ctest --test-dir build -R '^(Abel|Problems[.]Abel)' --output-on-failure`.
[Hydro tests](tests/test_abel_hydro.cpp) cover pressure feedback, retries,
AMR subcycling, option serialization and checkpoint continuation.
[The chemistry tests](tests/test_abel.cpp) check each reaction, rate
fits, photo thresholds, field ordering and analytic solutions.
Independent [SciPy Radau](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.Radau.html)
integrations provide two reference states, a fixed 300 K parcel and a
helium gas cooling from 100,000 K to 54,667.929 K over 3 × 10¹⁰ s.
