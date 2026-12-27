# Abel primordial chemistry

[Abel, Anninos, Zhang & Norman (1997)](https://doi.org/10.1016/S1384-1076(97)00010-9)
describe low-density primordial gas, roughly below 10⁴ particles per cm³.
The [chemistry library](include/abel.hpp) implements their full network from
[Appendix A, Tables 1–4](https://arxiv.org/pdf/astro-ph/9608040#page=24).
It tracks H, H⁺, H⁻, H₂, H₂⁺, He, He⁺, He²⁺ and electrons. All 19 two-body
channels and all nine photoreactions have separate coefficients. Both H⁻
and H₂⁺ evolve in time.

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
and controls when to update rates. No hydro timestep, thermal energy,
cooling, shielding or radiation transport is changed automatically.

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

Run `ctest --test-dir build -R '^Abel\.' --output-on-failure` after
building `astrotiger_tests`. [The tests](tests/test_abel.cpp) check all
channels individually, the rate fits, photo thresholds, field ordering,
analytic solutions, and a 300 K gas parcel against an independent
[SciPy Radau](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.Radau.html) integration.
