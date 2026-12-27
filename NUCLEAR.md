# Nuclear reaction networks

Select one network per build. The default is `off`. A network adds the
`astro_nuclear` library, a `nuclear_burn` problem in the usual driver, and
the `nuclear_tests` target when testing is enabled. Existing hydro problems
continue to transport passive species. They do not run a burn or change
their checkpoint format.

| `ASTROTIGER_NUCLEAR_NETWORK` | Evolved nuclei | Reaction model |
| --- | ---: | --- |
| `aprox13` | 13 | Approximate alpha chain from helium to nickel |
| `he-burn-19am` | 19 | Helium burning with a proton-catalyzed carbon bypass |
| `cno_he_burn_34am` | 34 | CNO and helium burning, including beta decays |
| `ase-iron` | 28 | Helium burning with free neutrons and iron-group weak reactions |
| `net90` | 89 | Thermally coupled network with free-nucleon captures and an electron equation |

## One-zone burn

```sh
cmake -S . -B build_19 -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_NUCLEAR_NETWORK=he-burn-19am
cmake --build build_19 --target astrotiger nuclear_tests
ctest --test-dir build_19 -R '([.]Nuclear[.]|^Problems[.]Nuclear)' --output-on-failure
./build_19/astrotiger --run.problem=nuclear_burn --burn.density=1e7 \
    --burn.temperature=1e9 --burn.fuel='{{0.98,He-4},{0.02,C-12}}' --run.finalTime=1e-8
```

The burn holds density fixed and updates temperature using the fully ionized
[Helmholtz EOS](https://github.com/dmarce1/helmholtz). With no overrides it
burns pure `He-4` at 10⁷ g/cm³ and 10⁹ K for 10⁻⁸ s. Supply one isotope or a
single chemistry mixture by mass, with explicit mass numbers. Use `H-1` for
free protons and `neutron` for free neutrons where available. The driver
prints the final temperature in K, net specific energy change `delta_e` in
erg/g, electron fraction `Ye` and each final mass fraction `X` by charge
`Z` and mass number `A`.

### Reference output

The example above gave these results on MrCharlie with the pinned sources
in the CPU Release build at `f960629`. All five runs returned Ye = 0.5.
The three helium-based Microphysics networks agreed at the precision shown
for this short burn. The network-specific tests also exercise proton
capture, oxygen-15 decay and nickel-56 electron capture to distinguish them.

| Network | Final He-4 mass fraction | Final C-12 mass fraction | Temperature rise (K) | Net heat (erg/g) |
| --- | ---: | ---: | ---: | ---: |
| `aprox13` | 0.9799867052 | 0.0200132915 | 105339 | 7.77745 × 10¹² |
| `he-burn-19am` | 0.9799867505 | 0.0200132439 | 104987 | 7.75149 × 10¹² |
| `cno_he_burn_34am` | 0.9799867505 | 0.0200132439 | 104987 | 7.75149 × 10¹² |
| `ase-iron` | 0.9799867505 | 0.0200132439 | 104987 | 7.75149 × 10¹² |
| `net90` | 0.9799873054 | 0.0200126927 | 100581 | 7.42611 × 10¹² |

These are regression values for one initial state. The last digit can vary
with the compiler and hardware.

## Calling the library

Link `astro_nuclear` and include [nuclear.hpp](include/nuclear.hpp).
`nuclear::isotopes()` returns the provider's evolved nuclei as
`chemistry::Nuclide` values. Intermediate species in effective rates occupy
no slots. `nuclear::fuel(chemistry::Composition::parse("He-4"))` expands a
fuel mixture into that order. An unspecified isotope such as `He`, a
molecule, an ion, or an isotope missing from the network is an error.

Construct a `nuclear::Network` once and reuse it. The default order matches
`isotopes()`. A custom transport order can be passed as a span of nuclides
or a `chemistry::Composition` with exactly one pure isotope per slot and
each network nucleus represented once.

* `burn(rho, T, dt, X)` advances normalized mass fractions in place. Use
  g/cm³, K and seconds. Charge neutrality determines the incoming electron
  fraction from the nuclei. The composition must have positive `Ye`.
* `burnConserved(rho, dt, rhoX, internal, total)` takes partial mass
  densities and two distinct energy densities in erg/cm³. Gather one cell's
  values in transport order before calling it on species-major arrays.
  Internal energy must use the same Helmholtz reference. The solve recovers
  the temperature and adds the same heat per volume to both energies,
  preserving kinetic energy. Density and momentum are unchanged.

Both return the final temperature, net heat per mass and electron fraction.
A zero duration leaves the state untouched. Invalid states and failed solves
throw before committing any of the caller's updates.

## Rates and integration

The four C++ networks use the [Microphysics network implementations](https://github.com/AMReX-Astro/Microphysics/tree/99b9b47cdb6d0d459deefeacdd4d78639bbd5f93/networks)
and the [Strang burn interface](https://amrex-astro.github.io/Microphysics/docs/integrators.html).
VODE integrates the coupled species and energy equations with screening
(`screen5`) and thermal neutrino losses (`sneut5`). The `ase-iron` solve
keeps explicit rates throughout, with no switch to NSE. The build generates
the network header and constants from the upstream input files. Only
[AMReX Base headers](https://github.com/AMReX-Codes/amrex/tree/015c14b65715b277fbc54706ebe7455b196d2254/Src/Base)
are used. The local kernels do not start a second parallel runtime.

[net90](https://github.com/rmcabezon/net90/tree/1e5aa0fd64a1210a5d46eff4eb61721affc64012)
follows [García-Senz et al.](https://arxiv.org/abs/2403.03743). Its Fortran
step uses screening, θ = 0.7 and the upstream capture table. The supported
range is 10⁷ ≤ T < 10¹¹ K and 10⁶ ≤ ρ Ye ≤ 10¹¹ g/cm³. A step limits the
temperature change to 1% and the duration to 2 ms, retrying with a smaller
step on nonconvergence. Calls into Fortran are serialized per process because
the solver shares mutable module state.

[The net90 build adapter](src/nuclear/prepare_net90.py) embeds the original
binary table and makes targeted changes to a build-tree copy of the solver.
It returns failures to the caller, initializes Newton work arrays, separates
aliased solver arguments and fixes a skipped elimination row. It includes
both electron and positron captures in the charge equation and Jacobian,
and pairs each neutrino loss with the corresponding nucleon. The bridge
checks the independently evolved electron fraction against nuclear charge.
It computes heat from the binding energy change of the normalized output
and subtracts both escaping neutrino losses.

## Dependencies

Use Python 3.9 or newer for the build scripts and a Fortran compiler for
`net90`. The build uses the same installed or fetched Helmholtz library as
the hydro EOS. A source build of Helmholtz requires CMake 3.25 or newer.
For offline builds set `FETCHCONTENT_SOURCE_DIR_HELMHOLTZ` and either
`FETCHCONTENT_SOURCE_DIR_NET90` or both `FETCHCONTENT_SOURCE_DIR_MICROPHYSICS`
and `FETCHCONTENT_SOURCE_DIR_AMREX_HEADERS` to the corresponding pinned source
trees in [the build file](src/nuclear/CMakeLists.txt). No rate downloads or
external data files are needed at runtime.
