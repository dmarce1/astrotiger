# Radioactive ejecta and emergent light

Use `transport.py` for spherical, nonrelativistic ejecta in free expansion.
It needs only Python's standard library. From the repository root, run
`python3 -B tests/check_supernova_transport.py` to reproduce the reference
comparisons. A two-shell example with a nickel-rich core is

```python
from tools.physical_constants import SOLAR_MASS
from tools.supernova.transport import light_curve, line_847, spectrum

sun = SOLAR_MASS
edges = [0.0, 7e8, 1.2e9]                # cm/s
masses = [0.7*sun, 0.7*sun]                # g
isotopes = [{"ni56": 0.6*sun, "fe56": 0.1*sun}, {"si28": 0.7*sun}]
for e in light_curve(edges, masses, isotopes, [5, 15, 30, 60, 120]):
    print(e.day, e.deposited, e.luminosity, e.escaped)  # days and erg/s
    if e.radius is not None:
        print(spectrum(e, [4000, 5000, 6000]))        # erg/s/Angstrom
    print(line_847(edges, masses, isotopes, e.day, range(780, 917, 2)))
```

Supply complete isotope inventories in grams at the end of explosive
burning. Each lower-case map must sum to its shell's mass. Use an empty
map for a vacuum shell. Exclude the bound remnant. Times are increasing,
positive days since explosion in the ejecta frame. The model treats the
seconds of burning as instantaneous on the decay timescales and assumes
zero initial stored radiation. Feeding abundances already evolved for days
would apply decay twice. The model ignores the remnant as an absorber.

## What the powers measure

* `gamma` and `positrons` give electromagnetic decay power, excluding
  neutrinos. The Bateman solution evolves Ni-56, Co-56 and Fe-56 in grams,
  retaining initial cobalt and iron. Other species contribute to the mass
  column, with no additional sources. Mean lives are 8.76 and 111.4 days.
  Each nickel decay gives 1.73 MeV in gamma rays. Each cobalt decay gives
  3.57 MeV in gamma rays including annihilation and 0.12 MeV in locally
  trapped positron kinetic energy. See [Wygoda, Elbaz & Katz (2019),
  equations 5 and 10–12](https://arxiv.org/pdf/1711.00969#page=3).
* `escaped` measures gamma-ray leakage. `deposited` is the remaining gamma
  power plus positron power. The grey effective energy-loss opacity defaults
  to 0.025 cm²/g for electron fraction near 0.5. This thin-limit value is
  used at all depths as an approximation to Compton energy transfer.
  Multiple scattering and positron escape at very late times are omitted.
* `luminosity` measures emergent bolometric radiation after diffusion and
  expansion losses. It excludes escaping gamma rays. Integrating from
  explosion gives `generated_erg = escaped_erg + radiated_erg + work_erg +
  stored_erg`. The work term is radiation pressure work in the prescribed
  flow. It does not update the hydrodynamics.

Each shell has uniform density in velocity space, so physical densities
fall as time to the power −3 and optical depths as time to the power −2.
Spherical symmetry permits one viewing direction and all projected
impact parameters. The formal solution for uniformly distributed emitters
within a ray segment of depth d behind foreground depth f is
`exp(-f) (1-exp(-d))/d`. Each projected annulus is integrated in normalized
half-chord using `order` panels of three-point Gaussian quadrature. Source
weights are normalized within each shell. Only one ray is stored at a time.
Time and memory costs scale as O(order × shells² × epochs) and
O(shells + epochs), respectively, including internal time steps. Refine
velocity bins, increase `order` and halve `step_days` to check a new profile.

The optical model uses [Khatami & Kasen (2019), equations 6–10 and
section 2.2](https://arxiv.org/pdf/1812.06522#page=2). It evolves
`dE/dt = deposited - E/t - L` and `L = t E / D` with
`D = 9 κ M / (4 π³ c v)`. Here v is the maximum speed of a uniform
sphere with the binned mass and kinetic energy and κ defaults to
0.1 cm²/g. Centered time steps use midpoint heating and losses with
fully implicit losses for stiff steps that would otherwise give negative
retention of previously stored energy. This approximation assumes a fixed
radiation profile. It can miss the early dark phase and bias peak times
for central heating. Diffusion becomes unreliable after transparency.

## Spectra

`spectrum` uses the radius in cm at radial optical depth 2/3 and the
effective temperature in K from the emergent light curve. It returns a
Planck continuum per Angstrom at supplied wavelengths in Angstroms. When
the ejecta are too transparent, both photospheric fields become `None`
and calling `spectrum` raises `ValueError`. No opacity from individual
optical lines, non-LTE excitation or directional colors are inferred here.
The [Kromer & Sim (2009) ARTIS treatment](https://arxiv.org/pdf/0906.3152)
requires atomic data and a separate transport calculation.

`line_847` predicts the unscattered Co-56 847 keV line in photons/s
integrated within each pair of supplied keV edges. Following
[Leising (2022), section 3 and Appendix A](https://arxiv.org/pdf/2205.06348#page=19),
use one photon per cobalt decay and 0.069 cm²/g for removal by scattering.
The energy shift is first order in the projected speed toward the observer.
Each energy bin selects a slab along the ray and only that slab's emission
is integrated through the overlying column. A restricted band omits the
wings. The model neglects the Compton continuum, travel-time delays and
relativistic intensity corrections. The direct photons are a diagnostic
of the same decay chain and must never be added to the grey energy ledger.

## Verification scope

The tests compare decay rates with Wygoda et al.'s rounded coefficients
at four ages and check generated energy against cumulative decays. They
compare escape with [Noebauer & Sim (2019), Appendix A.1, equation 166
in the preprint](https://arxiv.org/pdf/1907.09840#page=96), check the
normalized parabolic transparent line and its blue excess with opacity,
and integrate the thermal spectrum to recover the bolometric power.
An independent complete-trapping integral checks diffusion convergence.

The end-to-end peak test uses the [Lucy (2005) Fig. 2
benchmark](https://www.aanda.org/articles/aa/pdf/2005/01/aa1656.pdf#page=11).
The uniform 1.39 solar-mass sphere expands to 10,000 km/s at the outer
edge. Its 0.625 solar masses of Ni-56 are pure inside 0.5 solar masses
and taper linearly in mass coordinate to zero at 0.75 solar masses. Four
shell averages resolve this taper. The test prints the grey peak alongside
Lucy's 15.3 days. The 2.5-day tolerance is a model comparison allowing for
different decay, transfer and time-of-flight approximations. It establishes
neither observational precision nor agreement with the entire Monte Carlo
light curve. No merger spectrum or measured supernova is fitted by these tests.
