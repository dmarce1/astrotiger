# OPAL and TOPS stellar opacities

AstroTiger includes the 126 Type 1 GN93hz Rosseland mean tables from
[Iglesias & Rogers (1996), ApJ 464, 943](https://doi.org/10.1086/177381).
For the same 126 compositions, [LANL TOPS](https://aphysics2.lanl.gov/apps/)
supplies gray Planck mean absorption from ATOMIC. See
[Colgan et al. (2016), §2.8](https://doi.org/10.3847/0004-637X/817/2/116)
and [Medin et al. (2016), §4.3](https://doi.org/10.3847/0004-637X/832/2/102).
[Jiang & Blaes (2020), p. 4](https://iopscience.iop.org/article/10.3847/1538-4357/aba4b7/pdf#page=4)
also pair OPAL Rosseland means with TOPS Planck means.

The relative metal abundances follow Grevesse & Noels (1993).
Hydrogen and metal mass fractions `X` and `Z` may vary. Helium makes up
the balance. These data do not cover Type 2 carbon or oxygen enhancements,
conductive opacity, or frequency groups.

## Choosing an interface

Include [opacities.hpp](include/opacities.hpp). For either mass coefficient in
cm²/g, pass density in g/cm³ and temperature in K.

```cpp
double const kR = opalRosseland(1.e-3, 1.e6, .70, .02);
double const kP = topsPlanck(1.e-3, 1.e6, .70, .02);
```

This is table 73 at log T = 6, log R = −3. Its log opacity is 0.585,
so `kR` is about 3.846 cm²/g. Interpolating TOPS between 0.08 and
0.09 keV gives `kP` of about 22.11 cm²/g.

For gray transport, pass density in code units and either an EOS temperature
in K or ideal-gas thermal energy density in code units.

```cpp
auto const eosOpacity = opalOpacities(rho, temperatureK, X, Z);
auto const gasOpacity = opalOpacities(rho, e, mu, gamma, X, Z);
solveImplicitRadiation(uR, uG, rho, mu, gasOpacity, gamma, dt);
```

Both return `Opacities` in inverse code lengths. The ideal-gas form uses
the same temperature conversion as the analytical `opacities` model.
The temperature form lets a nonideal EOS supply the temperature. It does
not change the thermodynamic closure in the implicit exchange solver.

* `chi` is the total OPAL Rosseland mass extinction multiplied by the CGS
  mass column across one code length. It already includes scattering.
* `kappa` is the TOPS Planck mass absorption multiplied by the same
  column. The two means have different weightings and `kappa` can exceed
  `chi`.
* `scattering` uses the existing electron scattering fit capped at `chi`.
  Neither table supplies a separate gray scattering coefficient.

The existing analytical model and prescribed benchmark opacities are
unchanged. Select OPAL explicitly at the call site.

## Domain and interpolation

All logarithms are base ten. The 70 OPAL rows span 3.75 ≤ log T ≤ 8.70.
The 19 columns span −8 ≤ log R ≤ 1 for
`R = rhoCgs / (temperatureK / 1e6)^3`. The available domain is irregular.
Inputs must satisfy 0 ≤ Z ≤ 0.10 and 0 ≤ X ≤ 1 − Z.

OPAL interpolates log opacity bilinearly in log T and log R, as in
[AMRVAC’s OPAL implementation](https://amrvac.org/mod__opal__opacity_8t_source.html).

TOPS interpolates log absorption bilinearly in log T and log density.
The grid has 73 temperatures and 1,729 states per composition. Density
nodes use the five significant digits printed by TOPS. Between bands, both
rows must cover the requested density. At a temperature node only that
row contributes.

| kBT in keV | Density in g/cm³ | Rows |
| --- | --- | --- |
| 0.0005–0.0035 | 1e−12 to 1e−2 | 10 |
| 0.004–0.015 | 1e−12 to 1 | 9 |
| 0.02–0.175 | 1e−10 to 1e2 | 13 |
| 0.2–0.7 | 1e−8 to 1e4 | 13 |
| 0.8–2.625 | 1e−6 to 1e5 | 16 |
| 2.75–60 | 1e−4 to 1e7 | 12 |

Both means use linear composition interpolation of the logarithm as in
[Paxton et al. (2011), §4.3, p. 7](https://doi.org/10.1088/0067-0049/192/1/3).
For two adjacent metallicities, interpolate at fixed X through their last
shared constant-X track (0.95 or 0.90). Closer to pure hydrogen, AstroTiger
holds the fractional distance from that track to the helium-free edge fixed
on each metallicity layer. This keeps both samples inside the composition
grid, even where the upper layer ends at X = 0.90.

Each mass lookup requires positive finite density and temperature.
Unphysical states raise `std::invalid_argument`. A query outside the grid,
an OPAL blank or 9.999, or a TOPS cell with a flagged density substitution
raises `std::out_of_range` if the affected node contributes. TOPS explicitly
reported 24 substitutions. The [LANL FAQ, Q10](https://aphysics2.lanl.gov/static/opacdocs/opac-faq.html)
also discusses repeated values near the limits of a table.

For nonvacuum states, `opalOpacities` requires **both** lookups to succeed.
In particular, TOPS starts at about 5,802 K, above the first OPAL row at
5,623 K. There is no extrapolation or fallback to the analytical model.
The wrappers return zero coefficients in vacuum (zero density and, if
supplied, zero thermal energy). Each standalone lookup retains its own
domain.

## Reproducing the tables

[GN93hz, dated 10/03/95](https://github.com/amrvac/amrvac/blob/bc9a72d29990551f9eaa7d6a4b0af26b433d1220/src/tables/OPAL_tables/GN93hz)
is the original OPAL data file mirrored by AMRVAC. Only numerical data are
used. The [converter](src/opal/generate.py) checks the source digest, groups
the tables by Z and stores each three-decimal logarithm as an exact signed
16-bit integer in units of 0.001. The 167,580 slots take 335,160 bytes
before composition metadata. The tables are read-only and require no file
access, allocation or network transfer during a lookup.

To regenerate from the repository root, run

```sh
curl -fsSL https://raw.githubusercontent.com/amrvac/amrvac/bc9a72d29990551f9eaa7d6a4b0af26b433d1220/src/tables/OPAL_tables/GN93hz -o /tmp/GN93hz
python3 src/opal/generate.py /tmp/GN93hz
git diff --exit-code -- src/opal
```

The TOPS queries used mass fractions. The 19 relative metal fractions in
GN93hz sum to 1.000001 from rounding. Each was divided by that sum and
multiplied by Z. Elements with zero mass fraction were omitted.

To regenerate the compiled TOPS data from the collected
`TOPS_GN93_Planck.zip` archive, use Python 3.11 or newer. The archive
is only needed for regeneration.

```sh
unzip -p TOPS_GN93_Planck.zip Planck.csv > /tmp/Planck.csv
python3 src/tops/generate.py /tmp/Planck.csv
git diff --exit-code -- src/tops
```

The [converter](src/tops/generate.py) checks the CSV digest, table
numbers, mass fractions and grid. It converts keV to kelvin using the
exact SI ratio of 1.602176634e−16 J/keV to 1.380649e−23 J/K. It stores
217,830 valid values and 24 missing markers as 32-bit integers in packed
temperature rows (871,416 bytes before grid metadata). Rounding the log
absorption to 1e−8 changes a valid node by at most 1.16e−8 in relative
terms. This bound covers storage only. Interpolation and the physical
model introduce separate uncertainties.

[The tests](tests/test_opal.cpp) cover reference values, interpolation,
unsupported cells, the code-unit conversions and a conservative implicit
radiation exchange step.
