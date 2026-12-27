# OPAL stellar opacities

AstroTiger includes the 126 Type 1 GN93hz Rosseland mean tables from
[Iglesias & Rogers (1996), ApJ 464, 943](https://doi.org/10.1086/177381).
The relative metal abundances are fixed to Grevesse & Noels (1993).
Hydrogen and metal mass fractions `X` and `Z` may vary. Helium makes up
the balance. These data do not cover Type 2 carbon or oxygen enhancements,
conductive opacity, or frequency groups.

## Choosing an interface

Include [opacities.hpp](include/opacities.hpp). For a Rosseland mean mass
extinction coefficient in cm²/g, pass density in g/cm³ and temperature in K.

```cpp
double const kR = opalRosseland(1.e-3, 1.e6, .70, .02);
```

This is table 73 at log T = 6, log R = −3. Its log opacity is 0.585,
so `kR` is about 3.846 cm²/g.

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
* `kappa` remains the analytical Planck absorption fit. The separate
  `scattering` estimate uses the existing electron scattering fit capped
  at `chi`, as required by the exchange solver. Both are approximations.
  GN93hz does not supply either quantity separately.

The existing analytical model and prescribed benchmark opacities are
unchanged. Select OPAL explicitly at the call site.

## Domain and interpolation

All logarithms are base ten. The 70 temperature rows span 3.75 ≤ log T ≤ 8.70.
The 19 columns span −8 ≤ log R ≤ 1 for
`R = rhoCgs / (temperatureK / 1e6)^3`. The available domain is irregular.
Inputs must satisfy 0 ≤ Z ≤ 0.10 and 0 ≤ X ≤ 1 − Z.

The lookup interpolates log opacity bilinearly in log T and log R, as in
[AMRVAC’s OPAL implementation](https://amrvac.org/mod__opal__opacity_8t_source.html).
It uses linear composition interpolation, one of the approaches described by
[Paxton et al. (2011), §4.3, p. 7](https://doi.org/10.1088/0067-0049/192/1/3).
For two adjacent metallicities, interpolate at fixed X through their last
shared constant-X track (0.95 or 0.90). Closer to pure hydrogen, AstroTiger
holds the fractional distance from that track to the helium-free edge fixed
on each metallicity layer. This keeps both samples inside the composition
grid, even where the upper layer ends at X = 0.90.

The mass lookup requires positive finite density and temperature. Unphysical
states raise `std::invalid_argument`. A query outside the grid or one that
needs a blank or 9.999 entry raises `std::out_of_range`. Zero-weight
neighbors do not affect a valid node. There is no extrapolation or automatic
switch to a low-temperature opacity. The code-unit wrappers return zero
coefficients in vacuum (zero density and, if supplied, zero thermal energy).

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

[The tests](tests/test_opal.cpp) cover reference values, interpolation,
unsupported cells, the code-unit conversions and a conservative implicit
radiation exchange step.
