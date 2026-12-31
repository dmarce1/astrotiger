# Physical constants

[PhysicalConstants](../include/physical_constants.hpp) is the source for
Gaussian CGS constants, with kelvin and mole. Accessors return `long double`
by default and can return `double` or `float`. Derived quantities are computed
in `long double` during constant evaluation. Request the kernel's scalar type
at the call site. A quantity can round to zero or overflow in a narrower
floating-point format, so scale it in `long double` first when necessary.

The nominal solar conversions follow IAU 2015 B3. The solar mass in grams
inherits the uncertainty of the measured gravitational constant. The solar
geometric length uses the nominal mass parameter directly.

| Independent accessor | Published value in CGS | Unit and status | Source |
| --- | ---: | --- | --- |
| `speedOfLight` | 29979245800 | cm/s, exact | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `gravitationalConstant` | 6.67430e-8 | cm³/(g s²), measured | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `planck` | 6.62607015e-27 | erg s, exact | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `boltzmann` | 1.380649e-16 | erg/K, exact | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `avogadro` | 6.02214076e23 | 1/mol, exact | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `electronVolt` | 1.602176634e-12 | erg/eV, exact SI energy conversion | [BIPM SI Brochure, 9th ed.](https://www.bipm.org/en/publications/si-brochure) |
| `atomicMass` | 1.66053906892e-24 | g, measured | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `electronMass` | 9.1093837139e-28 | g, measured | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `fineStructure` | 7.2973525643e-3 | dimensionless, measured | [CODATA 2022 (Rev. Mod. Phys. 97, 025002)](https://doi.org/10.1103/RevModPhys.97.025002) |
| `solarMassParameter` | 1.3271244e26 | cm³/s², exact nominal | [IAU 2015 Resolution B3](https://doi.org/10.3847/0004-6256/152/2/41) |
| `solarRadius` | 6.957e10 | cm, exact nominal | [IAU 2015 Resolution B3](https://doi.org/10.3847/0004-6256/152/2/41) |
| `solarLuminosity` | 3.828e33 | erg/s, exact nominal | [IAU 2015 Resolution B3](https://doi.org/10.3847/0004-6256/152/2/41) |
| `astronomicalUnit` | 14959787070000 | cm, exact | [IAU 2012 Resolution B2](https://www.iau.org/static/resolutions/IAU2012_English.pdf) |
| `hydrogenIonization` | 2.1787094174619687763068E-11 | erg, evaluated from 13.598434599702 eV | [NIST ASD v5.12](https://doi.org/10.18434/T4W30F) |
| `deuteriumIonization` | 2.1793022287232933728746E-11 | erg, evaluated from 13.602134636569 eV | [NIST ASD v5.12](https://doi.org/10.18434/T4W30F) |
| `heliumIonization` | 3.9393340164492568974E-11 | erg, measured He I threshold (24.587389011 eV) | [NIST ASD v5.12](https://doi.org/10.18434/T4W30F) |
| `heliumPlusIonization` | 8.71868724037727080788E-11 | erg, evaluated He II threshold (54.4177655282 eV) | [NIST ASD v5.12](https://doi.org/10.18434/T4W30F) |
| `hydrogenRelativeMass` | 1.007825031907 | dimensionless, evaluated | [AME2026 Table A](https://doi.org/10.1088/1674-1137/aebceb) |
| `deuteriumRelativeMass` | 2.014101777844 | dimensionless, evaluated | [AME2026 Table A](https://doi.org/10.1088/1674-1137/aebceb) |
| `helium4RelativeMass` | 4.002603254655 | dimensionless, evaluated | [AME2026 Table A](https://doi.org/10.1088/1674-1137/aebceb) |
| `neutronRelativeMass` | 1.008664915901 | dimensionless, evaluated | [AME2026 Table A](https://doi.org/10.1088/1674-1137/aebceb) |
| `paraPositroniumLifetime` | 125 × 10⁻¹² | s, evaluated vacuum lifetime | [Cooke et al. (2015), Sec. I](https://arxiv.org/abs/1503.05755) |
| `orthoPositroniumLifetime` | 142.05 × 10⁻⁹ | s, evaluated vacuum lifetime | [Cooke et al. (2015), Sec. I](https://arxiv.org/abs/1503.05755) |

| Derived accessor | Unit | Definition |
| --- | --- | --- |
| `pi` | 1 | π |
| `speedOfLightSquared` | cm²/s² | c² |
| `reducedPlanck` | erg s | ℏ = h/(2π) |
| `gasConstant` | erg/(mol K) | R = N_A k_B |
| `boltzmannEv` | eV/K | k_B in eV/K = k_B/eV |
| `kelvinPerEv` | K/eV | T/eV = eV/k_B |
| `planckEv` | eV s | h in eV s = h/eV |
| `megaElectronVolt` | erg/MeV | 1 MeV = 10⁶ eV |
| `massEnergyPerMevFm3` | erg/cm³ | 1 MeV/fm³ = 10³⁹ MeV/cm³ |
| `electronRestEnergy` | erg | E_e = m_e c² |
| `electronRestEnergyKeV` | keV | E_e in keV = E_e/(10³ eV) |
| `electronComptonFrequency` | s⁻¹ | Angular Compton frequency ω_e = m_e c²/ℏ |
| `electronComptonWavelength` | cm | Compton wavelength λ_e = h/(m_e c) |
| `electronReducedComptonWavelength` | cm | Reduced Compton wavelength λ̄_e = ℏ/(m_e c) |
| `elementaryChargeSquared` | statC² | Gaussian e² = αℏc |
| `elementaryCharge` | statC | Positive Gaussian charge e = √(αℏc) |
| `classicalElectronRadius` | cm | Classical electron radius r_e = e²/(m_e c²) |
| `thomsonCrossSection` | cm² | Thomson cross section σ_T = (8π/3) r_e² |
| `bohrRadius` | cm | Bohr radius a₀ = λ̄_e/α |
| `inverseBohrRadius` | cm⁻¹ | 1/a₀ = α/λ̄_e |
| `criticalMagneticField` | G | Schwinger field B_Q = m_e c²/(e λ̄_e) |
| `stefanBoltzmann` | erg/(cm² s K⁴) | Stefan–Boltzmann constant σ = π² k_B⁴/(60 ℏ³ c²) |
| `radiationConstant` | erg/(cm³ K⁴) | Radiation constant a = 4σ/c |
| `hydrogenMass` | g | Neutral ¹H mass m_H = A_r(¹H) m_u |
| `deuteriumMass` | g | Neutral ²H mass m_D = A_r(²H) m_u |
| `protonMass` | g | Proton mass m_p = m_H − m_e + I_H/c² |
| `deuteronMass` | g | Deuteron mass m_d = m_D − m_e + I_D/c² |
| `neutronMass` | g | Neutron mass m_n = A_r(n) m_u |
| `protonRelativeMass` | 1 | Relative proton mass = m_p/m_u |
| `deuteronRelativeMass` | 1 | Relative deuteron mass = m_d/m_u |
| `heliumToHydrogenMassRatio` | 1 | ⁴He/¹H mass ratio = A_r(⁴He)/A_r(¹H) |
| `solarMass` | g | IAU nominal solar mass conversion M☉ = (GM)☉/G |
| `solarGravitationalRadius` | cm | Geometric length for one nominal solar mass = (GM)☉/c² |
| `parsec` | cm | IAU 2015 Resolution B2: pc = (648000/π) au |
| `megaparsec` | cm | Mpc = 10⁶ pc |
| `hubbleUnit` | s⁻¹ | Hubble parameter for h = 1: H₁ = (100 km/s)/Mpc |
| `reducedHubblePerMpc` | Mpc⁻¹ | H₁ × Mpc/c |
| `megaparsecLightCrossingTime` | s | Mpc/c |
| `day` | s | BIPM SI Brochure, 9th ed., Table 8: d = 24 × 60 × 60 s, exact |
| `julianYear` | s | IAU Julian year = 365.25 d, exact (https://iauarchive.eso.org/public/themes/measuring/) |
| `lightYear` | cm | Light-year = c × Julian year |
| `boltzmannMev` | MeV/K | k_B/(1 MeV in erg) |
| `massPerMev` | g/MeV | (1 MeV in erg)/c² |
| `molarEnergyPerMev` | erg/(mol MeV) | N_A × (1 MeV in erg) |
| `nuclearMassToHeat` | erg/(g mol) | −N_A c² |
| `comptonEnergyExchange` | erg/(s K⁵) | 4 σ_T a k_B/(m_e c) |
| `helmholtzIonEntropyFactor` | cm⁻² K⁻¹ | 2π m_u k_B/h² |
| `wavenumberToKelvin` | cm K | h c/k_B |

Regenerate the Python module and Fortran include with
`python3 -B tools/generate_physical_constants.py`. The generator compiles a
small C++ exporter and takes the rounded binary64 values from its output.
It also exports the independent decimal literals for Python tools that
use `Decimal`, such as the BSk24 table importer. Developers can check the
bindings with `--check`.

In code that uses geometric units, the solver still takes its configured
length as the base unit and uses L/c and Lc²/G as the time and mass units.
MCFLD wraps the CGS values in its existing Boost.Units quantity types.
RECFAST's integration still uses SI internally. The inputs to those
equations are converted from CGS at compile time.

The archived Timmes Fortran files and electron table retain their published
content. The build prepares the Timmes Fortran comparison with the same
generated values used by the C++ EOS. Net90 and Microphysics keep their reaction
fits, binding and level data, and weak-rate tables. The Saha level and
molecular partition tables, the RECFAST effective atom's excited levels and fitted rates,
and the Enzo star formation sound-speed calibration are model data. Their
dimensional conversions come from this class. Dimensionless test choices
such as G = 1, benchmark fixtures, and archived numerical measurements are
also part of their respective models.

## Change from the previous definitions

The table gives signed relative changes at fixed physical inputs, in parts
per million (ppm). It uses the prior values in the named module at commit
`ca6d8340`. These compare coefficients and scale factors directly.

| Quantity | Change (ppm) |
| --- | ---: |
| CGS Newton constant | +256.272 |
| CGS Boltzmann constant | −6.519 |
| CGS Planck constant | −0.807 |
| CGS atomic mass constant | −0.681 |
| CGS radiation constant | −23.652 |
| Solar mass in the shared CGS conversion | −799.060 |
| Solar mass in the SCF and white-dwarf conversion | −30.239 |
| Shared solar radius | −431.034 |
| Shared solar luminosity | −18461.538 |
| Parsec | −14.233 |
| Geometric mass unit for a fixed length | −256.207 |
| Geometric radiation constant for a fixed length | +232.614 |
| Saha atomic ionization exponent coefficient, eV/k_B | +116.778 |
| Abel Thomson cooling coefficient at fixed CMB temperature | +619.420 |
| Ensman ideal-gas heat capacity at fixed composition | −145.649 |
| Star formation minimum time at fixed input in Myr | +1828.571 |
| Cosmology photon density fraction at fixed h and CMB temperature | +232.085 |
| Helmholtz ideal-ion P/T coefficient | −1.203 |
| Helmholtz radiation energy density divided by T⁴ | −4.511 |
| net90 heat conversion per MeV per particle | −0.0162 |
| net90 Coulomb coefficient e² | +0.1925 |
| Positronium nonrelativistic 2P→1S rate | −203.75 |


A paired Helmholtz evaluation at 2,264 identical temperature, density, and
composition points kept electron pressure bitwise equal. The largest symmetric
fractional changes were 4.51 ppm for total pressure, 19.35 ppm for total energy,
111.44 ppm for heat capacity, and 1,276.07 ppm for entropy. The largest change
in the causal sound speed was 2.26 ppm. Four points deliberately placed next
to the Coulomb split at Γ = 1 changed branches because the constants in
Γ changed. No finite/nonfinite classifications changed. The comparison
used the preserved Timmes Fortran model with its original constants and the
build copy with generated constants. The separate parity test passed with the
same constants on both the new Fortran and C++ sides.

The Abel helium recombination regression was regenerated with
[`tests/reference_abel_helium.py`](../tests/reference_abel_helium.py), which
integrates the published reaction and cooling equations independently with
Radau. Saha reference values were regenerated with the independent
[Timmes ionization oracle](https://cococubed.com/codes/ionize/public_ionization.tbz)
using the shared thermodynamic constants. The original oracle values were
reproduced first using its archived inputs. Independent molecular oscillator
and translational sums reproduced the previous mass-action fixtures within
4 × 10⁻¹² before the same formulas were evaluated with the new constants.
Boltzmann transfer snapshots reflect the new constants. The independent CAMB
reference and solver convergence bounds retain their previous tolerances.

Using AME2026 Table A in place of the former AME2020 helium mass and
CODATA-derived light-nuclide masses changes the relative masses by
+0.022 parts per billion for ¹H, −0.010 for ²H, +0.131 for ⁴He, and −0.154 for
the neutron. The ⁴He-to-¹H mass ratio changes by +0.109 parts per billion.

Both revisions passed the white-dwarf mapping test. At width 64 the relative
pressure L1 error changed from 0.00142739620 to 0.00142745507, and the
mapped virial residual changed from 0.00409216563 to 0.00409222952. The
primary core temperature increased by 3.9 K out of 11.94 million K.

## Restart compatibility

Checkpoint layouts are unchanged. Gray FLD, grouped FLD, and Euler-coupled
FLD compare their stored radiation and material constants exactly and will
reject a checkpoint with old values. MCFLD compares its packed physical
configuration word for word, so changed rounded inputs can also cause an
explicit rejection. AMR self-gravity compares the stored code gravity
constant against the configured problem. A previous run can fail that
check when the problem derives its gravity constant from CGS.

A restart that stores only model state may still load, but its new evolution
uses the updated physical coefficients. An exact continuation of an old run
requires its original executable and units. There is no automatic
reinterpretation or rescaling of old conserved variables.
