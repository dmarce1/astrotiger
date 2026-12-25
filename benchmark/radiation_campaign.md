# OctoTiger radiation problems in AstroTiger

Choose `--run.problem=<case>_m1`, `<case>_m2` or `<case>_m3`. The unsuffixed
case selects M1. All runs write a final CSV by default. For Marshak, the
original M1 name and file remain `marshak` and `marshak.csv`.

| Case | Grid | End time | What to compare |
| --- | ---: | ---: | --- |
| `gaussian_diffusion` | 32³ | 0.2 | Scattered pulse and integrated excess energy |
| `streaming_wave` | 64³ | 0.2 | Exact oblique translation |
| `streaming_front` | 128³ | 0.2 | Exact periodic step overlap |
| `equilibrium_sphere` | 64 shells | 0.2 | Drift from the steady diffusion solution |
| `marshak` | 256 | 1 | Incident energy and material heating |
| `ensman_heating` | 80 shells | 160,000 s | Central heating under a brighter source |
| `ensman_cooling` | 80 shells | 980,000 s | Central cooling after switch-off |
| `subcritical_shock` | 32 | 38,300 s | Compression, precursor and temperature spike |
| `supercritical_shock` | 32 | 7,500 s | Hot precursor and signed flux |
| `radiating_blast` | 64 shells | 22,000 s | Expansion and radiation loss from a heated core |

These are first-order finite-volume comparisons. Change resolution with
`--grid.cellsPerAxis=N` (minimum 4, maximum 128 for periodic cases, fixed
256 for Marshak). `--run.finalTime` uses the units in the table. Physical
light speed is the default. All three closures support `--radiation.clightRsla=R`.
The total energy check includes gas plus R times radiation energy, prescribed
power, and the signed numerical flux at both ends. Reducing the light speed
changes the coupled solution. A short run checks setup and boundaries but
cannot establish the developed shock structure.

```sh
./build/astrotiger --run.problem=streaming_wave_m3
./build/astrotiger --run.problem=gaussian_diffusion_m1 --grid.cellsPerAxis=32
./build/astrotiger --run.problem=ensman_cooling_m2 --run.finalTime=6000
./build/astrotiger --run.problem=subcritical_shock_m1 --run.finalTime=0.05
ctest --test-dir build -R 'RadiationCampaign|Ensman|PeriodicRadiation|MarshakM[23]|Problems\.(gaussian_diffusion|radiating_blast|marshak_)' --output-on-failure
```

## Test definitions

The input data follow OctoTiger's `m1radiation` commit `36687647a`
(`test_problems/radiation/{README,STATIC,VALIDATION}.md`) and
`hpxr2c_radiation` commit `393d5de64`
(`test_problems/radiation/{profiles,hydro_benchmarks}.hpp`).
The [Ensman tests](https://ntrs.nasa.gov/citations/19950034539) use a
hydrogen ideal gas with γ = 5/3 and μ = 0.5. The shocks use OctoTiger's
planar wall frame. Radial tests use spherical shell volumes and areas with
the geometric terms of the [spherical moment equations](https://arxiv.org/abs/1903.05497).
This removes the Cartesian exterior corners. All three models use H = F/c
internally. M2 and M3 start with the M1 pressure tensor and evolve it
independently. In radial and planar runs M3 initializes the third moment Q
from the M2 closure and evolves it with the fourth moment R from the
[gray M3 closure](https://arxiv.org/abs/0812.3063). Its
spherical source is 3(P − R)/r. Reflection reverses H and Q and preserves
E, P and R.

### Periodic transport

The cube spans [−1,1]³ with c = 1. The scattering pulse has initial zero
flux, energy 1 + 0.01 exp(−r²/0.2²) summed over periodic images for the
excess, and χ = 5. Its total excess is 0.01 π^(3/2) 0.2³. The code mirrors
an octant and writes the whole cube. Every reflected tensor index reverses
the sign of its component.
The Fourier reference evolves each mode by the telegraph equation
E″ + 5E′ + |k|²E/3 = 0 with E′(0) = 0. The relative L1 diagnostic removes
the unit background. This is the linearized M1 comparison. M2 and M3 have independent
pressure dynamics, so they need not converge to that reference.

The two transparent beams start with F = cE n. The wave has
E = 1 + 0.5 cos(π[(2,−3,1)·x − √14 ct]) with n parallel to (2,−3,1).
The front travels along +x with energy 1 on the left half and 10⁻¹⁰ on the
right. Each beam has only N distinct planes of N² equivalent cells. The
solver evolves all moments on those planes, computing Cartesian fluxes
with the corresponding integer shifts. One CSV row per plane gives the
representative position, numerical and analytic cell averages, and phase
index. The catalog's original `radiation_front` and 1D `gaussian_pulse_*`
are separate tests.

### Stationary material

* The light bulb emits 0.01 with a Gaussian width of 0.2 in a scattering
  medium of χ = 5. The energy reference is 1 + 3χL erf(r/0.2)/(4πcr).
  Its continuation supplies the exterior state. The reference is a
  diffusion-limit equilibrium.
* The Marshak slab uses equal heat capacities, χ = 100 and incoming
  hemispheres drawn from baths at 4 and 10⁻¹² in energy units. M2 integrates
  the outgoing half of its fitted angular intensity for H, P and Q.
  M3 integrates through R and evolves Q with the same thermal baths.
  If the two mapped hemispheres fail to reproduce the full flux within
  10⁻¹¹ E, both models split the original polar quadrature instead. This
  preserves the fitted flux for [narrow angular peaks](https://epubs.siam.org/doi/10.1137/11084772X).
* Each thermal sphere has radius 2 × 10¹⁴ cm, density 3 × 10⁻¹¹ g/cm³ and
  extinction 1.19 × 10⁻¹¹ cm⁻¹. Density and extinction fall by ten orders
  of magnitude out to 2.5 × 10¹⁴ cm. The heating luminosity jumps from
  3.16 × 10³⁶ to 10³⁸ erg/s. Cooling starts in approximate diffusion equilibrium
  at 10³⁸ erg/s and switches off. The absorption fractions are 10⁻⁵ and 10⁻⁷.
  A uniform source occupies the first shell. Matter exchanges heat without
  recoil. At the outer face, M1, M2 and M3 integrate only outgoing directions
  of the reconstructed intensity. The incident intensity is zero. Copying a
  positive net flux can also copy a large incoming component. The diagnostic
  `outer_flux_factor` is F/(cE) in the outermost shell, before splitting into
  hemispheres.

### Moving material

The gas uses HLLC and the moving-material implicit solvers exchange energy
and momentum with radiation. On optically thick faces, the reduced energy
jump is used only if the two intermediate states stay physical. At the
planar shock Courant number of 0.75, M3 checks the incoming half-states
U ± F(U) after the isotropic jump correction. If the check fails,
both cells use the same unmodified Riemann flux. This uses the
[intermediate-state realizability criterion](https://arxiv.org/abs/2509.07689).

The shocks have density 7.78 × 10⁻¹⁰ g/cm³ on ±3.5 × 10¹⁰ cm. The gas moves
at −6 or −20 km/s toward a reflecting left wall. The right reservoir stays
at 10 K. Initial temperature falls linearly from 85 to 10 K. Radiation
uses the exact average of aT⁴ and F = 4vE/3. The comparison with Ensman's
spherical piston is qualitative. The default 32 cells are a coarse benchmark.

The blast deposits 10⁴⁷ erg in gas once, with a Gaussian width of 10¹² cm.
The initial luminosity of 10³⁴ erg/s sets the surrounding diffusion profile.
A uniform core joins an r⁻⁷ envelope at 10¹² cm. The outer radius is 10¹³ cm.
In the free-streaming tail M2 and M3 impose E ≥ |F|/(0.99c) at initialization
to resolve the first mixed angular states on the default polar grid.
The specified luminosity is unchanged. Both shocks and blast use
absorption opacity (3.115 × 10⁻¹⁰)/(7.78 × 10⁻¹⁰) cm²/g.

The physical CSVs use CGS, including physical F and normal pressure P.
The M3 columns `Q` and `Q_initial` measure the axial third moment in
energy-density units. A radial pencil beam has Q = ±E.
The radial luminosity column is 4πr²F at the shell center. The energy
balance instead uses the Riemann flux at the actual outer face.
