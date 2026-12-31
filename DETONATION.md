# White dwarf ignition and propagation

Three calculations address different questions.

* A **reactive OctoII mesh** can refine suspect regions and suppress
  or broaden burning at the grid scale. The controls are opt-in.
* A **time-dependent planar problem** tests whether burning keeps up with
  a freely moving shock in fresh fuel after a finite initial perturbation.
* A **shock-frame calculation** resolves early reaction structure with the
  shock speed supplied as input. It cannot establish ignition or select a speed.

The planar calculations share the [network](NUCLEAR.md) and [Helmholtz
EOS](third_party/helmholtz/README.md) with the mesh. They use their own 1D
integrators. The coarse front tests below do **not** establish physical
critical radii or demonstrate a merger detonation.

## Precedents and scope

[Seitenzahl et al. (2009), §§3.1–3.3 and Table 3](https://arxiv.org/pdf/0901.3677#page=12)
suppressed reactions in captured shocks, bracketed linear C/O hotspots and
required oxygen burning for their high-density success criterion. Their
threshold shifted substantially on resolving carbon consumption.
[Holcomb et al. (2013), §2 and Fig. 4](https://arxiv.org/pdf/1302.6235#page=5)
followed helium gradients through the transition to steady propagation.
[Shen & Moore (2014)](https://arxiv.org/abs/1409.3568) showed the importance
of composition, proton-catalyzed reactions and the assumed pressure profile
in He-rich material. None of the planar radii below should be applied to a
spherical, stratified or expanding helium shell.

[Katz & Zingale (2019)](https://arxiv.org/abs/1903.00132) found misleading
ignition behavior at low resolution. [Zingale et al. (2022)](https://arxiv.org/abs/2206.01285)
examined sensitivity to hydro and reaction coupling, including split and
deferred correction methods. [Mehta et al. (2026), §2.2](https://arxiv.org/html/2602.23414v1#S2.SS2)
use thermal refinement in merger calculations. A hot patch is a reason
to refine and save the surrounding profile. It gives no proof of ignition.

## Using the controls on OctoII AMR

Start with the [white dwarf library example](WHITE_DWARF.md), allowing
positive refinement depth at mesh construction. Use the existing
`burn.hydro` configuration with the local Helmholtz plasma, RK and CPU
burning. Include `detonation_amr.hpp` and `amr_gravity.hpp`. For example,
after configuring the hydro fields and solving for `data` with isolated
gravity support available, use this sequence inside the HPX driver.

```cpp
using Mesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;
Mesh mesh(data.model.width, 2);
white_dwarf::initialize(mesh, data);
detonation::Policy const policy{};
mesh.enableDetonation(policy);
amr::PeriodicGravity field(mesh, 1., data.gravitationalConstant,
    std::span<dark_matter::Particle>{}, gravity::Method::multigrid, true);
auto const layout = detonation::taggedLayout(mesh, 0.2, policy);
if (!layout.empty())
    field.regrid(layout);
auto const step = field.advanceBatch(time, finalTime, 1, amr::TimeStepping::subcycle);
```

Repeat tagging at synchronized step boundaries, including before the
first step if more levels are needed. An empty layout means no change.
Use the gravity object's regrid so the field follows the new mesh.
Record the policy with run parameters and enable it again after restart.
The example uses a synchronized mesh. The
[Double_Det driver](docs/distributed_reactive_gpu.md) also supports HPX
patch owners and guarded aprox13 burning on CUDA. It exchanges pressure
and velocity before evaluating shock vetoes on remote faces. Owners agree
on retry decisions before proceeding to the next source or hydro stage.
Tagging and regridding operate on the synchronized state.

* Recover mean thermal energy by subtracting bulk kinetic energy. Use the
  cell's transported isotope densities in hydro order to recover temperature,
  pressure and sound speed. Add tags to the density and gas-energy jump
  test with half-threshold retention. The default thermal tags require at
  least 0.01 mass fraction of He-4 above 0.3 GK or C-12 above 1.5 GK
  (inclusive). These configurable temperatures are search parameters.
* For every oriented face, including periodic seams and individual coarse/fine
  contacts, flag **both** neighbors when normal velocity decreases and
  `3 abs(P_R - P_L) > min(P_R,P_L)`. This face version of the pressure
  jump and compression test can miss smooth or oblique shocks and veto real
  burning. [Fryxell-style shock exclusion in multidimensional
  tests](https://iopscience.iop.org/article/10.1088/0004-637X/782/1/12)
  needs resolution checks. Flagged cells request refinement and skip
  the source, preserving all hydro and abundance modes during that source.
* Build a synchronized snapshot for each Strang half, after the first
  gravity kick and again after transport and reflux. Store pressure and
  inverse crossing time per leaf during the scan, then release pressure.
  Use code units for both `cs / dx` and the half-step duration. Physical
  length is `velocityUnit * burn.timeUnit / (baseWidth * refinementRatio()^level)` in cm.
* At each unmasked quadrature point, cap
  `max(abs(Δe)/e, sum(abs(ΔX_i))/2) <= f min(1, dt cs/dx)`, using the
  mean sound speed and the pre-burn thermal energy. The second term
  bounds **net** conversion. It cannot bound hidden forward/reverse cycles.
  Retry from the same initial abundances with a shortened network interval
  if necessary. Both the heat and abundances come from the accepted solve.
  Physical hydro time advances normally. The remaining reaction time is
  discarded, so this deliberately delays burning. The existing
  `burn.maxEnergyFraction`, post-source CFL and rollback tests still apply.

[Shen et al. (2018)](https://doi.org/10.3847/1538-4357/aaa8de) shorten the
burn interval. [Kushnir & Katz (2020), §§3–4](https://arxiv.org/pdf/1912.06151#page=7)
scale rates together and bound grouped molar changes and heat per sound
crossing. We found no exact calibration for this integrated mass-and-heat
criterion with OctoII's network. The default `f=0.1` is a safeguard.
The loose `f=1` experiments below expose sensitivity and do not justify
using that value in a merger. A speed or ignition result that depends on
this setting remains conditional.

## Reproduction

Use C++23, Python 3, the mathlib include tree and the pinned dependencies
from `src/nuclear`. The second build also needs the ordinary OctoII HPX,
I/O, gravity and test dependencies. Set `MATHLIB_INCLUDE_DIR` in CMake
when mathlib is outside the adjacent checkout. Use fresh directories for
another network, compiler or build type. The controls below use aprox13.

```sh
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_detonation_XXXXXX)
cmake -S tests/detonation -B "$b/plane" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS="-fno-fast-math -ffp-contract=off"
cmake --build "$b/plane" -j1
ctest --test-dir "$b/plane" --output-on-failure
"$b/plane/steady"
"$b/plane/planar" co gradient 400000 16 0.7 1 amr live
"$b/plane/planar" he slab 2e7 12 0.7 1 amr inert
python3 tests/detonation/survey.py "$b/plane/planar" --full > "$b/results.csv"
cmake -S . -B "$b/mesh" -DOCTOII_HELMHOLTZ=ON -DOCTOII_NUCLEAR_NETWORK=aprox13 \
    -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DOCTOII_BUILD_MMS=OFF
cmake --build "$b/mesh" --target amr_detonation nuclear_hydro_tests -j1
ctest --test-dir "$b/mesh" -R '^Detonation[.]AMR$|^ReactingHydro[.]Split$' --output-on-failure
```

## Native verification

On Sagan, both `Detonation.AMR` and `ReactingHydro.Split` passed with GCC 15,
Release (`-O1 -DNDEBUG -fno-fast-math -ffp-contract=off`), HPX 2 on one CPU
and aprox13. The first test reverses the isotope fields relative to network
order and exercises the actual 3D mesh.

* On a 4³ base with half the box refined, a compressive jump masks 16
  coarse cells and 64 fine cells. Reversing velocity moves the mask to
  the periodic seam. A train of jumps gives zero heat in the full step.
  A separate source call checks that a masked higher mode survives.
* A synthetic `white_dwarf::Data` input at 1 GK uses the white dwarf
  initializer. Pure 50/50 C/O stays coarse with the hydro jump threshold
  set above all jumps. Adding four adjacent, 1% denser, 98/2 He/C cells
  at the same temperature requests refinement. After gravity regrids,
  the coupled step releases heat and closes the change in gas plus
  potential energy against that heat within 2 × 10⁻¹¹ in code units.
* A hot uniform control advances to the same time with less heat when
  a deliberately small crossing fraction is applied. The separate
  existing split regression exercises the unguarded solver.

The native test uses periodic gravity and synthetic material, without an
SCF solve. It verifies the library handoff, local tags and source coupling.
It does not measure a 3D detonation speed, validate isolated binary
evolution or resolve a critical hotspot in stellar AMR.

## Planar test definition

`planar co|he|mix gradient|slab R_cm zones CFL f amr|uniform live|inert|coast`
takes a half-width R and an even number of finest cells per R. Initial
velocity is zero at uniform density. Mass fractions and temperatures are
sampled at cell centers. The inputs specify temperature, with pressure
computed from the EOS. No piston, driving, forced burning or subsequent
thermal deposition is used.

| Fuel by mass | Density (g/cm³) | Linear gradient peak → ambient (GK) | Prescribed slab → ambient (GK) |
|---|---:|---:|---:|
| co, 50% C-12 + 50% O-16 | 10⁷ | 2.4 → 1 | 3.5 → 0.2 |
| he, pure He-4 | 10⁶ | 1 → 0.01 | 2 → 0.2 |
| mix, 90% He-4 + 5% C-12 + 5% O-16 | 10⁶ | 1 → 0.01 | 2 → 0.2 |

The gradient allows spontaneous initiation **given** a prescribed initial
gradient. Its formation is outside this experiment. The slab deliberately
launches a blast. Compare to the same thermal slab with the network off.
The `coast` control burns normally through the first probe at 4R and
then disables reactions. It retains the same early energy release as the
live calculation. [Shen et al. (2024)](https://doi.org/10.3847/1538-4357/ad7379)
also check propagation well beyond the seed. We found no exact precedent
for this matched shutoff control.
The reflecting plane is at zero, the transmissive boundary at 12R.
The time limit is 12R divided by the initial ambient sound speed.

The first-order Godunov step uses OctoII's Helmholtz HLLC flux followed
by the local network. The planar driver skips cold reactions below 1.1 GK
for C/O and 0.21 GK for He-rich fuel, assuming negligible ambient burning
during these short runs. There is no such cutoff in the native AMR guard.
The 1D adaptive mode starts fine inside R, splits or joins pairs every two
steps with a two-parent buffer, uses one flux per face and one timestep.
Restriction conserves Euler densities and mass-weights the species, seed
tracer and specific heat history. This 1D mesh does not use DG subcycling.

Track the outermost interpolated `P=2 P0` crossing. Record the actual
position and time on first passing 4, 6, 8 and 10 R. Require all four
passages with a compressive jump within four fine cells. All three interval
speeds must exceed 1.5 ambient sound speeds with maximum/minimum below
1.15. Each interval must add over 10¹⁷ erg per gram swept. This global
heat includes older ash. To reject a propagating inert blast, also require
at each of the last three probes

* fuel depleted to C < 0.25 or He < 0.75, cumulative heat > 10¹⁷ erg/g
  and initial seed tracer < 0.01 within one R of the front,
* less than 1% seed by mass and over 10¹⁷ erg/g in the band 0.5–1.5 R
  behind it, with O < 0.4 by mass for C/O.

These are finite-distance acceptance tests. A failed run may include
transient burning or a wave still evolving at 10R. Zero D denotes an
incomplete transit. Integration failures exit nonzero. `heat` is total
deposition per area, `q` the probe-band specific heat or the change in
global deposition per swept mass between outer probes, in erg/g.
The solver accounts for wall impulse and flux leaving the domain.
Normalize mass and seed errors to their initial masses, momentum to
initial mass times ambient sound speed and the gas energy and transported
heat residuals to initial gas energy.

## Planar results on Sagan

These are CPU Release, GCC 13, strict floating point, aprox13. The initial
slabs have R = 2 × 10⁵ cm (C/O) and 2 × 10⁷ cm (He). Speeds are measured
from 4R to 10R in 10⁹ cm/s. Each row uses adaptive zoning, CFL 0.7 and
f = 1 unless changed in the row.

| Change | C/O | He | Passed propagation checks |
|---|---:|---:|---|
| 12 cells/R | 1.0252 | 1.0805 | both |
| 24 cells/R | 1.0753 | 1.1197 | both |
| 48 cells/R | 1.1026 | 1.1429 | both |
| 12 cells/R, CFL 0.35 | 0.9942 | 1.0642 | both |
| 12 cells/R, uniform fine | 1.0233 | 1.0805 | both |
| 12 cells/R, f = 0.5 | 0.9825 | 1.0775 | both |
| 12 cells/R, f = 0.2 | 0.5732 | 0.8420 | neither |
| 24 cells/R, f = 0.2 | 0.5888 | 1.1446 | He |
| 12 cells/R, f = 0.1 | 0.5014 | 0.5636 | neither |
| 24 cells/R, f = 0.1 | 0.5537 | 0.6589 | neither |
| 12 cells/R, burn through 4R only | 0.6439 | 0.6632 | neither |
| 12 cells/R, inert | incomplete | 0.3482 | neither |

An earlier pilot at 10 cells/R, CFL 0.6 and f = 0.2 also failed for both
slabs. The decrease in successive spatial differences is encouraging, but
halving the timestep alone shifts the 12-cell speeds by 3.0% and 1.5%.
The strength of source suppression changes the verdict. Inert helium
reaches the last probe without releasing any heat. Both matched shutoff
controls also reach 10R, but their last fresh bands contain just
1.67 × 10¹³ and 3.81 × 10¹⁴ erg/g respectively. Their interval speeds
span 0.582–0.747 and 0.578–0.806. With the same initial expansion,
continuing the source is necessary for the faster sustained waves.

The last three limiter rows are additional to the survey. Reproduce them
by changing the zone count and f in the two slab commands below. The
default f = 0.1 suppresses even these strong launches at both spacings.
At 24 cells/R the shortest accepted reaction clock fractions were 0.0024
for C/O and 0.0076 for He. A negative result with such a large delay
does not exclude a detonation at better resolution.

```sh
"$b/plane/planar" co slab 2e5 24 0.7 0.1 amr live
"$b/plane/planar" he slab 2e7 24 0.7 0.1 amr live
```

At 48 cells/R, the respective interval speeds span 1.090–1.112 and
1.098–1.185 in the same units. The last measured lags are 0.061 and
0.079 R. Both ash bands have less than 10⁻²³ initial seed by mass.
The C/O mesh split 219 and joined 234 parents. He split 218 with
no joins. The limiter still shortened 394 and 7 zone burns respectively,
with minimum accepted clock fractions 0.044 and 0.333. Across all 45
`survey.py --full` runs the largest absolute normalized balance residual
was 2.71 × 10⁻¹³ or less. All control expectations passed. Of the 45
waves, 24 passed the propagation test.

Compare [Kushnir (2019), Tables 2](https://arxiv.org/pdf/1806.01286#page=10)
[and 8](https://arxiv.org/pdf/1806.01286#page=15) at the corresponding
slab upstream densities, composition and 0.2 GK. The reference speeds
are the C/O pathological eigenvalue and helium Chapman–Jouguet speed.
Heat is in 10¹⁷ erg/g, using 1 MeV per proton mass = 9.5788 × 10¹⁷ erg/g.

| Fuel | Measured D / reference D | Swept heat | Last band heat | Reference heat | Band / reference mean ion mass (u) |
|---|---|---:|---:|---:|---|
| C/O | 1.103 / 1.156 | 6.393 | 6.306 | 6.386 | 30.70 / 24.76 |
| He | 1.143 / 1.534 | 11.34 | 9.756 | 15.00 | 9.96 / 50.12 |

The band samples finite-age ash. The references use much larger networks
and equilibrium end states. C/O leaves mass fractions 0.480 Si-28, 0.0557
Ni-56, 0.000039 C-12 and 0.000221 O-16. He leaves 0.355 He-4 and 0.643
Ni-56. The helium speed is 25.5% low and the residual light fuel makes
the ion mass especially different. Do not use these as freeze-out yields.

### Linear hotspot controls

At CFL 0.7 and f = 1 hold **spacing** fixed while changing R. Results
are failures and successes of the finite-distance criterion.

| Fuel | dx (cm) | Failed R (cm) | Passed R (cm) | Published R (cm) |
|---|---:|---|---|---|
| C/O | 2500 | 15000, 20000, 30000 | 40000, 50000 | 100000–110000 |
| He | 500000 | 4, 5, 6 × 10⁶ | 7, 8, 10 × 10⁶ | 7 × 10⁶ |

[Seitenzahl et al., Table 3](https://arxiv.org/pdf/0901.3677#page=37)
reports radii in **hundreds of cm**. Their 39.1 cm grid gave
39000–40000 cm, while 1.7, 0.4 and 0.1 cm gave the larger bracket.
Our mesh is much coarser even than that 39.1 cm run.
[Holcomb et al., Fig. 4](https://arxiv.org/pdf/1302.6235#page=5)
used much smaller cells for helium. Agreement of one upper endpoint
does not establish convergence. Both 5 and 6 × 10⁶ cm helium cases
released heat despite failing the propagation test. Larger gradients
also passed at R = 4 × 10⁵ cm with 16 cells/R for C/O and 2 × 10⁷ cm
with 12 cells/R for both pure and C/O-polluted He. The latter pair gave
1.084 and 1.088 × 10⁹ cm/s. The aprox13 comparison omits proton bypass
reactions and does not measure the full effect of pollution.

As a sensitivity check, rebuild with the proton bypass enabled.

```sh
cmake -S tests/detonation -B "$b/he19" -DCMAKE_BUILD_TYPE=Release \
    -DOCTOII_NUCLEAR_NETWORK=he-burn-19am -DCMAKE_CXX_FLAGS="-fno-fast-math -ffp-contract=off"
cmake --build "$b/he19" -j1
ctest --test-dir "$b/he19" --output-on-failure
"$b/he19/steady"
"$b/he19/planar" he gradient 2e7 12 0.7 1 amr live
"$b/he19/planar" mix gradient 2e7 12 0.7 1 amr live
```

Both 19-isotope runs passed. Pure He and polluted He respectively gave
speeds 1.078 and 1.083 × 10⁹ cm/s, swept heat 1.115 and 1.067 × 10¹⁸
erg/g, last-band Ni-56 fractions 0.622 and 0.638, and residual He-4
fractions 0.376 and 0.345. These trials use deliberately large gradients.
They do not test trace nitrogen, isobaric initiation or convergence of
the polluted helium ignition scale.

The same gradient endpoints on halving either CFL or spacing give
the following results. Halving spacing at fixed CFL also shortens the
physical timestep. The lag tolerance, sample depth and travel distance
scale with R in each trial.

| Fuel and R (cm) | Original | Half CFL | Half spacing |
|---|---|---|---|
| C/O 30000 | fail | fail | fail |
| C/O 40000 | pass | fail | pass |
| He 6 × 10⁶ | fail | fail | pass |
| He 7 × 10⁶ | pass | fail | fail |

The marginal C/O case loses even its 4R passage at half CFL. The 7 × 10⁶
helium case at half CFL reaches 10R with maximum/minimum speed 1.152,
just above the cutoff. At half spacing even the order of success and
failure reverses for He. There is no monotone, converged threshold to
bisect here. Inspect the individual probes before attributing a failure
to physical quenching.

## Resolved early reaction structure

`steady` follows the subsonic branch behind a prescribed, discontinuous
shock using [Kushnir, equations 1 and 4](https://arxiv.org/pdf/1806.01286#page=3).
Set y = ρ₀/ρ. Mass conservation gives shock-frame speed Dy. At each
composition and integrated specific heat q, solve for y and temperature
from the Helmholtz EOS with

* P = P₀ + ρ₀ D² (1 − y)
* e = e₀ + q + (P + P₀)(1 − y)/(2ρ₀).

Use the strong root, analytic EOS derivatives, and reject a sonic crossing
or relative energy or pressure residual above 10⁻¹¹. Integrate the network
at the beginning density, recompute the constrained state and integrate
distance by the trapezoid rule. Limit actual step increments in converted
mass fraction and |Δq|/10¹⁸ erg/g, rerunning the full step at half the
time interval if needed. This advances the same reaction and flow time
with no shock mask, cold cutoff or artificial reaction delay. Interpolate
to the stated mass fractions. The density update makes this first order.

All upstream temperatures are 0.2 GK. Distances are cm from the shock.
The input speeds in 10⁹ cm/s reproduce [§5.1.1](https://arxiv.org/pdf/1806.01286#page=16),
[§5.2.1](https://arxiv.org/pdf/1806.01286#page=25) and the He slab
reference from Table 8. Both GCC 13 builds gave the same printed data.

| Fuel, ρ₀ (g/cm³) | Input D | Target | 0.01 | 0.005 | 0.0025 | Published approximate distance |
|---|---:|---|---:|---:|---:|---:|
| C/O, 10⁷ | 1.157 | C = 0.05 | 2.147 | 2.154 | 2.158 | 1.9 |
| He, 10⁷ | 1.432 | He = 0.90 | 1680 | 1682 | 1683 | 1400 |
| He, 10⁷ | 1.432 | He = 0.50 | 75802 | 75821 | 75841 | 40000 |
| He, 10⁶ | 1.5342 | He = 0.90 | 55753 | 55811 | 55848 | — |
| He, 10⁶ | 1.5342 | He = 0.50 | 1849532 | 1851470 | 1852500 | — |

At C = 0.05 the heat is 2.055 × 10¹⁷ erg/g versus about 2.49 × 10¹⁷
in §5.1.1. The He half-consumption distance at 10⁷ g/cm³ exceeds the
published distance by 90%, far more than the change with integration
step. Input physics and network accuracy remain significant uncertainties.
With he-burn-19am, the corresponding 10⁷ g/cm³ He half-consumption
distance grows to 89842 cm. At 10⁶ g/cm³ it changes to 1837999 cm.
Use the **10⁶** row for the actual He slab. Even the 48-cell/R slab mesh
spans about 7.5 initial helium 10%-consumption lengths per cell, and the
C/O mesh spans about 1900 carbon 90%-consumption lengths. These estimates
assume the reference speeds. They cannot calibrate a broadened front to
the correct initiation threshold.
