# Enzo star formation

`--starFormation.enabled=true` turns on [Enzo Method 0](https://enzo.readthedocs.io/en/latest/physics/star_particles.html#method-0-cen-ostriker)
(`StarParticleCreation = 1`) in the local and distributed 3D periodic gas and particle solvers.
Both RK and ADER use the same source at the end of each accepted coarse step,
including when the finer levels subcycle. This corresponds to Enzo's
[once-per-root-step option](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/Grid_StarParticleHandler.C#L808-L844).
OctoII leaves creation and feedback off by default.

For example, this small cosmology run uses deliberately permissive density
and particle mass thresholds and prescribes rapid cooling to exercise
creation with the Jeans test enabled. These are test values. Calibrate
them for the physical system and resolution of a scientific run.

```sh
./octoII --hpx:threads=1 --run.problem=cosmology_3d \
  --grid.cellsPerAxis=8 --grid.boxLength=100 --grid.scale.initial=0.02 \
  --initial.particleCount=512 --run.finalTime=0.0001 \
  --starFormation.enabled=true --starFormation.overdensityThreshold=0 \
  --starFormation.minimumMass=0 --starFormation.coolingTime=0.001 \
  --checkpoint.interval=1
```

The gas projection stores unresolved velocity variance as heat. In the
8³ CPU check above, the first step created 249 stars. With the same
initial conditions and the default adiabatic setting it created none.

A fresh 2LPT start needs FFTW3. For other periodic Euler–Poisson problems,
enable `--gravity.darkMatter=true`. Stars move as collisionless particles.
Add `--starFormation.feedback=true` to enable Enzo's local thermal
feedback, gas return and metal production. To spread that return over
19 cells and enable stellar radiation, append these options to a mixed run.

```sh
--starFormation.feedback=true \
--starFormation.feedbackDistRadius=1 --starFormation.feedbackDistCellStep=2 \
--starFormation.radiativeFeedback=true
```

The default medium is transparent. For a fixed absorbing medium, set
`starFormation.uvOpacity` to a positive value in code area per mass.
For live hydrogen chemistry and radiation pressure, instead add

```sh
--starFormation.ionizationChemistry=true \
--starFormation.initialIonizedFraction=0.02 --starFormation.heliumFraction=0.24 \
--starFormation.radiationPressure=true
```

Use consistent physical density and velocity units. They determine the
hydrogen number density, temperature and reaction time in seconds.
Consider the radiation CFL cost before choosing a reduced speed of light.

## Prescription

[Cen & Ostriker (1992)](https://ntrs.nasa.gov/citations/19930031017)
model star formation by converting a fraction of collapsing gas into a
collisionless particle. [Bryan et al. (2014), §8.2.2](https://arxiv.org/pdf/1307.2265#page=28)
describe Enzo's implementation and the separate feedback model. For the
inequalities, Jeans mass and order of operations OctoII follows
[`star_maker2.F`, lines 143–283](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/star_maker2.F#L143-L283)
and its [default parameters](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/SetDefaultGlobalValues.C#L585-L610).

| Option under `starFormation.` | Default | Meaning |
| --- | ---: | --- |
| `enabled` | false | Create star particles |
| `overdensityThreshold` | 100 | Minimum gas density in units of the initial mean total matter density for cosmology, or in code units otherwise |
| `useJeans` | true | Require the gas cell mass to reach the local Jeans mass |
| `temperatureThreshold` | 11000 | Maximum temperature in kelvin for skipping the cooling test |
| `coolingTime` | −1 | Uniform cooling time in code time units, with −1 for no cooling |
| `efficiency` | 1 | Fraction converted per free-fall time, from 0 to 1 |
| `minimumMass` | 10⁹ | Minimum mass of an individual star particle in solar masses |
| `minimumTime` | 10⁶ | Minimum dynamical time recorded at birth, in years |
| `feedback` | false | Enable stellar feedback, requires `enabled=true` |
| `ejectionFraction` | 0.25 | Gas returned per unit formed mass, $0 \le f < 1$ |
| `metalYield` | 0.02 | New metals per unit formed nonmetal mass, $0 \le y \le f$ |
| `thermalEfficiency` | 10⁻⁵ | Heat per unit formed rest energy, $0 \le \epsilon_{\rm th} \le 1$ |

Only active leaf cells are candidates. Each must meet the gas density
threshold and have strictly negative centered velocity divergence.
A periodic neighbor across a coarse–fine interface supplies restricted
momentum and density or its coarse mean. All decisions use the same
pre-conversion state. Cloud-in-cell deposition of existing collisionless
particles at the candidate's resolution supplies $\rho_p$.

$$
t_{\rm ff}=\sqrt{\frac{3\pi}{32G(\rho_g+\rho_p)}},\qquad
M_J=\frac{\pi}{6\sqrt{\rho_g}}
       \left(\frac{\pi c_{\rm iso}^2}{G}\right)^{3/2}.
$$

The gas must have $t_{\rm cool}\le t_{\rm ff}$ or $T\le T_{\rm threshold}$.
The coupled gravity driver is adiabatic. The optional uniform cooling
time affects only this decision. The C++ source accepts a cell-specific
cooling-time callback. Named species supply the mean molecular weight for
temperature recovery and the non-H/He mass fraction for stellar
metallicity. Anonymous gas uses $P/\rho_g=c_{\rm iso}^2$ and zero metallicity.
Enzo uses $c_{\rm iso}^2=1.3095\times10^8\,T$ in cgs units for the Jeans test.

For a qualifying cell of mass $M_g=\rho_g\Delta x^3$ the proposed mass is

$$
M_\star = M_g\min\left(0.9,\epsilon\frac{\Delta t}{t_{\rm ff}}\right).
$$

Below the minimum particle mass nothing changes. Otherwise a particle
inherits the cell center, mass-weighted velocity, metallicity, accepted
time and $\max(t_{\rm ff},t_{\rm min})$. The time floor affects only the
stored attribute. The source scales all modes of density, momentum,
energy and partial densities by $q=1-M_\star/M_g$, and the entropy tracer
by $q^{1/\gamma}$. This preserves specific internal energy and gas
velocity. Combined mass and momentum are conserved. A collisionless
particle carries no thermal energy, and the new mass distribution can
change the discrete gravitational binding energy. Both effects enter
the reported total energy change.

The frozen cosmology box uses Mpc, Mpc/$c$ and its physical matter
density. In other problems `hydro.densityUnit` and `hydro.velocityUnit`
set the cgs scales, with $t_{\rm unit}=\sqrt{G_{\rm code}/(G_{\rm cgs}\rho_{\rm unit})}$.
The conversions use OctoII's physical constants and Enzo's $3.15\times10^7$
seconds per year.

## Stellar feedback

The [Enzo `star_feedback2` routine](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/star_maker2.F#L431-L588)
integrates the delayed star formation history of a particle. OctoII uses
the [default](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/SetDefaultGlobalValues.C#L585-L620)
single-cell prescription. After creation at accepted time $t$, process
all stars in ID order, including newborns. Use the interval $[t,t+\Delta t]$
with the accepted coarse step length, as in Enzo. For birth time $t_b$,
stored dynamical time $t_d$ and current stellar mass $M$, define

$$
x=(t-t_b)/t_d,\qquad h=\Delta t/t_d,\qquad S(x)=(1+x)e^{-x}.
$$

Reconstruct the original mass from the surviving fraction and integrate
$xe^{-x}$ over this interval to obtain the formed mass $F$,

$$
M_0=\frac{M}{1-f+fS(x)},\qquad
F=\min\{M, M_0[S(x)-S(x+h)]\}.
$$

Skip nonpositive birth times, future births and $x>12$. Skip the gas
return and thermal channel when $F < 10^{-10} M_g$, using the current
host gas mass $M_g$ before distributing the feedback. The age
test applies at the start of the interval. A newborn has $x=0$ and can
therefore contribute immediately. Use the current leaf containing the
particle, including after a periodic crossing or change of owner.

* Remove $fF$ from the star at fixed velocity $\mathbf v_\star$ and add
  $fF$ of gas and $fF\mathbf v_\star$ of momentum.
* Add $\epsilon_{\rm th} F c^2$ of heat. Following Enzo's dual-energy
  prescription, rebuild the entropy tracer from the new internal energy
  and total energy from that internal energy and the mixed gas velocity.
  Relative bulk kinetic energy lost in mixing does not become extra heat.
  Only the cell means change.
* Return $F[fZ_\star+y(1-Z_\star)]$ of metals **within** the ejecta.
  $Z_\star$ is the birth metallicity. For named species OctoII mixes
  ambient gas with the most or least metal-rich tracer to attain the
  required ejecta metallicity. Use a pure metal tracer, for example
  `--hydro.composition=H,C`, when tracking fresh metals. Positive yield
  requires such a tracer in a metal-bearing mixture. Anonymous gas and
  mixtures without metals retain their fractions and track no enrichment.

### Multi-cell return

Both stencil controls default to zero and require `feedback=true`.
Set `feedbackDistRadius` to $R$ and `feedbackDistCellStep` to $S$, in
cells at the current leaf level. Follow Enzo's [cell count](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/ReadParameterFile.C#L1861-L1881)
and [grid-edge rule](https://enzo.readthedocs.io/en/latest/physics/star_particles.html#distributed-stellar-feedback).
Offsets satisfy $\max_d |i_d|\le\min(R,S)$ and $\sum_d|i_d|\le S$.
Either zero selects the host cell alone. For $R=1$ the steps 1, 2 and
3 select 7, 19 and 27 cells, including the stencil center.

Shift the center inward just enough to keep the whole stencil in the
active patch. A star near a corner can lie outside its own gas stencil.
Where a leaf is narrower than the stencil, OctoII reduces the half-width
on that axis to $\lfloor(n_d-1)/2\rfloor$. Divide every gas source
equally among the selected cells and debit the star once. Results can
depend on the patch geometry. Moving the same patch to another HPX
owner preserves the stencil.

### Normal-star UV

With `feedback=true`, enable `radiativeFeedback=true` (default false).
Enzo's [NormalStar photon rate](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/Star_ComputePhotonRates.C#L230-L242)
uses [the same mass integral](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/Star_CalculateMassLoss.C#L26-L46).
Insert $4\pi\epsilon_\star F c^2$ in one 21 eV group with zero added
flux at the actual host, even below the gas return cutoff.
`stellarUV` is Enzo's StarEnergyToStellarUV, default $3\times10^{-6}$.
For pure emission set `thermalEfficiency`, `ejectionFraction` and
`metalYield` to zero. No additional mass is deducted for radiation.

OctoII uses its periodic M1 transport on the gas layout. For background
on stellar sources and M1 see [Rosdahl et al. (2013)](https://arxiv.org/abs/1304.7126).
All owners advance the photons after emission for the accepted step,
substepping to the M1 CFL limit. With $r=c/\hat c$ from
`radiation.clightRsla` (default 1), the conserved energy density is
$rE$. Divide the inserted energy density by $r$ and use $\hat c$
for transport and absorption. The closure requires a positive initial
$E$, set to $10^{-100}$ in code units. `stellar_uv_energy` reports
the integrated $rE$ above that background in code energy units.

`uvOpacity` is an effective neutral hydrogen mass opacity in code area
per mass, default zero. Each transport substep attenuates both moments
by $\exp(-\rho\kappa\hat c\,\Delta t)$ above the background.
Each 21 eV photon spends the [H I ionization energy](physical_constants.md)
$I_\mathrm{H}$ on the atom. The excess (about 7.402 eV) heats the gas
and updates its entropy tracer, following the [photoheating balance of
Wise and Abel](https://arxiv.org/pdf/1012.2865#page=4).

### Live ionization and radiation pressure

With `ionizationChemistry=true`, leave `uvOpacity` at zero. Gas owners
use the advected neutral hydrogen density to absorb UV. The two initial
fractions in the example default to zero (pure neutral hydrogen).
`initialIonizedFraction` counts ions per H nucleus and `heliumFraction`
is a mass fraction. The code selects `hydro.composition=H,H+` automatically
and appends He for nonzero helium. An explicit composition must start
with those species in that order. Additional tracers must be neutral
and hydrogen-free, e.g. `H,H+,He,C` for a metal tracer. Helium contributes
to the heat capacity but stays neutral. H+ supplies one electron per
ion, so charge neutrality needs no separately transported electron field.
The reaction transfers the same fraction of every donor mode to conserve
the total H density polynomial.

The model uses the hydrogen subset of [Enzo chemistry](https://enzo.readthedocs.io/en/latest/physics/chemistry.html)
and its [atomic rates](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/calc_rates.F#L421-L490).
At each radiation substep let $n$ count H nuclei per cubic centimeter,
$q$ count available photons per nucleus above the background and
$\tau=n\sigma\hat c\Delta t$. The [H I cross section](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/FindCrossSection.C#L41-L95)
at 21 eV is $1.93017\times10^{-18}$ cm². Solve for the final ionized
fraction $x$ and the fraction $f$ of photons absorbed together,

$$
f=1-\exp[-\tau(1-x)],\qquad
x-x_0=q f+n\Delta t\left[k_1(T)x(1-x)-\alpha_B(T)x^2\right].
$$

This couples photon loss to actual ionizations even in optically thick
cells (see [Deng et al., §6.2](https://arxiv.org/abs/2309.15900)).
The collisional ionization and case B recombination terms use the
final temperature. Case B assumes local reabsorption of recombinations
directly to the ground state. With $I_\mathrm{H}$ in eV, the implicit
thermal balance adds $(21-I_\mathrm{H})qf$
eV per nucleus and subtracts excitation, collisional ionization,
recombination and free-free cooling. Rate fits use temperatures from
1 to $10^8$ K. Gas can recombine and cool before the first stars form.
This local solve uses OctoII's M1 moments and does not implement Moray
ray tracing, helium ionization or a molecular network.

`radiationPressure` defaults to false and works with either absorption
model. Following [Wise & Abel, §2.5.4](https://arxiv.org/abs/1012.2865),
an absorbed directed photon gives the gas its energy divided by the
physical speed of light in momentum. For M1, transfer $fr\mathbf H/c$
per volume to gas momentum and attenuate $\mathbf H$ and $E$ above the
background by the same fraction. Isotropic light heats without a kick.
The momentum budget includes radiation when pressure is active.
Gas total energy includes the kinetic change from the kick separately
from photoheating, a nonrelativistic approximation that neglects
order-$v/c$ corrections to the heating (see
[Rosdahl & Teyssier, §2.3.3](https://arxiv.org/abs/1411.6440)).

## Distributed formation and feedback

Use `--amr.distributed=true` with two or more HPX localities. The
[distributed AMR setup](../README.md#dark-matter-with-distributed-amr-gas)
also applies to stars. A fresh distributed `cosmology_3d` start needs
`OCTOII_DISTRIBUTED_2LPT=ON`. A joint checkpoint already contains the
initial conditions. For a small test without a 2LPT generator, pass these
options to each locality of a two-locality run.

```sh
--run.problem=sod_3d --grid.cellsPerAxis=8 --amr.layout=octree \
  --amr.blockSize=4 --amr.distributed=true --run.finalTime=0.025 \
  --gravity.darkMatter=true --initial.particleCount=32 --initial.totalMass=0.01 \
  --hydro.velocityUnit=1e5 --starFormation.enabled=true --starFormation.useJeans=false \
  --starFormation.minimumMass=0 --starFormation.overdensityThreshold=0 \
  --checkpoint.interval=1 --output.interval=1
```

This shock-tube test turns off the Jeans criterion to exercise births on
a small mesh. The production default keeps it enabled.

Each gas owner tests only its leaves. It requests remote normal velocities
for the divergence stencil, using momentum and density separately wherever
a coarse cell needs a restricted neighbor. A particle whose cloud overlaps
another owner sends its ID, position and mass once to that destination.
Owners accumulate contributions in ID order, before any new star exists.

[Enzo assigns new IDs using per-grid creation counts](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/CommunicationUpdateStarParticleCount.C#L59-L153).
OctoII sends counts for productive patches to locality zero, which returns
each owner's starting IDs and the new total. Ordering by level, patch and
cell reproduces local creation order even when patches change owners.
With feedback active, each migrating star carries its three birth
attributes in the existing particle packet. The destination can deposit
locally without a separate request for the star's age or composition.
Births trigger a gravity refresh on every owner. Only steps without
births need a separate vote to detect feedback and refresh gravity
before the next kick or the binding energy calculation for a regrid. A field refresh alone never applies
either source.

## Output and restart

The particle CSV includes the original dark matter followed by stars in
birth order. Join the companion `<base>.<cycle>.stars.csv` on `id` for
creation time and dynamical time in code units and metallicity by mass.
ROCKSTAR receives only the original dark matter population.
`particle_mass` includes both populations. `stellar_mass` is the stellar
contribution in code units.

Re-use the same options and supply `--checkpoint.restart=<file>`.
Version 12 stores the birth records, reference density and formation
settings alongside the gas and seven-column particle rows. It checks
metadata and stellar records before publishing the restored state.
Single-cell thermal runs with the default stencil use version 13, which
also checks all three feedback coefficients. Nonzero stencil controls
or stellar radiation select version 16. It records the stencil and
radiation settings, including the reduced-speed ratio for UV runs.
Enabling live ionization or radiation pressure selects version 17,
which also checks both switches and the initial fractions. The existing
gas species checkpoint stores the evolved H and H+ fields.
`stellar_uv_moments` contains four doubles $(H_x,H_y,H_z,E)$ per gas
cell, in patch order. Restart restores those moments before the next
source interval. Particle rows store current masses. Birth records remain
immutable and use bounded I/O blocks. With feedback off they stay on
the creating owner until restart. With feedback on they move with the
particles. Local and distributed runs can restart one another. Mixed
runs with formation disabled retain version 8. Switching modes during
restart is rejected.

Build the `star_formation_tests` target and run
`ctest -R '^(CenOstriker|StarFormation)\.' --output-on-failure`.
Build `octoII` and run `ctest -R '^Problems[.]StarFormationRestart$' --output-on-failure`
to compare both particle tables at restart and after further evolution.

With `OCTOII_AMR_LAUNCHER` configured for two HPX localities, build
`octoII` and `compare_patch_fields`, then run
`ctest -R '^AmrDistributed[.]StarFormation$' --output-on-failure`.
