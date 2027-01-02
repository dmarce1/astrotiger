# Stellar self-consistent fields

The SCF problem constructs a Newtonian equilibrium on a uniform, isolated
Cartesian cube. It returns density, a structural pressure law and the
inertial velocity. The default is rigid rotation for a single star or a
synchronous binary. MESA stars can also rotate differentially. The structural indices
are independent of the adiabatic index used by a subsequent fluid evolution.
The existing `synchronized_binary` evolution benchmark retains its
specific donor and equal-entropy initialization.

## Examples

Run from a build directory. Each example overwrites its mode's CSV files. Use
`--output.enabled=false` for diagnostics alone.

```sh
# Nonrotating n = 1 polytrope
./octoII --run.problem=scf --scf.primary.index=1

# Rotating bipolytrope with a density jump
./octoII --run.problem=scf --scf.axisRatio=0.85 \
  --scf.primary.coreIndex=3 --scf.primary.interface=0.55 --scf.primary.densityJump=1.4

# Unequal-mass detached polytropes. Setting the secondary fill to 1 reaches L1.
./octoII --run.problem=scf --run.mode=binary --scf.massRatio=0.5

# Separate bipolytropes
./octoII --run.problem=scf --run.mode=binary --scf.massRatio=0.8 \
  --scf.primary.coreIndex=3 --scf.secondary.coreIndex=3

# Polytropic twins with a common envelope
./octoII --run.problem=scf --run.mode=binary --scf.contact=0.25

# Critical outer surface, q starts at 0.98 and evolves with the density
./octoII --run.problem=scf --run.mode=binary --scf.contact=1 \
  --scf.massRatio=0.98 --scf.freeMassRatio=true --scf.tolerance=1e-7 \
  --scf.primary.index=0.3 --scf.secondary.index=0.3

# Unequal-mass bipolytropes with a common envelope
./octoII --run.problem=scf --run.mode=binary --scf.contact=0.25 \
  --scf.massRatio=0.8 --scf.primary.coreIndex=3 --scf.secondary.coreIndex=3
```

`scf_single.csv` and `scf_binary.csv` give cell centers relative to the
box center, density, pressure, enthalpy, inertial velocity, star number
(0 vacuum, 1 primary, 2 secondary), a core indicator and `primary_fraction`. The star number labels the cell
center. In occupied cells multiply density by the last column and the cell
volume to get primary gas mass. The remainder belongs to the secondary.
Vacuum has zero density and pressure. An occupied surface cell can have
negative center enthalpy. Pressure and density are cell averages there. For synchronous models the gas is at rest in the rotating frame.

## Importing a MESA profile

For physical masses and thermal, isotope-resolved Helmholtz initial data,
see [white dwarf initial conditions](WHITE_DWARF.md). The structural
import below remains available without a nuclear network.

Use a [MESA zone profile](https://docs.mesastar.org/en/latest/using_mesa/output.html)
as the structural equation of state. A rotating single star, an unequal
binary with a tabulated secondary, and a pair sharing a common table look
like this.

```sh
./octoII --run.problem=scf --grid.cellsPerAxis=64 \
  --scf.primary.mesaProfile=LOGS/profile15.data --scf.axisRatio=0.9

./octoII --run.problem=scf --run.mode=binary --scf.massRatio=0.8 \
  --scf.secondary.mesaProfile=LOGS/profile15.data

./octoII --run.problem=scf --run.mode=binary --scf.contact=0.25 \
  --scf.primary.mesaProfile=LOGS/profile15.data \
  --scf.secondary.mesaProfile=LOGS/profile15.data
```

In C++ set `p.star[0].mesaProfile` or `p.star[1].mesaProfile` before
calling `scf::solve`. Set the filename on each star you want to import.
With separate surfaces either star may use another profile or an analytic
EOS. For contact use the same filename and core cut for both components.
They share one density scale and one enthalpy scale. The existing
`scf.freeMassRatio` option also applies.

### Input and units

The reader locates the zone header by name. The standard
[MESA columns](https://github.com/MESAHub/mesa/blob/main/star/defaults/profile_columns.list)
are `logRho`, `logP` and `logR`. Linear `rho` or `density`, `pressure`
and `radius`, and `logR_cm` or `radius_cm` work too. Logs are base 10.
Use CGS density and pressure. For structural imports alone only radius ratios enter. The reader
ignores input velocities unless `mesaRotation` is enabled. For older [OctoTiger profiles](https://github.com/STEllAR-GROUP/octotiger/blob/octo_mesa2/src/mesa/mesa.cpp)
without named columns the first thirteen lines are headers and columns
3, 4 and 5 are log density, log pressure and log radius respectively.

Provide at least two zones in radial order. Either direction is accepted.
Density and pressure must be positive and strictly increase inward.
A density inversion makes a single-valued barotrope ambiguous. Check
the indicated zone if the solver rejects the file.

### What is preserved

The radial density profile seeds the iteration. Each gravity update uses
the entire imported pressure–density relation to invert the signed
enthalpy. Consecutive samples define power laws in density, following
the [piecewise polytrope construction](https://arxiv.org/abs/0812.2163).
The Newtonian specific enthalpy is $H=\int_{P_s}^{P}dP/\rho$.
Each segment is integrated and inverted analytically, including the
logarithmic limit at $\gamma=1$. The outermost tabulated pressure
$P_s$ is subtracted to match the surrounding vacuum. Cut cells integrate
the EOS over the positive part of the linear enthalpy reconstruction.
Use `model.state(i,j,k)` for their pressure and enthalpy.

The equilibrium is scaled to OctoII's requested mass and geometry. The
profile's original stellar mass and radius are not automatically adopted.
The maximum well depth sets the enthalpy scale in a common envelope.
For a given component the reported `mesa_density_scale` and
`mesa_enthalpy_scale` multiply CGS density and enthalpy to give code
values. Their product multiplies $P-P_s$. In C++ the same factors are
available as `model.star[s].eos.mesaDensityScale()` and
`mesaEnthalpyScale()`. This is a structural model. It does not evolve
the profile's composition, temperature or differential rotation.

By default all zones are used. To replace the inner gas, set for example
`--scf.primary.mesaCoreRadius=0.1`. This is a fraction of the **input
radius**. At that radius the solver joins a continuous $n=3$ gas core
matching density and pressure and retaining the original central enthalpy
span. The final interface follows a constant enthalpy surface. Omit `index`, `coreIndex`, `interface` and `densityJump` on an
imported component. Refine the grid to resolve a steep core and check
the virial imbalance independently of the iteration defect.

### Differential rotation from MESA

Enable `mesaRotation` independently on each star. The input defines a
mass distribution of specific angular momentum. The resulting gas
velocity enters the enthalpy update on every iteration. For example,
these commands use two different MESA files in a circular detached orbit.

```sh
./octoII --run.problem=scf --grid.cellsPerAxis=64 --scf.tolerance=1e-6 \
  --scf.primary.mesaProfile=slow.data --scf.primary.mesaRotation=true

./octoII --run.problem=scf --run.mode=binary --grid.cellsPerAxis=128 \
  --scf.size=.36 --scf.primary.fill=.96 --scf.secondary.fill=.96 \
  --scf.flowTolerance=.01 --scf.maxIterations=200 \
  --scf.primary.mesaProfile=slow.data --scf.primary.mesaRotation=true \
  --scf.secondary.mesaProfile=fast.data --scf.secondary.mesaRotation=true
```

For a reproducible pair, use the
[slow model](https://github.com/matteocantiello/pbh/blob/a6d3895b534d1caf5d2cdcb16a016a957280fb98/rotating/M=1.0_MBHf=-11_wk0.1/LOGS/profile2.data)
and [fast model](https://github.com/matteocantiello/pbh/blob/a6d3895b534d1caf5d2cdcb16a016a957280fb98/rotating/M=1.0_MBHf=-11_wk0.2/LOGS/profile2.data)
from Cantiello's public MESA models. For the numerical checks we kept
a single header `zone mass logR logRho logP omega j_rot` and just those
columns. Keep all 3,867 and 3,862 zones respectively. These are weakly
differentially rotating solar-mass models with tiny central masses. The
examples use the gas alone. The analytic regression profiles in
`tests/test_scf.cpp` have stronger differential rotation.

In the 128³ check above, $q=1$ and the two profiles share one orbital
rate. The detached pair converged in 32 iterations with a density defect
of $9.50\times10^{-6}$ and a virial error of $3.07\times10^{-4}$.

| Component | Reference spin | Gas spin | Flow force | Flow divergence |
| --- | ---: | ---: | ---: | ---: |
| Primary | 3.52777e-8 | 3.52984e-8 | 1.26e-4 | 5.78e-3 |
| Secondary | 6.94683e-8 | 6.94810e-8 | 5.19e-5 | 9.91e-4 |

These are numerical checks in code units. For a smaller input, retain
every sixteenth row starting with zone 1 and append the innermost row.
With 243 zones per component and both fills set to 0.95 the pair converged
in 36 iterations. The full-zone calculation at 0.95 reached the run
time limit without a result. Sampling changes both the EOS interpolation
and the estimated face masses.

Use the same mass and radius units as for the particle fit. The reader
prefers [MESA's face values](https://github.com/MESAHub/mesa/blob/4b42b0c06fbb621ff3b067df038387bca911b9f3/star/private/star_utils.f90#L1843-L1851)
`j_rot` (cm²/s) and `dm_bar`. Alternatives are `i_rot * omega`,
$2r^2\omega/3$ for `omega` in rad/s, or $2rv_{\rm rot}/3$ for
`v_rot` converted from km/s (column 6 for legacy exports). In the absence
of `dm_bar`, weights come from `dm`, differences of the `mass` column
averaged onto faces, or spherical shell volumes times density, in that
order. The last two are estimates. The gas must have a nonzero spin
of one sign per component. Axes are parallel or antiparallel to $z$.

The solver distributes each face's mean $j$ over a thin spherical shell
as $\alpha=(3/2)j(1-\mu^2)$ for uniform $\mu=\cos\theta$. It tabulates
the inverse cumulative mass distribution in $|\alpha|$, restoring the
sign afterward. With a particle, the innermost mass equal to the particle
mass is removed from this distribution. Its `excised_spin` is diagnostic
only. The code rescales $j/\sqrt{G M R}$ by the SCF mass and reference
length of each star. The single star uses its equatorial radius. A
binary uses the fixed seed radius $R_i=0.38a_0(2M_i/M)^{1/3}$.
Changing `size` therefore changes the dimensional spin scale.

A circular barotrope needs a cylindrical angular velocity. Following the
[mass coordinate approach of Liu and Lindblom](https://arxiv.org/pdf/astro-ph/0012198#page=5),
the isolated solve uses the enclosed gas mass on cylinders to assign
$\alpha(s)$, where $s$ is distance to the spin axis. It integrates
$s\omega^2$ exactly within each annulus for piecewise linear $\alpha$
in $s^2$ and $\omega=\alpha/s^2$. Annular mass comes from interpolated
column densities. The first moment is normalized on the gas grid.
The result preserves the spin budget while allowing redistribution
relative to MESA's original spherical shells. Leave `axisRatio` at 1.
The solver finds the flattening and reports zero frame rate.

#### Detached binary approximation

An axisymmetric velocity in a tidal bulge generally transports gas
across density contours. This solver uses a finite projection of the
[Clebsch representation](https://arxiv.org/pdf/astro-ph/9501048#page=9)
and [steady Euler equation in the orbital frame](https://arxiv.org/pdf/0909.0952#page=2).
The stellar centers orbit at $\Omega$. Each star has its own nested
elliptical cylinders $t=D X^2+y^2/D$, with $X$ measured from that star's
center. The gas moves relative to the orbit with

$$
\mathbf u=(\alpha(t)/t-\Omega)(-y,X,0)+\nabla\psi,\qquad
H=B(\alpha)-\Psi-|\mathbf u|^2/2 .
$$

The mass table specifies circulation $2\pi\alpha$ around these cylinders.
The eight polynomial potentials of degree up to four, odd in $y$ and
even in $z$, enforce weak continuity $\int\rho\mathbf u\cdot\nabla f\,dV=0$
for each basis function $f$. A radial projection of
$\nabla B-\mathbf u\times(\nabla\times\mathbf v)$ sets a correction
to $dB/d\alpha$ per annulus. Its quadrupole sets $D$ by a bounded secant
iteration. `scf.tolerance` also limits the normalized quadrupole residual.
The underlying orbital and mass constraints are the same as for a
synchronous pair. `fill` fixes the Bernoulli constant from the orbital
well depth, so it is only a guide to the actual surface. Both fills must
be below one and the solver requires a resolved vacuum gap at L1.

Use `model.velocity(x,y,z)` for the inertial velocity $\mathbf v$ and
`model.level(x,y,z)` for $B-|\mathbf u|^2/2$. `gas_spin` measures
the resulting angular momentum about the local axis. Tidal deformation
can make it differ from `mesa_reference_spin`. The projected solution
is approximate. In particular, the eight moments do not enforce pointwise
continuity or an exact free-surface condition. Each rotating component
must pass two additional checks against `scf.flowTolerance`.

* `flow_force` is the gas-mass-weighted RMS residual of the vector
  equation above on the final flow update, in units of $G M_i/R_i^2$.
* `flow_divergence` integrates the absolute centered difference of
  $\nabla\cdot(\rho\mathbf u)$ over the returned grid, including adjacent
  vacuum. It is scaled by $\sqrt{R_i^3/(G M_i)}$ divided by the gas mass.

Inspect these diagnostics and the virial error under refinement. Strong
shear, underresolved cores, drift across the grid and near-contact
surfaces can prevent convergence. Independent rotation profiles across
a shared envelope are unsupported.

### A softened particle in the gas core

To fit the unresolved central mass of a MESA star, enable `mesaParticle`
on a component with a positive `mesaCoreRadius`. For example, on a profile
with a centrally concentrated core you can try

```sh
./octoII --run.problem=scf --grid.cellsPerAxis=128 \
  --scf.primary.mesaProfile=LOGS/profile15.data \
  --scf.primary.mesaCoreRadius=0.2 --scf.primary.mesaParticle=true
```

The fit uses the physical **input** mass. The reader takes `star_mass`
from the MESA header or `mass` from the outermost zone, in solar masses.
Set `mesaMass` to override this value or supply it for a legacy export.
Use solar radii for `logR` and `radius`, cm for `logR_cm`, `radius_cm`
and the legacy log-radius column. The fit uses $M_\odot=1.98847\times
10^{33}$ g, $R_\odot=6.957\times10^{10}$ cm and
$G=6.67430\times10^{-8}$ in CGS. The 3-D solve uses the requested
`initial.totalMass`, box size and code-unit gravity.

Following the [OctoTiger MESA fit](https://github.com/STEllAR-GROUP/octotiger/blob/octo_mesa2/src/eos.cpp#L484-L555)
and [Ohlmann et al. (2017)](https://www.aanda.org/articles/aa/pdf/2017/03/aa29692-16.pdf#page=5),
the gas extends all the way to the center. The potential of the
[cubic spline](https://github.com/STEllAR-GROUP/octotiger/blob/octo_mesa2/src/grid_fmm.cpp#L79-L130)
is finite there and exactly Newtonian from the cut radius $R_i=2h$
outward. With $H_i$, $P_i$ and $\rho_i$ evaluated at the cut, the inner
gas has $\rho=\rho_i[1+(H-H_i)\rho_i/(4(P_i-P_s))]^3$.

The spherical fit first integrates outward from $R_i$, adjusting the
enclosed mass to match the input total mass at the first zero of $H$ or
the input radius, whichever comes first. Inside the cut it solves
$dH/dr=-G[m_g(r)+M_p F(r/h)]/r^2$ and $dm_g/dr=4\pi r^2\rho$,
where $F$ is the enclosed spline fraction. Shooting for zero gas mass
at the center fixes $M_p$. A forward integration checks both interface
conditions and supplies the gas seed. Some cuts have no positive
particle solution. Check the input units and cut, or leave the particle
off to use a gas-only model.

The fit supplies a particle mass fraction and a softening length scaled
to each star's initial mass and radius. For a single star the reference
radius is the equatorial radius. For binaries the seed radius is
$0.38a(2M_s/M)^{1/3}$ with initial separation $a$. Each particle corotates
at its initial stellar center. Its mass and softening remain fixed, even
when $q$ varies. Separate stars may use different particle settings.
Contact requires matching profile, cut, particle flag and mass override.

`model.density` and the cell CSV contain **gas only**. Add
`model.star[s].particle.mass` to the gas integral to recover the component
mass. Both `mass` and `coreMass` already include that particle. The
companion file `scf_single_particles.csv` or `scf_binary_particles.csv`
lists the mass, softening, position, velocity and residual acceleration
along the line of centers. It contains only the header for a gas-only
model. The residual includes gas gravity, the companion and centrifugal
acceleration. Inspect it before releasing the particles in an evolution.
The SCF iteration enforces gas equilibrium with corotating particles and
does not independently relax their orbital positions.

Gas gravity is solved on the grid. Particle potentials are evaluated
analytically, with each gas–particle and particle–particle pair counted
once in the binding energy. The virial check uses `model.virial`, with
$-G M_p F(r/h)\,dm/r$ per gas–particle pair. This differs from the
potential energy inside $2h$. Particle self-energy is excluded.

### Solar profile check

A check with the [775-zone solar model in StarSmasher](https://github.com/jalombar/starsmasher/blob/cf4767419558e3b3b3e5d2fbba372e1abc9941a6/example_input/Creating_a_MESA_star/start1)
used only the `zone`, `logR`, `logRho` and `logP` columns, in that
order, with their header. To repeat the check with those columns in
`sun.data`, vary `grid.cellsPerAxis` in the following command.

```sh
./octoII --run.problem=scf --output.enabled=false --grid.cellsPerAxis=64 \
  --scf.primary.mesaProfile=sun.data --scf.primary.mesaMass=1 \
  --scf.primary.mesaCoreRadius=0.35 --scf.primary.mesaParticle=true \
  --scf.tolerance=1e-6
```

The fitted particle fraction was 0.07149023 and its softening length was
0.056 box lengths. Independent single-star solves with the SCF runner on
MrCharlie gave the following results.

| Grid | Iterations | Gas defect | Virial error |
| --- | ---: | ---: | ---: |
| 32³ | 30 | 9.22e-7 | 1.37e-3 |
| 64³ | 29 | 8.02e-7 | 8.11e-5 |
| 128³ | 29 | 7.80e-7 | 3.64e-6 |

The automated tests use a separate analytic envelope with known
interface enthalpy and enclosed mass. They also reconstruct the gas and
particle terms in the 3-D virial and check the rotating frame acceleration.

## Controls

Use the same dotted keys on the command line or in an OctoII INI file.

| Key | Default | Meaning |
| --- | ---: | --- |
| `run.mode` | single | `single` or `binary` |
| `grid.cellsPerAxis` | 32 | Power of two, at least 16. Resolve each core, surface and neck. |
| `grid.boxLength` | 1 | Cube side length |
| `initial.totalMass` | 0.001 | Combined mass in code units |
| `grid.order` | 4 | Gravity stencil, 2 or 4 |
| `gravity.solver` | multigrid | Isolated multipole boundaries, or use `fmm` for free space |
| `gravity.multipoleDegree` | 4 | Boundary harmonic degree for multigrid |
| `scf.size` | 0.32 | Fraction of box length used as equatorial radius or initial orbital separation |
| `scf.axisRatio` | 1 | Single star polar to equatorial radius, at most one |
| `scf.massRatio` | 1 | Binary secondary mass divided by primary mass, at most one |
| `scf.contact` | 0 | Zero for separate surfaces, (0, 1] for a common envelope, 1 at the outer saddle |
| `scf.freeMassRatio` | false | Contact only. Use `massRatio` to seed the model and let q evolve. |
| `scf.tolerance` | 1e-5 | Maximum unrelaxed relative density defect and common-envelope mismatch |
| `scf.flowTolerance` | 0.025 | Maximum detached flow force and mass-flux errors in dynamical units |
| `scf.relaxation` | 0.6 | Density update fraction in (0, 1] |
| `scf.maxIterations` | 400 | Failure limit |

Append these fields to `scf.primary` or `scf.secondary`.

| Field | Default | Meaning |
| --- | ---: | --- |
| `mesaProfile` | empty | Path to the zone profile for this component |
| `mesaCoreRadius` | 0 | Optional fractional radius for gas-core replacement in [0, 1) |
| `mesaParticle` | false | Fit a softened particle inside the MESA gas core |
| `mesaRotation` | false | Use this component’s MESA rotation data |
| `mesaMass` | 0 | Input mass in solar masses for spin or the particle fit, zero uses the file |
| `index` | 1.5 | Positive envelope or single polytropic index |
| `coreIndex` | 0 | Zero selects a simple polytrope. A positive index adds a core. |
| `interface` | 0.5 | Boundary enthalpy divided by central enthalpy, strictly between zero and one |
| `densityJump` | 1 | Core to envelope density ratio at the interface, at least one |
| `fill` | 0.95 | Fraction of the effective potential difference to L1, in (0, 1] |

Use `fill` only for separate binary surfaces. A shared envelope needs
one index and one pressure normalization. Simple polytropes accept unequal
mass ratios. With fixed q the requested ratio must be consistent with the chosen contact
depth and the common EOS. For fixed-q asymmetric **composite** contact, the secondary
needs a core index larger than its envelope index. The iteration adjusts its
interface to fit both the mass ratio and the common envelope. The core mass
fractions are outputs. Some choices admit no resolved equilibrium.

## Equations

The iteration alternates OctoII's Poisson solve with inversion of the
hydrostatic first integral. For rigid rotation about the z axis through $x_0$,

$$
\nabla^2\Phi=4\pi G\rho,\qquad
\Psi=\Phi-\tfrac12\Omega^2[(x-x_0)^2+y^2],\qquad H=C-\Psi.
$$

A single star fixes $C$ at the pole and obtains $\Omega^2$ from equality
of the polar and equatorial surface potentials. Equal radii select zero
rotation. For binaries, [Marcello et al. (2021), §4.1](https://arxiv.org/abs/2101.08226)
fix orbital angular momentum. Here $\Omega=\sqrt{G M a_0}/a^2$ uses the
initial separation $a_0$ and the current centroid separation $a$.
The rotation axis follows the barycenter. The final separation is an output.

The solver finds three local maxima alternating with two minima along
the line of centers, then refines each extremum with a quadratic vertex.
The local maximum between the wells defines L1. In deep contact the
potential at either centroid can exceed this local maximum. Following
[OctoTiger's SCF](https://github.com/STEllAR-GROUP/octotiger/blob/master/src/grid_scf.cpp),
a separate star uses $C_i=(1-f_i)\Psi_{\min,i}+f_i\Psi_{L1}$.
For contact the common constant is
$C=(1-f)\Psi_{L1}+f\min(\Psi_{L2},\Psi_{L3})$.
The outer saddles and the first vacuum encountered away from the axis
exclude disconnected centrifugal lobes.

[Kadam et al. (2016)](https://arxiv.org/abs/1709.00039) and
[Kadam et al. (2018), §2.1](https://arxiv.org/abs/1809.04884) match
pressure at the interface and allow density to jump. With the zero of
enthalpy at the surface, the envelope has
$\rho=A H^{n_e}$ and $P=\rho H/(n_e+1)$ for $H>0$.
At $H_i$, set $\rho_{ci}=\alpha A H_i^{n_e}$ and
$h_{ci}=(n_c+1)H_i/[\alpha(n_e+1)]$. In the core,

$$
h_c=h_{ci}+H-H_i,\qquad
\rho=\rho_{ci}(h_c/h_{ci})^{n_c},\qquad P=\rho h_c/(n_c+1).
$$

This gives $dP/dH=\rho$ on both sides. The mass integral fixes $A$.
For asymmetric composite contact the secondary interface moves inward
when the primary's $A$ would overfill the secondary mass budget.

## Cell averages and the L1 plane

Reconstruct a linear enthalpy from centered differences of the signed
effective-potential deficit, including neighbors in vacuum. In a surface
cell integrate the positive part raised to the envelope index for density
and to the index plus one for pressure. For indices below one the integration
extends through the full envelope. For smoother envelopes the slope
tapers linearly to zero as center enthalpy increases from one to 1.25
times the maximum center-to-corner variation. This recovers midpoint
sampling in the interior without a jump at first full occupancy. Cells
cut by the surface or an outer saddle keep the full slope. Composite
models retain a sharp, center-sampled core boundary. The interval in x is
clipped at the outer saddle planes to exclude exterior material, including
when a plane passes through a cell.

[Huré and Hersant](https://arxiv.org/abs/1610.05953) describe the difficulty of
singular surface gradients for indices below one.
[Marichal and Mossinghoff](https://arxiv.org/abs/math/0607715) derive related
cube-slicing identities. Here successive differences of the antiderivative
give the cell mean. Near-flat directions use a four-point Gauss rule to
avoid subtracting nearly identical antiderivatives.

Let $w_1$ and $w_2$ denote the two fractional volumes cut by L1. Both
masses integrate the same stored cell mean with these weights. Moments
use the centroids of the two subvolumes. To project intermediate densities
onto prescribed masses, solve the two-by-two system
$B a = M$ with $B_{ij}=\sum \rho w_i w_j\,\Delta V$, and multiply
each density by $w_1 a_1+w_2 a_2$. This accounts for overlap in the cut
slab. In a shared envelope the accepted state always has a single amplitude.

For two simple polytropes in contact, let $I_s=\int_s H^n\,dV$ on each
side of L1. The single constant $K=A^{-1/n}/(n+1)$ fixes the same $A$
throughout the fluid. The predicted mass ratio $q_*=I_2/I_1$ is independent
of $A$. As in [Marcello et al. (2021), §4.1](https://arxiv.org/pdf/2101.08226#page=22),
the fixed-q iteration rescales the intermediate sources to the target masses
to suppress runaway mass transfer. When $q_*$ agrees with the requested
$q$, the solver uses $A=M/(I_1+I_2)$ on **both** sides and checks the
unrelaxed density defect again with that single normalization. A fit that
requires two different values of $K$ cannot pass.

## Free mass ratio

Set `scf.freeMassRatio=true` with positive contact to solve for q at a
specified surface. The two envelopes share a single pressure scale. Any
core interface fractions remain fixed. For indices below one the seed uses broad, closely spaced lobes with
the requested initial mass ratio. At higher indices a mass-constrained
iteration prepares the seed. The subsequent Newton solve
recomputes both masses, the barycenter, orbital frequency and all three
saddles at every gravity evaluation. It normalizes only total mass and
never reflects the two components into one another, even with a unit seed.

The nonlinear unknowns are signed enthalpy, the three axial cuts and,
where needed, central enthalpies. A matrix-free GMRES solve approximates
each Newton correction using finite differences and a backtracking line
search. [Tichy et al.](https://arxiv.org/pdf/1910.09690) use Newton and GMRES
for a different binary initial-data problem. Convergence requires the
relative density defects, fractional change in q and motion of L1 in box
units all to be within tolerance, followed by another unprojected gravity
map. The reported iteration count includes seed preparation.

## Using and checking a model

Link the `gravity` target and include [scf.hpp](../include/scf.hpp).

```cpp
scf::Parameters p;
p.binary = true;
p.contact = 0.25;
auto const model = scf::solve(32, 1.0, 1.0, p);
int const i = 15, j = 16, k = 16;
double const rho = model.density[(i * model.width + j) * model.width + k];
auto const cell = model.state(i, j, k);
double const pressure = cell.pressure;
double const primaryDensity = rho * model.primaryFraction(i);
```

Use `model.state` to recover center enthalpy and pressure. Inverting an
averaged density with the pointwise EOS loses the within-cell variation.
Only averaged cells need extra thermodynamic records.

The fixed-q iteration reuses the gravity right-hand side for the proposed
density. Reflection symmetry leaves room for the previous residual and
update in the output buffer during binary
[Anderson mixing](https://doi.org/10.1137/10078356X). The stopping test
uses the largest component integral of $|\rho_{\rm proposed}-\rho|$
divided by that component's target gas mass, before damping. For asymmetric
contact it also bounds $|q_*/q-1|$ for simple polytropes or $|A_1/A_2-1|$
for composite models. The returned density is the final
unmixed proposal, so vacuum and the core discontinuity remain sharp.
The virial error $|2T+W+3\int P\,dV|/|W|$ uses the last Poisson field.
It measures a separate discretization error. Refine the grid and compare
both diagnostics before using a model for evolution.

[The tests](../tests/test_scf.cpp) recompute the potential from returned
densities, check the rotating Bernoulli integral and compare cell averages and center samples at three
resolutions against the spherical $n=1$ Lane–Emden solution. The marginal-contact test
uses [Benvenuto, Blain & Ferrero (2024), Table A4](https://doi.org/10.1093/mnras/stad3851)
at zero neck width, where the two fill conventions agree.
A lost saddle, a missing core or envelope, a gap on the sampled shared
neck, and exhaustion of the iteration limit produce errors. If an outer
saddle leaves the grid, decrease `scf.size`. If a core, surface, or
neck spans only a few cells, increase `grid.cellsPerAxis`.

## Grid continuation

Pass an accepted model as the last argument of `solve` to start free-q
contact from a field on the same grid or one level coarser. Use the same
box and total mass. Doubling resolution uses conservative minmod slopes.
The input density and L1 plane replace the seed. In free-q mode the
previous masses set the initial ratio. The same continuation argument
also works for asymmetric fixed-q contact with a single polytropic EOS.
In that case the requested ratio remains a convergence constraint. The example uses one grid sequence and no external snapshots.

```cpp
scf::Parameters p;
p.binary = true;
p.freeMassRatio = true;
p.massRatio = 0.98;
p.contact = 1;
p.star[0].index = p.star[1].index = 0.3;
p.tolerance = 1.e-7;
gravity::Options const g{.order = 4, .degree = 4};
auto m = scf::solve(32, 1., 0.001, p, g);
for (int n : {64, 128, 256})
    m = scf::solve(n, 1., 0.001, p, g, &m);
double const q = m.star[1].mass / m.star[0].mass;
```

A small nonlinear residual does not establish spatial convergence. At
critical contact the location of L1 relative to the mesh can materially
affect q. Compare the virial imbalance, density profiles and mass ratio
on several grids. Earlier fixed-q examples calibrated with whole-cell
assignments are not reference solutions for this discretization.
