# Stellar self-consistent fields

The SCF problem constructs a Newtonian equilibrium on a uniform, isolated
Cartesian cube. It returns density, a structural pressure law and rigid
rotation for a single star or a synchronous binary. The structural indices
are independent of the adiabatic index used by a subsequent fluid evolution.
The existing `synchronized_binary` evolution benchmark retains its
specific donor and equal-entropy initialization.

## Examples

Run from a build directory. Each example overwrites its mode's CSV. Use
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
volume to get primary mass. The remainder belongs to the secondary.
Vacuum has zero density and pressure. An occupied surface cell can have
negative center enthalpy. Pressure and density are cell averages there. The fluid is stationary in the rotating frame.

## Importing a MESA profile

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
Use CGS density and pressure. Radius can use solar radii or cm since only
ratios enter. Additional columns, including velocity, are ignored. Rotation
comes from the equilibrium solve. For older [OctoTiger profiles](https://github.com/STEllAR-GROUP/octotiger/blob/octo_mesa2/src/mesa/mesa.cpp)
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
span. The final interface follows an equipotential. OctoII uses gas
self-gravity throughout. The separate softened particle in
[OctoTiger's core model](https://github.com/STEllAR-GROUP/octotiger/blob/octo_mesa2/src/eos.cpp)
is absent. Omit `index`, `coreIndex`, `interface` and `densityJump` on an
imported component. Refine the grid to resolve a steep core and check
the virial imbalance independently of the iteration defect.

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
| `scf.relaxation` | 0.6 | Density update fraction in (0, 1] |
| `scf.maxIterations` | 400 | Failure limit |

Append these fields to `scf.primary` or `scf.secondary`.

| Field | Default | Meaning |
| --- | ---: | --- |
| `mesaProfile` | empty | Path to the zone profile for this component |
| `mesaCoreRadius` | 0 | Optional fractional radius for gas-core replacement in [0, 1) |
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
hydrostatic first integral. With rotation about the z axis through $x_0$,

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

Link the `gravity` target and include [scf.hpp](include/scf.hpp).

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
divided by that component's target mass, before damping. For asymmetric
contact it also bounds $|q_*/q-1|$ for simple polytropes or $|A_1/A_2-1|$
for composite models. The returned density is the final
unmixed proposal, so vacuum and the core discontinuity remain sharp.
The virial error $|2T+W+3\int P\,dV|/|W|$ uses the last Poisson field.
It measures a separate discretization error. Refine the grid and compare
both diagnostics before using a model for evolution.

[The tests](tests/test_scf.cpp) recompute the potential from returned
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
