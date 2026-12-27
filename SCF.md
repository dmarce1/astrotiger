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
./astrotiger --run.problem=scf --scf.primary.index=1

# Rotating bipolytrope with a density jump
./astrotiger --run.problem=scf --scf.axisRatio=0.85 \
  --scf.primary.coreIndex=3 --scf.primary.interface=0.55 --scf.primary.densityJump=1.4

# Unequal-mass detached polytropes. Setting the secondary fill to 1 reaches L1.
./astrotiger --run.problem=scf --run.mode=binary --scf.massRatio=0.5

# Separate bipolytropes
./astrotiger --run.problem=scf --run.mode=binary --scf.massRatio=0.8 \
  --scf.primary.coreIndex=3 --scf.secondary.coreIndex=3

# Polytropic twins with a common envelope
./astrotiger --run.problem=scf --run.mode=binary --scf.contact=0.25

# Unequal-mass bipolytropes with a common envelope
./astrotiger --run.problem=scf --run.mode=binary --scf.contact=0.25 \
  --scf.massRatio=0.8 --scf.primary.coreIndex=3 --scf.secondary.coreIndex=3
```

`scf_single.csv` and `scf_binary.csv` give cell centers relative to the
box center, density, pressure, enthalpy, inertial velocity, star number
(0 vacuum, 1 primary, 2 secondary), and a core indicator. Vacuum has zero
density and pressure. The L1 plane partitions a common envelope for mass
accounting. The fluid is stationary in the rotating frame.

## Controls

Use the same dotted keys on the command line or in an AstroTiger INI file.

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
| `scf.contact` | 0 | Zero for separate surfaces, positive and below one for overcontact |
| `scf.tolerance` | 1e-5 | Maximum unrelaxed relative density defect and common-envelope mismatch |
| `scf.relaxation` | 0.6 | Density update fraction in (0, 1] |
| `scf.maxIterations` | 400 | Failure limit |

Append these fields to `scf.primary` or `scf.secondary`.

| Field | Default | Meaning |
| --- | ---: | --- |
| `index` | 1.5 | Positive envelope or single polytropic index |
| `coreIndex` | 0 | Zero selects a simple polytrope. A positive index adds a core. |
| `interface` | 0.5 | Boundary enthalpy divided by central enthalpy, strictly between zero and one |
| `densityJump` | 1 | Core to envelope density ratio at the interface, at least one |
| `fill` | 0.95 | Fraction of the effective potential difference to L1, in (0, 1] |

Use `fill` only for separate binary surfaces. A shared envelope needs
one index and one pressure normalization. Simple polytropes accept unequal
mass ratios. The requested ratio must be consistent with the chosen contact
depth and the common EOS. For asymmetric **composite** contact, the secondary
needs a core index larger than its envelope index. The iteration adjusts its
interface to fit both the mass ratio and the common envelope. The core mass
fractions are outputs. Some choices admit no resolved equilibrium.

## Equations

The iteration alternates AstroTiger's Poisson solve with inversion of the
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

The solver estimates the effective potential along the line of centers and
uses quadratic vertices for the extrema. Following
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

For two simple polytropes in contact, let $I_s=\int_s H^n\,dV$ on each
side of L1. The single constant $K=A^{-1/n}/(n+1)$ fixes the same $A$
throughout the fluid. The predicted mass ratio $q_*=I_2/I_1$ is independent
of $A$. As in [Marcello et al. (2021), §4.1](https://arxiv.org/pdf/2101.08226#page=22),
the iteration rescales the intermediate sources to the target masses
to suppress runaway mass transfer. When $q_*$ agrees with the requested
$q$, the solver uses $A=M/(I_1+I_2)$ on **both** sides and checks the
unrelaxed density defect again with that single normalization. A fit that
requires two different values of $K$ cannot pass.

## Using and checking a model

Link the `gravity` target and include [scf.hpp](include/scf.hpp).

```cpp
scf::Parameters p;
p.binary = true;
p.contact = 0.25;
auto const model = scf::solve(32, 1.0, 1.0, p);
int const i = 15, j = 16, k = 16;
double const rho = model.density[(i * model.width + j) * model.width + k];
double const pressure = model.star[model.component(i)].eos.pressure(rho);
```

The implementation reuses the gravity right-hand side for the proposed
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
densities, check the rotating Bernoulli integral and compare two grids
against the spherical $n=1$ Lane–Emden solution. The marginal-contact test
uses [Benvenuto, Blain & Ferrero (2024), Table A4](https://doi.org/10.1093/mnras/stad3851)
at zero neck width, where the two fill conventions agree.
A lost saddle, a missing core or envelope, a gap on the sampled shared
neck, and exhaustion of the iteration limit produce errors. If an outer
saddle leaves the grid, decrease `scf.size`. If a core, surface, or
neck spans only a few cells, increase `grid.cellsPerAxis`.

## Unequal contact with one polytropic EOS

This example reproduces a discrete solution on a particular grid.

```sh
./astrotiger --run.problem=scf --run.mode=binary --grid.cellsPerAxis=32 \
  --scf.primary.index=0.3 --scf.secondary.index=0.3 --scf.massRatio=0.98 \
  --scf.contact=0.840175 --scf.tolerance=1e-7 --gravity.multipoleDegree=4
```

On MrCharlie the iteration reached $q=0.98000008$ after 58 steps, with
defect $8.13\times10^{-8}$ and virial error 0.0060. The returned field had
two density maxima joined through L1. Recomputing gravity gave
$\int\rho|H+\Psi-C|\,dV/\int\rho H\,dV=1.41\times10^{-7}$.

**This result is sensitive to the grid.** The solver assigns whole cells
by the position of their centers. Apportioning the intersected cells by
volume at L1 changes the measured ratio to 0.955. At the same contact depth,
the target was missed on $64^3$ after 120 iterations and on $128^3$ after
40 iterations. The coarse solution does not establish a continuum equilibrium.

For $n=1.5$, $q=0.8$ and contact 0.25, the common EOS predicted ratios
near 0.618 after 40 iterations on all three grids. The solver reports the
last predicted ratio when the iteration budget is exhausted. In a related
calculation, [Rasio & Shapiro (1995), §3.1](https://arxiv.org/pdf/astro-ph/9406032#page=8)
found Roche overflow before contact along their unequal-mass sequences.
