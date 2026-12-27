# Periodic self-gravity on adaptive Euler meshes

[The driver](../src/amr_gravity.cpp) advances ideal gas on stationary 3D
patches or octree blocks. `jeans_stable`, `jeans_unstable` and
`gravitating_slab` use the adaptive driver when `--amr.levels` is positive
or `--amr.layout=octree` is selected. Their default uniform finite-volume
driver is unchanged. For `sod_3d` and `sedov_3d`, explicitly select
`--gravity.selfGravity=true`. Both RK and ADER support synchronized and
subcycled stepping. The spatial order is three.

```sh
./build/astrotiger --run.problem=jeans_stable --grid.cellsPerAxis=8 \
  --amr.layout=octree --amr.levels=1 --amr.threshold=5e-7 \
  --amr.subcycle=true --run.finalTime=0.0001 --output.enabled=false

./build/astrotiger --run.problem=sedov_3d --gravity.selfGravity=true \
  --grid.cellsPerAxis=12 --amr.layout=octree --amr.levels=1 \
  --hydro.integrator=ader --amr.subcycle=true --run.finalTime=0.00001 \
  --output.enabled=false
```

The initial Jeans density perturbation has amplitude $10^{-6}$, so the
usual shock threshold of 0.08 will leave the base grid unrefined.
The three smooth problems use the [existing profiles](../include/literature_gravity.hpp)
and their original lengths and Newton constants. The physical box length
$L$ is 3 for Jeans and $6\pi$ for the slab. Hydro uses normalized coordinates
and evolves for $\Delta t/L$ with physical velocities. Snapshot coordinates
are in box lengths and the integrated diagnostic quantities are per unit
volume. For Sod and Sedov, $L=G=1$.

## Coupling and accuracy

[The coupling](../include/amr_gravity.hpp) solves
$\nabla^2\phi=4\pi G(\rho-\bar\rho)$ with the
[periodic multigrid solver](../src/gravity.cpp) on one locality or
[distributed multigrid](../src/amr_poisson.cpp) on multiple HPX localities. Like
[Nyx](https://amrex-astro.github.io/Nyx/docs_html/NyxGravity.html),
the field at synchronization uses density from all active levels.
Here the Poisson solve uses one uniform auxiliary grid. Its width is the
smallest power of two whose cube covers the number of active hydro cells,
with a minimum width of two for gas and four when particles are present.
This limits force resolution when refinement covers only a small part of the box.
`poisson_width` reports the actual resolution, which can change on remap.

The intersection volume $V_{ij}$ of leaf $i$ and gravity cell $j$
weights both operations. Deposit $\rho_j=\sum_i V_{ij}\rho_i/V_j$
and gather $\mathbf g_i=\sum_j V_{ij}\mathbf g_j/V_i$.
The two transfers are adjoints under volume weighting. This choice follows
[Springel's discussion of matched force interpolation](https://ned.ipac.caltech.edu/level5/Sept19/Springel/paper.pdf#page=26).
It conserves deposited mass. With the centered periodic gradient the
raw net force cancels up to solver tolerance and rounding. The
[kick correction](../include/gravity_kick.hpp) then removes the residual
net force and torque. Acceleration is constant inside each leaf cell.

Following the [time centering in RAMSES](https://ramses-organisation.readthedocs.io/en/latest/dev_docs/lecture/gravity.html),
the old and new accelerations each act for half a synchronized cycle.
All fine steps lie between these kicks. The initial CFL bound includes the
first change in velocity, and retries restore the state before that kick.
For each modal coefficient a kick of velocity $\mathbf v$ adds
$\rho\mathbf v$ to momentum and
$\mathbf v\cdot(\mathbf m+\rho\mathbf v/2)$ to gas energy, using the old
momentum $\mathbf m$. Internal energy and the entropy tracer remain unchanged
by the kick. Gravity is second-order split in time for either integrator.
The [synchronized work correction](#conservative-gravitational-work)
then balances the gas, particle and binding energies.

Version 6 gas checkpoints and version 8 gas and particle checkpoints
store the box length and Newton constant. The reader rejects a restart
into ordinary Euler or a different gravity configuration.
Gravity is reconstructed from the saved matter distribution. Repeat the
problem name, layout, integrator, gravity and time-stepping options.
[Tests](../tests/test_amr_gravity.cpp) cover the discrete Fourier force,
a non-power-of-two base mesh, impulses across refinement boundaries,
coarsening and rejection of a partially applied kick. They also integrate
the moments of asymmetric DG data, compare with a transport-only replay
when gas crosses a periodic seam, and check a moving compact disturbance
with quiet seams.

## Conservative gravitational work

For the stationary periodic gas solver the invariant per unit box volume is

$$
\mathcal E=\langle E_{\rm gas}\rangle+K_{\rm p}/L^3+W,\qquad
W=\tfrac12\langle\rho_{\rm gas}\phi\rangle+
  \frac{1}{2L^3}\sum_p m_p\phi_p .
$$

Gas energy includes both thermal and kinetic energy. The optional particles
contribute kinetic energy $K_{\rm p}$ and see the same potential as the gas.
Both potential gathers are adjoints of mass deposition. The diagnostic
`total_energy_change` reports the difference in $\mathcal E$.

For a fixed layout and a reciprocal linear Poisson solve, the integrated
gas-only work satisfies

$$
W^n-W^{n+1}=-\langle\bar\phi,\rho^{n+1}-\rho^n\rangle
=\frac{1}{L^3}\sum_{i\to j} F_{ij}(\bar\phi_i-\bar\phi_j).
$$

Here $\bar\phi$ averages the two endpoint potentials. Each oriented face
appears once and $F_{ij}$ is its signed mass transfer over the full step.
The second equality follows by summing the density update by parts. Thus
the final density after reflux includes all accepted fine substeps, even
for RK interfaces where a provisional coarse flux has been replaced.
[Mullen et al., equations 57–59](https://arxiv.org/pdf/2012.01340#page=8)
derive work from the continuity flux and averaged field.
[Castro](https://amrex-astro.github.io/Castro/docs/AMR.html) updates gravity
sources following synchronization.

### Gas, particles and the field

[Hydro](../include/amr_hydro.hpp) accumulates the actual mass transferred
by each accepted RK stage or ADER quadrature. It records the fine flux
on every mixed subface and discards provisional and rejected transfers.
The register is shared with species transport. The CUDA face projections
record the same mass. For local gas-only multigrid, each leaf gathers its
ordinary faces and incident fine subfaces on the GPU after the final
tick. The cold-cell transfer sweeps reuse two planes of the consumed
mass register. Other CUDA hydro paths export the register once per
hierarchy step for host settlement.

The [resident solver](../include/cuda_euler_cycle.hpp) projects leaf means
onto the periodic grid by integer overlaps and gathers the field with the
volume adjoint. It retains the previous potential and Poisson defect for
the local field work. Only scalar reductions and status flags return to
the host between synchronization events that need a complete mesh.
An adaptive topology change still uses the conservative host remap.

The warm-batch check on MrCharlie (Quadro P400) used 32 coarse cells
and 256 fine cells. Three subcycled coarse steps covered six fine ticks.
Both RK and ADER uploaded zero bytes and downloaded 138,384 bytes.
The final DG state accounted for 138,240 bytes (288 cells × 60 doubles).
The remaining 48 bytes per coarse step were the wave bound, source and
residual norms, binding energy, acceleration bound and two status words.
This count excludes initialization, diagnostics requested by the caller,
regrids and retries. Each extra heat sweep returns one more status word.
The regression in [test_amr_gravity.cpp](../tests/test_amr_gravity.cpp)
also alternates schedules on three levels, with four fine ticks per
subcycled step.

The gas energy mean on **each** side of face $i\to j$ receives

$$
Q_{ij} = \tfrac12 F_{ij}(\bar\phi_i-\bar\phi_j)
$$

divided by that cell's physical volume. The factor of eight between a
coarse and fine cell in 3D affects the density increment. It cancels in
the integrated work. The two velocity boosts still supply the predictor
and the nonconstant energy modes. Their mean work is replaced by the
accepted transfer work. The potential carried across the face is the
average of the two time-centered leaf potentials. In particular, the
formula is unchanged by a common additive constant in the potential.

A drifting particle is a transfer between two cloud-in-cell (CIC)
stencils. Its work is $m_p[\bar\phi(x_0)-\bar\phi(x_1)]$, gathering
both endpoint fields at both positions. Each endpoint host gets half
this work and pays the kinetic energy change of its own corrected
half-kick. Intermediate kinetic energy travels with the particle.
Wrapping and migration change ownership without changing the accounting.
This is a coupling to the gas in mixed runs. It does not change the
standalone collisionless integrator.

The [field balance](../include/amr_field_work.hpp) uses the uniform
Poisson faces. Write $D$ for deposited density minus the periodic mean,
$W_a=D_a\phi_a/2$ and $R_a=D_a-\Delta_h\phi_a/(4\pi G)$ for the local
Poisson defect. For spacing $h$ the time-integrated, outward field flux
through a face from $a$ to $b$ is

$$
J_{ab}=\frac{\phi_a^0\phi_b^1-\phi_a^1\phi_b^0}{8\pi G h}.
$$

This is antisymmetric in $a,b$. Expanding its divergence gives the
seven-point stencil and the cellwise identity

$$
\Delta W_a+\frac{1}{h}\sum_{b\sim a}J_{ab}
= \bar\phi_a\Delta D_a -
\tfrac12(\phi_a^0 R_a^1-\phi_a^1 R_a^0).
$$

The final term inside the subtraction is returned to gas through the
same overlap volumes as the potential. The mean-zero gauge makes the
volume integral of $W_a$ equal to the diagnostic binding energy. On a
nonmatching grid the local balance includes the conservative exchange
between each leaf and its overlapping Poisson cells, and between each
particle and its CIC stencil. There is no differencing of leaf potentials
across a level jump to estimate the field flux. This discretizes the
field term of [Jiang et al., equations 12–14](https://arxiv.org/pdf/1208.1795#page=3)
without a second solve for the time derivative of the potential.
The equation applies between synchronized states, including all fine
substeps in the interval. The global energy change is a diagnostic only.

### Changing the layout and protecting thermal energy

At fixed time [remapping](../include/amr_binding_remap.hpp) restricts
$(\rho-\langle\rho\rangle)\phi/2$ by volume, or prolongs the parent
potential at the actual child density contrast. Subtracting the uniform
gas background leaves the volume integral unchanged in the zero-mean
gauge and avoids heating cold uniform gas when a particle well is resolved.
Each leaf receives its remapped binding minus the new binding.
A stationary particle charges the corresponding CIC
binding difference to its host. This also handles changes in Poisson
resolution. Restart reconstructs the field without repeating the debit.

The [thermal bound](../include/amr_gravity_work.hpp) subtracts absolute
nonconstant Legendre coefficients from density and energy in the
mean-velocity frame. It also bounds kinetic energy using the momentum
fluctuations and density lower bound. A cell without enough certified
heat requests a conservative transfer across its own faces. The two
cells limit each proposed transfer by their remaining extensive budgets.
This follows the neighboring-cell positivity strategy of
[Myers, Colella and Van Straalen](https://escholarship.org/content/qt770961zr/qt770961zr.pdf#page=16).
If a deficit remains after 24 sweeps or no transfer makes progress, the
solver reports an error before applying any of the work adjustments.
These extra face transfers leave all density and momentum modes, the
entropy tracer and higher energy modes unchanged.

## Force and torque at synchronization

Each solve produces one correction for all leaf levels and any particles.
For gas cell $i$ of physical width $h_i$, use its mass $m_i=h_i^3\bar\rho_i$
and the centroid $r_i=x_i+h_i\rho_{1,i}/(6\bar\rho_i)$, where $x_i$ is its
geometric center and $\rho_{1,i}$ contains the three linear Legendre
coefficients. This is the exact lever arm of the modal kick. Particles
contribute their own masses and positions. Gas and particles can exchange
momentum and torque.

Let $M$ and $c$ be the total mass and centroid, $s_i=r_i-c$,
$F=\sum_i m_i g_i$, and $\tau=\sum_i m_i s_i\times g_i$. Solve

$$
J\omega=-\tau,\qquad J=\sum_i m_i(|s_i|^2I-s_i s_i^T),\qquad
g'_i=g_i-F/M+\omega\times s_i .
$$

The translation cancels the net force. The rotation cancels the torque
without changing that force since $\sum_i m_i s_i=0$. This minimizes
$\sum_i m_i |g'_i-g_i|^2$. The [stellar inertia solve](../include/rotation_fit.hpp)
handles axes with no rotational leverage. The CFL estimate bounds both
terms of the correction, including on a retry. Remeshing and restart
recompute the correction from the new field.

The kicks leave mass positions unchanged. At synchronization the
[hydro drift](euler_moments.md) advances the physical first mass moment
by $\Delta t P$ for total momentum $P$, less the position-weighted mass
flux through the box faces. Angular momentum includes the boundary
momentum flux as well. The particle-only expanding solver uses canonical
momenta and drift time $\int dt/a^2$. Particle wrapping changes the
moments measured in box coordinates.

Zero total gravitational torque is an imposed constraint on a periodic
cube. It can remove torque from periodic images as well as mesh error.
It does not turn the boundary condition into isolated gravity. For prior
work see [Mullen et al., equations 70–71](https://arxiv.org/pdf/2012.01340#page=11)
on uniform acceleration corrections and
[Marcello, equations 15–17](https://arxiv.org/pdf/1706.06989#page=4)
on equal and opposite torque-cancelling forces in a tree code.

## Distributed hydro and the periodic gravity solve

All five problems support `--amr.distributed=true` with at least two HPX
localities. The [launcher](../src/amr_launch.cpp) partitions hydro
patches as described in [distributed AMR](amr_distributed.md).
Both integrators support synchronized steps and temporal subcycling.
For example, use these arguments with a two-locality HPX launch.

```sh
./build/astrotiger --hpx:localities=2 --hpx:threads=1 --amr.distributed=true \
  --run.problem=jeans_stable --grid.cellsPerAxis=8 --amr.levels=1 \
  --amr.layout=octree --amr.threshold=5e-7 --amr.subcycle=true \
  --hydro.integrator=ader --run.finalTime=0.0001 --output.enabled=false
```

[Castro](https://amrex-astro.github.io/Castro/docs/gravity.html) treats
gravity synchronization explicitly when levels subcycle. AstroTiger
uses the same old and new full-hierarchy fields as its single-locality
solver. Each owner applies the old-field half-kick, advances hydro through
one complete synchronized cycle, then applies the new-field half-kick.
The fine hydro substeps share that cycle's gravity update.

### Where the gravity calculation runs

The [distributed solver](../src/amr_poisson.cpp) divides each multigrid
level into contiguous slabs along $x$, independently of the hydro
patches. A locality without hydro patches can still solve for the field.
All localities participate in the [HPX exchanges](../src/amr_collectives.cpp)
and reductions, including those with no slab at a particular level.
For background on multigrid halo exchanges and reducing the number of
owners at coarse resolutions, see [DL_MG](https://eprints.whiterose.ac.uk/129677/1/JCTC_20171215.pdf#page=24)
and [Scaling Structured Multigrid to 500K+ Cores through Coarse-Grid Redistribution](https://arxiv.org/abs/1803.02481).

1. Remote patch owners send density means in layout order. Locality zero
   deposits all gas leaves in mesh order and particle masses in stable ID
   order. It removes the periodic mean, normalizes the source and sends
   each remote slab owner its portion.
2. Both paths use 24 fixed symmetric V-cycles. Red-black smoothing
   reverses color order after prolongation. Restriction uses the scaled
   transpose of trilinear interpolation. Each distributed level exchanges
   the updated color and, at restriction, the boundary defects contracted
   along the contiguous axis. Coarse owners receive their restricted
   slices and return corrections with the needed ghost planes.
3. The final ordered sum checks the relative residual against $10^{-11}$.
   Locality zero gathers the potential, removes its mean and restores
   physical units.
   It samples the potential and centered gradient for gas and particles,
   then sends the accelerations, potential, local work on an accepted
   step and the common CFL bound in one reply per owner.

Locality zero uses **one full-grid scalar array** for both the deposited
source and the returned potential. Its fine right-hand side occupies the
first slab of this array during the solve. Each owner stores its own
potential and ghost planes. The console still needs $8n^3$ bytes for the
staging array at width $n$, plus its local solver storage, patch data and
communication buffers. For local energy it additionally retains one
previous potential, one defect and one density array reused for work,
each of size $8n^3$ bytes, plus the three old coordinates per particle.
Deposition and force sampling still run there.

The finest grid uses up to $n/2$ owners, or two when $n=2$. On coarser
levels, `ASTROTIGER_POISSON_COARSE` selects the largest width to solve
entirely on locality zero. Set it on the console to a power of two at
least 2. The default is 4. Increasing it removes exchanges on more small
levels and moves more work and storage to the console. The finest grid
remains distributed even when its width is at or below this threshold.

### Batches, regrids and restarts

Each batch starts with a solve and performs one more after every
accepted cycle. A longer `--amr.batchCycles` interval amortizes the
initial solve. Zero keeps patches resident until the next scheduled
regrid, output, checkpoint or final time. The console gathers the
complete state at those boundaries. Checkpoints are independent of the
number of localities.

A change of layout triggers a separate [gravity refresh](../src/amr_launch.cpp),
even at final time. The workers solve at fixed time. The console
samples both endpoint potentials from the already gathered fields and
applies the [local work](#conservative-gravitational-work) to the assembled
hierarchy before output or redistribution. Restarting at the requested
final time also runs a distributed solve, using only the gas density mean
and its three linear modes plus any particles. This refresh returns
diagnostics without applying a remap correction. Neither refresh advances
hydro, kicks particles or increments the cycle count.

### Gas and particle batches

With `--gravity.darkMatter=true`, the [launcher](../src/amr_launch.cpp)
assigns each particle to the owner of the leaf containing its position.
The leaf boxes are half open. A particle exactly on a face belongs to the
leaf on the high side. This follows the finest-grid ownership rule in
[Nyx §5.2](https://ccse.lbl.gov/Publications/almgren/nyx.pdf#page=20).
The particle and force-grid decompositions can differ, as in
[GADGET-2 §5.2](https://arxiv.org/pdf/astro-ph/0505010#page=17).

Each [particle batch](../include/amr_particles.hpp) starts with records
sorted by ID, the row number in the version 8 checkpoint. After hydro
accepts a coarse step, the owners apply the first half-kick, drift and
wrap their particles. Each particle that changed owners travels directly
to its destination during the density exchange. The new owner merges
arrivals in ID order before applying the second kick. A rejected hydro
attempt or a fine substep never drifts particles.

Locality zero returns the raw particle accelerations with the gas forces.
The [moment reduction](../include/amr_moment_sum.hpp) combines the gas
patches first, then adds particles in ID order for one correction shared
by both species. Each owner corrects its local accelerations and
finishes its particle kicks. A maximum reduction shares speed and
acceleration bounds and failure status. All localities use the same
timestep cap, including those
with no particles or no patches.

The console retains the synchronized input and a global table of
positions and owner IDs for deposition and interpolation. These
allocations grow with the particle count. The live momenta and cached
particle accelerations belong to the workers. Before accepting a batch
the console checks the ID permutation, masses and final leaf ownership.
It restores checkpoint order, so the next interval can regrid or
repartition without recording any locality IDs in the checkpoint.

### Reading the distributed counters

The `localities=` line totals **logical payloads** over the run. Each
nonempty directed peer buffer counts once. Local copies, HPX protocol
overhead and scalar maximum reductions are excluded. The `halo_bytes`
and `halo_buffers` counters cover hydro exchanges. `transfer_*` covers
worker requests and replies. `gravity_*` covers gravity coupling
**including** the `poisson_*` traffic. To isolate coupling, subtract `poisson_bytes` from
`gravity_bytes` and `poisson_buffers` from `gravity_buffers`.

#### Poisson work and traffic

* `poisson_cells` counts the finest Poisson cells once per nonzero
  solve, including batch starts and refreshes. `remote_poisson_cells`
  counts the subset owned outside locality zero. A source that vanishes
  after mean removal returns a zero potential without slab work.
* `poisson_cycles` sums the completed V-cycles, counting each cycle
  once across all localities. `poisson_width` and `residual` on the
  gravity diagnostic line describe the last field.
* `poisson_bytes` and `poisson_buffers` count source distribution,
  potential collection, colored halos, restriction halos, transfers between
  differently partitioned levels and the ordered residual sum.

For a nonzero solve with $A$ active fine slabs and $R$ remote fine cells,
source and potential together cost $16R$ bytes in $2(A-1)$ buffers.
An ordered residual check adds $8(A-1)$ bytes in $A-1$ buffers.
At a distributed level of width $m\ge4$, each owner sends two half
faces per color pass, $8m^2$ bytes in total. Both faces share one
buffer with two owners and use two buffers with more owners. At width
two, one half face serves both neighbors. Aligned levels transfer
corrections locally. The adjoint restriction at each distributed level
of width $m>2$ adds $16m(m/2+2)$ bytes per owner per V-cycle, in one
buffer for two owners or two buffers for more owners.

For example, a $4^3$ solve on two localities transfers 512 bytes in two
buffers for source and potential. Each V-cycle adds 2,048 bytes in 16
buffers for the eight color passes, 512 bytes in two buffers for
restriction halos and 128 bytes in two buffers for the change of
ownership and return of the coarse correction with ghosts. Each
ordered residual check adds eight bytes in one buffer.

The following MrCharlie measurements **predate the fixed symmetric
V-cycles**. For a mixed Sedov step, two HPX localities split the $16^3$
grid evenly. The $12^3$ base mesh used one octree refinement level,
subcycled RK, 177 particles of total mass 0.03 and final time $10^{-5}$.
Two solves took 22 V-cycles in total. Changing the coarse cutoff preserved
the serial gas and particle checkpoint datasets and the particle CSV.

| `ASTROTIGER_POISSON_COARSE` | Poisson bytes | Directed buffers |
| ---: | ---: | ---: |
| 2 | 1,014,544 | 1,106 |
| 4 | 983,568 | 754 |
| 8 | 899,088 | 402 |

The default of 4 keeps the $8^3$ work split. A cutoff of 8 saved 352
buffers in that run by moving the level to the console. These counts measure
logical payloads on one host. They exclude HPX overhead and do not
predict elapsed time on a network.

#### Coupling and dispatch

For one remote owner of $N$ hydro cells in $P$ patches, the following
payloads contribute to `gravity_bytes` and `gravity_buffers` in addition
to the solver traffic. Each row counts both directions. For $P=0$ only
the reply is present.

| Exchange | Bytes | Buffers when $P>0$ |
| --- | ---: | ---: |
| Initial or refresh density, acceleration, potential and CFL bound | $8(5N+1)$ | 2 |
| Accepted step, also includes field and particle work | $8(6N+1)$ | 2 |
| Mixed gas and particle moment correction per solve | $8(16P+10)$ | 2 |
| Gas-only moment correction per solve with more than two localities | $8(16P+16)$ | 2 |

With two gas-only localities, each sends 16 doubles per owned patch
directly to the other in one buffer per nonempty sender. The
time-averaged potential uses one scalar patch halo exchange. Each
positivity sweep uses two further scalar halos. These count toward
hydro halo traffic. An HPX maximum synchronizes the positivity decision.

For mixed runs the first solve in each batch uses the synchronized
positions on the console. Later requests add 24 bytes per particle on
the previous remote owner. Replies add 24 bytes per particle on the new remote
owner. A particle leaving a remote locality adds an eight-byte destination
tag. A move to locality zero also appends 24 bytes of momentum. A move
to any remote locality sends a separate 64-byte record grouped in one
buffer per source and destination pair. `remote_particle_steps` counts
drifts starting off locality zero. `particle_migrations` counts owner
changes across all accepted drifts.

Each batch or refresh adds two `transfer_buffers` per remote locality.
The [dispatcher](../include/amr_workers.hpp) includes the layout and
controls in `transfer_bytes`. With four-byte integers and eight-byte
`size_t`, the headers total 110 bytes plus 14 bytes per global patch
and another 24 bytes if the worker sent gravity buffers. The gas payload
depends on the operation.

| Operation | Request bytes per remote cell | Reply bytes per remote cell |
| --- | ---: | ---: |
| Advance, all six fields and ten modes | 480 | 480 |
| Regrid, density mean and slopes | 32 | 0 |
| Restart at final time, density mean and slopes | 32 | 0 |

Mixed requests add 64 bytes per remote particle. Advance replies add
64 bytes per returned particle and 16 bytes of counters per remote
worker. Refresh replies omit both.

### Checking the result

The [gravity tests](../tests/test_amr_gravity.cpp) reconstruct density
and work in every leaf from a separate hydro replay. They also sum the
oriented field fluxes for deliberately imperfect potentials and check
the local balance in every Poisson cell. The regrid tests cover repeated
refinement and coarsening, a cold gas around a particle and heat transfers
across a coarse face split into four fine faces.

On MrCharlie, ten comparisons with serial evolution covered RK and ADER,
quiet periodic seams, mixed levels with and without particles, subcycling,
particle migration and changes of Poisson width. At two, three and four
HPX localities the CPU runs reproduced all gas modes and particle states
exactly. The largest relative change in total energy was
$4.46\times10^{-17}$. On a Quadro P400 with two localities it was
$3.32\times10^{-17}$. The maximum absolute state difference from the
single-locality run was $1.59\times10^{-15}$ on the P400. One ADER
particle case differed by one unit in the last place in elapsed time.

Use the [checkpoint comparison](check_hpx_patches.py) with a two-locality
launcher. The `gravity3_dm_rk_*` and `gravity3_dm_ader_*` cases check
synchronized and subcycled steps. Add `--restart` for continuations from
a serial checkpoint. The `gravity3_dm_migrate_sync` and
`gravity3_dm_migrate_subcycle` cases seed two particles moving in opposite
directions across the periodic boundary. Both must migrate and retain
their IDs. Use `--batch-cycles=1` to return the state after each cycle.
Comparisons cover the full gas modes, layout, particle rows, final CSV
and time and gravity diagnostics.

The `gravity3_dm_idle` control leaves all particles on a single hydro
patch. Two localities still split the $4^3$ Poisson grid. The initial
and updated fields give `poisson_cells=128` and
`remote_poisson_cells=64` with no remote particle steps.
`gravity3_jeans_uniform` projects a uniform $12^3$ hydro mesh with a
density perturbation onto a $16^3$ Poisson grid. The checker requires
two solves in each one-step control and positive remote solver work and
traffic in all distributed gravity cases. With `--restart` it also verifies
one diagnostic solve at the saved time with unchanged energy and zero
cell updates, followed by a separate continuation comparison.
