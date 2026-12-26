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
[periodic multigrid solver](../src/gravity.cpp). Like
[Nyx](https://amrex-astro.github.io/Nyx/docs_html/NyxGravity.html),
the field at synchronization uses density from all active levels.
Here the Poisson solve uses one uniform auxiliary grid. Its width is the
smallest power of two whose cube covers the number of active hydro cells,
keeping its storage below eight grid cells per leaf cell. This limits force
resolution when refinement covers only a small part of the box.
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

Version 6 checkpoints store the box length and Newton constant and reject
a restart into ordinary Euler or a different gravity configuration.
Gravity is reconstructed from the saved density on restart. Repeat the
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

AstroTiger imposes the **integrated** work using the actual endpoint
difference. This also accounts for inexact solves and particle motion.
The local estimate is the work of the two corrected velocity kicks.
Let $Q$ be its volume average and $H_i$ a lower bound on the available
thermal energy density in leaf $i$. At synchronization the
[work correction](../include/amr_gravity_work.hpp) adds to each gas
energy mean

$$
\delta E_i=H_i\frac{W^n-W^{n+1}-\Delta K_{\rm p}/L^3-Q}{\langle H\rangle}.
$$

This minimizes $\langle(\delta E)^2/H\rangle$ over cells with positive
reserve subject to the integral constraint. It preserves the density,
momentum, tracer and higher energy modes. It can change temperature.
This is a global constraint with a local kick estimate. Individual cells
need not receive the work obtained by splitting each face contribution
equally between its neighbors. There is no second flux register and no
renormalization of hydro transport errors.

The thermal bound uses the mean-velocity frame. Subtract absolute nonconstant
Legendre coefficients from mean density and comoving energy, and bound
the remaining kinetic energy using the momentum fluctuations and the
density lower bound. Cells with no certified reserve receive zero weight.
If the entire box lacks reserve, positive work is shared by gas mass.
An unaffordable energy debit raises an error before any redistribution.
The entropy tracer retains its independent dual-energy evolution.

A regrid uses the same equation with $Q=\Delta K_{\rm p}=0$. The old
and new solves may even have different Poisson widths. Use
`PeriodicGravity::adapt` or `PeriodicGravity::regrid` to update a live
hierarchy. The distributed driver applies the remap work on the assembled
console mesh before checkpointing or redistributing. The initial hierarchy
defines the reference state. Restart reconstructs the field from the saved
state without applying the work a second time.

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
localities. The [launcher](../src/amr_launch.cpp) partitions the hydro
patches as described in [distributed AMR](amr_distributed.md). Both
integrators support synchronized steps and temporal subcycling. For
example, with an MPI-enabled HPX build, run two localities with

```sh
mpiexec -n 2 ./build/astrotiger --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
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

The Poisson hierarchy stays on locality zero. The communication pattern
follows the [single-processor gather, solve and scatter strategy](https://dd22.ics.usi.ch/images/slid_039.pdf#page=8)
used for coarse multigrid problems. Each remote owner sends density means
in layout order. Locality zero deposits all leaves in the original mesh
order, computes the periodic solution, and writes the three acceleration
components directly into each owner's reply. The reply also carries the
raw acceleration bound for the CFL calculation. An idle rank receives
only the bound at this stage. Every rank participates in both collective calls.
Only the console allocates the Poisson solver, so its memory capacity
and solve time limit scaling.

For a remote owner of $N>0$ cells, the field transfer contributes $4N+1$ doubles
to `gravity_bytes` and two directed buffers to `gravity_buffers`. An
idle remote locality contributes one double and one buffer. The counters
exclude local copies and HPX protocol overhead. Hydro halos and the
transfer of complete patch states are reported separately.

The additional [moment reduction](../include/amr_moment_sum.hpp) exchanges
16 doubles per participating patch in layout order, keeping the density
slopes local. For gas alone, two sites exchange summaries directly. With
more sites, remote owners send summaries to the root, which returns one
16-double total to every other site. The gravity counters include these
buffers. Each owner corrects its cached accelerations before either kick.

After both kicks each remote owner sends two more doubles per patch
(delivered work and thermal reserve) in one buffer. The console returns
two coefficients in a single reply to each other site, including idle ones.
Particle energies are accumulated in stable ID order within each patch
before and after migration. No particle records enter the work reduction.

Each batch starts with a solve and performs one more after every
accepted cycle. A longer `--amr.batchCycles` interval amortizes the
initial solve. Zero keeps patches resident until the next scheduled
regrid, output, checkpoint or final time. The console gathers complete
patch states at those boundaries. The next batch reconstructs gravity
from the remapped or restored density. Every layout change triggers a
console solve for the remap work, including a regrid at the final time.
The checkpoint format is independent of rank count. The standalone
worker test compares all modal coefficients and gravity diagnostics
with a serial reference over two consecutive batches on a two-level mesh.

### Gas and particle batches

With `--gravity.darkMatter=true`, the [launcher](../src/amr_launch.cpp)
assigns each particle to the owner of the leaf containing its position.
The leaf boxes are half open. A particle exactly on a face belongs to the
leaf on the high side. This follows the finest-grid ownership rule in
[Nyx §5.2](https://ccse.lbl.gov/Publications/almgren/nyx.pdf#page=20).
The particle and force-grid decompositions can differ, as in
[GADGET-2 §5.2](https://arxiv.org/pdf/astro-ph/0505010#page=17).
AstroTiger retains the periodic Poisson grid on locality zero.

Each [particle batch](../include/amr_particles.hpp) starts with records
sorted by ID, the row number in the version 8 checkpoint. After hydro
accepts a coarse step, the owners apply the first half-kick, drift and
wrap their particles. Each particle that changed owners travels directly
to its destination during the density exchange. The new owner merges
arrivals in ID order before applying the second kick. A rejected hydro
attempt or a fine substep never drifts particles.

Locality zero deposits gas in layout order and particle masses in ID
order. It returns the raw particle accelerations with the gas forces.
The moment reduction combines the gas patches first, then adds particles
in ID order for a single correction shared by both species. Each owner
corrects its local accelerations and finishes its particle kicks. A
four-scalar maximum reduction shares speed and acceleration bounds,
mesh width and failure status. All ranks use the same timestep cap,
including ranks with no particles or no patches.

The console retains the synchronized input and a global table of
positions and owner IDs for the Poisson solve. These allocations and
the field solve still limit scaling. The live momenta and cached
particle accelerations belong to the workers. Before accepting a batch
the console checks the ID permutation, masses and final leaf ownership.
It restores checkpoint order, so the next interval can regrid or
repartition without recording any locality IDs in the checkpoint.

#### Communication and checks

* `remote_particle_steps` counts accepted particle drifts off locality
  zero. `particle_migrations` counts changes of locality during those
  steps over all owners, including moves from locality zero.
* `transfer_bytes` includes 64 bytes per remote particle at both dispatch
  and return (ID, position, momentum and mass), plus 16 bytes of counters
  per remote reply. These records share the existing gas jobs and replies.
* For a remote owner with $N$ gas cells in $P$ patches, the mixed gravity
  exchange uses $8(4N+16P+11)$ bytes per solve before particle payloads.
  The first solve uses the starting positions already on the console.
  Later requests append three doubles per remote particle in the previous
  owner order. Replies append three doubles per particle in the new owner
  order. A nonmigrating remote particle thus adds 24 bytes to the first
  solve and 48 bytes to each later solve.
* A departing remote owner adds an eight-byte destination tag. Moves to
  locality zero also append 24 bytes of momentum. Moves to any other
  locality send a 64-byte record, grouped by destination. An idle site
  receives 88 bytes in two buffers per solve. The additional work
  reduction costs $16(P+1)$ bytes per remote owner per accepted step.
  The gravity counters measure packed payloads and exclude protocol
  overhead and the scalar maximum reduction.

Use the [checkpoint comparison](check_hpx_patches.py) with a two-locality
launcher. The `gravity3_dm_rk_*` and `gravity3_dm_ader_*` cases check
synchronized and subcycled steps. Add `--restart` for continuations from
a serial checkpoint. The `gravity3_dm_migrate_sync` and
`gravity3_dm_migrate_subcycle` cases seed two particles moving in opposite
directions across the periodic boundary. Both must migrate and retain
their IDs. Use `--batch-cycles=1` to return the state after each cycle.
The `gravity3_dm_idle` control leaves all particles on one patch.
Comparisons cover the full gas modes, layout, particle rows, final CSV
and time and gravity diagnostics.
