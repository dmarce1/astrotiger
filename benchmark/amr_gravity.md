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
The method does not enforce exact conservation of gas plus field energy.
`total_energy_change` includes the change in $\langle\rho\phi\rangle/2$.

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

Each batch starts with a solve and performs one more after every
accepted cycle. A longer `--amr.batchCycles` interval amortizes the
initial solve. Zero keeps patches resident until the next scheduled
regrid, output, checkpoint or final time. The console gathers complete
patch states at those boundaries. The next batch reconstructs gravity
from the remapped or restored density. A regrid that changes the mesh
at the end of the run triggers a console solve for the final diagnostics.
The checkpoint format is independent of rank count. The standalone
worker test compares all modal coefficients and gravity diagnostics
with a serial reference over two consecutive batches on a two-level mesh.

### Gas and particle batches

With `--gravity.darkMatter=true`, the [mixed driver](../src/amr_gravity.cpp)
keeps one particle array with the periodic Poisson solver on locality zero.
[Nyx §5.2](https://ccse.lbl.gov/Publications/almgren/nyx.pdf#page=20) places
particles on the ranks that own their force grids. Here the common force
grid spans the whole box on one locality, so crossing a hydro patch or
changing the hydro partition requires no particle migration. This keeps
the network cost independent of particle count at fixed layout and step
count. The particle calculation and storage remain limited to that locality.

After hydro accepts a coarse step, locality zero uses the old field to
half-kick and drift the particles. It deposits their masses on the same
grid as the new gas density, then solves once. Remote workers send their
gas moments in patch order. Locality zero adds the particle moments,
computes one correction for both species, and completes the particle kick.
It returns the center, translation, rotation and next particle timestep
limit in ten doubles per remote locality. All workers use that limit
before the next hydro prediction. No particle moves during a rejected
hydro attempt or an initial solve at a batch boundary.

In mixed mode the moment reduction always finishes on locality zero,
including for two sites. For a remote owner with $N$ cells in $P$ patches,
the density, field, moment and correction transfers total
$8(4N+16P+11)$ bytes in four directed buffers per solve. An idle locality
receives the raw bound and the correction with the timestep limit, or
88 bytes in two buffers. The mode flag shares the job byte used for
subcycling. No particle coordinates or velocities travel in the job.

The [checkpoint comparison](check_hpx_patches.py) includes
`gravity3_dm_rk_sync`, `gravity3_dm_rk_subcycle`, `gravity3_dm_ader_sync`
and `gravity3_dm_ader_subcycle`. Use `--restart` to seed both continuations
from a serial version 8 checkpoint. Comparisons include every particle row,
the full gas modes and layout, and the scalar time and gravity metadata.

On MrCharlie, the two-locality RK subcycle case used 34 patches, 2,176
gas cells and a $16^3$ Poisson grid. Both 177 and 10,000 particles at
total mass 0.03 used 87,216 gravity bytes in eight buffers for the initial
solve and one step. A one-patch control with an idle second locality used
176 bytes in four buffers. These counts exclude HPX protocol overhead.

For a particle-limited restart, the first particle was placed at
$x=0.99$ with $p_x=10^4$ in the 177-particle checkpoint at $t=10^{-5}$.
It crossed the periodic face and reached $x\simeq0.074$ after four steps
to $t=1.84\times10^{-5}$. With a regrid interval of two, automatic batching
used 305,256 gravity bytes in 28 buffers. Gathering every cycle used
348,864 bytes in 32 buffers. Both runs matched the serial continuation
bit for bit in the checkpoint datasets and particle CSV.
