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
It conserves deposited mass and, with the centered periodic gradient,
preserves net momentum up to solver tolerance and rounding. Fields are
cell averages. The force is constant inside each leaf cell.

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
coarsening and rejection of a partially applied kick.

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
global acceleration bound for the CFL calculation. An idle rank receives
only the bound. Every rank participates in both collective calls.
Only the console allocates the Poisson solver, so its memory capacity
and solve time limit scaling.

For a remote owner of $N>0$ cells, one solve contributes $4N+1$ doubles
to `gravity_bytes` and two directed buffers to `gravity_buffers`. An
idle remote locality contributes one double and one buffer. The counters
exclude local copies and HPX protocol overhead. Hydro halos and the
transfer of complete patch states are reported separately.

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
