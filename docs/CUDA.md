# CUDA solvers

CUDA targets that consume [PhysicalConstants](../include/physical_constants.hpp)
use C++20. Request `float` or `double` in device code. The immediate functions
evaluate using host `long double` and embed the converted value in device code.
`Physics.CudaConstants` checks host and device parity when a GPU is available.

The CUDA backend is optional. Use the normal OctoII build dependencies,
plus a CUDA compiler with C++20 support. Keep a C++23 compiler for the host
solver. Select the architecture of the GPU that will run the executable.
For example, for an A100 use the following commands.

```sh
cmake -S . -B build_gpu -DCMAKE_BUILD_TYPE=Release \
  -DOCTOII_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80
cmake --build build_gpu --target octoII cuda_tests
ctest --test-dir build_gpu -R '^Cuda' --output-on-failure
```

For a split compiler installation, set `CMAKE_CUDA_HOST_COMPILER` to a
compiler supported by nvcc on the first configure. The ordinary project
targets still use `CMAKE_CXX_COMPILER`. A CPU-only build uses the original
CMake command and adds no OctoII CUDA dependency.

## Selecting a device

The runtime variable `OCTOII_CUDA` selects the solver backend in a
CUDA-enabled binary. Leave it unset or use `0` for the CPU. Use `1` to
request the GPU for every eligible nonempty batch, including small
validation problems. This mode reports an error if a device is unavailable
when a supported solver requests it. Use `auto` for batches of at least
4,096 cells when a device is available. This threshold is a heuristic.
CPU-only AMR paths and FLD configurations that require the CPU can
also run with `auto`. Select the visible GPU with
`CUDA_VISIBLE_DEVICES` or the scheduler's binding.

The GPU tests compare host and device results within numerical tolerances.
They exercise small problems even below the automatic threshold. A test
that requires hardware skips if there is no visible GPU. Check for skips
before treating a green CTest result as device validation. For a memory
check on a GPU host, run the test binary under Compute Sanitizer.

```sh
compute-sanitizer --tool memcheck --error-exitcode 1 build_gpu/cuda_tests
```

The Euler–Poisson checks also use the AMR test driver. Run them on a
visible GPU to exercise uniform and mixed-level meshes, synchronized and
subcycled steps, and heat exchange across a cold coarse–fine interface.

```sh
cmake --build build_gpu --target octoII_tests cuda_euler_work_checks
OCTOII_CUDA=1 ctest --test-dir build_gpu -R '^AmrGravity\.' --output-on-failure
```

## Work split

| Solver | Device work | Host work |
| --- | --- | --- |
| Gravity | Second- and fourth-order multigrid, colored smoothing, mean or adjoint restriction, prolongation, residual reduction and coarse solves | Source assembly, exterior boundary data, James FFT, periodic gauge and output |
| Local periodic Euler–Poisson | Gas and particle deposition, multigrid, joint kicks, RK or ADER transport, entropy, conservative work, tagging and conservative remap | Scalar scheduling, construction of boxes and connectivity, output and checkpoints |
| [Distributed Euler–Poisson](../benchmark/cuda_distributed_gravity.md) | Slab multigrid, gas and particle coupling, both kicks, face work, heat transfers and synchronized remapping | HPX routing, ordered reductions, mesh connectivity, endpoint assembly and species projection |
| Euler and relativistic hydro | Order-three DG volume, same-level and coarse–fine faces, SSPRK3 interpolation and reflux for 2D and 3D Euler (including rotation) and 2D relativistic HLL and HLLC, slope limiting and positivity | Mesh changes, timestep choice, subcycle scheduling and fallback moment restoration |
| ADER | Local order-three Euler predictor, rotating-basis momentum source, predictor limiting, volume and face corrections including coarse–fine space-time traces, local single-fluid subcycle entropy and moment correction | Other prescribed sources and unsupported predictor configurations |
| Ideal MHD | 2D orders two and three and 3D order three, synchronized and subcycled RK and ADER, magnetic curl, wave bounds, volume derivatives, electric moments, HLL and HLLD faces, GLM damping, CT sharing, linear slope limiting and positivity | Stage scheduling, distributed work, rejected steps and final CT curl for diagnostics |
| Radiation | Periodic order-three M1 DG limiting and derivatives, M1 Gaussian transport, M2 and M3 gray closure and periodic transport, stationary scattering and reflected octants | Slab-specific closures, implicit material exchange and states that require the full host closure |

Unsupported solver configurations follow their CPU implementations.
The host retries a rejected gray closure or MHD batch before using its
results. CUDA API failures propagate as errors. This distinction matters
when checking extreme states and out-of-memory behavior.

## Device residency

The mesh owns its CUDA buffers. A copied mesh starts with an empty cache.
Regridding and checkpoint installation invalidate the old topology. The
host state remains available at solver boundaries, including after a CPU
step, a rejected update or a source kick.

* **Euler and SRHD.** Periodic grids and synchronized AMR meshes retain
  the basis and neighbor tables. A rate change updates the three angular
  velocity parameters and the level schedules. The cell centers stay on
  the device. Periodic SSPRK3 and synchronized local patches can run
  three stages and the endpoint limiter with one result download. The
  Euler limiter uses the same hierarchical primitive jumps and optional
  modified Fu–Shu detector as the CPU. Decisions within roundoff of the
  threshold trigger host replay. Uniform RK keeps its transverse shock check.
  The relativistic path limits components. All directions read the same
  state. Synchronized ghost transfers use the same dyadic Legendre
  operators and child order as the CPU. A bitmap records subsequent
  changes to the host copy. Positive zeros need no literal and dense
  edits use a single full upload.
* **Local hydro subcycling.** Each RK or ADER tick retains waiting
  parent histories, numerical fluxes and intermediate states. The GPU
  evaluates limiter ghosts from these histories and fine siblings.
  The Euler fallback returns one packet per tick with the limited endpoints,
  limiter losses, any required momentum means for drift and two energy
  coefficients per waiting donor for entropy synchronization. The host
  restores global moments and corrects entropy. Only changed coefficients
  need to be sent back. SRHD has no such correction, so it publishes
  the entire interval at synchronization. The caller can replay a
  rejected interval from its rollback state at the original step size.
* **Resident ADER subcycling.** Local 2D and 3D single-fluid Euler DG
  on a dyadic mesh uses the Euler–Poisson transport schedule without
  gravity. At each fine tick the GPU synchronizes entropy for cells
  finishing that tick, interpolating waiting donors at the same time.
  Compact donor lists cover level changes, including edges and corners.
  A device reduction accumulates limiter losses and drift for the final
  moment restoration once per coarse interval. The correction can differ
  in the last bits from host summation.

  The rollback copy costs 240 bytes per leaf in 2D or 480 in 3D.
  Reductions use 128 bytes per group of up to 128 leaves. The mesh also
  keeps the constant projection matrix and, where needed, one 32-bit
  offset per leaf plus a sentinel and 32-bit donor indices at level
  boundaries. The CFL reduction borrows the face projection buffer.

  With a warm mesh and no host access, only the wave bound and acceptance
  status return to the host (eight and four bytes respectively). A host
  read publishes pending fields. An exposed mutable reference forces
  publication after each interval and a rescan on entry. On rejection
  the GPU restores the saved input before replay through the checked
  solver. Rotation, scaling, split sources, recorded mass fluxes, WENO,
  multiple species and distributed subcycles retain their existing
  routes. See the [full-node comparison](../benchmark/cuda_hydro/ader_entropy.md).
* **2D Euler warp packing.** On compute capabilities 6.1 and 8.6, synchronized
  RK and ADER entropy updates assign one 16-point cell to each half-warp.
  Each cell independently updates or retains its tracer. An unpaired final
  cell uses the same warp with stores disabled in the unused half.
  Subcycled entropy, CFL and local ADER faces use paired work on 6.1 and
  8.0. Imported or mass-recording faces keep the original launch.
  In the SM61 and SM80 builds, the predictor reuses time-independent
  fluxes on the first Picard sweep and keeps the quadrature sum in its
  original order.
  See the [P400 results](../benchmark/cuda_hydro/ader_pascal.md) and the
  [A100 profile and full-node speedups](../benchmark/cuda_hydro/ader_ampere.md).
* **ADER prediction and packing.** The order-three space-time predictor
  uses one lane per output coefficient for the time integral. Each source
  is scaled once. Contributions from the lower neighbor, weak final
  trace, time-independent term and upper neighbor are added in the
  same order as the original projection. A highest-degree spatial mode
  with zero time power receives both diagonal terms.

  The host correction path verifies the entire host state on entry and
  after a retry. Between internal ticks only the entropy tracer may have
  changed on the host. For active prefixes of at least 4,096 cells, HPX
  patch tasks collect edits, unpack endpoints and collect limiter losses.
  The scan over per-patch counts assigns disjoint spans of one upload.
  The upload reuses the previous endpoint scratch when it fits. A dense
  edit falls back to a full upload. Each patch retains its original order
  of summation, including the final global moment correction. See the
  [full-node measurements](../benchmark/cuda_hydro/ader_subcycle.md).
* **MHD.** Both integrators keep a complete local mesh, its
  boundary plan and two state buffers on the GPU across every fine tick.
  A warm step uploads the current coefficients and returns the wave
  bound and the final state with its acceptance flag. Shared CT moments
  have a single writer. Hanging traces follow dependency order and
  third-order 3D CT applies the same interior energy projection as the
  CPU. Limited second-order 2D patches use mean stencils across levels.
  RK retains dense output only for cells touching mixed interfaces and
  corrects the coarse fluid update with the accumulated subface fluxes.
  Shared CT moments advance on the child clock. ADER predicts all nine
  fields at each local step start. GLM integrates each face on its
  overlap interval. CT freezes the starting potential for prediction
  and advances the electric circulation on the finest clock. Rejected
  intervals restart from the intact host state. Distributed layouts
  and meshes exceeding the device memory or indexing budget keep host
  stage updates. The memory estimate leaves a quarter of the available
  memory for other allocations.
* **Local periodic Euler–Poisson.** With one GPU the 3D multigrid solver
  keeps the gas, particles, endpoint fields and accepted fluxes on the
  device through synchronized or subcycled steps and regrids. The host
  constructs the patch layout and donor indices from one tag byte per
  leaf. The device projects the DG modes, repairs clipped moments, solves
  the new field and settles changes in gas and particle binding energy.
  A rejected projection leaves the old hierarchy active. With
  `OCTOII_CUDA=auto`, a change crossing the device selection threshold
  uses a host remap and publishes the synchronized state.

  The driver publishes the current gas and particles at output, checkpoint
  and final time. `PeriodicGravity::advance` publishes after one cycle.
  `advanceBatch`, `adapt` and `regrid` publish by default. Pass `false` as
  their final argument to defer publication and call `publish()` before
  inspecting the host solution. An explicit request for potential or
  acceleration downloads that array once per endpoint. Keep particle
  storage alive and stable. Reconstruct the gravity object after direct
  edits to either host state. Local species and FMM runs retain
  their existing coupling paths.
* **Other gravity solves.** The multigrid hierarchy stays on the device. Periodic solves
  transfer compact interiors and reconstruct ghosts on the host. Isolated
  solves upload the exterior data around a zero interior. James screening
  exports the required face layers for the host FFT. The second solve
  reuses the source and interior and imports only the new boundary values.
* **Radiation.** Stationary periodic M1 scattering can run the entire
  third-order IMEX step and consecutive diffusion steps on the device.
  Each stage and the endpoint enforce the M1 cone using Bernstein
  controls and a nodal check. For split sources the host receives scale
  factors only when a correction is needed. Resident runs preserve the
  original first row for the RK sum. The final state returns after CFL and admissibility
  checks succeed. Rejection leaves the original state intact for the
  ordinary host limiter and retry path. The octant pulse can already
  advance multiple steps without transferring the halos.

The backend uses one visible device per process. Output, regridding,
peer communication and HPX orchestration stay on the host. To measure traffic, subtract
two snapshots of `astro_cuda::transfers()` on the calling thread. This
counts explicit host copies and payload bytes in each direction and
excludes device-to-device copies and kernel arguments.

Keeping intermediate values on the GPU follows the [CUDA transfer
guidance](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html#data-transfer-between-host-and-device).
[AthenaK](https://arxiv.org/abs/2409.16053) describes grouping mesh blocks
for device execution and staging transfers for host consumers.

### Rotation during expansion

Both `grid.omega.clock=physical` and `grid.omega.clock=supercomoving` run
on the GPU for local 3D Euler AMR. With constant physical spin the angular
velocity in solver time varies as $a^2$. Each active level shares one set of
time coefficients. RK uploads three multipliers once per tick. ADER uploads
four Lobatto multipliers and a 3×3 matrix for multiplying temporal momentum
modes by the varying rate. The same coefficients drive the cell and face
fluxes and the rotating-basis source. Constant rates need no extra upload.

```sh
OCTOII_CUDA=1 ./build_gpu/octoII --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=sedov_3d --grid.cellsPerAxis=8 --amr.levels=1 \
  --grid.scale.initial=0.5 --grid.scale.hubbleConstant=1 \
  --grid.omega.y=2 --grid.omega.clock=physical \
  --hydro.integrator=ader --amr.subcycle=true \
  --run.finalTime=0.00001 --output.enabled=false
```

## Numerical references

[AMReX](https://doi.org/10.1177/10943420211022811) describes device data
management and ghost fills across refinement levels.
[Zanotti and Dumbser](https://arxiv.org/abs/1312.7784) describe local
space-time prediction on adaptively refined MHD meshes. OctoII
uses its own two-point integrations and constrained-transport traces.
[AthenaK](https://arxiv.org/abs/2409.16053) groups block operations
on accelerators, including MHD and adaptive mesh updates.

[Klöckner et al.](https://arxiv.org/abs/0901.1024) separate the element and
face work of nodal DG on GPUs. [GAMER-2](https://arxiv.org/abs/1712.07070)
groups adaptive mesh work for CPU and GPU execution.
[GPU Accelerated Discontinuous Galerkin Methods](https://arxiv.org/abs/1403.1661)
implements slope limiting on the device for shallow water equations.
[ATON](https://arxiv.org/abs/1004.2503) uses GPU moment transport, and
[Garrett et al.](https://www.sciencedirect.com/science/article/pii/S0021999115005896)
exploit the structure of entropy-based moment systems.
The MHD fluxes follow the existing OctoII implementation of
[Miyoshi and Kusano](https://doi.org/10.1016/j.jcp.2005.02.017) and
[Mignone and Tzeferacos, equations 23–25](https://arxiv.org/abs/0911.3410).

## Same-level hydro faces

For local 2D Euler batches with at most 1,092 cells, SSPRK3 and ADER
project both coordinate directions in one launch. A second launch
applies both lifts in axis order, with one writer per coefficient.
The second face plane costs 120 bytes per cell, capped at 128 KiB per
batch. The subcycle endpoint packet reuses this space. Larger batches,
3D, SRHD, partitioned work and mass flux recording keep separate
directional launches. Small batches can reserve the extra plane before
partitioning or mass recording is selected.

The [hydro launch study](../benchmark/cuda_hydro/README.md) compares
complete steps, device memory, launch counts and transfers.

## Coarse–fine hydro interfaces

Each mortar represents one fine subface. The GPU evaluates the two traces
at the fine quadrature points and projects one shared flux. A second kernel
gathers all incident contributions for each cell. The coarse lift includes
the subface area fraction. One writer per modal coefficient avoids floating
point atomics where several faces meet.

With subcycling, the GPU stores fine levels first. A tick advances just the
active levels while the waiting parents keep their data on the device.
SSPRK3 retains the boundary predictors and accumulates both fine flux
integrals minus the provisional coarse flux in a register. It applies the
correction to the last coarse increment before the stages are combined.
ADER evaluates the parent polynomial on each half of the time interval
and adds both contributions directly to the pending coarse update.
Rotation uses the fine coordinates for both solvers and the parent rate
for the provisional coarse solve.

`OCTOII_CUDA=auto` selects the backend once for the entire local
hierarchy, including fine-only ticks. The host schedules levels and handles
retries. Resident single-fluid ADER and Euler–Poisson read waiting parent
histories on the GPU for entropy synchronization. Other standalone
Euler subcycles use host donor data.
The flux-register convention follows
[AMReX's description of reflux](https://amrex-codes.github.io/amrex/docs_html/AmrCore.html).
The [Trixi GPU mortar implementation](https://github.com/ShahuK283/trixi-gpu-amr-gsoc)
also separates flux evaluation from projection to avoid competing writes.

## Distributed patch hydro

Use a CUDA build with the [distributed HPX launcher](../benchmark/amr_distributed.md).
Bind each process to its intended visible GPU. For example, on a system
with one GPU per node and one HPX locality per node, run

```sh
mpiexec -n 2 env OCTOII_CUDA=1 OCTOII_AMR_PROFILE=1 \
  ./build_gpu/octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
  --run.problem=sod --grid.cellsPerAxis=64 --amr.levels=2 \
  --hydro.integrator=ader --amr.subcycle=true --run.finalTime=0.005
```

For 2D and 3D Euler and 2D HLL or HLLC SRHD, each owner batches its
patches and compact strips of imported cells. Only owned cells receive
volume updates, limits and flux corrections. At a rank boundary both
owners compute the same oriented flux on their GPUs and apply their own
lifts. Subcycling keeps waiting predictors and flux registers on the
device even when a rank has no active volume on a fine tick.

SSPRK3 exchanges the stage inputs before limiting, then publishes the
limited boundary modes before the Riemann solves. ADER exchanges the
space-time predictors before the corrector. Both use the existing host
halo buffers and HPX collectives. Inter-locality transfers go through
HPX on the host. Mesh blocks are batched as in
[Parthenon](https://arxiv.org/abs/2202.12309), with the peer ordering
fixed in advance as in [GALÆXI](https://ir.cwi.nl/pub/34478/34478.pdf#page=6).

The CFL reduction also selects a common backend. With
`OCTOII_CUDA=auto`, every nonempty rank must have a GPU and at
least 4,096 owned cells. Idle ranks still participate in collectives.
Profiling prints `amr_cuda_hydro` with owned and imported counts on each
owner after a successful GPU step. The host retains timestep selection,
stage scheduling, global moment restoration and entropy synchronization.
Helmholtz and 3D SRHD remain CPU paths.

The [distributed CUDA check](../benchmark/check_cuda_patches.py) verifies
device use on each owner and compares the diagnostics and checkpoint
payloads of local and distributed GPU solves. With the test targets
built, run

```sh
python3 benchmark/check_cuda_patches.py ./build_gpu/octoII --launcher 'mpiexec -n 2'
```

Add `--restart` to compare continuations. Configuring
`OCTOII_AMR_LAUNCHER` also registers `AmrDistributed.CudaHydro` in CTest.
