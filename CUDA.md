# CUDA solvers

The CUDA backend is optional. Use the normal AstroTiger build dependencies,
plus a CUDA compiler with C++17 support. Keep a C++23 compiler for the host
solver. Select the architecture of the GPU that will run the executable.
For example, for an A100 use the following commands.

```sh
cmake -S . -B build_gpu -DCMAKE_BUILD_TYPE=Release \
  -DASTROTIGER_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80
cmake --build build_gpu --target astrotiger cuda_tests
ctest --test-dir build_gpu -R '^Cuda' --output-on-failure
```

For a split compiler installation, set `CMAKE_CUDA_HOST_COMPILER` to a
compiler supported by nvcc on the first configure. The ordinary project
targets still use `CMAKE_CXX_COMPILER`. A CPU-only build uses the original
CMake command and adds no AstroTiger CUDA dependency.

## Selecting a device

The runtime variable `ASTROTIGER_CUDA` selects the solver backend in a
CUDA-enabled binary. Leave it unset or use `0` for the CPU. Use `1` to
request the GPU for every eligible nonempty batch, including small
validation problems. This mode reports an error if a device is unavailable
when a supported solver requests it. Use `auto` for batches of at least
4,096 cells when a device is available. This threshold is a heuristic,
not a measured crossover. Select the visible GPU with
`CUDA_VISIBLE_DEVICES` or the scheduler's binding.

The GPU tests compare host and device results within numerical tolerances.
They exercise small problems even below the automatic threshold. A test
that requires hardware skips if there is no visible GPU. Check for skips
before treating a green CTest result as device validation. For a memory
check on a GPU host, run the test binary under Compute Sanitizer.

```sh
compute-sanitizer --tool memcheck --error-exitcode 1 build_gpu/cuda_tests
```

## Work split

| Solver | Device work | Host work |
| --- | --- | --- |
| Gravity | Second- and fourth-order multigrid, colored smoothing, mean or adjoint restriction, prolongation, residual reduction and coarse solves | Source assembly, exterior boundary data, James FFT, periodic gauge and output |
| Euler and relativistic hydro | Order-three DG volume, same-level and coarse–fine faces, SSPRK3 interpolation and reflux for 2D and 3D Euler (including rotation) and 2D relativistic HLL and HLLC | Mesh changes, timestep choice, stage limiting and subcycle scheduling |
| ADER | Local order-three Euler predictor, rotating-basis momentum source, predictor limiting, volume and face corrections including coarse–fine space-time traces | Other prescribed sources and unsupported predictor configurations |
| Ideal MHD | 2D orders two and three and 3D order three on the patch mesh, magnetic curl evaluation, wave bounds, volume derivatives, electric moments, interior HLL and HLLD faces, GLM damping | Patch and batch seams, coarse half-face bounds, shared electric traces, boundary lifts, flux registers and positivity checks |
| Radiation | Periodic order-three M1 DG derivatives, M1 Gaussian transport, M2 and M3 gray closure and periodic transport, stationary scattering and reflected octants | Slab-specific closures, implicit material exchange, DG limiting and states that require the full host closure |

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
  the device. On synchronized meshes, SSPRK3 keeps the original state, running
  sum and current solution on the device. Host limiters read each stage,
  and only changed coefficients are sent back. A bitmap marks edits and
  positive zeros need no literal. Dense edits use one full upload. Bitwise comparison with
  the last successful download also catches edits made through old host
  references. Subcycled meshes share one batch across all fine steps of
  a synchronization interval.
* **ADER.** The source-free Euler predictor feeds the volume and face
  correctors directly. The host receives only the required coarse/fine
  predictor traces and, for stationary drift correction, the momentum
  means. It also receives the corrected state for limiting. Synchronized
  steps reuse the space-time tables, storage and state mirror.
* **MHD.** Batches of up to 4,096 cells share the mesh lifetime. Geometry
  and basis data stay resident. The first eligible residual can use the
  state just uploaded for the wave-speed bound. The GPU accumulates
  interior fluxes and electric moments and returns the active residuals
  and status together. The host owns patch seams, stage updates, limiting,
  subcycling and retries. These writes invalidate the earlier device state.
* **Gravity.** The multigrid hierarchy stays on the device. Periodic solves
  transfer compact interiors and reconstruct ghosts on the host. Isolated
  solves upload the exterior data around a zero interior. James screening
  exports the required face layers for the host FFT. The second solve
  reuses the source and interior and imports only the new boundary values.
* **Radiation.** Stationary periodic M1 scattering can run the entire
  third-order IMEX step and consecutive diffusion steps on the device.
  The host receives the final state only after the CFL and admissibility
  checks succeed. Rejection leaves the original state intact for the
  ordinary host limiter and retry path. The octant pulse can already
  advance multiple steps without transferring the halos.

The backend uses one visible device per process. Distributed patch
operations that need remote state stay on the host. Output, regridding
and HPX orchestration also stay on the host. To measure traffic, subtract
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
ASTROTIGER_CUDA=1 ./build_gpu/astrotiger --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=sedov_3d --grid.cellsPerAxis=8 --amr.levels=1 \
  --grid.scale.initial=0.5 --grid.scale.hubbleConstant=1 \
  --grid.omega.y=2 --grid.omega.clock=physical \
  --hydro.integrator=ader --amr.subcycle=true \
  --run.finalTime=0.00001 --output.enabled=false
```

## Numerical references

[Klöckner et al.](https://arxiv.org/abs/0901.1024) separate the element and
face work of nodal DG on GPUs. [GAMER-2](https://arxiv.org/abs/1712.07070)
groups adaptive mesh work for CPU and GPU execution.
[ATON](https://arxiv.org/abs/1004.2503) uses GPU moment transport, and
[Garrett et al.](https://www.sciencedirect.com/science/article/pii/S0021999115005896)
exploit the structure of entropy-based moment systems.
The MHD fluxes follow the existing AstroTiger implementation of
[Miyoshi and Kusano](https://doi.org/10.1016/j.jcp.2005.02.017) and
[Mignone and Tzeferacos, equations 23–25](https://arxiv.org/abs/0911.3410).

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
correction to the last coarse increment before the host combines stages.
ADER evaluates the parent polynomial on each half of the time interval
and adds both contributions directly to the pending coarse update.
Rotation uses the fine coordinates for both solvers and the parent rate
for the provisional coarse solve.

`ASTROTIGER_CUDA=auto` selects the backend once for the entire local
hierarchy, including fine-only ticks. The host still schedules levels,
fills limiter halos, and handles timestep retries. Distributed patch
solves continue to use the CPU. The flux-register convention follows
[AMReX's description of reflux](https://amrex-codes.github.io/amrex/docs_html/AmrCore.html).
The [Trixi GPU mortar implementation](https://github.com/ShahuK283/trixi-gpu-amr-gsoc)
also separates flux evaluation from projection to avoid competing writes.
