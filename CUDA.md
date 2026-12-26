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
| Euler and relativistic hydro | Order-three DG volume and same-level face terms on supported 2D and 3D periodic grids and AMR batches, including rotating Euler and 2D relativistic HLL and HLLC | Mesh changes, timestep choice, coarse–fine faces, reflux and host limiting |
| ADER | Local order-three Euler predictor, rotating-basis momentum source, predictor limiting, volume and same-level face correction | Coarse–fine temporal traces, other prescribed sources and unsupported predictor configurations |
| Ideal MHD | 2D orders two and three and 3D order three on the patch mesh, magnetic curl evaluation, wave bounds, volume derivatives, electric moments, interior HLL and HLLD faces, GLM damping | Patch and batch seams, coarse half-face bounds, shared electric traces, conservative lifts, flux registers and positivity checks |
| Radiation | Periodic order-three M1 DG derivatives, M1 Gaussian transport, M2 and M3 gray closure and periodic transport, stationary scattering and reflected octants | Slab-specific closures, implicit material exchange, DG limiting and states that require the full host closure |

Unsupported solver configurations follow their CPU implementations.
The host retries a rejected gray closure or MHD batch before using its
results. CUDA API failures propagate as errors. This distinction matters
when checking extreme states and out-of-memory behavior.

The Poisson hierarchy stays on the device between cycles. The octant pulse
can evolve multiple steps without transferring its halos. MHD groups
small patches and splits large ones into at most 4,096 cells per batch.
It reuses scratch through the stages, substeps and retries of one advance.
The hydro RK batch retains its topology across stages. ADER only returns
predictor polynomials needed for host coupling. Regridding, I/O and HPX
orchestration remain on the host. The backend uses a single visible
device per process and does not distribute a mesh across GPUs.

### Rotation during expansion

Both `grid.omega.clock=physical` and `grid.omega.clock=supercomoving` run
on the GPU for local 3D Euler AMR. With constant physical spin the angular
velocity in solver time varies as $a^2$. Each active level shares one set of
time coefficients. RK uploads three multipliers once per batch. ADER uploads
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
