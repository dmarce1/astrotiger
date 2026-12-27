# GR radiation with HPX and CUDA

Use `octoII --run.problem=grrad` with any of the [31 modes](GRRAD.md).
The standalone `grrad` program is the serial reference.

| Selection | Execution |
| --- | --- |
| Default, `OCTOII_CUDA=0` or `auto` | CPU |
| Build with `-DOCTOII_CUDA=ON` and set `OCTOII_CUDA=1` | Require CUDA on each participating locality |
| `--amr.distributed=true` | Use all HPX localities, at least two, with the selected backend |
| `--output.enabled=true` | Write one ordered `grrad.csv` from the console locality |

For example, with HPX's MPI parcelport enabled, run on two localities using
the external launcher configured for your installation.

```sh
export OCTOII_CUDA=1
mpiexec -n 2 ./build/octoII --hpx:localities=2 --hpx:threads=1 \
    --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
    --run.problem=grrad --run.mode=groups_m3 --grid.cellsPerAxis=32 \
    --run.finalTime=0.05 --output.enabled=true
```

Choose the visible device for each process at launch. Multiple processes
can share one device. No GPU peer access is required. The application uses
only HPX for inter-locality communication. No process launcher or native
communicator appears in the solver. This division of work follows the
HPX and CUDA model used by [Diehl et al.](https://arxiv.org/abs/2107.10987).

## Layout and communication

The [execution API](include/grrad_parallel.hpp) links through
`grrad_execution`. Either call `grrad::runParallel` once from the console
or run one matching sequence of `grrad::Parallel` operations per locality.
All sites must agree on mesh shape, orders, bands, solver controls and
timestep. The named HPX channels support one collective solve at a time.
Use disjoint input and output buffers. If a site fails a checked stage,
all participating sites must discard the trial state.

The uniform periodic grid is split into contiguous x slabs with at least
one cell per site. Lower ranks own any extra columns. The first local
column is `offset()` in global coordinates. Both cells and nodes use x
fastest. Each node stores all bands, each band all angular fields. Geometry
and prescribed media can be supplied once per locality when uniform.
The switch in the AMR options selects distribution. The GR radiation driver
has no mesh refinement, load balancing or distributed checkpoint format.

* Finite volume and nodal DG send endpoint states and normal fluxes over
  HPX channels. Two neighbors that are the same site share one message.
  The collective speed bound includes metric waves for dynamical gravity.
* Static diffusion uses preconditioned conjugate gradients. Setup exchanges
  coefficient traces. Each iteration exchanges only boundary search values
  and uses two reductions for norms and dot products, including error flags.
  This uses the local matrix and remote vector partition described in
  [Ginkgo's distributed solver guide](https://gko-project.org/user-guide/concepts/distributed/solvers-and-preconditioners.html).
  With `closedX=true` and `limited=false` a one-dimensional grid has closed ends.
* Packet migration sends six doubles per migrating photon via HPX, retaining
  the unwrapped position and weighted covariant momentum. The homogeneous
  hybrid layer instead keeps histories local and rotates the single emitter.
  Replay requires the same number of sites because each has its own stream.
  Output and diagnostic totals use reductions. The pulse driver gathers
  final profile rows only when requested.

## Accelerator coverage

| Operation | Device work | Host work |
| --- | --- | --- |
| M0–M4, P0–P8, gray and grouped | Angular projection, P_N reconstruction, geometric and material sources, fluxes and stresses | Frame setup, packing, realizability checks and nonlinear M2–M4 entropy inversion |
| FV and DG | Spatial stencil, volume and face terms, frequency transfer and gas update stencil | Halo packing, wave bounds, primitive recovery, gas flux construction and FO-CCZ4 evolution |
| M1 gas and magnetic exchange | Implicit Newton solve, including primitive recovery | Validate and commit opposite increments |
| [Spectral exchange](GRRAD_SPECTRUM.md) | Local frame and densitized variable transformations | Existing full Compton and pair collision solver |
| [Diffusion](GRRAD_DIFFUSION.md) | Moving closure and resident Krylov vectors, matrix products, preconditioning and block reductions | Static coefficients, final block sums, convergence and timestep control |
| [Packets and MCFLD](GRRAD_DIFFUSION.md) | Geodesic stages, scattering and interface transfers | Metric callbacks, random stream, thermal emission, interface logic and deposits |

The host keeps the public physics types. CUDA receives plain arrays. Angular
work is tiled, and CG retains its work vectors for the solve. Other operations
can stage data through host memory between kernels. These paths provide
correctness comparisons without an assumption about speedup.

## Checking a build

With testing enabled, configure `OCTOII_AMR_LAUNCHER` to a two-process
launcher to register the distributed cases. Use the same processor binding
as the other HPX tests. CUDA cases require a visible device and skip when
none is available.

```sh
cmake --build build --target grrad grrad_tests grrad_parallel_tests
# In CUDA builds also build the device comparisons.
cmake --build build --target grrad_cuda_tests
ctest --test-dir build -R '^GrRad' --output-on-failure
```

The [parallel checks](tests/grrad_parallel.cpp) exercise uneven slabs,
finite-volume gas and gravity, DG pressure and CFL, periodic and closed
diffusion, failure votes and [local collisions](tests/grrad_parallel_spectrum.cpp).
Every profile is compared with a reference and repeated byte for byte.
Distributed MCFLD uses a CPU reference with the same site count. The
deterministic examples use the serial driver. The CUDA unit tests also
compare packet events and random state, angular quadratures, GRMHD exchange
and spectral rates against the host operators.
