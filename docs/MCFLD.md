# Gray Monte Carlo and diffusion in OctoII

The `mcfld` problem runs the MCFLD project's gray radiation solver on a uniform or
adaptive three-dimensional Cartesian mesh. It follows photon packets in transparent
material and solves an implicit ordinary diffusion equation in opaque material.
MCFLD is the historical project name. The diffusion coefficient has no flux
limiter. Use the hybrid or packet modes when the diffusion approximation fails.

## Running the reference problems

The solver uses the header-only Boost.Units library. Build the usual
`octoII` target. A small comparison with the original CPU code takes two
steps on a 100 cm box, with an optically thin half and an opaque half.

```sh
./build/octoII --run.problem=mcfld --grid.cellsPerAxis=4 --run.finalTime=.04
./build/octoII --run.problem=mcfld --mcfld.hydro=true --mcfld.velocityX=1e5
./build/octoII --run.problem=mcfld --run.mode=sphere --mcfld.subcellInterface=true --run.finalTime=.05
```

Use `run.mode` to select initial data and `mcfld.transport` to choose the
transport method independently. The default `hybrid` reclassifies material at
the start of each synchronized radiation interval. Set `imc` for packets
everywhere or `diffusion` to force the implicit field solve everywhere.
Forced diffusion requires positive extinction in every cell.

| `run.mode` | Initial data | Gas dynamics by default |
| --- | --- | --- |
| `interface` (default) | Offset radiation pulse, opacity jump at the midpoint | off |
| `streaming` | Same pulse in transparent material | on |
| `equilibrium` | Uniform material and radiation at 1 K | on |
| `diffusion` | Cosine perturbation with uniform scattering | on |
| `sphere` | Hot Kramers sphere, dilute exterior, central luminosity of 10³⁵ erg/s | off |
| `sod` | Gas shock tube in transparent material | on |

Lengths are in cm. **Time on the command line is in box light-crossing times**
(`L/c`). The solver uses CGS units internally and reports elapsed physical
time in seconds. The default box is 100 cm and the duration is 0.6 crossings.
The sphere uses 10¹⁰ cm and 10 crossings. The maximum radiation step is 0.02
crossings, or 0.05 for the sphere. Gas evolution respects its own CFL limit.

| Option | Meaning and default |
| --- | --- |
| `grid.cellsPerAxis` | 8, with 4–128 cells on each axis. Use `grid.order=1` for the cell averages. |
| `grid.boxLength` | Override the physical box side in cm. |
| `mcfld.diffusionThreshold` | Minimum optical depth for hybrid diffusion, default 3 and minimum 3. |
| `mcfld.p1Interface` | Convert all incident packets and emit the combined P1 half current. Default false, local CPU only. |
| `mcfld.subcellInterface` | Use a planar split from the reconstructed extinction inside a cell. Default false. |
| `mcfld.packetsPerCell` | Number per census birth or source sample, default 8. |
| `mcfld.maxPackets` | Maximum number in one packet vector, default 4,194,304. A failed step rolls back the state. |
| `mcfld.seed` | Unsigned 64-bit seed, default 42. |
| `mcfld.boundary` | `reflecting`, `periodic` or `outflow` on all faces. The sphere defaults to outflow, other cases to reflecting. |
| `mcfld.hydro` | Evolve the gas with radiation forces. When false, prescribe density and velocity while retaining thermal exchange. |
| `mcfld.velocityX` | Uniform initial x velocity in cm/s, default zero. Use nonrelativistic velocities. |
| `hydro.gamma` | Ideal-gas adiabatic index, default 5/3. |

At fixed physical opacity, refining the grid decreases cell optical depth.
For example, the thick side of `interface` has optical depth `200/N` for
the default box with N cells per axis. Above 66 cells the default threshold
puts the entire problem in transport. Packets survive across steps and each
emitting cell can produce a new sample on every step. The packet limit applies
to each census or trial separately. Budget memory for the saved census,
replay, temporary packet storage, mesh and linear solve. Increase the limit
only when that storage is available.

With output enabled, `mcfld.csv` contains the final cell centers, density,
velocity, temperature, gas total energy density, comoving radiation energy
density `E0`, radiation energy density used for conservation, and diffusion
volume fraction. Each radiation column already includes the streaming census.
Use `radiation_energy` once in the energy sum, including for cut cells. The
driver checks gas plus radiation plus losses through the boundary and work
on prescribed motion against initial energy plus the injected source.
Interface transfers are internal to this sum.

## Restarting a hybrid run

With `output.enabled=true`, set `checkpoint.interval` to a positive number
of root steps. The driver writes `mcfld_checkpoint_N.bin` at that cadence
and at completion. Zero disables checkpoint writes. This example restarts
an adaptive CPU run from the first accepted root step.

```sh
./build/octoII --run.problem=mcfld --grid.cellsPerAxis=4 --amr.levels=1 --mcfld.subcellInterface=true --run.finalTime=.04 --output.enabled=true --checkpoint.interval=1
./build/octoII --run.problem=mcfld --grid.cellsPerAxis=4 --amr.levels=1 --mcfld.subcellInterface=true --run.finalTime=.06 --checkpoint.restart=mcfld_checkpoint_1.bin
```

Keep the same physics, packet sampling, seed, mesh and regrid controls.
`run.finalTime` is the new absolute endpoint in light crossing times.
To reproduce an uninterrupted trajectory, choose a checkpoint on that
trajectory. Ending a prefix with a shorter last step changes the time grid.
A restart can change the number of HPX localities and `amr.partition`.
The console writes a single versioned binary file at an accepted endpoint.
It contains the ordered live census with random states, leaf topology,
material and radiation fields, frozen extinction and cut geometry, clocks
and cumulative diagnostics. Placement and communication caches are rebuilt
for the new runtime. This uses the production composite grid and census
on the console. It does not persist the private owner-resident IMC pilot.

The reader checks the format, settings, sizes, checksum, grid, energy
budget and packet moments before installing the state. A failed load
leaves the previous solution intact. Files require little-endian IEEE
binary64. The checksum detects accidental corruption.

## Adaptive meshes

Set `amr.levels` to 1–6. MCFLD uses a cell-centered octree with one cell per
leaf and 2:1 face balance, including across periodic boundaries. The default
of zero keeps the original uniform mesh. The examples below use the CPU.

```sh
./build/octoII --run.problem=mcfld --amr.levels=2 --amr.regridInterval=1 --grid.cellsPerAxis=4 --run.finalTime=.06
./build/octoII --run.problem=mcfld --run.mode=sod --amr.levels=1 --amr.layout=octree --run.finalTime=.04
```

* `grid.cellsPerAxis` sets the root resolution. One refinement replaces
  a cell with eight children. `mcfld.maxCells` limits the number of leaves,
  including children needed for balance. The default is 524,288.
* A leaf is tagged when either the density or comoving radiation energy
  jump across a face exceeds `amr.threshold` (default 0.08) times the
  corresponding peak on the mesh. Initialization resamples the analytic
  problem at refined centers. The default regrid check runs every four
  fine steps at a synchronized endpoint, or once per root step if that
  already spans four or more fine steps. An explicit `amr.regridInterval`
  counts root steps. Zero freezes the initial hierarchy.
* Refinement copies conserved averages. Eight siblings can merge when
  all jumps are below one quarter of the tagging threshold. Whole-leaf
  transport also requires a common radiation representation. In cut-cell
  mode the remap clips the old diffusion volume against each target leaf
  and its new plane. Only the uncovered portion emits new packets. Each
  old sibling contributes its own energy. Restriction averages gas mass,
  momentum, total energy and diffusion energy by volume. Unresolved kinetic
  energy becomes heat. Photons retain their positions, directions, weights
  and random streams. The solver locates them in the new leaves and
  rebuilds the census. A change in optical depth can switch a leaf between
  transport and diffusion using the regular conservative projection.
* Each coarse face is partitioned into the matching fine faces. Each gas
  flux contributes to the two cell updates
  with opposite signs, scaled by subface area and each cell's own volume.
  The diffusion solve uses both half-cell optical resistances on every
  subface. Weighting the equations by volume makes the composite matrix
  symmetric. Leakage samples the emitting subface. A crossing photon
  selects its destination from its two transverse coordinates.
* The adaptive gas step uses piecewise constant face states and SSP RK2.
  `mcfld.subcellInterface=true` enables planar cuts on both mesh types
  on the CPU and on adaptive meshes with CUDA. The material law uses a limited linear reconstruction of
  extinction, with area-weighted neighbors across level changes. Prescribed
  leaf opacities are piecewise constant. The gas flux uses the full subface.
  Radiation pressure and advection use the common diffusion aperture.
  As in the [AMReX embedded boundary geometry](https://amrex-codes.github.io/amrex/docs_html/EB.html),
  volume and open face area enter separately. These cuts separate two
  radiation representations inside the gas, with packet exchange across
  exposed faces and internal planes.

The adaptive CSV appends `level,dx,volume` to each row. Sum each energy
density times the volume on **that row**. Rows contain leaves only, and
their order can change between regrids. The reported `regrids` count is
the number of actual mesh changes after initialization.

For background, [Saftly et al.](https://arxiv.org/abs/1304.2896) compare
neighbor lists with tree traversal for Monte Carlo ray tracing.
[Commerçon et al.](https://arxiv.org/abs/1102.1216) describe implicit
diffusion and gas coupling on an adaptive grid. MCFLD retains the
original project's ordinary diffusion coefficient.

## Time subcycling

With `amr.levels>0` the driver enables subcycling by default. For a root
interval Δt, level ℓ takes steps of Δt/2^ℓ even if every root has children.
The deepest **occupied** level sets the shortest interval. The solver
synchronizes after each root step. It does not batch multiple cycles.
Set `amr.subcycle=false` to advance all leaves together.

* Each [gas half-step](../src/mcfld/hydro.cpp) recurses through the hierarchy.
  A coarse predictor supplies intermediate boundary values to the two fine
  steps. Only the fine stages contribute to the accepted coarse–fine flux.
  Their area- and time-weighted fluxes also update the coarse cell.
* [Packets](../src/mcfld/radiation.cpp) can cross many levels in one flight.
  All packets, thin-cell emission and exchange, and hybrid leakage share
  the finest clock. The transport mask stays fixed until synchronization.
  Fully diffusive leaves use the local level interval for emission and
  absorption. Both fragments of a cut leaf share the finest clock because
  they exchange energy with the same material reservoir.
* Each [diffusion face](../src/mcfld/diffusion.cpp) advances on the finer of
  its two clocks. Both rows receive the same time-integrated conductance.
  A coarse cell can therefore receive interface energy between its local
  source updates. Failed radiation attempts roll back the entire interval
  before changing centering or subdividing it.

The summary counts accepted packet intervals in `radiation_steps`, gas
leaf updates in `hydro_leaf_steps` and thick-cell source updates in
`diffusion_leaf_steps`. A coupled run has two gas half-steps per step.
[Commerçon et al.](https://arxiv.org/abs/1401.1112) discuss coarse–fine
boundary conditions for implicit diffusion with adaptive time stepping.
The mixed clocks here have no established global order of accuracy.

## Distributed AMR

Use an HPX build with a working parcelport, at least two localities and
`amr.levels>0`. For example, with the launcher configured for your HPX build,

```sh
hpxrun.py -l 2 -t 1 -- ./build/octoII --run.problem=mcfld \
  --grid.cellsPerAxis=4 --amr.levels=2 --amr.distributed=true \
  --amr.partition=morton --amr.subcycle=true --run.finalTime=.04
```

The coordinator owns the complete hierarchy, accepted fields and census,
handles regridding and replay, and writes profiles and checkpoints. This
limits the problem size to what fits on the coordinator. Each mesh change
rebuilds an equal-leaf-count partition. Choose `amr.partition=level`
(default), `domain` (Cartesian order) or `morton` (interleaved coordinates).
The choice affects the number of cross-owner faces and packet migrations.

* [Packet owners](../src/mcfld/distributed.cpp) cache local geometry and face
  neighbors, follow batches to their first owner crossing, and return sparse
  tallies and unfinished histories to the coordinator for routing. A packet
  carries its random state, remaining flight time and census index.
  [AREPO-MCRT](https://doi.org/10.3847/1538-4357/abc47e) also groups photon
  transfers by destination.
* [Gas face owners](../src/mcfld/hpx_hydro.cpp) evaluate batches of Riemann
  problems. The coordinator applies the resulting fluxes and pressure work.
* [Diffusion owners](../src/mcfld/distributed_diffusion.cpp) store their matrix
  rows and Krylov vectors. They fetch unique neighboring values per peer
  and exchange scalar reductions through HPX. The coordinator checks the
  returned solution against the assembled matrix.

Subcycling works independently of the distribution flag. Add
`--mcfld.cuda=true` to the distributed command to run packet transport
and diffusion on each owner's GPU. Each HPX locality needs a visible device
of compute capability 6.0 or later. Set `CUDA_VISIBLE_DEVICES` separately
for each locality in the launcher to select distinct GPUs. Localities can
share a GPU for correctness checks if their combined allocations fit.

```sh
hpxrun.py -l 2 -t 1 -- ./build_gpu/octoII --run.problem=mcfld \
  --grid.cellsPerAxis=4 --amr.levels=2 --amr.partition=morton \
  --amr.distributed=true --mcfld.cuda=true --run.finalTime=.06
```

The summary reports `sites`, `active_sites` and `migrations`.
`cuda_packet_sites` counts distinct owners that completed CUDA packet
batches. `cuda_diffusion_sites` is the largest number of owners that
solved nonempty CUDA row blocks in a single diffusion solve. Both counts
are zero for single-locality runs and CPU runs. They count HPX owners,
so two owners on one device can both contribute.

The [CUDA worker](../src/mcfld/cuda_transport.cpp) keeps geometry on the
device until the mesh changes. It uploads material once per replay and
returns a packet at its first crossing into a neighbor's streaming leaf,
after applying any periodic wrap. Its remaining time, event count, random
state and census index continue on the next owner. Conversion at a thick
neighbor deposits energy there while the reflected packet stays local.
[Shift](https://www.sciencedirect.com/science/article/pii/S0306454921005636)
also partitions Monte Carlo histories by domain.

Each [diffusion owner](../src/mcfld/cuda_diffusion.cu) keeps its matrix and
vectors on the device throughout a solve. As in
[GPU HPCG](https://developer.nvidia.com/blog/optimizing-high-performance-conjugate-gradient-benchmark-gpus/),
the matrix product uses neighboring vector entries. Here HPX transports
only requested entries between owners during each product. The coordinator
combines scalar contributions in locality order and makes the convergence
and restart decisions for all owners together.

## CUDA

Build with a CUDA toolkit supporting your GPU. The kernels use double
precision and require compute capability 6.0 or later. Set the CMake
architecture to match the target GPU, for example 86 for SM 8.6.

```sh
cmake -S . -B build_gpu -DCMAKE_BUILD_TYPE=Release -DOCTOII_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=86
cmake --build build_gpu --target octoII mcfld_cuda_tests
./build_gpu/octoII --run.problem=mcfld --amr.levels=1 --mcfld.cuda=true --run.finalTime=.04
ctest --test-dir build_gpu -R '^McfldCuda[.]' --output-on-failure
```

`mcfld.cuda=true` forces both device solvers. Otherwise a CUDA build uses
[the project-wide backend selection](CUDA.md#selecting-a-device) on whole
leaves and adaptive cut cells. In `auto` mode the initial leaf count selects
the backend for the entire run. Uniform cut cells and distributed uniform
runs require CPU transport. An explicit
`mcfld.cuda=true` request fails on a CPU-only
build or when no suitable device is available. On both mesh types the
CUDA transport kernel follows histories, including scattering, absorption,
periodic crossings, moving interfaces and the two incident energy moments.
A warp refills completed lanes from a work queue. Each history writes its
own census slot. Tallies are accumulated in double precision and can differ
in the last bits when the order of atomic additions changes.

For adaptive planar cuts add `--mcfld.subcellInterface=true` to the
single-locality or distributed CUDA command above. From the frozen
extinction coefficients CUDA reconstructs planes, both clipped volumes
and diffusion centroids. It clips shared and streaming apertures, including
the embedded section and each HPX owner's entry polygons. A coarse/fine
pair uses the fine face. Both images use the same coupled area. The host
orders the faces, computes optical resistance and moving-frame acceptance,
and assembles the diffusion rows. Geometry uses batches of at most 2048
leaves or candidate faces, with no extra locality exchange. Each CUDA packet owner tests the
embedded plane against the Cartesian crossing, resolves the receiving
aperture and handles conversion, reflection, recoil and streaming placement.
The original incident weight and direction follow migrating histories
when analog tails are enabled. The checkpoint stores the physical state.
The next transport rebuilds the device views after restart or a regrid.

The [CUDA diffusion solver](../src/mcfld/cuda_diffusion.cu) applies a sparse
matrix in compressed row storage and uses Jacobi-preconditioned conjugate
gradients. It combines matrix application and the first stage of the inner
product, and combines solution and residual updates with the residual
norms. [Rupp et al.](https://arxiv.org/abs/1410.4054) discuss kernel fusion
in iterative GPU solvers. On a single locality the host checks a small
status record every four iterations. The GPU stops updates as soon as the tolerance is met.
It recomputes the true residual before accepting convergence. The host also
checks the final residual and positivity against the assembled system.

The host owns mesh adaptation, material and gas updates, source and
leakage sampling, coupled iteration, rollback and output. Packet scratch
is sized per batch. The packet limit applies on both backends.

## Numerical method

The [public C++ interface](../include/mcfld/core.hpp) exposes `Config`, `Grid`,
`Radiation` and `Diagnostics`. Fill gas, radiation and prescribed mass
opacities or call `initializeProblem`. Initialize the packet census once with
`Radiation::initialize`. Use `advanceStep` for gas and radiation together,
or `Radiation::step` for the radiation and material exchange alone. Keep the
same configuration and grid geometry. The C++ step takes a dimensional
duration in seconds.

* The gas half-steps use primitive MUSCL reconstruction, Rusanov fluxes and
  SSP RK2. Diffusion pressure, advection and compression use the comoving
  field. The full radiation step owns the current at a streaming interface.
* The [packet solver](../src/mcfld/transport.cpp) uses continuous absorption,
  isotropic physical and effective scattering and a centered Fleck factor.
  For volumetric heat capacity ρcᵥ, β = 4aT³/(ρcᵥ) and
  f = 1/(1 + αβcσₐΔt). The effective absorption is fσₐ. Material exchange
  transforms each lab weight by one Doppler factor, while a comoving energy
  density on the lab time slice uses two. Replays iterate the gas velocity
  to the midpoint when hydro is active.
* The diffusion flux is −c∇E₀/(3σₜ). The two half-cell optical resistances
  determine one common face conductivity. A Jacobi-preconditioned conjugate
  gradient solve checks its true residual. For cut cells the unknown is
  scaled by the square root of the diffusion volume relative to the
  root-cell volume to preserve symmetry across level changes.
* The [moving P1/Marshak match](../include/mcfld/moving_interface.hpp) uses
  boosted half currents. At rest, for cell optical thickness τ, the transmitted
  fraction is p = 8/(3τ + 4) and the outward leakage speed is q = 2c/(3τ + 4).
  An isotropic field balances because pc/4 = q. By default, the residual weight
  reflects. Inadmissible hybrid interfaces revert to packet transport.
* A packet arriving at time t after the start of a step contributes its
  projected energy density to I and that density times (1 − t/Δt) to J.
  The centered solve uses α = 1/2 and M = J. Replaying the same random
  streams couples emitted packets and incident radiation within the step.
  With stage value E*, the endpoint is
  `(E* - (1 - α) Eold)/α + I - M/α`. This uses the actual M in the solve.
  A stiff negative endpoint triggers a backward Euler retry with α = 1 and
  M = I. Recoverable failures subdivide the interval.

MCFLD uses its own finite-volume gas step.
It does not implement DG transport, reduced light speed, frequency
groups or self-gravity. The standalone project's moving
self-gravitating star requires additional gravity and initialization machinery.

## Experimental P1 interface

Choose `--mcfld.p1Interface=true` for full packet conversion in a single-locality
CPU hybrid run. Both whole faces and `--mcfld.subcellInterface=true` are
supported, including octree subfaces. The default still splits incident
packets. The two choices use the same cell-depth criterion and ordinary
diffusion operator. Restart with the same choice. Explicit CUDA, distributed
transport and forced pure modes reject this option.

At a streaming-to-diffusion crossing, end the packet history and transfer
the full incident energy to the radiation ledger, reserving material work
and applying the incident momentum. Streaming-to-streaming crossings are
unchanged. For each interface aperture let I be the incident energy over
one flight interval. At rest, for centroid-to-face optical depth d, define

```text
p = 4 / (3 d + 2)                 q = c / (3 d + 2)
Q = q E_stage A Δt               O = Q + (1 − p) I
```

This is the same Marshak net current as the split scheme. Only the total
outgoing energy O is sampled. The stage uses p times the incident arrival
moment (p I for backward Euler). The endpoint charges the exact outgoing
correction used on that replay. Each struck aperture tracks incident energy
and its first remaining-time moment independently. Replays iterate both as
well as the existing cell moments and gas velocity. Emission samples uniform
leakage plus the positive response at its mean arrival time. For a negative
response it samples a bounded uniform interval centered on the combined
mean. These choices preserve the first time moment in expectation and
discard finer time structure.

The face-normal P1 approximation fits both half currents. In the stationary
case the crossing density on 0 < μ < 1 is proportional to
`μ [2(O + I) + 3 μ (O − I)]`. A moving face in the material frame uses
the boosted normal, crossing cone and existing moving current coefficients.
The approximation omits tangential flux. A negative outgoing intensity,
inadmissible time moment or negative total causes rollback and a conservative
switch of the affected cell to packets for that interval. No packet weight
is clipped. A thin diffusion fragment can therefore remain in diffusion
even when p exceeds one.

Compare `mc_to_diffusion - diffusion_to_mc` for net exchange. Both gross
counters include the returned energy in P1 mode. The new emission angles,
positions and times can change subsequent histories. [Densmore (2006)](https://doi.org/10.1016/j.anucene.2005.11.007)
compares Marshak and asymptotic matching under anisotropic illumination.
Angular accuracy under strong companion irradiation requires a separate
transport reference.

The matched pulse in `Mcfld.P1AndSplitCpuPulseEnergyBudgets` records the
gross currents, net transfer, crossings and final packet count in GoogleTest
XML. For the 100 cm cube with 4³ cells, eight packets per cell, seed 42 and
two steps of 0.02 L/c, the optimized CPU run gave

| Interface | In (erg) | Out (erg) | Net into diffusion (erg) | Crossings | Final packets |
| --- | ---: | ---: | ---: | ---: | ---: |
| Split | 9.845208 | 0.502587 | 9.342621 | 140 | 1,024 |
| P1 | 189.520258 | 180.177637 | 9.342621 | 140 | 1,011 |

Repeating this configuration with paired seeds 0 through 63 on MrCharlie
(GCC 13.3, CPU, double precision) gave a mean net transfer of 11.0360244858 erg
for both methods. The largest paired difference was below 1.64e-13 erg.
The maximum relative total energy change was below 8e-16 in both runs.
This short test checks conservation and the current match. It does not
measure runtime or the effect of sustained, anisotropic irradiation.

## Sphere convergence limits

The local CPU solver checks diffusion cell moments, P1 face currents when
enabled, and the material frame velocity when hydro is active. If a source
iteration exhausts its pass budget (100 by default), the solver restores the
state and retries at half the timestep. After 12 halvings a failed source solve reports the
pass count and the checks that still failed on the last attempt. Energy
balance alone cannot establish convergence of these quantities.

Two sphere configurations can require repeated retries even with the default
seed. Use `--run.problem=mcfld --run.mode=sphere` with the options below.

| Options | Observed limitation |
| --- | --- |
| `--grid.cellsPerAxis=8 --grid.boxLength=1e13 --run.finalTime=2 --mcfld.hydro=true --mcfld.subcellInterface=true` | The material frame velocity can oscillate outside its tolerance after the cell moment has converged. Whole-cell faces avoid this stall in this case. |
| `--grid.cellsPerAxis=16 --run.finalTime=.25 --mcfld.p1Interface=true` | Replaying sampled packets can cycle through the same face currents and cell moments. Increasing the iteration count alone cannot resolve an exact cycle. The default split interface completed this case. |

Combining P1, hydro and planar cuts introduces a separate risk **if the
radiation step succeeds**. Reclassification can leave a very small diffusion
fragment. The second hydro half-step then recomputes the CFL bound with the
local rate divided by the diffusion volume fraction. A fraction near 10⁻⁷
can force many gas substeps. The solver aborts if a half-step would require
more than 100,000 substeps. This limit is independent of the radiation
retry limit.

## Verification and references

```sh
cmake --build build --target mcfld_tests octoII
ctest --test-dir build --output-on-failure -R '^(Mcfld(Amr|Mesh|Regrid|Clock|Subcycle)?[.]|Problems[.]Mcfld|AmrDistributed[.]Mcfld)'
```

The [octree](../tests/test_mcfld_mesh.cpp), [coarse–fine](../tests/test_mcfld_amr.cpp)
and [regridding](../tests/test_mcfld_regrid.cpp) tests check 2:1 balance,
unequal-volume diffusion, gas conservation and photon ownership.
[Hydro](../tests/test_mcfld_hydro_subcycle.cpp) and
[radiation](../tests/test_mcfld_clock.cpp) tests check level clocks and
coarse–fine synchronization. Configure `OCTOII_AMR_LAUNCHER` for the
[HPX comparison](../benchmark/check_mcfld_hpx.py), or run it directly with
`python3 benchmark/check_mcfld_hpx.py ./build/octoII --launcher hpxrun.py`.
It compares the leaf fields, mesh, counters and energy budget against one
locality for each partition policy. With a CUDA build and a GPU visible
on every locality, add `--cuda` to compare distributed CUDA with both
serial CPU and serial CUDA. The corresponding CTest is
`AmrDistributed.McfldCuda`. The [device tests](../tests/test_mcfld_cuda.cpp)
also exercise the event limit and reflection at an off-owner interface.

The [solver regressions](../tests/test_mcfld.cpp) include the 4³ comparison,
vacuum rays, variable-opacity diffusion, equilibrium, timed packet arrival,
material recoil, a planar half-cell, switching and rollback. In the two-step
comparison with seed 42, the original CPU solver recorded 1,024 surviving
packets, 140 crossings, 9.84520820011 erg entering diffusion and 0.50258709946
erg returning to transport. Matching these samples checks the port. It does
not measure Monte Carlo sampling uncertainty or establish convergence.

[Fleck and Cummings](https://doi.org/10.1016/0021-9991%2871%2990015-5) introduced
implicit Monte Carlo. [N’Kaoua](https://doi.org/10.1137/0912028) coupled a
matrix Monte Carlo method to deterministic Rosseland diffusion.
[Densmore](https://doi.org/10.1016/j.anucene.2005.11.007) compared interface
conditions. [Roth and Kasen, equations 23–31](https://arxiv.org/abs/1404.4652)
give the photon transformations. The fixed-face match, arrival-time replay
and treatment of cut cells here follow the original MCFLD implementation.
