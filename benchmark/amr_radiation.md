# Radiation transport on adaptive patches

The [finite-volume solver](../include/amr_radiation.hpp) advances radiation
moments on the actual leaf cells. It supports these periodic runs.

| Problem | Domain | Closure | Sources |
| --- | --- | --- | --- |
| `radiation_front` | Unit interval | M1 | Free transport |
| `streaming_front_mN` | Cube from −1 to 1 | M1, M2, M3 | Free transport along x |
| `streaming_wave_mN` | Same cube | M1, M2, M3 | Free transport along (2, −3, 1) |
| `gaussian_diffusion_mN` | Same cube | M1, M2, M3 | Isotropic scattering |

Use `N=1`, `2` or `3` in the problem name. A positive `--amr.levels`
enables refinement. The `patch` layout clusters buffered tags. The
`octree` layout uses fixed-width leaves and splits each flagged block
into eight children in 3D or two in 1D. With zero levels, `octree`
partitions the uniform grid into blocks. The default of zero levels
with `patch` retains the original drivers.

```sh
./build/astrotiger --run.problem=radiation_front --grid.cellsPerAxis=64 \
  --amr.levels=2 --amr.regridInterval=1 --amr.subcycle=true \
  --run.finalTime=0.05 --output.enabled=false

./build/astrotiger --run.problem=streaming_front_m3 --grid.cellsPerAxis=16 \
  --amr.layout=octree --amr.blockSize=2 --amr.levels=1 \
  --amr.subcycle=true --run.finalTime=0.01 --output.enabled=false \
  --amr.parallel=true --hpx:threads=4 --hpx:use-process-mask
```

For a sequential comparison use `--amr.parallel=false`. Run the same
adaptive problem and grid settings in both cases. The original uniform
streaming solver saves only distinct phases and the Gaussian solver uses
reflection symmetry. An adaptive run covers the whole domain and may use
considerably more memory than these uniform reference runs.

## Multiple HPX localities

All four families above support `--amr.distributed=true` with either
time-stepping mode. For an HPX build with the MPI parcelport, try

```sh
mpiexec -n 2 ./build/astrotiger --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
  --run.problem=radiation_front --grid.cellsPerAxis=64 --amr.levels=2 \
  --amr.subcycle=true --amr.regridInterval=4 --run.finalTime=0.05
```

The console builds the initial mesh and performs regrids, global diagnostics
and CSV output. The [launcher](../src/amr_radiation_launch.cpp) sends each
worker the patch bounds and the full moments of its own cells. Each worker
reconstructs the same Morton ordering and partitions by cell count, weighted
by the number of substeps when subcycling. A single patch stays on the console.
The console retains the synchronized solution until every worker completes
the batch. A batch ends at the next regrid or the final time. A positive
`--amr.batchCycles` sets an additional limit in complete coarse steps.

Like the [RAMSES ghost exchange](https://ramses-organisation.readthedocs.io/en/latest/dev_docs/lecture/mpi.html),
each locality refreshes the remote states it needs for the update. A donor
cell is sent at most once per peer per active step. Coarse states remain
cached during finer substeps. For a face split between two owners, both
compute the same oriented flux and apply their own side of the update.
This saves a second exchange of fluxes. The planar streaming front only
uses x faces. If no active face crosses a locality boundary, all workers
skip the halo exchange and advance independently until the next gather.

`halo_bytes` and `halo_buffers` count moment data sent between owners
and nonempty source-to-destination buffers. `transfer_bytes` and
`transfer_buffers` count remote batch requests and replies, including
the compact topology, interval, fields and scalar counters. These are
logical payloads. They exclude collective control traffic, serialization
framing and transport headers. The counts are independent of CSV output.

## Interface update

[Rosdahl et al., §5.3](https://arxiv.org/pdf/1304.7126#page=16) refined
M1 photon moments with the mesh and applied partial updates from the fine
level to the neighboring coarse cells. Here a newly refined cell inherits
its parent average. Coarsening volume-averages **every** evolved moment.
The transport scheme is first order. M1 uses the existing HLL flux and
M2/M3 use the existing entropy closures and unit-speed Lax–Friedrichs flux.
The Gaussian pulse uses implicit Euler damping of flux, traceless pressure
and third moments. Its M1 interface optical depth uses the center separation.

One oriented numerical flux on each fine face contributes with opposite
signs to the two neighboring cells. The factor on each side is the fine
face area times the fine step duration divided by that cell's volume and
the reduced light speed ratio. Thus a mixed subface adds a factor of 1/8
on the coarse side in 3D, or 1/2 in 1D. The parent state supplying boundary
values stays fixed until both child steps finish. This directly accumulates
the [area- and time-weighted fine flux](https://amrex-codes.github.io/amrex/docs_html/AmrCore.html)
without storing a second flux for the coarse cell.
The default step is synchronized. With `--amr.subcycle=true`, the coarsest
occupied level determines the cycle length, and each finer level takes
twice as many steps as its parent. The reduced light speed ratio applies
to both transport and scattering.

## Tagging and diagnostics

Both sides of an energy jump are tagged. Divide the absolute jump by
the larger energy for the front and wave, or by the imposed Gaussian
amplitude 0.01 to resolve the perturbation on a unit background.
Refine at `--amr.threshold` and retain refinement at half this threshold.
Regrid only at cycle boundaries. Zero `--amr.regridInterval` freezes the
initial adapted grid.

The drivers report active cells, number of patches, finest occupied
level, layout changes, fine steps and total cell updates. They check
volume-weighted energy conservation and also total directed flux in free
transport. The streaming cube runs report the volume-weighted energy L²
error against the translated analytic cell averages. Gaussian diagnostics
use the conserved mean energy. CSV output includes the cell center,
radiation energy and flux components, level and cell width for each leaf
cell. Rows are in patch order. These drivers use neither hydrodynamic
checkpoint files nor ADER. Physical boundaries, gas exchange and multigroup
transport remain separate drivers.

[Unit tests](../tests/test_amr_radiation.cpp) cover the slab, mixed-level
beam transport, coarsening, reduced light speed, cell update counts and
the match to uniform M2/M3 transport and scattering for each moment.

The [parallel regression](../tests/check_amr_radiation_parallel.cmake)
runs the 1D front, all three 3D streaming fronts and the scattering M1
pulse twice with two HPX threads. Only `--amr.parallel` changes between
runs. The fronts use subcycling and the pulse uses synchronized steps.
Each run checks for multiple patches and refinement, with regridding
enabled every cycle. The test compares work counts and the complete
17-digit CSV output byte for byte via SHA-256. This covers leaf geometry,
energy and flux. Higher moments are internal to the solver and are
covered separately by the unit tests.

```sh
ctest --test-dir build -R '^Problems[.]AmrRadiationParallel$' --output-on-failure
```
