# Fixed AMR benchmarks

The following benchmarks run on CPUs with one fixed level of 2:1 refinement.
Use `--run.catalog` to check the executable. The `available` flag covers
the uniform driver. The `distributed_amr` flag and `distributed_amr_layouts`
describe the AMR entry point in that build. The catalog's default width and
order refer to the uniform driver.

## Selecting a mesh

For a single locality, this command runs a manufactured hydro solution on a
mixed octree mesh. It requires a build with `OCTOII_BUILD_MMS=ON`.

```sh
octoII --run.problem=mms_hydro --run.finalTime=0.04 \
  --grid.cellsPerAxis=8 --grid.order=1 --amr.layout=octree --amr.blockSize=2 \
  --amr.levels=1 --amr.ratio=2 --amr.threshold=0.5 --amr.partition=level \
  --amr.subcycle=false --amr.regridInterval=0
```

Use the same AMR flags for the other benchmarks. On multiple HPX localities
add `--amr.distributed=true`. For patches select `--amr.layout=patch` and
omit `--amr.blockSize`. The default block width is four. Octrees accept two
or four, with additional even divisors for nuclear parcels.

Leave batching, subcycling, mesh motion, regridding, additional physics and
checkpoint restart off. Omit `--checkpoint.interval` or set it to zero.
Use `--output.enabled=false` for diagnostics without files.
Only the particle case accepts a positive `--output.interval`.
To select the uniform solver, omit the mesh refinement flags.
Distributed uniform gravity and particle runs still use their original options.

## Static gravity

`gravity`, `binary_potential`, `gravity_prism` and `maclaurin_spheroid`
require `OCTOII_DISTRIBUTED_GRAVITY=ON` for AMR. Use a 3D box of positive
finite length, a power of two from 16 to 128 cells per axis (default 32)
and order 2. Choose `--run.mode=multipole` or leave the mode empty.
Keep `--gravity.solver=multigrid` and omit `--run.finalTime`.
The multipole degree ranges from 0 to 16 and defaults to 4.

At threshold 0.5, the central half of each axis defines the refined cube.
The isolated solve uses an auxiliary uniform grid with twice the base width.
The solver averages potential and acceleration back to the physical leaves.
Thresholds above one select coarse leaves with the same auxiliary solve.

## Collisionless particles

`dark_matter` uses periodic multigrid in a unit cube. Choose order 2 and a
power of two from 8 to 128 cells per axis (default 32). The default sphere,
`wave` and AMR-only `boosted_wave` are supported. The waves require a cubic
particle count of at least eight. For a periodic crossing use
`--run.mode=boosted_wave --grid.cellsPerAxis=8 --initial.particleCount=216`
with `--initial.totalMass=0.01 --run.finalTime=0.24 --output.interval=1`.
The boosted wave adds a uniform velocity of 0.5 along x.
The AMR driver excludes 2LPT, expansion, light cones and ROCKSTAR.
At threshold 0.5 it refines the low octant. Above one it uses a uniform
coarse mesh for comparison.

## Manufactured solutions

`mms_hydro`, `mms_radiation` and `mms_coupled` use the periodic unit cube.
Choose 8, 16 or 32 base cells per axis. The adaptive default is 16 cells
and first-order finite volumes. Set `--grid.order=2`, `3` or `4` for a
discontinuous Galerkin solution with total polynomial degree one less
than the order. Use the same mesh flags as in the example above.
All levels advance together with explicit Runge–Kutta transport. The
coupled solver uses the native IMEX stages for local gas–radiation exchange.
Each coarse face receives the area-weighted projections of the four fine
fluxes. Owners exchange traces or, for several sides, one donor polynomial.

CSV columns start with the cell location and means. Higher orders append
the same fields with suffixes `_m1`, `_m2` and so on in graded Legendre
order. The reported relative L2 norm integrates the polynomial on each
leaf using independent five-point Gauss quadrature per axis. It excludes
the auxiliary entropy tracer. Silent runs return norm sums and counters
without gathering the solution.

Use `--run.problem=mms --run.mode=hydro` to select the hydro case by alias.
The alias defaults to coupled evolution with RK. The uniform solver retains
orders 1 through 4 and the hydro default with ADER.

The gas cases require `hydro.dualEnergy.pressureSwitch` at most 0.001 and
`hydro.dualEnergy.updateSwitch` at most 0.1. The two radiation cases accept
`--radiation.clightRsla`. Keep all other radiation controls at their defaults.
Refinement selects the low octant at threshold 0.5 and no cells above one.

## Constant-density nuclear parcels

`nuclear_burn` requires `OCTOII_NUCLEAR_NETWORK=aprox13` for AMR.
The uniform problem remains a single zone for any compiled network.
The adaptive mesh covers a unit interval with 8 to 16384 base cells,
order 1 and a block width dividing the base width. The default width is 24.
Each leaf evolves for the requested time in seconds using `burn.density`
and `burn.fuel`. Set a positive base `burn.temperature` below 10¹¹ K.
The center of the slab starts up to 25% hotter than the base value.
All local temperatures must remain in the network's valid range.

At width 24 and threshold 0.5, four-cell octree blocks give 32 leaves and
patches give 40. The solver restricts the results to parents by mass.
For a helium test use `--burn.fuel=He-4 --burn.density=1e7` with
`--burn.temperature=1e9 --run.finalTime=1e-8`.
