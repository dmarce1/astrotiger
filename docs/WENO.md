# Finite-volume WENO

Set `--hydro.reconstruction=weno` to evolve cell averages and reconstruct
Legendre polynomials for the modal solver's quadrature, boundary conditions,
source terms and Riemann solvers. The default is `modal`. The choice travels
with the other physics options to HPX workers.

```sh
./build/octoII --run.problem=sod --hydro.reconstruction=weno --hydro.integrator=rk
./build/octoII --run.problem=sod_3d --amr.levels=1 --amr.subcycle=true \
    --hydro.reconstruction=weno --hydro.integrator=ader
./build/octoII --run.problem=alfven_wave --amr.layout=octree \
    --hydro.reconstruction=weno --hydro.integrator=ader
./build/octoII --run.problem=gaussian_pulse_m1 --hydro.reconstruction=weno
./build/octoII --run.problem=crossing_beams_3d_m2 --grid.order=3 \
    --grid.cellsPerAxis=8 --hydro.reconstruction=weno
```

Use the same grid orders, boundary conditions and time integrators supported by
the corresponding modal problem. In particular, MHD uses ADER on periodic
patches. Special-relativistic hydro uses RK. In `radiation_hydro_3d` WENO
reconstructs the gas on its own AMR mesh. The independent radiation mesh
keeps its M1 finite-volume transport. Radiation retains its IMEX stages
or, for the P2 crossing beams and emitting spheres, SSPRK3. The independent
first-order and slope-limited finite-volume benchmarks and nodal solvers
have separate discretizations. Unsupported problem selections report an error.

## Spatial and temporal discretization

The [reconstruction](../include/weno.hpp) fits polynomials to **cell averages**.
One [CWENO polynomial](https://arxiv.org/abs/1607.07319) covers the entire cell,
so predictor, source and face evaluations share a reconstruction. We use
[CWENOZ indicators](https://arxiv.org/abs/1811.08688) through order seven,
with central linear weight 3/4 and equal weights for the remaining stencils.
Each line uses differences scaled by its maximum absolute average, including
the center. Its regularization is bounded below by machine epsilon.
Order one is piecewise constant. Order N uses 2 floor(N/2) + 1 cells per
axis. Even orders discard the last coefficient. Successive dimension sweeps
retain the requested total-degree or tensor basis, including mixed modes.

* RK reconstructs the current stage before transport. IMEX radiation applies
  its implicit source to that reconstructed stage.
* ADER reconstructs the initial state for the local space-time predictor.
  The corrector integrates the numerical flux and sources against the
  constant test function. See [Dumbser et al.](https://arxiv.org/abs/1511.04728).
* Gas and partial densities use the existing admissibility and conservative
  species corrections. In the uniform Newtonian RK reconstruction, a
  density lower bound below the cell mean times the square root of machine
  epsilon triggers the same fallback to the cell mean used on patches.
  This prevents unresolved contacts from setting the next step through an
  artificially large sound speed. CT preserves the staggered representation of the
  magnetic field. GLM uses the reconstructed magnetic field and the existing
  cleaning source.
* On 2:1 patches, a coarse cell restricts neighboring child averages. A fine
  cell samples the average over the corresponding part of a reconstructed
  parent. Reconstruction includes edge and corner neighbors. Subcycling
  reuses the solver's time predictors and conservative flux registers.
  See [ADER-WENO with local time stepping](https://arxiv.org/abs/1212.3585).

The general grid keeps modal work arrays for dense output, predictors, source
coupling and checkpoint interoperability. Higher coefficients are regenerated
from means. The P2 Cartesian radiation path stores only the means between
stages.

## CUDA

Build with `-DOCTOII_CUDA=ON`. The same reconstruction and integrator
options work with the CUDA backend.

```sh
OCTOII_CUDA=1 ./build/octoII --run.problem=sod --hydro.reconstruction=weno --hydro.integrator=rk
OCTOII_CUDA=1 ./build/octoII --run.problem=sod_3d --amr.levels=1 --amr.subcycle=true \
    --hydro.reconstruction=weno --hydro.integrator=ader
cmake --build build --target cuda_weno_tests weno_tests
ctest --test-dir build --output-on-failure -R '^CudaWeno'
OCTOII_CUDA=1 ./build/weno_tests
```

The [CUDA kernel](../src/cuda_weno.cu) reconstructs total-degree P1 and P2
polynomials from double-precision averages in one to three dimensions.
It reads periodic neighbors directly or accepts a one-cell halo prepared
on the host. Each axis pair supplies one P2 mixed mode, with the later
axis reconstructed first. A block transfers its input means once and
returns the nonconstant modes once. The host retains the original means
and applies the existing admissibility checks.

* On periodic uniform grids and single-locality 2:1 patches, P2 Euler uses
  CUDA for RK fluxes or the ADER predictor and corrector. The host schedules
  reconstruction before each stage or predictor and at each accepted
  endpoint. The stage path retains the histories for AMR subcycling.
  Two-dimensional SRHD supports RK. Periodic P2 M1 supports split RK
  derivatives.
* The patch MHD solver offloads RK interior fluxes and electric moments
  or the ADER predictor for cells starting an interval. The host handles
  the ADER corrector, interfaces, cleaning and CT synchronization. A waiting
  parent keeps its predictor until its children catch up.
* Multi-species and distributed hydro keep their existing host transport
  schedule with CUDA reconstruction on eligible blocks. Physical boundary
  laws, halo exchange and time interpolation stay on the host. Higher
  orders, tensor bases and the separate Cartesian radiation reconstruction
  use the CPU. WENO bypasses fused DG updates that would evolve old slopes.

## Verification

```sh
cmake --build build --target weno_tests octoII_tests octoII
ctest --test-dir build --output-on-failure -R '^(Weno|Problems\.(Weno|InvalidReconstruction|UnsupportedWeno))'
```

The standalone `amr_benchmark`, `hydro_benchmark` and `subgrid_benchmark`
drivers accept `--reconstruction=weno`. For manufactured solutions, use a build with `OCTOII_BUILD_MMS=ON`.
The standalone convergence driver accepts `--reconstruction=weno` with
`--integrator=rk` or, for `--mode=hydro`, `--integrator=ader`.

When `OCTOII_AMR_LAUNCHER` is configured, run the two-locality restart
check with `ctest --test-dir build -R '^AmrDistributed.WenoSpecies$' --output-on-failure`.
This compares serial checkpoints with distributed RK and ADER runs through
subcycling, restart, regridding and redistribution of the partial densities.
