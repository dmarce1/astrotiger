# Distributed MHD patch interiors

Run the patch or octree driver with `--amr.distributed=true` and two or
more HPX localities. This example assumes an MPI-enabled HPX build with
one worker thread in each process's CPU mask.

```sh
mpiexec -n 2 ./build/astrotiger --hpx:localities=2 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=alfven_wave_3d --grid.cellsPerAxis=8 --amr.levels=1 \
  --amr.distributed=true --amr.subcycle=true --hydro.integrator=ader \
  --hydro.mhdCleaning=ct --run.finalTime=0.0001 --checkpoint.interval=1
```

The same path supports `rk`, `glm`, and `--amr.subcycle=false` independently.
It handles the existing 2D order-two and order-three patch solvers and the
3D order-three solver. Uniform 1D tubes retain their original driver.
For a comparison, run the same problem in a separate directory on a single
locality with `--amr.distributed=false --amr.parallel=false`. Use
[compare_patch_fields.cpp](compare_patch_fields.cpp) to compare the patch
table, every field mode, and any CT background and potential datasets
between the two checkpoints.

## Work and synchronization

[Stone et al.](https://doi.org/10.3847/1538-4365/ab929b) describe the
matching of both face fluxes and edge electromotive forces on refined MHD
meshes. [Schive et al.](https://arxiv.org/abs/1712.07070) overlap AMR
patch computations with transfers. AstroTiger uses these ideas with
HPX actions and its [DG predictor and CT representation](amr_mhd_ader.md).

The console locality assigns whole patches in weighted Morton order.
Each active owner evaluates the volume quadrature and every Riemann solve
strictly inside its patches. ADER owners also build their local predictors.
Remote owners return modal residuals and CT electric coefficients.
The console computes its own patches while those actions run and recomputes
only the boundary-cell predictors needed for shared faces and limiting.
It applies the returned contributions before computing interpatch fluxes
in the original order. Flux registers, inactive CT donor rings, electric
quadrant sums and hanging traces remain on the console.

The console retains the full mesh, advances the clocks, checks admissibility
and handles regrids, output and restart. A failed remote physical check
rejects the whole interval. All outstanding actions finish before retry.
Regridding or restart can change the partition without changing the
checkpoint format. A single patch cannot occupy multiple localities.
Distributed MHD uses CPU kernels. The existing CUDA path remains available
in a single-locality run.

## Communication cost

Each active remote locality gets one job and returns one reply per RK
derivative or ADER quadrature interval. GLM skips waiting interiors.
CT uses the finest quadrature clock for shared edge circulation. A waiting
CT parent sends its frozen potential and the partial fluid residual, so
the owner continues the original sum in exactly the same order. This
per-stage dependency means `--amr.batchCycles` does not combine MHD stages.

For $M$ DG modes and $D$ spatial dimensions, a GLM cell sends and receives
$9M$ doubles in each direction. A CT cell sends and receives
$(8-D)M + K$ doubles per direction, where $K$ counts stored potential
coefficients. A waiting CT parent adds $(8-D)M$ doubles per cell to the
request. Batches include one small header and the level and extents of
each patch. Neither global coordinates nor face tables travel with the jobs.

The driver reports `transfer_bytes` for logical request and response data
including patch descriptors, and `transfer_buffers` for their combined
count. These exclude HPX and transport framing. `remote_cells` counts
remote cell evaluations across stages and retries. Separate halo counts
are zero because the console solves all interpatch interfaces. This
decomposition trades full interior transfers for a single synchronized
copy of coarse/fine flux and CT state. It still requires enough memory
for the complete mesh on the console.
