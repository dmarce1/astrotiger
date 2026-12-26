# HPX patch execution

Set `--amr.parallel=false` for sequential patch execution. The default
`true` uses HPX when two or more worker threads are available. One patch,
one worker and standalone library use outside HPX take the serial loop.
`--amr.distributed=true` separately enables [multi-locality Euler](amr_distributed.md).

[Octo-Tiger](https://arxiv.org/abs/2412.15518) uses HPX tasks on adaptive
mesh blocks. [AMReX](https://arxiv.org/abs/2009.12009) partitions work
on rectangular grids and separates data movement from local computation.
Here the local scheduler starts at most one additional task per available
worker and lets the caller help consume the same queue. The worker count
bounds future storage even for thousands of blocks. Every task joins before
the next phase or exception propagation. Independent local work includes
predictors, volume terms, limiting and snapshot speeds. Regridding and I/O
still occur at synchronized boundaries.

Euler face lifts follow an ordered schedule. The next face touching a
cell waits for the last contribution to that cell, so a parallel wave
never writes one residual twice. Coarse/fine flux registers keep their
original indices. Both modes call the same compiled numerical callback. Allowing the
compiler to inline only the serial call can change where multiply-adds
fuse and introduce [rounding differences](https://docs.nvidia.com/cuda/floating-point/index.html).
The CFL maximum and reported totals retain deterministic order. MHD instead preserves ordered boundary and electric-field work.
The [MHD](amr_mhd_ader.md), [gravity](amr_gravity.md) and
[radiation](amr_radiation.md) notes describe their numerical scope.
[Zanotti et al.](https://arxiv.org/abs/1504.07458) discuss local time
stepping in relativistic AMR and [CASTRO](https://iopscience.iop.org/article/10.1088/0004-637X/715/2/1221)
describes AMR with general equations of state and gravity. The relativistic
and Helmholtz adapters here use the existing Runge–Kutta solver.

## MrCharlie CPU benchmark

Measured on local commit `e582e687cddeecf8ee07d82747b153ef43c9683d`
before the distributed and concurrent branch changes. The CPU was an
Intel Xeon Gold 5118. The build used GCC 13, Release `-O3 -march=native`,
HPX, Helmholtz enabled, MMS disabled and APEX disabled. Four HPX workers
were pinned individually to CPUs 18–21, with siblings 42–45 reserved.
One-second host samples showed no competing builds or known solver jobs.
The busiest sibling had five non-idle clock ticks during a 38.1 s run.
Another project transferred less than 7 KiB by SSH at the transition from
2D octree to the 3D warmup. The global benchmark and per-core locks were held.

The same binary alternated sequential and parallel runs. The serial path
used a single executing patch loop in the same four-worker runtime. Idle
HPX workers can spin. Timings cover evolution plus any regridding at
cycle multiples of four, excluding setup, initial refinement, output and
checking. Each case discarded one pair for warmup. The table divides the
median serial wall time by the median parallel wall time for the identical
case. Each variant checks conservation and compares all final modal
coefficients bitwise, patch geometry, time, update and fine-step counts
and the number of layout changes with the serial reference. All 152
measured runs passed. See the [individual samples](hpx_patches.csv).

| Problem and layout | Final patches | RK sync | RK subcycled | ADER sync | ADER subcycled |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64² Sod clustered | 5 | 2.08× | 1.92× | 2.22× | 2.06× |
| 64² Sod octree | 448 | 2.79× | 2.69× | 3.47× | 3.48× |
| 12³ Sedov clustered | 1 | 1.002× | 0.998× | 1.003× | 1.010× |
| 20³ Sedov clustered | 7 | 1.53× | 1.29× | 1.49× | 1.26× |
| 12³ Sedov octree | 76 | 2.84× | 2.62× | 3.47× | 3.57× |

Clustered 12³ refined the entire mesh, leaving a single patch and no
patch concurrency or temporal subdivision. At 20³ the largest patch
limits load balance. The octree and clustered layouts do different amounts
of work, so compare each speedup only to its own serial counterpart.

### Reproduce

```sh
cmake --build build --target hpx_patches
export APEX_DISABLE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run_patches() {
    taskset -c 18-21 ./build/hpx_patches --hpx:threads=4 --hpx:use-process-mask --levels=1 "$@"
}
run_patches --width=64 --cycles=6 --repeats=5
run_patches --width=64 --cycles=6 --repeats=5 --octree
run_patches --width=12 --cycles=4 --repeats=3 --volume
run_patches --width=12 --cycles=4 --repeats=3 --volume --octree
run_patches --width=20 --cycles=2 --repeats=3 --volume
```

For the driver comparisons, build `astrotiger` and `compare_patch_fields`,
then run `python3 benchmark/check_hpx_patches.py build/astrotiger`.
Add `--skip-helmholtz` for a build without the EOS. The driver writes
temporary HDF5 checkpoints and compares the complete datasets and scalar
metadata. The separate `Problems.AmrRadiationParallel` test compares
radiation leaf output and work counts.
