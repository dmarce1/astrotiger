# Distributed gravity on Queen Bee 4

For paired halos, selective smoothing and multiple HPX workers per locality,
see the [worker scaling comparison](../qb_mg_workers/README.md).

For the subsequent tree reductions, coarse-grid placement controls and
updated comparison, see [the tree study](trees.md). The results below
use ordered sums and compact coarse grids.

**Use a coarse cutoff of 16 for adaptive CPU multigrid.** With direct
HPX transfers, the periodic 128³ solve and force evaluation took 73.90 ms
on 32 workers across four nodes, down from 398.49 ms (5.39× faster).
Isolated multigrid already used direct transfers. The same comparison
was 75.13 vs 77.49 ms, a 3% difference. Multigrid field fingerprints matched the original
solver for both boundaries at every matching partition tested.

**For repeated solves on these smooth test problems, FFT with fourth-order
forces delivered the smallest force errors and beat multigrid in time.**
At 128³ and 32 workers, the periodic and isolated times were 6.83 ms and
18.18 ms. Initial planning and kernel construction can change the tradeoff
for a single solve. On that isolated case the constructor alone took
60.10 ms for FFT4 and 0.26 ms for multigrid, which defers coarse-grid and
channel setup until the first solve.

![Four-node times by grid, method and boundary](scaling.svg)

## Same grid and worker count

Milliseconds including all three force components on four nodes with
eight workers per node. The last column divides current multigrid time
by FFT4 time. The old solver was measured only at 64³ and 128³.

| Mesh and boundary | Original MG | Direct MG | FFT2 | FFT4 | FFT4 speedup |
|---|---:|---:|---:|---:|---:|
| 64³ periodic | 192.74 | 27.63 | 2.32 | 3.47 | 7.96× |
| 64³ isolated | 30.88 | 24.96 | 2.30 | 3.25 | 7.68× |
| 128³ periodic | 398.49 | 73.90 | 4.47 | 6.83 | 10.82× |
| 128³ isolated | 77.49 | 75.13 | 10.94 | 18.18 | 4.13× |
| 256³ periodic | — | 599.35 | 30.60 | 47.81 | 12.54× |
| 256³ isolated | — | 676.32 | 110.95 | 144.28 | 4.69× |

## Accuracy

Relative vector force L2 error on the same 32-worker runs. FFT2 is the
cheapest here but has larger error than multigrid. The last column gives
the reduction in error from direct multigrid to FFT4.

| Mesh and boundary | Direct MG | FFT2 | FFT4 | Error reduction |
|---|---:|---:|---:|---:|
| 64³ periodic | 8.033e-4 | 1.606e-3 | 3.093e-6 | 260× |
| 64³ isolated | 1.653e-3 | 2.909e-3 | 3.199e-5 | 52× |
| 128³ periodic | 2.008e-4 | 4.015e-4 | 1.935e-7 | 1038× |
| 128³ isolated | 4.133e-4 | 7.284e-4 | 2.014e-6 | 205× |
| 256³ periodic | 5.020e-5 | 1.004e-4 | 1.210e-8 | 4150× |
| 256³ isolated | 1.033e-4 | 1.822e-4 | 1.261e-7 | 819× |

At 128³ relative potential errors for multigrid were 2.008e-4 periodic
and 7.946e-5 isolated. Both FFT variants reached about 3.02e-16 and
1.28e-13 respectively. The isolated sphere is centered and smooth, so
these results do not establish performance at the same error for arbitrary
sources near the boundary. Multigrid took 12 V-cycles except on the
isolated 256³ grid, which took 13. The largest final relative residual
was 9.54e-12. At fixed locality count the old and new multigrid solutions
matched in cycle count, residual and field fingerprint across all
controls, including all tested cutoffs. Between different locality
counts we compared analytic errors.

## Strong scaling

Each entry gives **best four-node time in ms / total workers / speedup
over one worker on one node**. The reference uses the same grid, boundary
and solver. All placements and individual time samples are in
[scaling.csv](scaling.csv).

| Mesh and boundary | Direct MG | FFT2 | FFT4 |
|---|---:|---:|---:|
| 64³ periodic | 25.12 / 16 / 2.26× | 1.44 / 16 / 4.83× | 1.99 / 16 / 7.59× |
| 64³ isolated | 23.68 / 16 / 3.25× | 1.97 / 16 / 8.90× | 3.04 / 16 / 10.62× |
| 128³ periodic | 73.90 / 32 / 6.75× | 4.47 / 32 / 15.39× | 6.83 / 32 / 18.96× |
| 128³ isolated | 75.13 / 32 / 8.74× | 10.01 / 64 / 26.42× | 13.85 / 64 / 27.89× |
| 256³ periodic | 599.35 / 32 / 7.82× | 21.77 / 64 / 30.15× | 33.34 / 64 / 35.12× |
| 256³ isolated | 676.32 / 32 / 8.94× | 86.03 / 64 / 25.10× | 105.23 / 64 / 29.41× |

Direct multigrid peaked at 16 workers on 64³ and 32 workers on both
larger grids. For periodic 128³ the old solver peaked at eight workers
on four nodes, then slowed to 1091.44 ms at 64. Direct transfers reduced
that 64-worker time to 95.03 ms. At 32 workers, placing direct multigrid
on one, two and four nodes gave 83.33, 80.79 and 73.90 ms periodic and
84.39, 78.25 and 75.13 ms isolated. Node placement changes memory bandwidth
and network traffic together.

At 256³ going from 32 to 64 workers increased multigrid time by 7%
periodic and 5% isolated. Both FFT variants still benefited. Each multigrid
color pass must wait for neighboring planes, and the remaining interior
shrinks as the slab gets thinner. The ordered reductions also have a
serial dependency. The isolated solver also accumulates multipole
coefficients serially. These timings do
not separate those costs.

## Choosing the coarse cutoff

The [200 tuning rows](cutoffs.csv) cover 36 combinations of grid, boundary,
node count and locality count. We varied the largest coarse width assigned
to a single owner, leaving the finest grid split. **16 won 30 groups**
on median warm solve time alone. Width 32 won four groups, all with four
localities on four nodes. Widths 8 and 4 won once each. The largest
slowdown from choosing 16 instead of the individual winner was 4.0%.
Force evaluation uses the finest grid and was excluded from this decision.

On four nodes with 32 localities at 128³ the tuning job gave the following
times in ms and total nonempty remote payloads per solve. The timing job
above independently reran the selected default.

| Width | Periodic ms | Packets | MB | Isolated ms | Packets | MB |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 76.07 | 19,379 | 531.55 | 76.55 | 18,388 | 514.79 |
| 4 | 77.24 | 19,163 | 531.53 | 75.55 | 18,172 | 514.78 |
| 8 | 71.79 | 18,323 | 531.31 | 72.54 | 17,524 | 514.61 |
| **16** | **71.00** | **16,619** | **529.57** | **70.26** | **16,012** | **513.06** |
| 32 | 75.90 | 13,187 | 515.51 | 76.84 | 12,772 | 499.79 |
| 64 | 153.95 | 7,043 | 475.79 | 129.16 | 6,820 | 463.22 |

Moving from 4 to 16 eliminated 13.3% of periodic packets and 11.9% of
isolated packets while saving less than 0.4% of bytes. Width 64 minimized
both, but one owner then had to process the entire 64³ coarse mesh and
return the corrections. Set `OCTOII_POISSON_COARSE` on the console to
override the adaptive CPU default of 16. The fixed-cycle symmetric solver
and CUDA solver retain 4. CUDA was outside this CPU study.

## Communication changes

[The prior profile](../mg_profile/README.md) counted 731 all-to-all
rounds in the periodic 128³ case with 32 localities and cutoff 4. There
were 480 color halo rounds, 96 redistributions and 155 hops in five ordered
sums. The new [HPX channel code](../../../src/amr_poisson_channels.ipp)
uses zero all-to-all rounds for these transfers. The 18 global maximum
reductions in that steady-state example remain. The original isolated
solver already used point-to-point channels.

- Send only the updated color to the neighboring owners. Combine both
  faces for a two-owner periodic ring, post the transfers before updating
  interior planes and wait before changing color. The fixed-cycle adjoint
  stencil also exchanges its own contracted boundary rows directly.
- Cache the nonempty intersections between successive grids. Copy the
  local portion and use one transfer per remote slice. Reuse the storage
  for pending sends and receives.
- Pass each running sum in slab order with one tag for the entire chain.
  Preserve the normalized long-double pieces for the mean and the serial
  accumulation order for residuals and isolated boundary moments. Only
  the compact final expansion is distributed to all sites.

These counts include same-node transfers between different localities.
MB uses decimal units. The counters exclude control messages, headers,
empty slots and reductions. FFT transpose counters precede any transport
splitting. At 128³ on 32 workers, FFT4 counted 2,048 payloads and 49.79 MB
periodic, 2,018 and 165.26 MB isolated. The counters do not measure
physical network packets or inter-node bytes.

The tuning follows research on [coarse-grid redistribution](https://doi.org/10.1137/17M1146440)
and [HPGMG communication granularity](https://amirkamil.com/papers/pgas15.pdf).
Here we measured the existing transition to one owner. Incremental
redistribution and deeper halos that repeat boundary work remain untested.
In particular, at 128³ on 64 owners there are only two fine planes per
owner and no interior planes to overlap.

## Protocol and scope

Queen Bee 4 jobs 1298050 (cutoffs) and 1298055 (scaling) used four
exclusive CPU nodes, each with two 32-core Xeon Platinum 8358 sockets
and SMT off. A placement used one, two or all four nodes. Each locality
had one pinned HPX worker. Startup hostname and CPU records were checked
for distinct cores and equal counts per host. A 64³ grid has at most 32
active multigrid owners, including when 64 HPX localities participate.
These are 3D cell-centered slab solves. There is no mesh evolution, I/O
or GPU offload in the timer.

The source is OctoII `7f36bea4` with this multigrid change, the pinned
`hpxfft` revision `b65d666e`, HPX 2.0.0 with its MPI parcelport,
Open MPI 5.0.11, GCC 13.2 and FFTW 3.3.11 codelets. The application
uses HPX for every data transfer. The CPU solver used
`-O3 -march=native -fno-fast-math -ffp-contract=off`. The FFT build
enabled SSE2, AVX and AVX2, with the library's default strip policy.
The original control builds the same driver with the unmodified
`amr_poisson.cpp` and its includes from `7f36bea4`.

Each row contains constructor time, one first solve, and three subsequent
solves. The driver fills the same source before synchronizing at the start
of each sample. It reads the local clock after solving and again after
evaluating all three acceleration components, accumulating their squared
norm. Each time is the maximum duration over localities. The tables use
the median of the three warm maxima including force evaluation unless
marked solve only. Times exclude source generation, reference fields,
error reductions and result collection. The two duration maxima can
belong to different ranks. The first solve in a fresh process can include
large one-time HPX startup costs. Trial order is fixed, so small timing
differences should be treated cautiously.

The [raw samples and medians](scaling.csv) include the relative L2 norms
of potential and vector force errors against the analytic [wave and
sphere](../../../include/gravity_problem.hpp). The box has side 2,
mass 0.75 and gravitational constant 1. Isolated runs use a centered
compact sphere of radius 0.75. The multipole degree is four. Periodic
FFT solves use the continuous Fourier symbol and remove the zero mode.
Isolated FFT solves use the padded free-space kernel and pruned transforms.
FFT2 and FFT4 denote the centered force order. MG uses a second-order
discrete Poisson operator and second-order force. A residual tolerance
does not control the discretization error.

The reducer checks finite results, agreement of analytic errors,
and the multigrid residual, cycles and field fingerprints at fixed
partition across routes and cutoffs. It compares packet and byte counts
where the partitions and cutoffs match. The fingerprint covers every
owned potential and all three force components of the last trial.
Jobs 1298053 and 1298181 ran the 2-, 3- and 5-locality checks, including the serial
reference, uneven and empty slabs, interleaved solvers, invalid source
recovery, zero inputs, adjoint restriction, and builds with and without
distributed FFT support. The latter job included the incoming serial FMM
update from `3024e73d` and verified both benchmark executables against
their pre-run hashes.

## Reproduction

From the repository root, initialize the pinned HPX FFT submodule and
prepare its codelets as in the project build. Use an out-of-tree shared
build directory in a CPU allocation. Match the compiler and launcher
to the HPX installation. The optional `before` target takes a reference
source directory containing all four original multigrid files.

```sh
bench=benchmark/gravity_compare/qb_multigrid
mkdir -p "$build/control" sweep scale
git archive 7f36bea4 -- src/amr_poisson.cpp 'src/amr_poisson_*.ipp' |
    tar -xf - -C "$build/control"
cmake -S "$bench" -B "$build" -DHPX_DIR="$HPX_DIR" -DCMAKE_BUILD_TYPE=Release \
    -DREFERENCE_SRC="$build/control/src" -DENABLE_SSE2=ON -DENABLE_AVX=ON -DENABLE_AVX2=ON \
    -DCMAKE_C_FLAGS_RELEASE="-O3 -DNDEBUG -march=native" \
    -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -march=native"
cmake --build "$build" --parallel 8 --target compare before
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MG_NODES=4 MG_SITES=32 MG_WIDTH=0 MG_TUNE=0
mpiexec -n "$MG_SITES" --map-by "ppr:$((MG_SITES/MG_NODES)):node" \
    --rank-by slot --bind-to core "$build/compare" \
    --hpx:threads=1 --hpx:use-process-mask --hpx:localities="$MG_SITES" \
    --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
    > "scale/${MG_NODES}_${MG_SITES}_compare_${MG_WIDTH}.csv"
```

Each launch writes its own file. `MG_WIDTH=0` selects both 64 and
128. For the scaling study run all powers of two from 1 through 64
localities for each of 1, 2 and 4 nodes, skipping placements with
fewer localities than nodes. Substitute `before` for `compare` at
one locality and for four-node placements to measure the original
multigrid solver. Use `MG_WIDTH=256` for `compare` on one locality
and the four-node placements.

For the sweep, use `MG_TUNE=1` and write to `sweep/`. With
`MG_WIDTH=0` run 4, 16 and 32 localities on one node and 4, 8, 16,
32 and 64 on four nodes. With `MG_WIDTH=256` use 32 and 64 on four
nodes. Check the placement lines on stderr and run
`python3 "$bench/summarize.py" sweep scale` with Python 3.10 or later
in a directory where the two output CSVs can be created.
