# Distributed multigrid on Queen Bee 4

**Replace the periodic solver's all-to-all exchanges with direct HPX
transfers first.** At 128³ on 32 localities across four nodes, the median
solve fell from **421.40 to 81.99 ms** at exactly the same solver payload.
Assigning widths 16 and below to one locality brought this to **77.14 ms**.
Isolated gravity already has direct transfers. That coarse-grid
setting reduced its time from **80.06 to 75.73 ms**.

This historical profile used a benchmark-only direct route. See the
[production comparison with FFT](../qb_multigrid/README.md) for the
subsequent implementation, cutoff sweep and solver defaults.

![Strong scaling on four nodes at two grid sizes](scaling.svg)

## Scaling

Median warm solve in milliseconds on four nodes. For each boundary the
second time column uses direct transfers and a coarse cutoff of 16.
The one-core reference times were 55.69 and 73.98 ms on 64³ and 485.42
and 636.18 ms on 128³ for periodic and isolated respectively.

| Grid | Localities | Periodic default | Periodic direct, 16 | Isolated default | Isolated, 16 |
|---|---:|---:|---:|---:|---:|
| 64³ | 4 | 42.74 | 29.54 | 39.54 | 33.24 |
| 64³ | 8 | 45.19 | 24.16 | 31.71 | 25.13 |
| 64³ | 16 | 80.30 | 23.45 | 28.88 | 23.48 |
| 64³ | 32 | 189.56 | 27.11 | 31.27 | 26.08 |
| 64³ | 64 | 476.75 | 34.55 | 40.38 | 33.50 |
| 128³ | 4 | 271.33 | 157.16 | 192.35 | 185.74 |
| 128³ | 8 | 181.58 | 108.95 | 125.19 | 119.35 |
| 128³ | 16 | 240.57 | 84.95 | 92.32 | 87.25 |
| 128³ | 32 | 421.40 | 77.14 | 80.06 | 75.73 |
| 128³ | 64 | 932.13 | 92.24 | 87.19 | 81.37 |

The periodic default peaks at **8** localities for 128³ in this
four-node sweep and slows down by a factor of 5.13 going to 64. With
direct transfers and cutoff 16, both boundaries peak at **32** localities
on 128³ and **16** on 64³. At the larger grid's peak the speedups over
one locality are 6.29× periodic and 8.40× isolated.

The periodic slowdown also occurs within a single node. At 32 localities
on 128³ the default took 437.93, 491.24 and 421.40 ms on one, two and
four nodes. Direct transfers with cutoff 16 took 93.79, 86.94 and
77.14 ms. Isolated at cutoff 16 took 90.73, 82.34 and 75.73 ms. Host count
changes memory bandwidth and placement as well as network traffic.

## Where the time goes

[Periodic halos](../../../src/amr_poisson.cpp) build a vector for every
locality, then enter an HPX [all-to-all](../../../src/amr_collectives.cpp).
Only the two neighboring owners need values. With two owners both faces
are already in one packet. Every other destination is empty, and even
idle sites participate. [Isolated halos](../../../src/amr_poisson_isolated.ipp)
already use pairwise channel operations on each internal face.

At 128³ and 32 localities each solve took 12 V-cycles. Each distributed
level has four pre- and four post-smoothing color passes per cycle.
At cutoff 4 the five distributed widths are 128, 64, 32, 16 and 8.
That gives **480 periodic halo collectives**, another **96** for the
four ownership changes in both directions, and **155** to pass the five
ordered scalar sums across 31 slab cuts. The 18 global maxima are separate.
One ordered hop carries a scalar or its exact long-double representation,
yet the default enters a global exchange for every hop.

These are matched 128³, four-node, 32-locality controls. MB is decimal.
The first three rows keep the same partition and arithmetic.

| Route | Cutoff | All-to-all rounds | Packets | MB | Median ms |
|---|---:|---:|---:|---:|---:|
| Periodic default | 4 | 731 | 19,163 | 531.53 | 421.40 |
| Direct periodic halos only | 4 | 251 | 19,163 | 531.53 | 122.17 |
| Direct periodic halos, remaps and folds | 4 | 0 | 19,163 | 531.53 | 81.99 |
| Direct periodic | 16 | 0 | 16,619 | 529.57 | 77.14 |
| Direct periodic | 32 | 0 | 13,187 | 515.51 | 83.82 |
| Periodic default route | 32 | 371 | 13,187 | 515.51 | 340.68 |
| Isolated | 4 | 0 | 18,172 | 514.78 | 80.06 |
| Isolated | 16 | 0 | 16,012 | 513.06 | 75.73 |
| Isolated | 32 | 0 | 12,772 | 499.79 | 80.33 |

There is a practical distinction between these packet counts and
inter-node traffic. At 32 localities on four nodes, consecutive groups
of eight owners shared a node. Of the 64 directed periodic fine-grid
faces per pass, only eight have their other endpoint off-node. That is
48 MiB of inter-node endpoint payload per solve for the finest halos
alone, out of 384 MiB aggregate. The actual path taken by a collective
can differ from the point-to-point path.

The default periodic trace spent **339.00 of 419.57 ms** in halos on
the slowest locality. The 128 and 64 levels alone cost 265.11 ms.
Changing just the coarse levels leaves the expensive fine-grid
collectives in place. Changing the route removes the global rendezvous
for sparse traffic even though the solver sends the same values.

At cutoff 16 the fine-level schedule stays intact. Eliminating the 16
and 8 exchanges saves 192 color rounds and 2,304 periodic or 1,920
isolated halo packets. Total packets fall 13.3% and 11.9% respectively,
while bytes fall less than 0.4%. Cutoff 32 saves even more packets, but
makes one owner do more work and return larger slices. On 128³ at 32
localities the mean remap time rose from 8.57 to 14.57 ms periodic and
7.79 to 15.60 ms isolated going from 16 to 32.

### Why direct transfers still saturate

Mean exclusive milliseconds per locality in the separate 128³ trace,
four nodes, direct routes and cutoff 16. The last column combines time
in ordered scalar transfers and global maxima, including exposed waiting.

| Boundary | Sites | Smoothing | Halos | Remaps | Physical boundary | Scalar transfers and maxima |
|---|---:|---:|---:|---:|---:|---:|
| Periodic | 32 | 8.26 | 22.67 | 8.57 | 0 | 32.92 |
| Periodic | 64 | 4.25 | 18.08 | 18.41 | 0 | 47.70 |
| Isolated | 32 | 9.50 | 19.92 | 7.79 | 11.65 | 15.13 |
| Isolated | 64 | 5.01 | 16.27 | 17.55 | 14.97 | 21.53 |

Moving from four to two fine planes per locality leaves **no interior
plane** to update while the two faces travel. It also forces a new
64-to-32 owner transition at the first restriction. With four planes,
both 128³ and 64³ fit on the same 32 owners. At 64 sites the periodic
solver also needed one extra ordered residual check before acceptance.
At the same cycle count that adds 63 hops. The isolated boundary moment
fold visits slabs in order and then distributes the coefficients. Its
cost persists as each site's local stencil work shrinks.

## What to change

1. Port the benchmark's direct periodic transfers to the CPU solver.
   Retain half-plane parity, two-owner coalescing, tags on idle sites,
   interior overlap, and the exact order of the scalar folds. Cache the
   few active peers and buffer capacities instead of scanning every site
   and allocating a vector per site for each scalar hop. Test thin and
   uneven slabs, repeated instances and failure paths before deployment.
2. Use cutoff 16 for these 64³ and 128³ workloads as a starting point.
   Tune it with the owner count. For 128³, use about four fine planes per
   locality before adding more workers inside each locality. Compare an
   incremental redistribution schedule against the current one-owner
   cutoff, optimizing for **solve time** while reporting both bytes and
   packets. [Prior work on coarse-grid redistribution](https://doi.org/10.1137/17M1146440)
   chooses intermediate processor counts with a cost model.
3. Keep the serial accumulation order by default. Precompute slab-to-slab
   routes for scalar and moment chains and keep the endpoint broadcast
   compact. A tree sum would change floating-point order and could move
   the convergence test. Treat it as a separate reproducibility experiment.
4. If halo latency still limits wider slabs, test a deeper halo and
   redundant boundary updates across multiple colors. Compare extra
   bytes, memory and work against fewer waits. [Shan et al.](https://amirkamil.com/papers/pgas15.pdf)
   studied message granularity and synchronization in HPGMG-FV.
   [Communication-avoiding geometric multigrid](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2012/EECS-2012-258.pdf)
   studies multi-layer ghost regions for red-black smoothing. Neither
   approach guarantees a win for two-plane slabs.

## What was measured

- Queen Bee 4, exclusive CPU jobs 1296885 and 1296935 on December 28, 2026.
  Each node has two Xeon Platinum 8358 sockets, 64 physical cores total,
  no SMT, four NUMA domains. Each HPX locality had **one pinned worker**.
  A locality count is a total across nodes. We checked the hostname,
  distinct CPU IDs and equal counts per host at startup. The first allocation
  covered one and two nodes through 32 localities. The second covered
  four nodes and all 64-locality placements. The one-site reference is
  the same distributed solver on one core.
- Adaptive CPU V-cycles on a cell-centered unit-gravity box of side 2.
  The periodic wave has mass 0.75. The isolated sphere has mass and radius
  0.75 with degree-four multipole boundaries. These are two different
  sources. Compare variants **within** a boundary type. The 64³ case has
  only 32 paired slabs, so 64 localities leave 32 empty even at the top.
- One warm-up, three solves with tracing disabled, one separate trace per
  configuration. Times are medians of the three maxima of local solve
  times. No timestamps from different nodes are subtracted. Source
  generation, object creation, the initial allocation, verification and
  driver collectives are outside the timer. Per-solve normalization,
  boundary construction, convergence tests and restoration are included.
  Fixed trial order and three repeats limit interpretation of small gaps.
- A finite-value check and a 64-bit fingerprint over every owned potential
  and all three acceleration components matched the default on the same
  placement for every repetition and control. All 310 configurations
  converged in 12 cycles. Relative residuals
  were 8.17e-12 periodic and 7.47e-12 isolated on 64³, and 9.29e-12
  periodic and 9.37e-12 isolated on 128³. They matched across placements.
  This checks invariance of the discrete solve. The benchmark does not
  measure continuum truncation error.
- The [CSV](queenbee.csv) includes the individual maxima, total outgoing
  logical packets and payload bytes across all sites, the halo subset,
  collective generations per solve, and exclusive phase times for the
  **single slowest locality of the traced solve**. Columns with
  the `mean_` prefix average each phase over all sites, including idle
  ones. The halo timer covers packing, posting, exposed waits and unpacking.
  It excludes the overlapping interior update. Inactive sites can charge waits to the next transfer
  or reduction. A phase time is not a pure network latency. `chain_ms`
  measures time in ordered scalar transfers, `fold_ms` their arithmetic,
  and `vote_ms` the componentwise maxima. The isolated coefficient chain, broadcast
  and face evaluation are all in `boundary_ms`.
- HPX parcelport counters were disabled in this build. Logical counts
  omit transport headers, empty collective slots and runtime messages.
  They include transfers between localities on the same node. Neither
  packet counts nor collective generations measure physical wire traffic.

## Reproduction

[instrument.py](instrument.py) creates an MG-only copy of
[src/amr_poisson.cpp](../../../src/amr_poisson.cpp) in the build directory,
disables FFT dispatch there, inserts the timers and connects
[channel.ipp](channel.ipp). Mode 0 uses the original routes. Mode 1
switches only periodic halos to channels. Mode 2 also switches periodic
non-halo transfers to the existing isolated slice routine. Isolated
tests always use mode 0. The default CPU arithmetic is shared across
all modes. The measured source was based on OctoII `7ddecd55`.

The generator reads the original multigrid files from Git at `7ddecd55`.
With an archive or shallow checkout, set `-DREFERENCE_SRC=/path/to/old/src`
to the directory holding those files.

From the source root, use a compute allocation with HPX 2 and its
distributed parcelport enabled. The Queen Bee build used GCC 13.2,
HPX 2.0.0, Open MPI 5.0.11 as the HPX runtime transport, one thread
for numerical libraries and APEX disabled. Use the same runtime as
the HPX installation when configuring CMake. The target links only
`HPX::hpx`. All communication in the benchmark goes through HPX.
Set `build` to a fresh out-of-tree directory on a shared filesystem
and create an empty `raw` directory before running the example.

```sh
bench=benchmark/gravity_compare/mg_profile
cmake -S "$bench" -B "$build" -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR"
cmake --build "$build" --parallel 4
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MG_REPS=3 MG_NODES=2 MG_SITES=32
mpiexec -n "$MG_SITES" --map-by "ppr:$((MG_SITES/MG_NODES)):node" \
    --rank-by slot --bind-to core "$build/mg_profile" \
    --hpx:threads=1 --hpx:use-process-mask --hpx:localities="$MG_SITES" \
    --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
    > "raw/${MG_NODES}_$MG_SITES.csv"
python3 "$bench/summarize.py" raw/*.csv > queenbee.csv
```

Repeat the launch for each node count and locality count before reducing.
Check the `MG_SITE` records on stderr before accepting a placement.
The reducer requires complete runs and checks the grid-by-grid halo
counts independently. It also checks identical traffic for matched
ownership with and without direct channels.
