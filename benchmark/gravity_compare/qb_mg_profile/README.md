# Why distributed multigrid saturates on Queen Bee

The [production comparison](../qb_multigrid/trees.md) follows this
profiling study. To keep the original controls independent, the probe
reads the pre-tree multigrid sources from Git at `fae2fb65`. For a
source archive or shallow clone, pass `-DREFERENCE_SRC=/path/to/src`
with that revision’s `amr_poisson.cpp` and four matching `.ipp` files.

**The first bottleneck is the serial path through the slabs.** At 128³
and 64 workers, parallelizing scalar sums cut the periodic probe from
93.27 to 52.53 ms **without removing a single send or byte**. Isolated
gravity also accumulates boundary moments in slab order. Parallelizing
both cut it from 81.16 to 52.35 ms. The tree variants change summation
order. They are experimental controls, and no solver defaults changed.

![Where the time goes on four nodes](phases.svg)

## Unmodified solvers

Warm solve medians in milliseconds on four nodes. Force evaluation is
separate, so the FFT4 advantage is larger than in the earlier comparison
including forces. FFT also slows down on thin slabs at small problem sizes.

| Grid / workers | MG | FFT2 | FFT4 | MG / FFT4 |
|---|---:|---:|---:|---:|
| 64³ periodic / 16 | 26.29 | 1.20 | 1.22 | 21.55× |
| 64³ periodic / 32 | 26.69 | 2.14 | 2.03 | 13.15× |
| 64³ periodic / 64 | 33.94 | 4.26 | 4.13 | 8.22× |
| 64³ isolated / 16 | 23.46 | 1.69 | 2.57 | 9.13× |
| 64³ isolated / 32 | 25.68 | 2.15 | 3.10 | 8.28× |
| 64³ isolated / 64 | 32.43 | 5.47 | 6.12 | 5.30× |
| 128³ periodic / 16 | 83.06 | 3.44 | 3.57 | 23.24× |
| 128³ periodic / 32 | 73.15 | 3.59 | 3.71 | 19.72× |
| 128³ periodic / 64 | 85.84 | 8.21 | 7.99 | 10.75× |
| 128³ isolated / 16 | 86.63 | 17.26 | 23.28 | 3.72× |
| 128³ isolated / 32 | 72.45 | 10.14 | 15.31 | 4.73× |
| 128³ isolated / 64 | 83.96 | 11.07 | 12.95 | 6.49× |
| 256³ periodic / 16 | 672.12 | 33.14 | 34.00 | 19.77× |
| 256³ periodic / 32 | 594.34 | 21.43 | 23.55 | 25.24× |
| 256³ periodic / 64 | 633.60 | 17.49 | 19.97 | 31.73× |
| 256³ isolated / 16 | 780.72 | 157.14 | 207.42 | 3.76× |
| 256³ isolated / 32 | 672.30 | 100.98 | 127.20 | 5.29× |
| 256³ isolated / 64 | 706.08 | 76.32 | 98.69 | 7.15× |

Doubling workers from 32 to 64 on 256³ increased MG time 6.6% periodic
and 5.0% isolated. FFT4 time fell 15.2% and 22.4%. The MG regressions
are not explained by inter-node bandwidth alone. At 128³ on 64 workers
the unmodified periodic solver took 87.68, 86.97 and 85.84 ms on one, two
and four nodes. Isolated took 81.07, 79.68 and 83.96 ms. Moving to one
node removed all inter-host traffic but left the same HPX dependencies.
Memory bandwidth, NUMA placement and node selection also change.

## Where time goes

Mean exclusive ms per rank in the baseline trace. Local includes stencil
work, restriction, prolongation, residual scans and the small remainder.
Halo time includes pack, post, exposed wait and unpack. Remap covers
the transfers between grids. Sums and votes include local accumulation,
the scalar chain and global maxima. Boundary includes the separate
moment chain, fan-out and ghost evaluation.

| Grid / workers | Local | Halos | Remaps | Sums and votes | Boundary | Total |
|---|---:|---:|---:|---:|---:|---:|
| 128³ periodic / 32 | 13.9 | 22.3 | 8.6 | 33.1 | 0.0 | 78.0 |
| 128³ periodic / 64 | 7.7 | 20.0 | 21.7 | 48.0 | 0.0 | 97.5 |
| 128³ isolated / 32 | 19.0 | 20.3 | 7.5 | 15.1 | 11.7 | 73.6 |
| 128³ isolated / 64 | 10.4 | 16.7 | 17.1 | 21.5 | 15.2 | 81.0 |
| 256³ periodic / 32 | 227.5 | 136.1 | 12.0 | 232.9 | 0.0 | 608.6 |
| 256³ periodic / 64 | 193.3 | 179.5 | 23.1 | 250.8 | 0.0 | 646.7 |
| 256³ isolated / 32 | 288.4 | 110.6 | 11.7 | 186.5 | 75.8 | 672.9 |
| 256³ isolated / 64 | 250.7 | 149.1 | 22.0 | 213.4 | 79.2 | 714.4 |

- At 128³ going from 32 to 64 ranks, local periodic work fell 6.2 ms,
  but remaps grew 13.2 ms and sums and votes grew 14.8 ms. The 64-rank
  periodic solve had six ordered sums and 19 maximum reductions. The
  source mean, centering correction, source norm and potential gauge
  each visit slabs in turn. Two residual checks reached the serial fold.
  Late ranks wait on the previous owner. Early ranks then wait for the
  last owner to reach the maximum reduction. Optimizing the maximum alone
  cannot eliminate that wait.
- On 256³ at 64 workers, scalar sums and votes took 250.8 ms periodic and
  213.4 ms isolated. Isolated boundary work added 79.2 ms. The combined
  probe reduced those three figures to 17.7, 10.5 and 3.1 ms. Even
  then, halos took 143.1 and 148.4 ms. Interior work on smaller grids
  becomes too short to hide the transfer time.
- At 128³ with 64 workers and 12 V-cycles, three distributed widths ×
  eight color passes × 12 cycles give **288 dependent halo rounds** on
  the active path. Periodic MG counted 24,498 sends and 983.54 MiB across
  ranks, versus FFT4's 8,192 logical payloads and 63.99 MiB. Isolated
  MG counted 23,796 sends and 967.81 MiB versus 8,190 and 176.90 MiB.
  The FFT makes two major transposes per solve. MG repeatedly revisits
  the same neighbor links and changes grid ownership.

## Controlled experiments

Warm solve-only medians in ms within the probe executable. The last
column compares the combined experiment with the same probe's baseline.
Use the unmodified timings above for absolute solver comparisons.

| Grid / workers | Base | Stride | Fewer | Scalar | Moments | Both | Delayed | Combined | Speedup |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128³ periodic / 32 | 77.75 | 74.19 | 75.46 | 47.22 | — | — | 70.41 | 46.64 | 1.67× |
| 128³ periodic / 64 | 93.27 | 91.02 | 89.12 | 52.53 | — | — | 76.72 | 51.36 | 1.82× |
| 128³ isolated / 32 | 76.27 | 72.94 | 75.04 | 61.07 | 64.97 | 50.12 | 68.12 | 49.58 | 1.54× |
| 128³ isolated / 64 | 81.16 | 78.04 | 79.43 | 67.68 | 67.03 | 52.35 | 74.28 | 50.66 | 1.60× |
| 256³ periodic / 32 | 602.70 | 586.08 | 586.64 | 368.94 | — | — | 561.10 | 367.19 | 1.64× |
| 256³ periodic / 64 | 643.86 | 637.23 | 650.24 | 403.07 | — | — | 616.65 | 399.57 | 1.61× |
| 256³ isolated / 32 | 669.59 | 670.77 | 672.35 | 491.09 | 597.90 | 419.60 | 638.68 | 419.09 | 1.60× |
| 256³ isolated / 64 | 713.94 | 711.04 | 729.46 | 512.93 | 635.70 | 439.41 | 690.35 | 433.57 | 1.65× |

## What to implement next

1. **Offer an explicit parallel reduction policy.** Start with scalar
   sums, then isolate the multipole tree behind the same opt-in policy.
   Keep the serial path for exact reproduction. Across all 26 base cases
   the scalar-only tree retained the same potential and acceleration
   fingerprints on these smooth sources. All 13 isolated moment-tree
   cases changed fingerprints. Every experiment retained the baseline
   cycle count and residual below 1e-11. The change in relative force L2
   error was below 2e-12. Test asymmetric sources, large dynamic range,
   near-threshold convergence and different partitions before deployment.
2. **Keep coarse slabs near their contributors.** At 128³ with 64 workers,
   spacing owners reduced cross-host payload from 132.00 to 64.13 MiB
   periodic and 117.01 to 48.39 MiB isolated. Both saved 1,104 logical
   sends. The speed benefit was modest, 93.27 to 91.02 ms and 81.16 to
   78.04 ms. This option preserved the original fingerprints and residuals.
   Reducing owner count more aggressively saved more sends but increased
   remap time. On 256³ periodic, 64 ranks, it cost 46.2 vs 23.1 ms in remaps.
3. **Reduce synchronized color passes.** Benchmark two colors per exchange
   on slabs wide enough to support redundant edge updates. Include the
   extra ghost storage, source data and bytes in the comparison. An
   alternative is fewer ranks with threaded work inside each slab. A
   rank per two planes offers no interior work to overlap. Both need
   separate measurements.
4. **Avoid unnecessary residual work.** On the 128³ periodic 64-rank case,
   deferring checks saved 12 votes and one 63-hop fold. Use conservative
   rejection bounds and keep a full check at every possible convergence
   point. The delayed experiment knows the test problem's cycle count
   and would be inappropriate as a general solver rule.

## What the controls change

All variants below run only inside this benchmark. The production solver
and the default cutoff of 16 are unchanged. Changes are relative to
`base`, which runs the production route in the probe.

| Mode | Change | Arithmetic |
|---|---|---|
| `stride` | Map logical coarse owner q to rank q × (fine-grid owners / current owners). At each halving, one of every two previous owners stays active. | Same order |
| `fewer` | As above, but require at least four planes per coarse owner before the single-owner cutoff. | Same order |
| `scalar` | Compute slab partial sums concurrently and send them up a fixed binary tree ending at the last active rank. Use the local residual sum already computed for the convergence check. | Regroups sums |
| `moments` | Compute degree-four moments locally, combine 25 coefficients by summation and the squared support radius by maximum in a tree, then use the original broadcast. | Regroups moments |
| `both` | Scalar and moment trees together. Only relevant for isolated gravity. | Regroups both |
| `combined` | Both applicable trees plus `stride`. | Regroups sums |
| `delayed` | Skip residual tests through cycle 11 on these known 12- or 13-cycle problems. | Same accepted fields here, unsafe as a general stopping rule |

The tree still sends one partial per non-root owner per sum. Its longest
path at 64 owners has six stages instead of 63. Each mean retains the
separate exponent and double-precision pieces of the long-double
significand. The final global maxima and coefficient broadcast remain.
Tree timing measures the combined benefit of parallel arithmetic, the
shorter dependency path and avoiding repeated residual stencils. It
does not isolate link latency.

The original rank ordering makes the 128→64 restriction costly with
64 workers on four hosts. Each pair of neighboring fine ranks supplies
one coarser owner. Mapping the pair to the lower of its two ranks keeps
all those transfers on-host. It also spreads the coarser halos across
more host boundaries. The table reports the net effect across all levels.
At 64 workers only two fine planes remain per rank, leaving no interior
planes to update while waiting for halos. The additional remap at the
first restriction is absent at 32 workers.

## Prior work

[Shan et al.](https://amirkamil.com/papers/pgas15.pdf) evaluated message
granularity and synchronization in HPGMG. [Reisner, Olson and
Moulton](https://arxiv.org/abs/1803.02481) selected intermediate owner
counts with a redistribution cost model. Our two simple schedules
test the placement and count separately on OctoII's 1D slab decomposition.
[Higham](https://nhigham.com/wp-content/uploads/2023/10/high93s.pdf)
analyzes rounding in pairwise and recursive summation. Fixed tree order
makes the experiment reproducible at a given partition without guaranteeing
the serial result. [Singh](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2012/Archive/EECS-2012-258.pdf)
studied multiple color updates with deeper ghost regions. We have not
tested that scheme here.

## Measurement and reproduction

These are **CPU, solve-only** measurements of the 3D periodic wave and
degree-four isolated compact sphere from the [previous study](../qb_multigrid/README.md).
See [summary.csv](summary.csv) for the full matrix, including production
times with acceleration evaluation. Initial construction and setup are
excluded. Each HPX locality had one pinned worker. The source is OctoII
`cb744559` on Queen Bee 4, two 32-core Xeon Platinum 8358 sockets per node,
SMT off, HPX 2, GCC 13.2, Open MPI 5.0.11 for the launcher and HPX
parcelport, `-O3 -march=native -fno-fast-math -ffp-contract=off`.
All transfers and reductions are through HPX.

- The unmodified [comparison executable](../qb_multigrid/compare.cpp),
  SHA256 `cf703873da391feb6fb7ffcd14d2208a0246130d28a5a0d9ab55ff22a2ad58c1`,
  ran again at each placement. FFT2 and FFT4 indicate centered force
  order. The isolated transform includes free-space padding and pruning.
  The control job used the same codelets and FFT settings as the study.
- [instrument.py](instrument.py) modifies private build-tree copies of
  multigrid. [profile.cpp](profile.cpp) does one warm-up and three pairs
  of untraced and traced solves per case. Only the driver task is
  timed. There are no extra barriers during the solve. Source fill, the
  analytic comparison and collection of counters happen outside it.
- Each solve time is the maximum of local elapsed times. We use the
  median of the three maxima. The controlled comparisons use the same
  probe executable with timers disabled in all variants. Its generated
  branches and different code layout can affect timings. Trial order is
  fixed and three samples cannot resolve small differences reliably.
- The cost breakdown uses the trace with the median maximum, averaging
  exclusive times over all participating localities, including empty
  slabs. The rows sum to the mean elapsed time in that trace. A wait
  can include scheduling, load imbalance and delays from earlier phases.
  A sum of rankwise maxima would double-count time.
- The transport counters describe logical solver sends between HPX
  localities. Host placement was checked for distinct cores, consecutive
  equal-size rank blocks and the requested number of hosts. Cross-host
  counts use the endpoints of these sends. They omit global reductions,
  startup, responses, headers and runtime traffic. FFT counts precede
  strip splitting. They cannot determine actual link utilization.
- The 128³ four-node cases came from job 1298457. The subsequent one-node
  control landed on four nodes and the placement guard stopped that job.
  We discarded that control. Job 1298465 used 64 available slots per node
  for the other placements. Each timed case used exclusive nodes.
  Job 1298466 validated the 182 retained variant rows. Job 1298489
  rebuilt the probe against the latest headers at `c4beab0a` and verified
  both boundaries on four workers at 64³ and 128³.

To reproduce, build the `compare` target as in the previous study and
set `control` to its build directory. Set `build` to another fresh directory
on shared storage. Use the same HPX and compiler installation for both.
From the project root in a CPU allocation, for one four-node case run

```sh
bench=benchmark/gravity_compare/qb_mg_profile
cmake -S "$bench" -B "$build" -DHPX_DIR="$HPX_DIR" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --parallel 5 --target profile
mkdir -p raw
export MG_NODES=4 MG_SITES=64 MG_WIDTH=128 MG_REPS=3 MG_BASE=0 MG_TUNE=0
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for program in "$control/compare" "$build/profile"; do
    stem="raw/${MG_NODES}_${MG_SITES}_${MG_WIDTH}_$(basename "$program")"
    mpiexec -n "$MG_SITES" --map-by "ppr:$((MG_SITES/MG_NODES)):node" \
        --rank-by slot --bind-to core "$program" \
        --hpx:threads=1 --hpx:use-process-mask --hpx:localities="$MG_SITES" \
        --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
        > "$stem.csv" 2> "$stem.err"
done
python3 "$bench/reduce.py" raw > results.csv
```

For the complete sweep use 16, 32 and 64 localities on four nodes for
64³, 128³ and 256³. Add four and eight localities on four nodes at
128³, plus 64 localities on one and two nodes at 128³. The reducer
expects these paired file names, three pairs per variant and Python
3.10 or newer. Only power-of-two locality counts are supported.
