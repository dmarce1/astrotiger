# Tree reductions and coarse-grid placement on Queen Bee 4

**The two changes sped up all 30 four-node multigrid cases.** At
256³ with 64 workers, multigrid was 1.62× faster for periodic and 1.65×
faster for isolated boundaries. Tree reductions accounted for most of
the gain. Multigrid still peaked at 32 workers on this grid. FFT4
continued to improve through 64 and delivered the smallest force errors.

![Strong scaling for both boundaries on three grids](trees.svg)

## Choosing a route

The CPU solver defaults to spaced coarse owners. The isolated solver
uses trees by default. Periodic retains ordered reductions by default
to preserve serial summation for particles and restarts. To select the
**combined** path measured here for both boundaries, set these on the
console locality before the first solve of a new solver instance.

```sh
export OCTOII_POISSON_REDUCTION=tree
export OCTOII_POISSON_PLACEMENT=spaced
```

Use `ordered` and `compact` to restore the previous routes. Choices
are shared in the existing coarse-cutoff vote and cached. Invalid
values fail collectively. The adaptive CPU cutoff remains 16 and the
fixed-cycle cutoff remains 4. CUDA keeps its compact, ordered path.
The comparison calls the distributed 3D solvers directly.

## Time including force evaluation

Warm medians in milliseconds on **four nodes, 64 workers total**. The
first four columns after the case are the same multigrid solver at
cutoff 16 with different routes. Ordered uses compact owners. Placed
changes only ownership. Tree changes only the sums. Combined applies
both. FFT2 and FFT4 refer to the centered acceleration stencil order.

| Grid and boundary | Ordered | Placed | Tree | Combined | FFT2 | FFT4 | Combined / FFT4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 64³ periodic | 33.70 | 32.32 | 26.48 | 28.85 | 5.30 | 4.47 | 6.45× |
| 64³ isolated | 32.44 | 32.87 | 26.26 | 25.22 | 4.17 | 4.72 | 5.34× |
| 128³ periodic | 84.94 | 83.80 | 48.38 | 47.07 | 7.37 | 8.37 | 5.62× |
| 128³ isolated | 77.35 | 75.32 | 47.65 | 46.27 | 10.12 | 15.83 | 2.92× |
| 256³ periodic | 640.30 | 625.64 | 391.78 | 394.06 | 24.35 | 35.17 | 11.20× |
| 256³ isolated | 714.03 | 713.72 | 429.52 | 432.45 | 84.41 | 104.25 | 4.15× |

The [324 rows](trees.csv) include constructor time, the first solve and
three separate warm samples both with and without forces. On 256³ the
combined solve alone took 388.43 ms periodic and 428.43 ms isolated,
versus 21.82 and 96.20 ms for FFT4. Setup can reverse the choice for
a single solve. On 128³ isolated, constructor time plus the first call
with forces was 56.62 ms for combined MG and 76.00 ms for FFT4. With
reused plans, FFT4 recovered the difference by the second solve.

Across all 18 four-node cases at 16, 32 and 64 workers, tree alone
beat ordered in 18, by a median factor of 1.50. Placement alone beat
ordered in 16, by a median factor of 1.03. Adding placement to the
tree helped in 12 of 18 with median speedup 1.01×. It sometimes slowed
the solver, particularly on 64³ periodic at 64 workers. The default
spaced layout prioritizes reducing traffic when performance is close.

## Scaling

Each entry is the **speedup from 1 to 64 workers** for the same
method. The one-worker reference used one node. The endpoint used
four nodes. The last column gives the best observed combined MG time
in the four-node sweep over 4, 8, 16, 32 and 64 workers.

| Grid and boundary | Ordered MG | Combined MG | FFT2 | FFT4 | Best combined ms / workers |
|---|---:|---:|---:|---:|---:|
| 64³ periodic | 1.69× | 1.99× | 1.31× | 3.36× | 19.00 / 32 |
| 64³ isolated | 2.38× | 3.06× | 4.01× | 6.62× | 18.43 / 32 |
| 128³ periodic | 5.85× | 10.59× | 8.37× | 15.20× | 46.29 / 32 |
| 128³ isolated | 8.40× | 14.04× | 25.94× | 24.35× | 46.27 / 64 |
| 256³ periodic | 7.14× | 11.64× | 26.89× | 33.18× | 364.86 / 32 |
| 256³ isolated | 8.42× | 13.95× | 25.32× | 29.39× | 418.41 / 32 |

At 256³, doubling from 32 to 64 workers **increased** combined MG time
by 8.0% periodic and 3.4% isolated. FFT4 time fell by 25.3% and 27.1%.
At fixed 64 workers on 128³, moving between one, two and four nodes
gave combined times of 47.75, 47.78 and 47.07 ms periodic and 48.07,
48.83 and 46.27 ms isolated. A single host removes inter-host traffic
but leaves locality synchronization, memory traffic and the HPX channels.

## Accuracy

Relative vector acceleration L2 errors on the same 64-worker cases.
The sources are the periodic wave and the centered smooth isolated
sphere of radius 0.375 times the domain length. These are equal-grid
comparisons. FFT2 has larger force errors than MG, while FFT4 meets
or beats MG accuracy on every case.

| Grid and boundary | Combined MG | FFT2 | FFT4 | MG potential L2 | FFT4 potential L2 |
|---|---:|---:|---:|---:|---:|
| 64³ periodic | 8.033e-4 | 1.606e-3 | 3.093e-6 | 8.036e-4 | 2.72e-16 |
| 64³ isolated | 1.653e-3 | 2.909e-3 | 3.199e-5 | 3.183e-4 | 3.31e-11 |
| 128³ periodic | 2.008e-4 | 4.015e-4 | 1.935e-7 | 2.008e-4 | 3.02e-16 |
| 128³ isolated | 4.133e-4 | 7.284e-4 | 2.014e-6 | 7.946e-5 | 1.28e-13 |
| 256³ periodic | 5.020e-5 | 1.004e-4 | 1.210e-8 | 5.020e-5 | 3.25e-16 |
| 256³ isolated | 1.033e-4 | 1.822e-4 | 1.261e-7 | 1.985e-5 | 1.15e-14 |

All MG routes used 12 cycles except isolated 256³, which used 13.
The largest final relative residual was 9.535e-12 against 1e-11.
At fixed locality count and reduction order, changing ownership or
host placement preserved the MG field fingerprint and residual.
Comparing ordered to combined across all placements, all 32 periodic
fingerprints matched, and 3 of 32 isolated fingerprints matched.
The largest absolute changes in the reported isolated relative errors
were at most 8.28e-14 in potential and 2.79e-14 in force. These differences between
error norms give no pointwise bound. Results on these smooth
sources do not bound errors for arbitrary sources near a boundary.

## Communication

At 256³ and 64 workers, cumulative logical transfers per solve were

| Boundary | Ordered MB / sends | Combined MB / sends | FFT4 MB / sends |
|---|---:|---:|---:|
| Periodic | 4252.54 / 36,723 | 4197.88 / 35,619 | 400.52 / 8,192 |
| Isolated | 4534.52 / 38,925 | 4475.31 / 37,729 | 1325.58 / 8,130 |

Placement saved 54.66 MB and 1,104 sends periodic and 59.21 MB and
1,196 sends isolated. Tree alone left the counters unchanged. The
remaining color exchanges, restriction and correction transfers
repeat through 12–13 V-cycles. The [earlier profile](../qb_mg_profile/README.md)
identified halo waits and grid transfers as substantial costs after
parallelizing the sums. The present measurements do not break down
wait time. MB is decimal. The counters cover solver payloads between
localities, including those on the same host. They exclude global
votes, headers and runtime traffic. FFT counts precede strip splitting.

## What changed

Each CPU locality can now fold its own slab while its peers do the
same. At each tree level one subtree sends to the next higher range
of slabs. The final active slab still holds the answer. For A active
slabs the [reduction](../../../src/amr_poisson_channels.ipp) has
ceil(log₂ A) dependent hops instead of A−1, with A−1 sends in both
cases. At 64 active owners that is six hops instead of 63. All localities
advance the same tag even when they own no planes. The existing global
votes and the fan-out of the final isolated expansion remain.

Periodic means retain their split long-double significands and separate
exponents. Both solvers sum squared norms. Tree mode reuses the partial
residuals at the convergence check. The isolated solver also combines
the degree-four moments componentwise and takes the maximum support
radius. The tree is deterministic for a fixed slab partition. It changes
the grouping of additions and can change the final bits or a convergence
decision near a tolerance.

When the number of owners contracts, the [coarse layout](../../../src/amr_poisson.cpp)
keeps the first contributing locality for each coarser pair of planes.
For instance, 64 owners become the 32 even IDs, then every fourth ID.
For seven owners the first contraction selects 0, 1, 3 and 5 because
the first owner holds two pairs. This keeps local intersections local
without a lookup table. The fine grid, stencil, ordering within each slab,
coarse cutoff, V-cycle and ghost widths stay the same.

[Reisner, Olson and Moulton](https://arxiv.org/abs/1803.02481) modeled
incremental redistribution onto fewer processors. Here the hierarchy
keeps the existing level sizes and changes which locality owns each
coarse slab. [Shan et al.](https://amirkamil.com/papers/pgas15.pdf)
studied message granularity in geometric multigrid. We keep the existing
one-packet-per-remote-slice transfers and measure both count and payload.
[Higham's analysis](https://nhigham.com/wp-content/uploads/2023/10/high93s.pdf)
explains why regrouping floating-point sums requires a separate numerical
comparison.

## Reproduction and checks

Queen Bee 4 job 1299349 allocated four 64-core CPU nodes with two Intel
Xeon Platinum 8358 sockets per node and SMT off. Each HPX locality had
one worker pinned to a distinct physical core. The 19 launches used
one, two or four hosts, with consecutive rank blocks and equal counts
per host. On 64³ only 32 MG owners can be active. Other localities
still participate in the collective operations.

The base was OctoII `fae2fb65` plus this change and HPX FFT
`b65d666e`. The timed executable SHA-256 was
`a11ecfa69fc69639031202c1d8cacc78cdbd560ec13d2adc9faeb40f045b1cfb`.
The solver used GCC 13.2 with `-O3 -march=native -fno-fast-math -ffp-contract=off`.
All communication was through HPX 2, with its MPI parcelport and Open MPI
5.0.11 launcher. FFTW 3.3.11 used SSE2, AVX and AVX2 codelets with the
usual HPX FFT strip policy. Isolated FFT uses the pruned padded free-space
transform.

Build `compare` as in the [cutoff study](README.md#reproduction) and
use the same launcher with `MG_TUNE=2`. For `MG_WIDTH=0` (64³ and 128³),
run powers of two from 1 to 64 localities on one node, 64 on two nodes,
and 4 through 64 on four nodes. For `MG_WIDTH=256` run one locality
on one node and 4 through 64 on four nodes. Capture stdout and stderr
separately for each run.

```sh
mkdir -p raw
export MG_TUNE=2 MG_NODES=4 MG_SITES=64 MG_WIDTH=256
stem="raw/${MG_NODES}_${MG_SITES}_${MG_WIDTH}"
mpiexec -n "$MG_SITES" --map-by "ppr:$((MG_SITES/MG_NODES)):node" \
    --rank-by slot --bind-to core "$build/compare" \
    --hpx:threads=1 --hpx:use-process-mask --hpx:localities="$MG_SITES" \
    --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
    > "$stem.csv" 2> "$stem.err"
# After all 19 placements
python3 "$bench/summarize_trees.py" raw
```

[The reducer](summarize_trees.py) checks rank placement, completeness,
convergence, analytic errors, field fingerprints at fixed partition and
reduction order, and traffic at fixed partition and ownership. The
[driver](compare.cpp) measures the slowest locality separately for the
solve and the solve with forces. It times one first call and three warm
calls per method, with setup, source generation, error norms and
diagnostic transfers outside the warm timers. Trials used a fixed
method order within each launch. Small differences in three samples
are not conclusive.

Jobs 1299345 and 1299351 exercised 1, 2, 3, 5, 6 and 8 localities,
including a forced cutoff of 4, uneven and empty slabs, adjoint
restriction, ordered parity, tree repeatability, invalid source
recovery, wide means and both FFT-enabled and MG-only builds.
Job 1299350 reproduced the historical probe and the ordered case.
Its invalid-placement check exposed an ambiguous test diagnostic.
After correcting the test, job 1299351 checked both configuration
errors collectively and retried on the same solver. The timed binary
hash stayed unchanged.
