# Why gravity still costs several V-cycles after FMG

On Queen Bee 4, **the repeated fine V-cycles dominate**. At 256³ full
multigrid (FMG) initialization took 5.5 ms with either boundary. Each
subsequent cycle repeated a chain of halo exchanges, coarsening, coarse
solves and a global convergence test. The periodic wave took nine cycles
and the isolated sphere took fourteen. The FFT solver applies its Green
function with a forward and inverse transform pair.

Two changes in a benchmark-only solver reduced this cost at the same
1e−11 relative residual tolerance. The strongest 256³ candidates were
a **10% larger finest-grid coarse correction** for the periodic wave and
**1.15 relaxation with extra intermediate smoothing** for the isolated
sphere. Both deserve a broader test before changing production defaults.

![Relative residual after initialization and after each fine V-cycle](convergence.svg)

## What changed convergence

The [complete residual histories](convergence.csv) start immediately after
nested iteration. The ordinary early rejection path only needs part of a
failed residual. A separate untimed solve evaluated the full relative L2
residual after every cycle and had to return the same cycle count and
terminal residual.

* **Periodic.** The original residual went from 7.21e−3 at initialization to
  3.69e−4 after one cycle. The late ratio between consecutive residuals was
  about 0.117. Increasing only the restriction weight for the finest defect
  by 10% left the initial residual unchanged. By cycle 4 the residual was
  3.58e−9 versus 4.48e−7. The advantage arose early, then diminished as
  the residual approached tolerance. Reducing the weight by 5% cost two
  extra cycles.
* **Isolated.** The initial residual was 3.61e−2. The outermost cell layer
  contributed 64% of its square, 20% after cycle 1 and just 0.30% by
  cycle 7. The remaining seven cycles primarily reduced interior defects.
  The late residual ratio was 0.22–0.24. The weighted smoother with extra
  intermediate sweeps started at 3.19e−2 and gave late ratios around 0.07.
  Improving the initial boundary interpolation alone would leave most of
  the slow tail.

These problems use different sources as well as different boundary
conditions. Neither history isolates the effect of the boundary alone.

## Four-node parameter screen

[Job 1302951](pilot.csv) used four workers per HPX locality and four
planes per locality on the finest grid. The two controls bracket the
trial sequence. Times are medians of three warm solves, using the slowest
locality for each sample. They exclude construction, force readout and
diagnostic scans. The trial columns use the same choice for a given
boundary on both grids.

| Grid | Boundary | Localities | Controls (ms) | Trial (ms) | Fine cycles | Trial residual | Trial force error |
|---|---|---:|---:|---:|---:|---:|---:|
| 128³ | periodic | 32 | 27.67 / 23.04 | 19.32 | 10 → 8 | 4.56e−12 | 2.01e−4 |
| 128³ | isolated | 32 | 31.36 / 31.34 | 24.22 | 15 → 9 | 1.27e−12 | 4.13e−4 |
| 256³ | periodic | 64 | 64.25 / 66.59 | **53.92** | 9 → 7 | 2.40e−12 | 5.02e−5 |
| 256³ | isolated | 64 | 92.58 / 91.11 | **64.97** | 14 → 8 | 7.78e−12 | 1.03e−4 |

All 76 retained rows met tolerance. Absolute changes in analytic relative
L2 force and potential error norms from the matching control were below
6.8e−12. The solutions can differ in their low bits. This single forward
screen gives candidate settings. It cannot resolve small differences or
establish optimal weights for other sources.

Keep the finest sweeps cheap. At 256³ isolated, relaxation 1.15 alone
took 12 cycles and 79.26 ms. Two sweeps before and after every nonbottom
level with that relaxation took eight cycles and 85.25 ms. Keeping one
sweep before and after on the finest level achieved those same eight
cycles in 64.97 ms. At 128³ periodic, a nine-cycle variant with one sweep
at all nonbottom levels (`w115_115_110_o`, 17.71 ms) beat the eight-cycle
correction trial. Optimize elapsed time as well as cycle count.

| 256³ | Logical sends per solve | Payload per solve, decimal GB |
|---|---:|---:|
| Periodic control → correction trial | 13,569 → 11,076 | 2.168 → 1.718 |
| Isolated control → relaxation trial | 12,735 → 11,956 | 2.674 → 1.913 |

The extra intermediate sweeps in the isolated trial offset some of the
message savings. The periodic variant `w115_115_110_o` traded 3.53 ms
for fewer sends (8,896) and more payload (1.781 GB) than the seven-cycle
trial. Counts cover explicit solver payloads, excluding runtime headers,
collective internals and benchmark traffic.

## Where the time goes

[Mean times](phases.csv) in ms across all localities and all three warm
samples of the original FMG configuration at 256³, 64 × 4. Timers are
exclusive within each locality. Waiting on a different locality can
coincide with useful work there, so removing an entire wait category
would not necessarily save that much elapsed time.

| Phase | Periodic | Isolated |
|---|---:|---:|
| Pack, post and reconstruct faces | 12.34 | 15.88 |
| Exposed face waits | 6.71 | 6.66 |
| Smoothing | 13.26 | 16.73 |
| Restrict and prolong corrections | 5.50 | 13.92 |
| Wait for return on inactive coarse owners | 11.65 | 15.10 |
| Other interlevel routing and waits | 1.47 | 2.28 |
| Local convergence checks | 1.63 | 4.85 |
| Convergence vote including arrival skew | 4.47 | 9.26 |
| Preparation, isolated boundaries, restoration and control | 6.40 | 6.31 |
| **Mean wall time** | **63.43** | **90.99** |

[FMG startup](startup.csv) is included in these times. It accounts for
5.51 ms periodic and 5.54 ms isolated. Early rejection already limits
fine residual scans to 22% and 25% of a full scan on every check. The
separate vote still happens every cycle.

Locality zero participates on every level and entered 150 periodic and
124 isolated face exchange rounds including startup. With contiguous
rank placement, only about 6.6% and 4.9% of explicit bytes would cross
nodes. These are route estimates. We did not measure link utilization.
The gap includes packing, copying, reconstructing neighbor updates, and
waiting for contracted coarse grids even within a node.

## Scaling and the FFT comparison

The [earlier production comparison](../qb_mg_fmg/README.md) and its
[paired samples](../qb_mg_fmg/samples.csv) supply the FFT timings and
strong scaling. Job 1301345 used the same problems and four-node layouts,
with two measurement orders. The current screen measured multigrid at
one layout per size. It did not retime FFT at scale.

| Grid | HPX layout | Periodic FMG / FFT4 (ms) | Isolated FMG / FFT4 (ms) |
|---|---|---:|---:|
| 128³ | 32 × 4 | 23.51 / 3.86 | 28.18 / 9.71 |
| 128³ | 64 × 4 | 30.45 / 6.45 | 31.11 / 9.76 |
| 256³ | 32 × 4 | 81.77 / 15.03 | 120.41 / 69.76 |
| 256³ | 64 × 4 | 62.11 / 13.96 | 91.30 / 47.30 |
| 256³ | 128 × 2 | 86.74 / 20.87 | 114.49 / 47.08 |

At 256³ and 64 × 4, the original FMG solver took 4.45× the periodic FFT
time and 1.93× the isolated FFT time. Its explicit payload was 5.4× and
2.0× the corresponding FFT payload. The isolated FFT has extra work for
the padded free-space convolution. FFT4 was also more accurate on these
two analytic cases. See the [force errors and setup costs](../qb_mg_fmg/README.md#accuracy-and-communication)
before applying these warm times to a one-off solve.

### Priorities for the next experiment

1. **Reduce cycles first.** Validate the two weights on a wider set of
   wavelengths, off-center sources, mixed spectra and uneven partitions.
   Compare both measurement orders with an uninstrumented control. The
   multipliers need no new halo fields, messages or full-grid passes.
   They change the floating-point updates. Keep the physical FMG source,
   final residual test and symmetric preconditioner unchanged.
2. **Keep enough planes per owner.** Four planes per locality with four
   workers is a good starting point here. At fixed 256 cores, going to
   two planes on 256³ increased FMG time 40% periodic and 25% isolated.
   The first coarsening then idles half the localities. Test a later
   contraction against the cost of more one-plane exchanges. Record
   bytes and sends as well as time.
3. **Reduce serialized work on the active path.** Test parallel packing
   and reconstruction of large faces, with small levels kept serial.
   Measure the impact on the last active coarse owner. Isolated
   restriction and prolongation alone took 13.92 ms per average locality.
4. **Remove avoidable votes cautiously.** Compare a fixed, short initial
   block of cycles without convergence votes against the current prefix
   path. Preserve nonfinite and device failure reporting and require a
   complete residual before accepting. Count extra cycles on easy inputs.
   The entire vote category was only 4.47 and 9.26 ms, some of it arrival
   skew, so this ranks below convergence improvements.

## How the probe works

[Henshaw, §4.4](https://www.overtureframework.org/publications/automg.pdf#page=12)
analyzes weighted red-black relaxation for three-dimensional smoothing.
[Tomida and Stone, §§2.3.1–3](https://arxiv.org/pdf/2302.13903#page=5)
use cell-centered multigrid with over-relaxation, averaging and trilinear
interpolation in Athena++. [Zhang (1997)](https://www.sciencedirect.com/science/article/pii/S0096300396001944)
describes scaling restricted residuals as a way to adjust the coarse
correction in linear multigrid. The specific settings here are empirical.

[Instrumentation](instrument.py) generates copies in the build directory.
The measured path uses cutoff 16, tree reductions, spaced owners, paired
halos, early rejection, FMG and a 16-sweep bottom solve at 2³. Entries
`base` and `repeat` disable timers. Entry `trace` enables phase timers
with the same numerical settings. Each method starts with a fresh solver
and one cold solve. A separate method primes the locality pool.

Codes `wPRE_POST_BETA_S` divide the three integers by 100. The first two
weights apply the [relaxation update](trial.hpp)
`old + omega * (GS - old)` before and after correction at widths ≥16,
including paired ghost reconstruction and intermediate FMG cycles.
At unit weight the code takes the original update. BETA multiplies the
restricted defect only on the descent from the finest level. For S,
`o` takes one pre- and one post-sweep everywhere above the bottom,
`t` takes two of each, and `f` takes one of each on the finest level and
two elsewhere. The original `d` selects `f` periodic and `o` isolated.
The highlighted trials are `w100_100_110_d` and `w115_115_100_f`.

## Reproduction and checks

Use the measured OctoII snapshot `4c6a9f938b671092c9b347e03b9c6107faa9971f`
with this directory overlaid. Results apply to that snapshot. Use HPX
FFT `b65d666e` as `hpxfft` and the [Queen Bee environment](../qb_multigrid/README.md#reproduction)
with HPX 2, GCC 13.2 and FFTW 3.3.11. Build inside a CPU allocation.
Set `build` to a private scratch path and `archive` to the FFTW tarball.
Use a single BLAS/OpenMP thread. HPX handles all transfers.

```sh
cmake -S benchmark/gravity_compare/qb_fmg_profile -B "$build" \
  -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR" -DFFTW_ARCHIVE="$archive" \
  -DENABLE_SSE2=ON -DENABLE_AVX=ON -DENABLE_AVX2=ON \
  -DCMAKE_C_FLAGS_RELEASE="-O3 -DNDEBUG -march=native" \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -march=native"
cmake --build "$build" --parallel 6 --target plain probe
```

Job 1302946 checked seven translation units for
`-fno-fast-math -ffp-contract=off`. At 64³ on 3 × 2 and 128³ on 4 × 4,
both boundaries matched the unmodified MG field fingerprint, analytic
errors, residual and iterations at unit weights. Paired reconstruction
also matched separate color exchanges for `w115_115_100_o`,
`w110_100_105_d`, `w100_100_110_d` and `w125_125_100_d`. These checks
compare identical partitions. The unmodified binary also ran FFT4.

For the four-node screen, place 8 or 16 HPX localities per node with
four cores per locality. Set the same environment on all localities.

```bash
export MG_TUNE=3 MG_GROUP=1 MG_WORKERS=4 MG_NODES=4 MG_COLOR=0
export MG_LIST='w100_100_100_o w100_100_100_t w105_105_100_d w110_110_100_d w115_115_100_d w120_120_100_d w125_125_100_d w115_100_100_d w100_115_100_d w110_110_100_o w115_115_100_o w120_120_100_o w115_115_100_f w115_115_100_t w100_100_95_d w100_100_105_d w100_100_110_d w115_115_105_o w115_115_110_o w115_115_95_o'
for shape in '32 128' '64 256'
do
    read -r MG_SITES MG_WIDTH <<< "$shape"
    export MG_SITES MG_WIDTH
    mpiexec -n "$MG_SITES" --map-by "ppr:$((MG_SITES/4)):node:PE=4" \
      --rank-by slot --bind-to core "$build/probe" --hpx:threads=4 \
      --hpx:use-process-mask --hpx:localities="$MG_SITES" \
      --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
      > "p$MG_SITES.csv"
    grep -q QB_VERIFIED "p$MG_SITES.csv" || exit 1
    awk -f benchmark/gravity_compare/qb_fmg_profile/extract.awk \
      "p$MG_SITES.csv" > "summary$MG_SITES.csv"
done
```

[The extractor](extract.awk) retains a compact subset. It omits the
priming method and four exploratory weights out of twenty. For each
layout, `QB` rows give width, boundary, method, three warm times, relative
potential and force errors, cycles, residual, payload bytes and sends.
The [pilot table](pilot.csv) adds layout and median time. In
[phases.csv](phases.csv), `mean` averages all localities and `root`
averages locality zero. Columns from `serial_wall` onward are overlapping
worker diagnostics and counters, excluded from the phase sum. In
[startup.csv](startup.csv), initialization time and face rounds are per
locality. Bytes and scanned cell counts sum over localities per solve.
For `H` rows, sum the normalized squared defects across ranks, take the
square root for `err`, and divide the face-only and edge-plus-corner
contributions separately by the total square. The resulting fractions
in [convergence.csv](convergence.csv) are disjoint.
