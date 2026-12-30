# Weighted distributed multigrid on Queen Bee 4

The optimized isolated solve saved time on every layout, but it removed
more work from the part that scales well. On a 256³ sphere, fine V-cycles
fell from 14 to 8. The locality active on every level nevertheless
entered **136 face exchange rounds instead of 124**. More intermediate
smoothing and earlier loss of active owners limit the benefit of more cores.

At the original relative residual limit of 1e−11, the best follow-up
for isolated gravity was to use different fine pre- and post-relaxation
weights. At 256³ this saved one cycle for the core, displaced sphere and
binary. Keep the current periodic weights. The largest speedup required
a different stopping target and has a different accuracy contract.

![Exchange rounds and time per locality](scaling.svg)

## Why isolated scaling fell

Job 1304485 ran the actual previous FMG policy, weighted FMG and FFT4
on qbd296–299, four dual-socket Xeon Platinum 8358 nodes. The sources
are the [diagonal periodic wave and centered isolated sphere](../qb_mg_weighted/sources.hpp).
Each method used a fresh solver and a cold solve, then three warm solves.
Here and below the time per solve is the median of the three slowest-rank
times, averaged over two launcher orders unless a single screen is specified.
Setup, source generation, acceleration readout, field validation, detailed
phase traces and full residual histories are excluded from these wall times.

| Cores | HPX sites × workers | Periodic FMG ms | Weighted ms | FFT4 ms | Isolated FMG ms | Weighted ms | FFT4 ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 32 × 1 | 159.93 | 114.98 | 23.07 | 254.99 | 160.67 | 127.06 |
| 128 | 32 × 4 | 82.60 | 57.45 | 15.28 | 119.68 | 81.91 | 69.39 |
| 256 | 64 × 4 | 69.23 | 53.96 | 14.64 | 88.78 | 61.49 | 46.07 |
| 256 | 128 × 2 | 88.20 | 59.90 | 21.20 | 120.69 | 78.62 | 47.24 |

* At 32 × 1 weighting saved 37.0% on the sphere. At 64 × 4 it saved
  30.7%. The ratio of the 32-core time to the 256-core time fell from
  2.87× to 2.61×. FFT4 achieved 2.76×. Both orders showed the same
  decline for isolated MG. The [previous eight-field run](../qb_mg_weighted/README.md)
  showed 2.77× to 2.58× averaged over the four isolated sources.
* The decline occurred mainly within a locality in this run. At 32
  localities the 1-to-4 worker gain fell from 2.13× to 1.96×. At four
  workers the 32-to-64 locality gain changed from 1.35× to 1.33×.
* These are end-to-end policy comparisons. The optimized path also
  parallelizes packing and defers early convergence checks. The timing
  differences cannot be attributed to relaxation weights alone.
* Periodic results are noisier. At 64 × 4 the weighted wave measured
  42.88 and 65.03 ms in opposite orders. Both are included. The two
  timer-enabled samples measured 44.62 and 44.48 ms. The 32-to-256-core
  speedups on this wave were 2.13× weighted and 2.31× unweighted. Avoid drawing
  a general conclusion about periodic scaling from that pair.

### Communication and work

The [phase table](profile/phases.csv) uses exclusive elapsed time on
each locality and then averages over all localities. Each order uses the
actual call attaining the median maximum time. Waits overlap computation
on other ranks, so their sum is not an attainable speedup. The input and
output work includes normalization, boundary construction, gauge, unit
conversion and control. Restriction and interpolation are counted as grid
work with smoothing. Faces include packing, posting, overlap left exposed
as wait, ghost reconstruction and the owned black boundary update. The
inactive wait counts the return of the correction to a locality that
dropped out on descent. Routing includes all other interlevel transfers
and waits. The norm includes the global decision and arrival skew.

| Case | Layout | Grid work | Faces | Inactive wait | Routing | Norm and vote | Input and output | Total ms |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Isolated old | 32 × 1 | 152.48 | 68.74 | 7.97 | 2.15 | 18.36 | 12.53 | 262.24 |
| Isolated weighted | 32 × 1 | 91.61 | 46.74 | 6.18 | 1.43 | 7.77 | 11.93 | 165.67 |
| Isolated old | 32 × 4 | 55.30 | 28.74 | 7.93 | 1.63 | 17.41 | 10.33 | 121.34 |
| Isolated weighted | 32 × 4 | 35.08 | 21.52 | 6.62 | 1.03 | 8.25 | 9.65 | 82.15 |
| Isolated old | 64 × 4 | 25.74 | 27.75 | 15.56 | 2.35 | 14.86 | 6.76 | 93.02 |
| Isolated weighted | 64 × 4 | 16.38 | 20.48 | 14.17 | 1.46 | 5.47 | 5.74 | 63.69 |
| Isolated weighted | 128 × 2 | 11.57 | 24.85 | 25.01 | 3.57 | 6.63 | 5.11 | 76.73 |
| Periodic old | 64 × 4 | 13.54 | 22.73 | 10.83 | 1.43 | 6.05 | 6.23 | 60.80 |
| Periodic weighted | 64 × 4 | 10.07 | 15.21 | 8.61 | 1.09 | 3.39 | 5.99 | 44.36 |
| Periodic weighted | 128 × 2 | 6.95 | 18.78 | 21.75 | 2.88 | 5.12 | 5.72 | 61.20 |

Three observations explain the remaining gap.

1. **Work moved down the hierarchy.** Both weighted solvers take one
   pre- and post-sweep at 256³ and two each below it. Previously, isolated
   FMG used one everywhere above the bottom. In [level order](profile/levels.csv)
   256³, 128³, 64³, 32³, the root's isolated rounds changed from
   28 + 30 + 32 + 34 to 16 + 36 + 40 + 44, including FMG initialization.
   Periodic already used two intermediate sweeps and fell from 150 to
   108 rounds. At 64 × 4 isolated explicit payload fell from 2.674 to
   1.913 GB, yet sends fell just 6.1% from 12,735 to 11,956.
2. **Coarse ownership contracts.** Moving from 32 to 64 sites with four
   workers cut grid work by 18.70 ms on isolated gravity but face work
   saved only 1.04 ms. Inactive wait rose 7.55 ms. At 64 sites the
   128³-to-64³ transition leaves 32 owners and accounts for 9.59 ms of
   the 14.17 ms inactive wait. At 128 sites the first descent already
   loses half the owners. Its 18.05 ms alone exceeds the entire inactive
   wait at 64 sites. Four-plane fine slabs beat two-plane slabs at the
   same core count on both boundaries.
3. **The face cost includes local work.** Of 20.48 ms isolated at 64 × 4,
   post and pack took 7.41 ms, replay and boundary update 6.59 ms, and
   exposed waiting 6.48 ms. Only 5.0% of explicit bytes crossed node
   boundaries by rank mapping (periodic 6.6%). These are logical payloads
   excluding HPX headers and implicit collective traffic. No link counters
   were sampled. Isolated multipole work, exchange and face evaluation
   together cost 2.85 ms. The padded FFT spent 39.24 ms in transforms
   and 5.75 ms in redistribution. Periodic FFT spent 9.41 and 3.00 ms.

## Fewer fine cycles

On the wave, the weighted [full residual](profile/defects.csv) was
7.16e−3 just after initialization, 4.79e−9 after four cycles and 3.98e−12
after six. On the sphere it started at 3.19e−2 and reached 3.81e−7 after
four, 2.51e−8 after five and 7.78e−12 after eight. At cycle seven it was
still 1.10e−10. Face cells excluding edges carried 61% of the initial
squared residual and 28% at cycle seven. Boundary handling alone cannot
remove the remaining interior error. Full scans ran on a separate solve
required to match the timed terminal residual and cycle count.

### Keep the 1e−11 criterion

The [single-change screen](screen/samples.csv) used 64 × 4 on 256³
and 32 × 4 on 128³. Each screen ran in one order, with identical
weighted controls at both ends. Small timing differences are uncertain.

* The higher-order FMG seed from [Tomida and Stone, Eq. 18 and Fig. 1](https://arxiv.org/pdf/2302.13903#page=5)
  uses weights (5, 30, −3)/32 or their mirror on each axis. It keeps the
  V-cycle correction trilinear. With one coarse ghost layer our version
  had to refresh both fine ghost colors after each initial interpolation.
  The 128³ sphere dropped from nine cycles to eight. At 256³ the sphere
  stayed at eight and the wave needed seven instead of six. An additional
  V-cycle on the first coarse level also saved no fine cycles at 256³.
* Reducing both intermediate sweeps to one cost four extra cycles on
  the 256³ sphere. Taking one on just the down or up leg cost one extra
  cycle. For the down-leg change, messages fell from 11,956 to 10,904
  but payload rose from 1.913 to 1.944 GB. The 63.36 ms result sat near
  the two controls. A four-plane minimum at coarse levels reduced sends
  to 7,556 and bytes to 1.734 GB, yet took 68.11 ms. A cutoff of 32 also
  failed to improve both problems. Avoid shrinking the active set earlier.
* Informed by [Yavneh on red-black SOR](https://epubs.siam.org/doi/abs/10.1137/0917013)
  and the [previous correction experiments](../qb_fmg_profile/screen.md),
  we varied fine pre/post and intermediate weights and the first two
  defect multipliers. No single change beat six cycles on the wave or
  eight on the sphere at the strict target.

In job 1304527 on qbd146, 164, 233 and 241 we [screened 96 combinations
per boundary](refine/samples.csv) on the same two 256³ sources. We selected
by fewest cycles, then smallest final residual, then name. This avoids
selecting a lucky timing. The best strict cycle counts stayed at six and
eight. Testing six other density fields revealed a useful difference.

| 256³, 64 × 4 | Current → selected cycles | Current ms | Selected ms | Target 1e−7 ms | Target 1e−5 ms |
|---|---:|---:|---:|---:|---:|
| Diagonal wave | 6 → 6 | 46.36 | 45.27 | 33.84 | 33.92 |
| Axial | 6 → 6 | 47.18 | 46.65 | 36.13 | 34.16 |
| Oblique | 7 → 8 | 50.72 | 57.56 | 34.25 | 34.14 |
| Mixed | 7 → 8 | 52.21 | 59.49 | 36.81 | 34.50 |
| Centered sphere | 8 → 8 | 64.87 | 64.14 | 44.61 | 37.82 |
| Compact core | 8 → 7 | 61.70 | 55.35 | 42.86 | 35.51 |
| Displaced | 8 → 7 | 62.07 | 55.71 | 44.64 | 35.87 |
| Unequal binary | 8 → 7 | 60.43 | 54.97 | 43.61 | 35.66 |

**Isolated.** Use 1.08 pre and 1.19 post on the finest level and
1.24 on intermediate grids at least 16 wide. Multiply the first two
restricted defects by 0.99 and 1.02, leaving the physical source and
deeper corrections unchanged. These are the parameters in
`w108-119-124-99-102-9`. The average fell 7.6% from 62.27 to 57.54 ms
at 256³, winning seven of eight individual order/source comparisons.
At 128³ the average fell from 22.81 to 21.75 ms with four wins in eight.
This is a candidate for broader testing. It changes rounding and has
little margin on the binary, which stopped at 8.74e−12.

**Periodic.** The selected `w110-110-115-107-100-9` reduced the final
wave residual to 1.38e−12, but increased mean 256³ time from 49.12
to 52.24 ms. Keep the current policy. Delaying the first full convergence
decision until cycle six periodic or seven isolated preserved all 32
same-layout fingerprints. It saved about 2.5% on 256³ periodic, with
negligible gains on 256³ isolated. Easy or near-zero sources could
pay for unnecessary cycles.

### A different stopping target

[Confirmation data](confirm/samples.csv) cover the eight [analytic
densities](../qb_mg_weighted/sources.hpp) at two resolutions. Each row
averages four source medians. All trial variants share one diagnostic
binary with timers disabled, with the order reversed in a second pass.
The plain solver and FFT4 references use the production translation
units on the same nodes in one independent pass. Rounding and code
generation can differ between the trial and production executables.
The two relaxed targets use the **current** weights.

| Case | Plain MG ms | Trial MG ms | Selected ms | Delayed vote ms | 1e−7 ms | 1e−5 ms | FFT4 ms |
|---|---:|---:|---:|---:|---:|---:|---:|
| Periodic 128³ | 17.37 | 17.81 | 17.12 | 16.85 | 12.64 | 11.55 | 4.06 |
| Periodic 256³ | 51.59 | 49.12 | 52.24 | 47.87 | 35.26 | 34.18 | 14.76 |
| Isolated 128³ | 22.65 | 22.81 | 21.75 | 22.32 | 14.73 | 12.34 | 10.32 |
| Isolated 256³ | 62.69 | 62.27 | 57.54 | 62.24 | 43.93 | 36.22 | 46.41 |

The 1e−7 experiment brought the four 256³ isolated problems down to five
cycles, 8,238 sends and 1.249 GB on average. All periodic 256³ sources
took four cycles, the first permitted convergence check. The 1e−5 trials
on that grid therefore performed the same periodic iterations and their
timing differences are noise. All 128³ cases took four or five cycles at
1e−7. FFT4 remains more accurate on both boundaries.

[Unrounded analytic errors](confirm/accuracy.csv) give the following
maximum changes across both boundaries, resolutions and all sources.
For each trial we report `100 × |trial error / strict error − 1|`. Each
error is relative L2 against the analytic field. These are changes in
error norms. They cannot bound pointwise differences or long-term drift.

| Stopping target | Largest force-error change | Largest potential-error change |
|---|---:|---:|
| 1e−7 | 0.00219% | 0.00299% |
| 1e−5 | 0.0124% | 0.0350% |

The 1e−7 trial beat the current strict solver in all 32 order/source/grid
comparisons. At 256³ the isolated solve averaged 43.93 ms versus 46.41 ms
for FFT4, a small difference across separate executions. Readout
included, the respective times were 48.10 and 55.13 ms. The relaxed
periodic solve still took 2.39 times as long as FFT4. Including force
readout narrowed this to 37.88 versus 27.73 ms. Even with four V-cycles,
periodic MG moved 1.043 GB compared with 0.401 GB for FFT4, despite
fewer explicit sends (7,179 versus 8,192). Further reductions in message
count alone would leave both the volume and the sequential dependencies.

For scale, at 256³
the strict MG force error for the sphere was 1.03e−4, compared with
1.26e−7 for FFT4. On the wave the same errors were 5.02e−5 and 1.21e−8.

### What to try next

1. **Keep the strict solver as the reference.** Test the isolated
   pre/post split on irregular clustered densities and near-boundary
   sources before exposing it. At 256³ it saved 4.73 ms of the 15.86 ms
   gap between trial MG and FFT4. Lower residual at a fixed cycle count
   did not reliably predict better results on a different source.
2. **Test a force-error budget separately.** A relative residual near
   1e−7 is worth evaluating for mesh-limited problems. Require comparisons
   of per-cell and particle accelerations, accumulated momentum and
   long-time energy against strict solves. A global L2 residual cannot
   certify local accuracy. [Work on flux-based stopping criteria](https://who.rocq.inria.fr/Martin.Vohralik/Files/Pub_NM_18_a.pdf#page=17)
   separates algebraic and discretization errors. Its bounds do not
   directly apply to this code.
3. **Target the 128³ sweep and return to 64³.** Keep four workers per
   site. First measure fused packing of both outgoing faces and reuse of
   sent buffers once HPX completes the send. Preserve the exact red-black
   dependency. Reducing the cost of local copies matters even for same-node
   neighbors. For a larger redesign, test smaller, more nearly cubic
   subdomains with delayed owner contraction. Measure any additional
   neighbor messages against fewer surface bytes, as illustrated by
   the [HPGMG communication patterns](https://hpgmg.org/static/SC16-HPGMG-BoF-Intro.pdf#page=9).
   We did not time these proposed kernel or decomposition changes.

## Reproduction and interpretation

This is a benchmark-only study. Use OctoII revision
`0f1b5a4f8d1979ded94f678a4d652e62bd8a2d6f` plus this directory, with
`hpxfft` at `b65d666ee6cf7cbab2a0ff4461d8f7f667e0fbbd`. See the
[Queen Bee build environment](../qb_multigrid/README.md#reproduction).
Both jobs used GCC 13.2, HPX 2, FFTW 3.3.11 codelets, HPX's MPI
parcelport, and one physical CPU core per HPX worker. APEX was disabled.
All application communication uses HPX. [Source hashes](inputs.sha256)
are relative to the repository root. The launcher added the refinement
branch after the first measurements. Both jobs used the same binaries.

* [instrument.py](instrument.py) generates separate copies in the build
  directory, extending the [earlier FMG probe](../qb_fmg_profile/README.md).
  It times exclusive driver intervals without summing worker timers.
  In the level table each entry averages over all sites, with the wait
  for a missing owner charged to the **fine** side of that transition.
  `root` means site zero. `slow` is the rank attaining the maximum time
  on the selected call. `init` and worker statistics overlap other phases.
  The face-round count includes FMG startup. The histories use a separate
  full scan immediately after the seed and after each cycle.
* The [driver](measure.sh) records placement, method order and source
  selection in a spec alongside each launch. `plain` runs production
  solvers. `probe` selects variants and traces. `debug` uses an
  assertion-enabled driver and MG implementation. `prime` warms up each
  boundary, `now` and `repeat` use the optimized solver, `old` uses
  unweighted FMG. Both use paired halos, tree reductions, spaced owners,
  prefix rejection and cutoff 16. `traceNow` and `traceOld` enable timers.
  `wA-B-C-D-E-F` divides A through E by 100. They set the fine pre/post
  weights, intermediate weight and first two defect scales. F is the
  first depth with one sweep each way instead of two. F=9 never triggers.
  The parameters are confined to [variants.hpp](variants.hpp) and the
  generated solver. `r7` and `r5` change only the residual threshold.
* IDs 0 through 3 are wave, axial, oblique and mixed for periodic, and
  sphere, core, displaced and binary for isolated. The MG stencil and
  force are second order. Isolated MG uses degree-four multipoles. FFT4
  uses a fourth-order force and the padded free-space kernel for isolated
  gravity. The comparison fixes mesh and density. Both the operator and
  the accuracy achieved differ between methods.
* Job 1304460 passed 144 records on 64³ (3 × 2) and 128³ (4 × 4).
  The unmodified and traced controls matched. Assertion-enabled, paired
  and separate-color runs matched at fixed partition for the methods in
  `check`. [report.py](report.py) verifies coverage, CPU masks, finite
  results, convergence, fingerprints, slowest-rank times, phase totals,
  byte and message counts, and final residual histories. It uses the
  [shared validation helpers](../qb_mg_worker_profile/reduce.py).
* [Profile samples](profile/samples.csv) include both orders. For
  [confirmation](confirm/samples.csv), selection used the smallest
  residual among minimum-cycle weights on each centered training problem.
  Only the two selected weight codes and the order of the trial variants
  were carried into the wider comparison. The same sources were used
  on 128³. Neither timing order is an independent machine replication.

From the repository root, set `build` to a fresh absolute directory
and `archive` to the FFTW tarball. Use one-node CPU allocations with
at least 16 cores for the build and checks, and four 64-core nodes for
the distributed runs. Keep the source, compiler and runtime identical.

```bash
b=benchmark/gravity_compare/qb_weighted_profile
sha256sum --quiet -c "$b/inputs.sha256"
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake -S "$b" -B "$build" -DCMAKE_BUILD_TYPE=Release \
    -DHPX_DIR="$HPX_DIR" -DFFTW_ARCHIVE="$archive" \
    -DENABLE_SSE2=ON -DENABLE_AVX=ON -DENABLE_AVX2=ON \
    -DCMAKE_C_FLAGS_RELEASE="-O3 -DNDEBUG -march=native" \
    -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -march=native"
cmake --build "$build" --target plain probe debug
run_case() {
    local raw="$build/$1"
    bash "$b/measure.sh" "$build" "$raw" "$1"
    mkdir -p "$raw/verified"
    local script="$PWD/$b/report.py"
    (cd "$raw/verified" && python3 -B "$script" ..)
}
run_case check
# Four nodes from here
run_case profile
run_case screen
run_case refine
export PER_TEST="w110-110-115-107-100-9 late"
export ISO_TEST="w108-119-124-99-102-9 late"
run_case confirm
awk -F, 'BEGIN{OFS=",";print "n,bc,variant,phi_l2,force_l2"} \
    $1=="QB" && $6!="0prime"{print $4,$5,$6,$17,$18}' \
    "$build"/confirm/verifyf{128,256}.csv > "$build/accuracy.csv"
```
