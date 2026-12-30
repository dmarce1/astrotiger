# Weighted full multigrid for distributed gravity

On Queen Bee 4, the weighted CPU solver took less time than the previous
full multigrid (FMG) solver in all 64 matched source and layout comparisons.
FFT4 was faster and more accurate in all 64. These are repeated solves
of the 3D uniform slab problem.

| 256³ on 64 HPX localities × 4 workers | FMG | Weighted FMG | FFT4 | Time saved vs FMG |
|---|---:|---:|---:|---:|
| Periodic, four sources | 71.59 ms | **46.79 ms** | 14.63 ms | 34.6% |
| Isolated, four sources | 92.23 ms | **60.76 ms** | 46.60 ms | 34.1% |

## Use the new mode

For the measured configuration, set these in the environment before
creating a new adaptive CPU multigrid solver. The console locality
selects the settings on the first solve and shares them in the existing
configuration vote.

```sh
export OCTOII_POISSON_START=weighted
export OCTOII_POISSON_REDUCTION=tree
```

`weighted` enables nested iteration and defaults to one pre- and one
post-sweep on the finest grid and two of each at intermediate levels.
At widths of at least 16, the red-black update is
`old + 1.15 * (GaussSeidel - old)` on both owned cells and replayed
ghosts. Periodic solves also scale the first restricted *defect* by
1.10. The physical FMG source, 2³ bottom solve and 1e−11 convergence
criterion are unchanged. All inputs still receive a full residual test
before acceptance, except the exact zero-source early return.

The tree setting is independent. Omitting it retains the existing
reduction default, including ordered periodic sums. The default start
remains `zero`, and `fmg` still selects unweighted nested iteration.
Fixed symmetric cycles and CUDA ignore the new controls.

| Override | Weighted default | Other choice | Behavior |
|---|---|---|---|
| `OCTOII_POISSON_SMOOTH` | `fine` | `one`, `full` | Existing sweep policies override the weighted schedule. |
| `OCTOII_POISSON_PACK` | `parallel` | `serial` | Split paired face packing into joined HPX row tasks at widths ≥256. Fuse ghost reconstruction with the corresponding owned black rows. Serial keeps separate phases. |
| `OCTOII_POISSON_CHECK` | `defer` | `each` | On widths ≥64, first test after four cycles, then every cycle. Easy nonzero inputs can do extra work. |
| `OCTOII_POISSON_SLAB` | `paired` | `wide` | Experimental four-plane minimum on distributed coarse levels. External finest ownership stays fixed. |

For the other start modes the new overrides default to `serial`, `each`
and `paired`. Existing `OCTOII_POISSON_HALO=color` bypasses paired packing.
The weighted mode adds no full-grid allocations, extra halo fields or
additional per-sweep messages. The optional wide schedule trades
earlier contraction for thicker active coarse slabs and can change local
workspace requirements. Use the measured four-plane finest layouts first.

The [previous profile](../qb_fmg_profile/README.md) motivated the weights.
[Tomida and Stone, §§2.3.1–3](https://arxiv.org/pdf/2302.13903#page=5)
use cell-centered red-black relaxation at 1.15.
[Zhang (1997)](https://www.sciencedirect.com/science/article/pii/S0096300396001944)
analyzes scaling restricted residuals to alter the correction.
[Basu et al.](https://escholarship.org/uc/item/5mj57586) study local
recomputation to avoid exchanges. [Reisner et al.](https://arxiv.org/abs/1803.02481)
study incremental coarse redistribution. [PETSc](https://petsc.gitlab.io/petsc/release/manualpages/KSP/KSPSetCheckNormIteration/)
also supports deferring the first convergence norm. The thresholds and
periodic correction factor here are specific to this solver.

## Strong scaling

![Mean warm solve times for eight density distributions](scaling.svg)

Milliseconds per solve. Each row uses the same four nodes for all methods.
Each cell averages the four source medians for that boundary. For each
source, the median uses three warm solves after one cold solve. Each
sample is the maximum wall time over localities. The driver reloads the
source before each call, and excludes generation, setup, acceleration
readout, analytic checks and field fingerprints from solve time.

| Grid | Cores | HPX layout | Periodic FMG | Weighted | FFT4 | Isolated FMG | Weighted | FFT4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 256³ | 32 | 32 × 1 | 172.27 | 122.70 | 23.27 | 255.40 | 156.50 | 127.20 |
| 256³ | 64 | 32 × 2 | 149.70 | 105.53 | 18.57 | 212.94 | 129.47 | 101.58 |
| 256³ | 128 | 32 × 4 | 89.35 | 64.15 | 15.12 | 126.55 | 80.46 | 70.20 |
| 256³ | 128 | 64 × 2 | 103.16 | 70.52 | 14.92 | 136.76 | 88.34 | 64.58 |
| 256³ | 256 | 64 × 4 | 71.59 | 46.79 | 14.63 | 92.23 | 60.76 | 46.60 |
| 256³ | 256 | 128 × 2 | 99.81 | 64.63 | 21.81 | 123.82 | 78.35 | 51.24 |
| 128³ | 128 | 32 × 4 | 22.73 | 17.37 | 3.83 | 30.88 | 21.38 | 9.94 |
| 128³ | 256 | 64 × 4 | 27.59 | 21.04 | 6.32 | 32.92 | 23.25 | 10.04 |

From 32 × 1 to 64 × 4 on 256³, periodic strong scaling improved from
2.41× to 2.62×. Isolated speedup fell from 2.77× to 2.58× because the
new solver saved a larger fraction at low core counts. Its absolute
times were lower throughout. Doubling localities to 128 × 2 at fixed
256 cores increased weighted solve time by 38% periodic and 29%
isolated. At 128³ the best tested MG layout was 32 × 4.

At 256³ and 64 × 4, including acceleration readout increased weighted
and FFT4 elapsed times to 49.39 and 27.19 ms periodic and 64.77 and
54.97 ms isolated. For one-off isolated problems setup matters.
The respective constructor times averaged 2.09 and 186.25 ms.

## Accuracy and convergence

At 256³ and 64 × 4, reported errors are relative L2 against analytic
fields. The two multigrid variants agree to the precision shown for
these errors. On all measured layouts the largest absolute change in
either error norm was below 6.9e−12. The maximum weighted relative
residual was 9.89e−12 or smaller. These changes preserve the original
discretization accuracy while changing low bits of the solution.

| Density | Fine cycles | FMG ms | Weighted ms | FFT4 ms | Weighted residual | MG force error | FFT4 force error | MG potential error | FFT4 potential error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| wave | 9 → 6 | 77.43 | 44.43 | 13.34 | 3.98e-12 | 5.02e-5 | 1.21e-8 | 5.02e-5 | 3.25e-16 |
| axial | 8 → 6 | 57.73 | 43.31 | 14.15 | 7.41e-12 | 5.02e-5 | 1.21e-8 | 5.02e-5 | 3.53e-16 |
| oblique | 11 → 7 | 75.63 | 48.89 | 15.76 | 6.62e-12 | 2.52e-3 | 2.36e-5 | 1.86e-3 | 3.99e-15 |
| mixed | 11 → 7 | 75.58 | 50.51 | 15.30 | 4.07e-12 | 3.33e-4 | 5.93e-6 | 5.92e-5 | 2.58e-16 |
| sphere | 14 → 8 | 87.55 | 60.82 | 45.08 | 7.78e-12 | 1.03e-4 | 1.26e-7 | 1.99e-5 | 1.15e-14 |
| core | 15 → 8 | 94.33 | 60.46 | 48.30 | 5.95e-12 | 8.26e-4 | 9.09e-6 | 9.98e-5 | 4.30e-12 |
| offset | 14 → 8 | 88.20 | 60.75 | 47.22 | 4.27e-12 | 3.22e-4 | 9.09e-7 | 6.67e-5 | 1.77e-14 |
| binary | 15 → 8 | 98.84 | 61.03 | 45.79 | 6.94e-12 | 9.43e-4 | 1.42e-5 | 1.27e-4 | 1.61e-12 |

[Sources](sources.hpp) use a cube of side 2, total mass 0.75 and G = 1.
The periodic tests include the original diagonal wave, a shifted axial
mode, a (7, −4, 3) wave and four modes with different phases and spatial
scales. The uniform background makes the densities positive. Reference
potentials follow from the individual Fourier eigenvalues. Isolated
tests use compact polynomial spheres with analytic enclosed mass. They
cover radii 0.75 and 0.25, a displaced radius-0.45 sphere and an unequal
2:1 binary of radii 0.28 and 0.19. All support lies inside the inscribed
sphere. MG uses degree-four isolated boundary moments and second-order
forces. FFT4 uses the padded free-space Green function for isolated
problems and fourth-order force readout for both boundaries.

## Communication

Mean explicit sends and decimal GB per solve across the four sources at
256³ and 64 × 4. Counts include same-node payload, and exclude runtime
headers, implicit collective traffic and post-solve checks.

| Boundary | FMG | Weighted FMG | FFT4 |
|---|---:|---:|---:|
| Periodic | 14,574.75 / 2.337 | 10,389.75 / 1.606 | 8,192 / 0.401 |
| Isolated | 13,110.5 / 2.766 | 11,956 / 1.913 | 8,130 / 1.326 |

Weights and scheduling together reduced payload by 31% on both problems.
Explicit sends fell by 29% periodic and 9% isolated. The two intermediate
sweeps cost more messages per isolated cycle. Deferring three early
convergence votes saves additional collective calls outside these counts.

## Which changes helped?

The [one-node screen](components.csv) from job 1303700 used 256³,
four localities and four workers each. The values below are the medians
of three warm solves, in ms. Each of the last four columns starts from
the weighted arithmetic and smoothing schedule.

| Source | FMG control | Weighted only | Parallel faces | Deferred vote | Both | Separate colors only |
|---|---:|---:|---:|---:|---:|---:|
| Wave | 478.31 | 354.94 | 358.38 | 355.01 | 352.37 | 365.73 |
| Sphere | 730.90 | 457.22 | 454.83 | 455.47 | 454.47 | 467.72 |

Most of the improvement came from reducing fine cycles. For the wave,
paired halos used 939 sends and 98.17 MB, compared with 1,803 sends and
91.05 MB for separate colors. The sphere used 900 sends and 95.87 MB
versus 1,716 and 89.41 MB. Fewer sends helped despite the extra bytes.
The small differences from parallel packing and deferred votes varied by
source and do not establish independent multi-node speedups. Four owners
at cutoff 16 gave the same coarse partition for both slab policies.
The two-owner regression forced a different partition at cutoff 2.
The wide policy remains experimental.

## Evidence and limits

[results.csv](results.csv) includes all three warm observations, setup,
cold solve, force readout, errors and explicit traffic for each matched
method. The primary results use the complete forward sweep from job
1303766 on qbd101 and qbd378–380, each with two Xeon Platinum 8358 CPUs.
The earlier allocation (1303745) lost a UCX buffer registration on
qbd132 after five complete layout pairs. Its 40 matched comparisons are
labeled `earlier` and kept separate. All 40 had the same ordering of solve
times and analytic errors as the main run. The reverse sweep in 1303766
stopped with a segmentation fault during the first baseline launch,
with PMIx and libevent in the trace. No partial pairs or reverse samples
are included. The fixed launch order can bias small differences.

The reference used the previous FMG policies, `fine` periodic and `one`
isolated, both with paired halos, tree reductions, spaced placement,
prefix rejection and cutoff 16. The old and new solvers shared the FFT,
driver and field libraries. The two methods solve different discrete
problems, so comparison is at the same resolution and source. FFT4 has
lower discretization error. The tests cover smooth positive densities
and compact polynomial sources. They do not establish convergence rates
for discontinuous sources or noisy deposition.

Job 1303700 checked 234 MG records on 8³, 64³, 128³ and 256³ with 5 × 2,
3 × 2, 4 × 4 and 4 × 4 layouts respectively, including empty and uneven
owners. Optimized and assertion-enabled builds matched for each algorithm
on errors, cycle count, residual and field digest, including the separate
color path. The ordinary FMG control matched the original binary. On two
localities, job 1303821 rechecked 162 records on 8³ and 64³ after shared
header updates and ran [regression.cpp](regression.cpp). It checked
rank-zero configuration, rejection and retry, zero and nonfinite inputs,
source replacement and coarse redistribution. The header refresh was
checked for correctness only.

## Reproduction

Start from the repository root with the [Queen Bee HPX environment](../qb_multigrid/README.md#reproduction)
and the pinned `hpxfft` checkout (`b65d666e`). The measured sources used
`16e92679` with the APEX hooks from `6fb87a88` on both builds. Profiling
was disabled. Use GCC 13.2, HPX 2.0.0 and the FFTW 3.3.11 archive.
Set `build` to an empty absolute scratch path, `HPX_DIR` to the package
directory and `archive` to the local FFTW tarball. Run inside CPU
allocations. All communication goes through HPX.

```sh
b=benchmark/gravity_compare/qb_mg_weighted
base="$build/baseline"
mkdir -p "$base"
git archive 6fb87a88 'src/amr_poisson*' | tar -x --strip-components=1 -C "$base"
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake -S "$b" -B "$build" -Dbase="$base" -DCMAKE_BUILD_TYPE=Release \
    -DHPX_DIR="$HPX_DIR" -DFFTW_ARCHIVE="$archive" \
    -DENABLE_SSE2=ON -DENABLE_AVX=ON -DENABLE_AVX2=ON \
    -DCMAKE_C_FLAGS_RELEASE="-O3 -DNDEBUG -march=native" \
    -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -march=native"
cmake --build "$build" --target original weighted check_weighted regression
# One node with at least 16 physical cores
bash "$b/check.sh" "$build" "$build/check"
# Four nodes with 64 physical cores each
bash "$b/measure.sh" "$build" "$build/raw"
python3 "$b/summarize.py" "$build/raw" "$build/results.csv"
```

The scripts use strict arithmetic with contraction disabled. The full
measurement script includes reverse order and component screens for
future runs. For these interrupted allocations the command was
`python3 summarize.py sample-1303766 results.csv sample-1303745`.
Supplying the earlier directory selects only the eight and five
verified forward layouts. The summarizer checks placement, coverage,
finite norms, convergence and partition-specific MG signatures.
