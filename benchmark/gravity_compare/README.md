# Gravity on one MrCharlie CPU core

See the [tuned SIMD comparison at matched accuracy](tuned/README.md) for the
current solver. This page records the original comparison before the
[profile](profile/README.md) and the M2L optimizations.

[Fourth order](order4.png) · [Second order](order2.png) · [Per-case results](summary.csv) · [All samples](samples.csv) · [128³ accuracy](accuracy_128.csv)

**Fourth-order multigrid was the fastest way to reach each tested joint
error target.** On the 64³ grid it ran 83× faster than FMM on the periodic
wave. On the isolated sphere it ran 28× faster with multipole boundaries
and 11× faster with James screening. Acceleration and potential sometimes
favor different methods, so both errors matter when choosing a solver.

## Median milliseconds per solve

| Order | Grid | Periodic FMM | Periodic MG | Isolated FMM | MG multipole | MG James |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 8³ | 0.6332 | 0.6444 | 1.486 | 0.508 | 2.958 |
| 4 | 16³ | 19.28 | 2.793 | 15.97 | 1.736 | 8.294 |
| 4 | 32³ | 749.7 | 8.373 | 177.7 | 6.764 | 24.05 |
| 4 | 64³ | 6676 | 80.8 | 1821 | 64.1 | 168 |
| 2 | 8³ | 0.4323 | 0.1412 | 1.033 | 0.1516 | 0.5882 |
| 2 | 16³ | 15.4 | 0.8043 | 12.95 | 0.8307 | 2.06 |
| 2 | 32³ | 751.1 | 5.103 | 177.3 | 4.622 | 11.36 |
| 2 | 64³ | 6707 | 42.83 | 1814 | 38.78 | 85.55 |

At fourth order on 8³ the periodic times overlap. FMM also beats James
on the 8³ sphere. From 16³ through 64³ multigrid wins every comparison
at equal width and order. At second order on 64³ the paired speed factors
are 158× periodic, 47× multipole and 21× James.

The largest jump is periodic FMM from 16³ to 32³ at fourth order.
Time increases 39× for 8× as many cells. This coincides with a change in
the [translation lists](../../src/gravity_fmm.cpp). At 16³ the leaf level
has four boxes per axis. Periodic images combine into 64 kernels per
target. At 32³ there are eight boxes per axis and the leaf list has
$93 \times 8 - 93 = 651$ far interactions per target before skipping
inactive boxes. Profiling would be needed to apportion the time among
translations, direct work and other costs.

## Accuracy and time at a given error

Fourth-order relative L₂ errors at 64³ are shown below. Lower is better.

| Boundary | Method | Potential | Acceleration |
| --- | --- | ---: | ---: |
| periodic | FMM | 2.929e-6 | 9.357e-7 |
| periodic | MG | 1.031e-6 | 2.062e-6 |
| isolated | FMM | 1.071e-6 | 2.686e-5 |
| isolated | MG multipole | 1.634e-6 | 2.283e-5 |
| isolated | MG James | 1.639e-6 | 2.282e-5 |

On the sphere FMM reduces potential error by 34% relative to multipole
MG and increases acceleration error by 18%. On the wave FMM has 2.2×
smaller acceleration error at 64³. At 128³ the ranking reverses and MG
has 10.2× smaller acceleration error. The Fourier analysis below explains this
change. At second order on 64³ the acceleration error is larger for FMM
on both problems, reaching 1.60e-3 periodic and 2.90e-3 isolated, compared
with 8.03e-4 and 1.65e-3 for periodic and multipole MG, respectively.

![Fourth-order solve times and errors by resolution](order4.png)

For **both potential and acceleration** to meet a relative error limit,
the fastest qualifying run for each method used fourth order and the same
grid as its competitors. The table gives the fastest qualifying time for
each boundary across all measured widths, orders and methods. Only timed
runs are eligible. No values are interpolated.

| Limit on each error | Periodic MG | Isolated MG multipole |
| ---: | ---: | ---: |
| 1e-3 | 16³ · 2.79 ms | 32³ · 6.76 ms |
| 1e-4 | 32³ · 8.37 ms | 64³ · 64.1 ms |
| 1e-5 | 64³ · 80.8 ms | No timed grid qualifies |

For **periodic acceleration alone**, FMM often qualifies one grid earlier.
These are the fastest qualifying runs for each method, all fourth order.

| Limit on acceleration error | Periodic FMM | Periodic MG |
| ---: | ---: | ---: |
| 1e-3 | 8³ · 0.633 ms | 16³ · 2.79 ms |
| 1e-4 | 16³ · 19.3 ms | 32³ · 8.37 ms |
| 1e-5 | 32³ · 750 ms | 64³ · 80.8 ms |
| 1e-6 | 64³ · 6,676 ms | No timed grid qualifies |

The 8³ FMM result has 1.15% potential error. At a 1e-5 acceleration limit,
multigrid still runs 9.3× faster even with eight times as many cells.
The 1e-6 result is specific to this wave and grid.

![Second-order solve times and errors by resolution](order2.png)

## What was measured

The comparison uses the [production CPU solver](../../include/gravity.hpp) at
`ebdbb6d`. The multigrid implementation requires a cube, so all matched
runs are 3D. Like the [Poisson solver study by Gholami et al.](https://arxiv.org/abs/1408.6497),
we compare the time to reach an error target as well as the time at the same
resolution. These results apply to this implementation and these sources.

The [driver](compare.cpp) samples one density array per problem and passes
that same array to every solver. Each grid has N cells per axis in a cube of
side 2 with total mass 0.75 and G = 1. The two [analytic solutions](../../include/gravity_problem.hpp)
are the ones used by the static gravity example.

* **Periodic wave.** The density is the mean times
  $1 + 0.5\cos(2\pi(x+y+z)/L)$. The potential has zero mean. FMM uses
  the periodic Ewald correction. The mean-subtracted source fills the grid.
* **Isolated sphere.** The density is proportional to $(1-r^2/R^2)^6$
  inside $R=3L/8$ and zero outside. The solution matches $-GM/r$ outside.
  FMM uses a single free-space kernel for both isolated labels. Multigrid
  is measured twice, with the default degree-four exterior multipoles and
  with James screening. James timings include both solves and the boundary
  transforms. Spherical symmetry favors the low-degree exterior expansion.
  Empty cells and boxes reduce FMM work, so the timings do not generalize
  directly to a dense, asymmetric isolated source.

Both use the same second- or fourth-order centered gradient. For multigrid,
the Laplacian matches that order, the relative residual tolerance is
$10^{-10}$ per solve and the SIMD smoother is enabled. For
[FMM](../gravity_fmm.md), the translation degree stays at 12. Order controls
the gradient and ghost layers. FMM has no multigrid cycles or residual.
Zero entries in those diagnostic columns are unused.

Both errors are relative L₂ norms over **every interior cell**. For the
acceleration we sum the squared differences of all three components before
taking the square root, normalized by the L₂ norm of the exact vector
field. We compare directly to the continuum field with no fitted shift.
These errors include sampling, potential solution and, for acceleration,
differentiation. A multigrid residual alone cannot measure them.

## Timing protocol

The executable links both methods in the same CPU-only build with James
enabled. MrCharlie has Intel Xeon Gold 5118 CPUs. GCC 13.3 used C++23,
`-O3 -DNDEBUG -march=native` and FFTW 3.3.10. The standalone
[build script](build.sh) keeps the production `-ffp-contract=off` setting
for `gravity.cpp` only. There is no application or HPX startup in a sample.

On December 26, 2026 (CST) the benchmark ran pinned to CPU 8 in a
coordinated quiet window on MrCharlie. The host was 99.62% idle at
preflight. During the suite CPU 8 was fully occupied and its sibling
CPU 32 was 0.051% busy. Six rounds per configuration give 240 observations.
All 40 warm-up error and cycle results matched the independent untimed run.
The timing bars on the plots span the minimum to maximum over six rounds.

A case constructs its solver once and calls `solve()` once to warm up.
The raw CSV retains constructor and first-call times separately. Each is
one observation per configuration repeated on the corresponding rows,
and some setup tables are shared across cases. The steady-state timer
encloses only `solve()`, including potential ghosts. It excludes density
generation, construction, lazy acceleration queries, error evaluation and
I/O. Each solve initializes its field afresh.

One round measures each method in cyclic order, moving the first method
to the end on each subsequent round. An observation is the average over
16 calls at 8³, two at 16³ and one at larger sizes. The summary reports
the median, minimum and maximum across rounds and the median of the
within-round FMM time divided by the other method's time. A ratio above
one favors multigrid. The extra 128³ run has zero timed calls. Its zero
time columns in the [accuracy CSV](accuracy_128.csv) mean unmeasured.

## Why the periodic force ranking changes

For this wave the fourth-order [centered gradient](../../src/gravity.cpp)
applied to the exact sampled potential multiplies the analytic acceleration
by

$$
D(\theta) = \frac{8\sin\theta-\sin(2\theta)}{6\theta},\qquad
\theta = \frac{2\pi}{N}.
$$

At 64³ the gradient alone would give a relative error of $3.09\times10^{-6}$.
The measured FMM acceleration error is smaller, $9.36\times10^{-7}$.
Part of the potential error therefore cancels the gradient error on the
driving wave.

At 128³ the FMM potential error falls to $2.83\times10^{-7}$ while the
acceleration error rises to $1.32\times10^{-6}$. If the numerical potential
contained only the driving wave, its relative acceleration error would be
bounded by $|1-D|+D\,e_\Phi=4.76\times10^{-7}$. The excess requires
error in other modes. Differentiation can amplify these shorter scales.
This limits what the coarse-grid force comparison tells us about finer
grids at fixed expansion degree.

## Reproduction

Run from the repository root on an idle machine with FFTW development
files, pkg-config, Python 3 and Matplotlib. Select a physical core with
an idle sibling. The two orders run in separate processes. The first
fourth-order FMM constructor on 8³ took 21.74 ms, so reuse of setup
matters for small problems.

```bash
b=build/gravity_compare
mkdir -p "$b/history"
git archive 27c15fb -- src include benchmark/gravity_compare | tar -x -C "$b/history"
d=$b/history/benchmark/gravity_compare
bash "$d/build.sh" "$b"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 8 "$b/compare" 6 4 8 16 32 64 > "$b/samples.csv"
taskset -c 8 "$b/compare" 6 2 8 16 32 64 > "$b/order2.csv"
tail -n +2 "$b/order2.csv" >> "$b/samples.csv"
python3 "$d/summarize.py" "$b/samples.csv" > "$b/summary.csv"
taskset -c 8 "$b/compare" 0 4 128 > "$b/accuracy_128.csv"
cp "$d/plot.py" "$b/"
MPLBACKEND=Agg python3 "$b/plot.py"
```
