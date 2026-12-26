# Relativistic Sod tube against the exact solution

For the five-run medians on CPU 8 at `49e4a5e`, see
[HLLC versus HLL on uniform and adaptive grids](solver_comparison/README.md).
The uniform study below uses the earlier `f83bd51` measurements.

This page reports the uniform grids. The [patch AMR comparison](AMR.md)
uses the same problem, exact solution and finest cell widths.
See [AMR versus uniform by solver](AMR.md#patch-amr-versus-uniform-grids)
for the ratios at matched error and runtime.

**HLLC reduced the L₁ error in rest density by 7.1–7.4% across all three grids.**
The gain came from a sharper contact. Within the two contact windows, HLLC
reduced the density error by 18.5–19.7%. Outside those windows HLL had
slightly smaller density error. Pressure and normal velocity were also
slightly more accurate with HLL on every grid. Both methods roughly halved
their global errors when the number of cells per axis doubled.

![Rest density, pressure and velocity against the exact solution](results/profiles.png)

## Integrated absolute errors at t = 0.125

| Grid | Flux | Steps | Rest density | Velocity | Pressure | Density in contact windows |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 64² | HLL | 63 | 0.020246 | 0.016161 | 0.014960 | 0.009283 |
| 64² | HLLC | 63 | 0.018762 | 0.016220 | 0.015099 | 0.007455 |
| 128² | HLL | 126 | 0.010236 | 0.007968 | 0.007443 | 0.005048 |
| 128² | HLLC | 126 | 0.009506 | 0.008071 | 0.007528 | 0.004090 |
| 256² | HLL | 252 | 0.005130 | 0.004262 | 0.003822 | 0.002492 |
| 256² | HLLC | 251 | 0.004752 | 0.004324 | 0.003892 | 0.002031 |

[Full precision results](results/errors.csv) use HLL as the baseline for
the percentages above. At 64² the exact contact and shock are only 3.05
cell widths apart. At 256² they are 12.21 cell widths apart. The adaptive
step counts can differ because the acoustic bounds depend on the evolved
states. This comparison covers one shock tube, limiter and end time.

## Serial wall times

[Google Benchmark](https://github.com/google/benchmark/blob/main/docs/random_interleaving.md)
interleaves repetitions to limit the effect of changing system conditions.
Here the order alternates deterministically. During each of five pairs on Sagan (Ryzen 9 3900X), one solver ran
64², 128² and 256² in sequence and exited before the next solver started.
HLL went first in pairs 1, 3 and 5. HLLC went first in pairs 2 and 4.
Both binaries used the same single HPX worker on Linux CPU 7, with
its SMT sibling 19 reserved and unused by benchmark jobs. Other jobs
could run on other cores. HPX reported physical PU 7 and the launcher
checked thread affinity after each case. On this installation,
`--hpx:bind=none` allowed the worker to move to CPU 0 even under
`taskset`. The measurements below use `--hpx:use-process-mask`.

| Grid | HLL seconds | HLLC seconds | HLLC vs HLL |
| --- | ---: | ---: | ---: |
| 64² | 0.9451 (0.9425–0.9704) | 0.9952 (0.9879–1.0135) | +5.30% |
| 128² | 7.9140 (7.8591–8.0925) | 8.2542 (8.0902–8.9611) | +4.30% |
| 256² | 70.1595 (69.7030–71.1874) | 72.4297 (72.1488–76.0271) | +3.24% |

Times are seconds. Each entry gives the median and the observed minimum
and maximum across five trials. The percent difference is
100 × (median HLLC / median HLL − 1) at each width.
The [raw measurements](results/timings.csv) include two monotonic
wall-clock intervals. The table uses `wall_s`, from grid construction
through profile output and checks, excluding HPX startup and shutdown.
The `advance_s` interval covers the time-stepping loop alone.
Each run reaches t = 0.125 using the solver's own CFL-limited steps.

### L₁ error versus median wall time

![Density, velocity and pressure errors versus median wall time for HLL and HLLC on three grids](results/error_vs_time.png)

At each resolution, HLLC took 3.24–5.30% longer and reduced density
error by 7.13–7.38%. Its velocity and pressure errors were higher by
0.37–1.46% and 0.93–1.84%, respectively. The percentages on the plot
compare errors at the same resolution. Both axes use logarithmic scales.

[Schaal et al. (2015), Fig. 5](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Schaal_et_al_2015.pdf#page=11)
compare hydrodynamics schemes by plotting L₁ error against elapsed time
for a sequence of grids. Here each point pairs the exact-solution error
with the median of the five single-core wall times for that solver and grid.
Regenerate all three runtime plots from the two archived CSV files with
`python3 benchmark/srhd_sod/plot.py --runtime benchmark/srhd_sod/results`.

The purple curve in each ratio plot gives equal weight to rest density,
velocity and pressure. At each shared horizontal coordinate we compute
$G=(R_\rho R_{v_x} R_p)^{1/3}$ from the three interpolated HLLC/HLL ratios.
[Fleming and Wallace (1986)](https://doi.org/10.1145/5666.5673) describe
why the geometric mean is useful for summarizing benchmark ratios.
We include every change in slope of any field within the shared range.

### L₁ error at equal runtime

![HLLC to HLL L₁ error ratios versus median wall time for the three fields and their geometric mean](results/error_ratio.png)

At the same wall time, HLLC reduces rest-density error by **5.78–6.43%**
relative to HLL. Its velocity error is **2.11–2.71%** higher and its
pressure error is **2.45–2.83%** higher. Ratios below one favor HLLC.
The geometric mean of the error ratios ranges from **0.9950 to 0.9972**.

For each field we interpolate each solver's log L₁ error against log median
wall time, then divide the HLLC estimate by the HLL estimate at the same
time. The curves span the shared interval from 0.9952 to 70.1595 seconds.
They include both 128² medians (7.9140 and 8.2542 seconds), where the
interpolation slopes change. The ranges describe variation with runtime.

### Runtime at equal L₁ error

![HLLC to HLL runtime ratios versus target L₁ error for the three fields and their geometric mean](results/runtime_ratio.png)

Below the dashed line HLLC takes less time. Above it HLL takes less time.
Markers show the limits of each field's shared error range. The labels
give the minimum and maximum interpolated runtime ratios over that range.
The geometric mean of the runtime ratios ranges from **0.9861 to 0.9892**
over the common L₁ interval of about 0.005130–0.014960. It summarizes
three separate accuracy targets. A run meeting all three targets at once
could have a different runtime ratio.

On this shock tube HLLC reaches a given rest-density error in **16.93–18.80%
less time** than HLL. Matching velocity error takes HLLC **6.47–9.06% more
time**, and matching pressure error takes **7.96–9.59% more time**. Each
comparison sets a target for one field independently. The faster solver
stays the same throughout each field's overlapping error range.

| Field | Target L₁ | HLL (s) | HLLC (s) | HLLC vs HLL |
| --- | ---: | ---: | ---: | ---: |
| Rest density | 0.014 | 2.983 | 2.475 | −17.03% |
| Rest density | 0.010 | 8.518 | 7.050 | −17.24% |
| Rest density | 0.006 | 42.777 | 34.883 | −18.45% |
| Velocity | 0.014 | 1.455 | 1.555 | +6.87% |
| Velocity | 0.010 | 3.999 | 4.311 | +7.80% |
| Velocity | 0.006 | 21.280 | 23.161 | +8.84% |
| Pressure | 0.014 | 1.157 | 1.252 | +8.27% |
| Pressure | 0.010 | 3.221 | 3.482 | +8.10% |
| Pressure | 0.006 | 16.024 | 17.418 | +8.70% |

These are estimates from the straight segments of the log–log plot.
For each solver, bracket the target error $E$ by adjacent [global errors](results/errors.csv)
$E_0, E_1$ and use the corresponding [median wall times](results/timings.csv)
$T_0, T_1$. Interpolate with
$T(E) = T_0 (T_1/T_0)^{\log(E/E_0)/\log(E_1/E_0)}$.
The last column gives $100(T_{\mathrm{HLLC}}/T_{\mathrm{HLL}} - 1)$ in percent.

The shared error ranges are approximately 0.005130–0.018762 for density,
0.004324–0.016161 for velocity and 0.003892–0.014960 for pressure.
We used the full-precision endpoints and both 128² errors in each range.
The log of the time ratio is linear in log error between those points,
so they capture all extrema without extrapolation. The percentages span
different targets and do not measure run-to-run uncertainty.

### Reproduce the timings

The measurements use the same solver revision and compiler settings as
the accuracy runs. Every profile was checked byte for byte against the
corresponding archived CSV. To repeat these timings on Linux, choose
one available CPU, reserve its sibling as well, and run from the
repository root. The temporary build below combines the original solver
snapshot with the timed benchmark driver.

```sh
work=$(mktemp -d)
git archive f83bd51 include src/util.cpp | tar -x -C "$work"
mkdir -p "$work/benchmark"
cp -r benchmark/srhd_sod "$work/benchmark/"
cmake -S "$work/benchmark/srhd_sod" -B "$work/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --parallel 2
APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 7 \
  python3 benchmark/srhd_sod/timing.py "$work/timings.csv" --build "$work/build" \
  --pairs 5 --reference benchmark/srhd_sod/results
```

Different compiler and CPU combinations may change the last bits. Omit
`--reference` to check repeatability within a run without requiring
byte agreement with the Sagan profiles. To summarize the existing data
without running any simulations, use
`python3 benchmark/srhd_sod/timing.py benchmark/srhd_sod/results/timings.csv --summary`.

## Exact solution

This is AstroTiger's [built-in SRHD Sod problem](../../include/srhd_problems.hpp) at
*t* = 0.125, with γ = 5/3 and *c* = 1. Gas starts at rest. The high state
(ρ, p) = (1, 1) occupies x < 0.25 and x > 0.75. The middle state is
(0.125, 0.1). The two periodic Riemann solutions have not yet interacted.
The plot shows the wave pattern from x = 0.25. The other is its mirror
about x = 0.5, with the opposite sign of velocity.

[Rezzolla & Zanotti (2001), §§3–5](https://arxiv.org/pdf/gr-qc/0103005#page=4)
give the rarefaction invariant and shock relations. The reference code
solves the Taub adiabat for the post-shock enthalpy and matches the two
fluid velocities by bisection in pressure. Inside the expansion fan it
solves (v − cₛ)/(1 − v cₛ) = (x − 0.25)/t on the left isentrope.
It uses no numerical wave speeds or fitted front positions.

| Exact quantity | Value |
| --- | ---: |
| Common pressure | 0.3089099552 |
| Contact velocity | 0.4370650403 |
| Rest density before / after the contact, left to right | 0.4941959053 / 0.2412236886 |
| Shock speed | 0.8185914167 |
| Rarefaction head / tail position | 0.1637418051 / 0.2152505563 |
| Contact / shock position | 0.3046331300 / 0.3523239271 |

## How the errors were measured

The benchmark uses the production [HyperSubgrid](../../include/hyper_subgrid.hpp),
[SRHD fluxes](../../include/srhd_state.hpp), limiter and adaptive SSPRK(3,3)
step on the full periodic unit square. Only the Riemann solver changes
within each pair. The order-three DG polynomials have total degree two.
HLLC includes the contact wave and retains the production HLL fallback for
an inadmissible intermediate state. See [Mignone & Bodo (2005), §3.1](https://arxiv.org/pdf/astro-ph/0506414#page=4).

For each field q the reported L₁ error is the integral of |qDG − qexact|
over the unit square. The transverse solution is uniform to roundoff, so
this equals the integral along x. Both mirror waves count. We evaluate
the conserved polynomial inside each cell, recover rest density ρ,
velocity vₓ and pressure p, then take absolute differences at the same
points. The analysis independently inverts the ideal-gas equation of
state and checks the forward conversion. The reported ρ is
the rest density. The conserved lab density is D = ρW.

The quadrature splits at cell faces, exact wave fronts and contact-window
edges. The contact column integrates the absolute density error over both
windows, each centered at the exact contact with half-width equal to
half the contact-to-shock separation (0.0238454). It is a contribution
to the total density error. The reference is also checked against the
exact integrals of x momentum, D and E − D on [0, 0.5], respectively
0.1125, 0.28125 and 0.4125.

## Reproduce

From the repository root, with AstroTiger's HPX, HDF5 and Silo dependencies
plus NumPy and Matplotlib, run the following. The experiment has a separate
CMake project. The numerical runs need one HPX thread each.

```sh
cmake -S benchmark/srhd_sod -B build/srhd_sod -DCMAKE_BUILD_TYPE=Release
cmake --build build/srhd_sod --parallel 2
(
  cd build/srhd_sod
  APEX_DISABLE=1 ./sod_hll --hpx:threads=1 --hpx:use-process-mask
  APEX_DISABLE=1 ./sod_hllc --hpx:threads=1 --hpx:use-process-mask
)
python3 benchmark/srhd_sod/plot.py build/srhd_sod
```

To skip the evolution and recompute the errors from the saved coefficients,
copy the six `hll*_*.csv` files from [results](results) into a new directory
and give its path to [compare.py](compare.py) or [plot.py](plot.py).
Each row holds a zero-based x-cell index followed by the three Legendre
coefficients for each of Sₓ, D and e = E − D. The local coordinate spans
[−1, 1]. The two-dimensional computation checks every transverse row
and all discarded modes before writing a single planar profile.

## Validation

The six runs used AstroTiger `f83bd51` on Sagan, GCC 15.2.0, Release
(`-O3 -DNDEBUG -march=native`), double precision. The analysis used NumPy
2.3.5 and Matplotlib 3.10.7. Each solver ran on a single HPX thread.
The 64² planar coefficients matched the corresponding final HDF5 checkpoint
of the production executable exactly for both choices of `solver`.

```sh
./build/astrotiger --run.problem=sod --run.mode=srhd --hydro.srhdSolver="$solver" \
  --output.interval=0 --checkpoint.interval=1000 --hpx:threads=1 --hpx:use-process-mask
```

Across all six runs the largest absolute drift in any conserved integral
was below 4.4 × 10⁻¹³. The largest discarded transverse coefficient or
row discrepancy was below 2.6 × 10⁻¹⁷. The exact contact and shock
satisfy all three Rankine–Hugoniot relations to within 10⁻¹⁴. The error
integrals use 128-point Gauss–Legendre quadrature per smooth subinterval.
Doubling to 256 points changed each integral by less than 0.0003%.
