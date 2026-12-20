# astrotiger

Build with GCC 13 or newer, CMake, HPX, HDF5 (C and C++) and Silo with its
HDF5 driver (`libsilo-dev` on Debian/Ubuntu). Set `HPX_DIR` to
the directory containing `HPXConfig.cmake` if HPX is outside the CMake search path.
The manufactured solution study uses FFTW3 via pkg-config. Configure with
`-DASTROTIGER_BUILD_MMS=OFF` to omit the study and its dependency.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
ctest --test-dir build -R '^Dg' --output-on-failure
```

The solver, tests and benchmarks link the `dg_transforms` static library.
The 16 main transform sources in `src/dg` each implement one concrete type
and order for all four dimensions. For example, `dg_simd_double_4.cpp`
contains order-4 kernels for native SIMD doubles. Four additional
`dg_*_minimum.cpp` files implement the high-order Bernstein minima.
The compiler selects each native SIMD width for the build target.
After editing `src/codegen.cpp` or `src/dg/generate_tensor.hpp`, run
`cmake --build build --target generate_code` to refresh the sources and
the declarations and tables in `include/dg`, then rebuild.

The generator rounds each coefficient and quadrature coordinate directly
to its target scalar type. Scientific notation uses 8 digits after the
decimal for `float` and 16 for `double`, giving 9 and 17 significant digits.

The tests check total-degree kernels for orders 1–4 in one through four
dimensions using independent Legendre polynomials and Gauss nodes, including
mixed modes, weak derivatives, face traces, lifts,
constant flux cancellation, basis conversions and Lobatto face indexing.
The subgrid tests exercise HPX boundary exchanges and limiting with both
Runge–Kutta and ADER stepping.

CTest uses an installed GoogleTest package or downloads the pinned release.
For an offline build, set `FETCHCONTENT_SOURCE_DIR_GOOGLETEST` to a GoogleTest
source checkout. Use `-DBUILD_TESTING=OFF` to skip the test dependency or
`-DCMAKE_BUILD_TYPE=Debug` for AddressSanitizer and UndefinedBehaviorSanitizer
on the test executables. CTest turns off APEX profiling during tests.

## Selecting a problem

```sh
./build/astrotiger --list-problems
./build/astrotiger --problem=sedov
./build/astrotiger --problem=kelvin_helmholtz --output-every=100
./build/astrotiger --problem=gaussian_pulse --final-time=0.2
./build/astrotiger --problem=mms --mode=coupled --order=3 --gridLength=16
```

The same options work in a file passed with `--configFile=run.ini`, one
`key=value` per line. Command-line values take precedence. Problem names
accept either underscores or hyphens. Omitting `--problem` runs Sod.
`--final-time` overrides the end time. Use `--no-output` to skip solution
files and checkpoints while retaining the printed diagnostics.

| Problem | Grid | DG order | End time | Output |
| --- | ---: | ---: | ---: | --- |
| `sod` | 64² | 3 | 0.125 | Silo snapshots, prefix `X` |
| `sedov` (also `blast`) | 64² | 3 | 0.1 | Silo snapshots |
| `kelvin_helmholtz` | 64² | 3 | 1.5 | Silo snapshots |
| `gresho` | 64² | 3 | 3 | Silo snapshots |
| `radiation_front` | 256 | 1 | 0.15 | Final CSV profile |
| `marshak` | 256 | 1 | 1 | Final CSV profile including material energy |
| `gaussian_pulse` (also `gaussian`) | 256 | 3 | 0.2 | Final CSV profile with exact P1 cell averages |
| `gaussian_pulse_m1` | 256 | 3 | 0.2 | Final CSV profile with P1 comparison |
| `radiation_diffusion` | 16³ | 3 | 0.05 | Silo snapshots at cell optical depth 10⁴ |
| `mms_hydro`, `mms_radiation`, `mms_coupled` | 16³ | 3 | 0.05 | Aggregate relative L2 error |

The hydro runs write the initial and final state. Sod also writes every
step by default. Set `--output-every=N` to change the step interval or
use zero for endpoints only. Files use the canonical problem name except
for the original Sod prefix. CSV columns `x,E,F` give cell centers and
cell averages of radiation energy and flux. Each problem uses the unit
interval in each direction and periodic boundaries except for Marshak.

MMS accepts grid widths 8, 16, 32 and orders 1–4. Adaptive hydro accepts
a configurable base width at order 3.
`--problem=mms` defaults to coupled and accepts `--mode=hydro`,
`--mode=radiation` or `--mode=coupled`. The standalone `mms_convergence`
and `radiation_diffusion` executables still run their full parameter sweeps.
The [problem catalog](src/problems.cpp) contains the defaults and dispatches
each request once, before the numerical loop.

### Hydrodynamics

All four problems support both `--integrator=rk` (default) and
`--integrator=ader`. They use the HLLC Euler solver with γ = 5/3. Sod places the
two jumps at x = 1/4 and 3/4. The cylindrical Sedov blast follows
[Bauer §6.6.3](https://www.imprs-hd.mpg.de/66114/thesis_bauer.pdf#page=140).
Four central cells share unit excess energy in a gas at rest with density
1 and pressure 10⁻⁴. The end time keeps the shock away from the periodic
edges. The [dual-energy limiter](#whole-cell-hydro-positivity) preserves
cell averages and bounds density, total energy and entropy tracer throughout
each cell.

The [McNally et al. shear layers, equations 1–5](https://arxiv.org/pdf/1111.1764#page=3)
have exponential transitions of width 0.025, pressure 2.5 and a transverse
perturbation `vy = 0.01 sin(4πx)`. The [Gresho vortex, Springel §8.5](https://arxiv.org/pdf/0901.4107#page=42)
is centered at (1/2, 1/2). Its azimuthal speed rises to 1 at radius 0.2
and falls to zero at 0.4. The radial pressure gradient balances rotation.

### Patch-based AMR

Use `--amr-levels=N` for up to N factor-of-two refinements on the periodic
2D hydro problems. The default of zero retains the original uniform solver.
For example, the following Sod run starts at 64² and allows local resolution
up to 256². Use a separate directory for each run to keep output series apart.

```sh
APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
  --problem=sod --gridLength=64 --amr-levels=2 --amr-threshold=0.08 \
  --regrid-interval=4 --output-every=0 --final-time=0.04
```

- The base width must be a positive multiple of four. The finest width must
  be at most 32768 for the signed cell indices and padded array sizes.
- The initial solution is projected on the base grid and then refined. This
  preserves the deposited Sedov energy and its original physical footprint.
- At each cell interface, take the larger of the relative density and total
  energy jumps, with each jump divided by the larger adjacent mean.
  A jump at least `--amr-threshold` (default 0.08) tags both sides. A jump
  at least half this value retains existing refinement.
- `--regrid-interval` defaults to four completed steps. Zero freezes the
  initial layout. The runtime reports the final number of patches, active
  cells, finest occupied level and number of layout changes during the run.
- Patches advance sequentially on one HPX locality. Radiation and MMS
  continue to use their existing uniform drivers.

[Layout construction](include/amr_layout.hpp) groups tags into 4×4 cell
tiles, expands by one tile in each direction with periodic wrap, and uses
[Berger–Rigoutsos clustering](https://amrex-codes.github.io/amrex/docs_html/GridCreation.html)
with a 70% target fill. Each coarser level includes the entire finer footprint
and a buffer. Subtracting covered boxes leaves disjoint rectangular patches
with 2:1 balance across faces and corners. Only active cells store conserved
variables and either Runge–Kutta stages or the ADER predictor. A fine box
can cross coarse patch boundaries.

[Modal transfers](include/amr_transfer.hpp) evaluate the parent Legendre
polynomial on child coordinates and use its mass-weighted adjoint for
conservative restriction, following
[Schaal et al. §§4.2–4.4](https://arxiv.org/pdf/1506.06140#page=8).
The [exchange plan](include/amr_exchange.hpp) maps limiter neighbors onto
equal cell volumes and includes corner donors for the dual-energy maximum.
At each stage the solver limits the participating patches from the same snapshot.
Each fine subface gets one HLLC flux per quadrature point. The two cells
apply opposite lifts of that flux with the coarse subface area included in
the projection, following the [DG mortar construction, Fig. 1](https://arxiv.org/pdf/2008.10593#page=6).
Both sides use the same flux integral to conserve the interface update.

#### Temporal subcycling

By default all patches take a common CFL step. Add `--amr-subcycle` to take
two fine steps per parent step at each refinement. Only occupied levels
count. For example, levels 0, 1 and 2 take 1, 2 and 4 steps per cycle.
If just level 2 remains, each cycle takes one step. The CFL calculation
samples the wave speeds at the start of a cycle and scales each patch's
local time bound to the coarsest occupied level. The final cycle is shortened
to reach the requested end time. A failed positivity check retries the entire
cycle at half the step size, including the fine steps already taken.

Regridding, output and checkpoints occur at synchronized cycle boundaries.
The driver counts their intervals in cycles. For a two-level refinement,
use `--regrid-interval=1` to check tags every four fine steps while all
three levels are active. The reported `steps` includes the checkpoint cycle.
`fine_steps` and `cell_updates` count accepted work since this invocation.

For SSPRK(3,3), [Hoang et al., Eq. (3.3)](https://arxiv.org/pdf/1905.09705#page=8)
predict the coarse state for each fine stage from the first two coarse
increments. AstroTiger uses those weights for the limiter and the Riemann
traces, and inverse stage scaling for the fine data needed by the coarse
predictor. It limits predicted traces for positivity. Each mixed subface
accumulates all modal fluxes from both fine steps with the RK weights.
The coarse update replaces its provisional contributions with this integral
before applying the final limiter. RK needs an extra rollback snapshot
only for patches taking multiple steps.

ADER follows the [space-time AMR approach of Zanotti, Fambri and Dumbser](https://arxiv.org/abs/1504.07458).
A parent keeps its local prediction until both child steps finish.
For synchronized stepping the [face projection](include/amr_transfer.hpp)
bisects the tangential axis only. With subcycling it bisects time as well.
At each space-time mortar the solver projects one HLLC flux, retains the
time-average modes and adds the two opposite lifts to the pending solutions
with the fine step duration. This directly sums both half-step contributions
on the coarse side. The limiter and entropy update read the waiting
parent's midpoint polynomial. ADER retains one original solution per patch
for retry and reuses its prediction buffers after synchronization.

The following commands compare the same spatial refinement settings.
Both check tags every four fine steps while all three levels are active.

```sh
./build/astrotiger --problem=sod --integrator=ader --gridLength=64 --amr-levels=2 \
  --regrid-interval=4 --final-time=0.024 --no-output
./build/astrotiger --problem=sod --integrator=ader --gridLength=64 --amr-levels=2 \
  --amr-subcycle --regrid-interval=1 --final-time=0.024 --no-output
```

#### Comparing solvers

Build and run the single-worker Sod comparison with

```sh
cmake --build build --target amr_benchmark
APEX_DISABLE=1 ./build/amr_benchmark --hpx:threads=1 --hpx:use-process-mask \
  --repeats=5 --final-time=0.04
```

The benchmark rotates method order after a warm-up. The reported medians
include time integration, tagging and remapping, excluding grid construction,
initial projection, output and diagnostics. The density error compares cell
averages on each active cell against the matching area of the 128² solution.

#### MrCharlie measurements

[Raw results](benchmark/results/amr_mrcharlie.csv) for commit `c0ca792`,
GCC 13.3 Release, Xeon Gold 5118, one HPX worker pinned to CPU 17 with
`taskset -c 17` and `--hpx:use-process-mask`. The SMT sibling was idle.
The four timing columns report median elapsed seconds at each end time.
The first two rows use five measured repeats and the last uses three.
The static split uses 32×64, 32×24 and 32×40 patches.
AMR starts at 64² with one refinement level, threshold 0.08 and interval 4.

| End time | Uniform 64² | Static split 64² | Uniform 128² | AMR 64² → 128² | AMR speedup vs 128² | AMR density L1 difference vs 128² |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.012 | 0.129 | 0.129 | 1.538 | 0.751 | 2.05× | 1.03e−17 |
| 0.040 | 0.489 | 0.489 | 5.543 | 2.996 | 1.85× | 8.32e−12 |
| 0.125 | 1.608 | 1.612 | 17.606 | 12.446 | 1.41× | 9.74e−10 |

The full Sod evolution used 4,188,160 AMR cell updates versus 4,882,432
on the fine grid. The adaptive run reached all 16,384 cells by the end, so
the peak active-cell count was the same. Its mass and energy changes were
2.08e−16 and 3.36e−16. These measurements compare the two solver paths in
the same executable. The reference is a numerical solution at the finest
resolution. Differences in cell averages do not measure error against the
exact Riemann solution.

A separate 64² run with two refinement levels reached time 0.04 in 190 steps
and ended with seven patches and 36,352 active cells. Restarting at step 100
reproduced the complete patch table and all five final modal fields byte for
byte across the subsequent regrid.

#### RK subcycling on MrCharlie

[Sod comparisons at 909e9c7](benchmark/results/amr_subcycle_rk_mrcharlie.csv)
use the same CPU, compiler and single-worker affinity as above. Each pair
starts on identical refined patches, warms up once and alternates run order
for three timed repetitions. The comparison excludes initialization and
I/O. Adaptive pairs check tags every four finest-level steps in both modes.
Use `--fixed-layout` to omit regridding or `--amr-levels=1` to select a depth.

```sh
APEX_DISABLE=1 taskset -c 17 ./build/amr_benchmark --hpx:threads=1 \
  --hpx:use-process-mask --compare-subcycling --gridLength=128 \
  --final-time=0.005 --repeats=3
```

| Base → finest width | End time | Synchronized | Subcycled | Density L¹ difference |
| --- | ---: | ---: | ---: | ---: |
| 64 → 128 | 0.040 | 3.259 s | 3.383 s | 4.12e−6 |
| 64 → 256 | 0.012 | 4.062 s | 3.991 s | 4.90e−6 |
| 128 → 256 | 0.005 | 2.003 s | 1.795 s | 1.05e−6 |
| 128 → 512 | 0.005 | 9.782 s | 7.150 s | 1.87e−6 |

The 128 → 512 case saved 26.7% of the cell updates. On the smaller
64 → 128 case, one layout change left less coarse work to skip, and
subcycling was 3.8% slower. Density differences integrate the absolute
difference of the two piecewise-constant cell means over their common
partition. They include differences in CFL histories and final step sizes.
Absolute mass and energy changes were below 4e−16 across the table.
In a separate two-level run to time 0.024, restart from cycle 10 matched
cycle 28 of the uninterrupted run byte for byte in all fields and bounds.

#### RK and ADER after integration on MrCharlie

At `9f33f01`, the [RK](benchmark/results/amr_rk_merged_mrcharlie.csv) and
[ADER](benchmark/results/amr_ader_merged_mrcharlie.csv) comparisons use the
same adaptive Sod setup and measurement procedure as above. This first
batch (`during_tests`) reports the median of three timed runs after warm-up
on CPU 17. The machine was shared and this build and test suite used
other cores during part of the batch. Compare the two stepping modes
within each pair, since load varied between pairs.

| Base → finest width | End time | RK synchronized | RK subcycled | ADER synchronized | ADER subcycled | Fewer cell updates |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 → 128 | 0.040 | 5.399 s | 5.843 s | 6.879 s | 6.374 s | 6.4% |
| 64 → 256 | 0.012 | 4.601 s | 4.505 s | 6.310 s | 6.687 s | 15.9% |
| 128 → 256 | 0.005 | 2.220 s | 1.818 s | 3.002 s | 2.428 s | 17.7% |
| 128 → 512 | 0.005 | 12.368 s | 9.847 s | 13.744 s | 10.521 s | 21.7% |

The 128 → 512 refinement stayed in place over this short run. Both
integrators performed 46 synchronized steps or 12 subcycled coarse cycles
with 48 fine steps. Wall time fell by 20.4% for RK and 23.5% for ADER.
The density L¹ differences between the two schedules were 3.74e−6 for RK
and 7.90e−6 for ADER. These measure agreement between the schedules.
The largest absolute mass or energy change in the table was 3.04e−16.

The second batch (`after_tests`) repeated the smallest and largest cases
after the test suite finished. MrCharlie was still shared. Step counts,
cell updates, layout changes, conservation and density differences matched
the first batch. The 64 → 128 layout changed once. With only 6.4% fewer
cell updates, RK spent more time on subcycling than it saved.

| Base → finest width | Repeats | RK synchronized | RK subcycled | ADER synchronized | ADER subcycled |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64 → 128 | 5 | 3.399 s | 3.653 s | 5.094 s | 4.736 s |
| 128 → 512 | 3 | 10.300 s | 8.323 s | 12.958 s | 9.878 s |

```sh
APEX_DISABLE=1 taskset -c 17 ./build/amr_benchmark --hpx:threads=1 \
  --hpx:use-process-mask --compare-subcycling --integrator=ader \
  --gridLength=128 --amr-levels=2 --final-time=0.005 --repeats=3
```

All 449 Release tests passed. The 75 focused AddressSanitizer and
UndefinedBehaviorSanitizer tests passed with leak detection disabled. In the
64 → 256 ADER examples above, four layout changes left seven patches.
Restarting from cycle 10 reproduced the final patch bounds and every modal
coefficient byte for byte at cycle 114 synchronized and cycle 29 subcycled.
All four combinations also completed Sedov from 32 → 64 through time 0.1.

### Radiation profiles

The streaming front evolves the original slab with the M1 closure and
no source terms. Inside `1/4 < x < 3/4`, `E = aR (5000 K)^4` and
`F = 0.9 E` in units with c = 1. Outside, the energy is 1000 times smaller
and the flux vanishes.

The Marshak wave uses [stationary material with equal radiation and material heat capacities](https://www.octotiger.org/campaigns/local-20261011/runs/l2/marshak/euler/marshak.html).
Initially `E = e = 10^-12` and `F = 0`. The left boundary receives a
half-isotropic bath of energy 4 (unit incident flux), and the right
boundary receives the cold background. The outgoing hemisphere uses
the interior M1 intensity, following [Kanno et al. §2.4](https://doi.org/10.1093/pasj/65.4.72).
First-order HLL transport is followed by a local backward Euler update
for `E_t = 100(e - E)`, `e_t = -E_t` and `F_t = -100 F`. The run checks
the change in total energy against the time integral of the net boundary flux.

Both Gaussian cases start from `E = 10^-4 + exp(-(x-0.5)^2/(2 × 0.05^2))`
and zero flux with pure scattering χ = 5. The [P1 equations](https://www.fernuni-hagen.de/analysis/docs/bachelorarbeit_liemert.pdf#page=22)
use `Pxx = E/3`, giving `E_tt + χ E_t = E_xx/3`. For a cosine mode of
wavenumber k centered on the pulse, let `a = χ/2` and `ω² = k²/3 - a²`.
The initial mode amplitude multiplies
`exp(-at) [cos(ωt) + a sin(ωt)/ω]` for energy and
`exp(-at) k sin(ωt)/(3ω)` for the corresponding sine mode of flux.
The mean energy is constant. The [reference](src/gaussian_pulse.cpp)
averages each mode over the cell with a sinc factor. The printed norms are
absolute L2 differences of cell averages. For nonlinear M1 these differences
also include the effect of changing closure. The M1 pulse uses the
[whole-cell M1 limiter](#whole-cell-m1-realizability). The linear P1
reference retains its original transport scheme.

## Visualization and restart

The Sod driver writes `X.<cycle>.silo` initially and after each completed step.
Open `X.visit` in VisIt to follow the series. Each uniform snapshot contains one
rectilinear mesh, the cycle and double-precision simulation time, and one
zone-centered scalar per DG mode. For example, `rho_0` is the cell mean and
`rho_1` is the next density coefficient. Higher modes are coefficients of the
local polynomial. The viewer displays each coefficient separately.

Adaptive snapshots contain a Silo multimesh with one rectilinear block per
active patch. AMR checkpoints store all modal fields and level-local patch
bounds. Restarts rebuild the exchange plan and require matching base width,
maximum level, threshold, regrid interval and dual-energy switches. Uniform
and adaptive checkpoints use separate formats.

All hydro runs write `<prefix>.<cycle>.chk.h5` every 100 steps and at completion
by default. The prefix is `X` for Sod and the problem name for other runs.
Use `--checkpoint-interval=0` to disable checkpoint writes. For example,
run the following commands in a directory reserved for this simulation.

```sh
APEX_DISABLE=1 ./build/astrotiger --checkpoint-interval=25 --hpx:bind=none
APEX_DISABLE=1 ./build/astrotiger --restart=X.25.chk.h5 --hpx:bind=none
```

For other hydro runs, repeat the original problem selection alongside the
checkpoint path, for example `--problem=sedov --restart=sedov.100.chk.h5`.
The file records the grid and fields but does not identify the initial condition.
Restart resumes at the saved cycle and time without reinitializing or limiting
the solution. It rewrites the snapshot at that cycle and replaces later entries
in the corresponding `.visit` file. A fresh run starts a new series. Replaying
a run can overwrite files with the same cycle numbers, so use a separate output
directory to keep both runs.

The custom HDF5 checkpoint stores a dataset per conserved field with shape
`[mode, x, y, ...]`. Every mode uses the solver's native precision and cell
order. Root attributes record the format version, field count, cell width,
order, degree convention, quadrature rule, cycle and time. Restart requires
matching metadata, field names, data types and dataset dimensions. Euler
checkpoints from before the addition of `tau` lack this field and cannot
be restarted with the dual-energy solver. Checkpoints made with Gauss–Legendre
transport also fail the quadrature check. The next step recomputes the CFL
timestep and all integrator work arrays. Repeat the time integrator and
subcycling flags on restart to reproduce the same evolution.

## ADER-DG for Euler hydrodynamics

The periodic hydro drivers and the manufactured solution study accept
`--integrator=ader`. The default is `--integrator=rk`. ADER selects hydro
when the study mode is omitted and rejects radiation and coupled modes.

```sh
APEX_DISABLE=1 ./build/astrotiger --integrator=ader --hpx:use-process-mask
APEX_DISABLE=1 ./build/mms_convergence --integrator=ader --mode=hydro --fields --check --hpx:use-process-mask > ader.csv
```

Use `Ader` as the integrator type of `HyperSubgrid` and call
`grid.aderStep(dt)` once per step. For order `N`, `grid.beginStep()` returns
a reference timestep of `dx / ((2N - 1) sum_d max |lambda_d|)` for ADER.
Choose a [CFL factor](benchmark/hydro_comparison.md#timestep-selection)
appropriate to the flow. Call `grid.applyLimiter()` after projection.
The hydro study defaults to a factor of 0.8 and clips the last step to
the time remaining.

### Local space-time prediction

[The predictor](include/ader.hpp) stores Legendre modes. Quadrature values
are temporary and local to a SIMD pack. For 3D hydro the generated 4D
kernels use coordinates `(time, x, y, z)` on the reference cube. At order
four the default total-degree basis holds 35 space-time modes per field,
evaluated at 625 Gauss–Lobatto points. Each space-time face has 20 modes
and 125 such points. The 2D Sod run uses three axes including time.
Both integrators initialize spatial modes by Gauss–Legendre projection.
They use Gauss–Lobatto for evolution, including time in the ADER predictor.

Let $\Pi$ denote quadrature projection onto the chosen space-time basis
and $J$ the time integral from $-1$ to $\tau$ with the upwind DG initial
condition. For homogeneous flow, start with $q^0=U^n$ and
take $N-1$ Picard sweeps for degree $N-1$. With a prescribed source $S$,
the initial guess also includes the projected source integral. Each sweep computes

$$
q^{k+1}=U^n+J\left[
  \frac{\Delta t}{2}\Pi S
  -\frac{\Delta t}{\Delta x}\sum_d
    \partial_{\xi_d}\Pi F_d(q^k)
\right].
$$

Each cell evaluates Euler fluxes at quadrature points, projects them,
then differentiates the flux modes directly. No neighbor data enter this
solve. For $j>0$, $J P_j=(P_{j+1}-P_{j-1})/(2j+1)$, and $J P_0=P_0+P_1$.
When the next time mode is outside the space, replacing $P_{j+1}$ by
$P_j$ preserves the endpoint at $+1$ and all moments through degree $j-1$.
This implements the weak time equation without a dense matrix solve.
The sweep count targets the discretization order and does not impose a
nonlinear residual tolerance.

### Conservative correction

[The corrector](include/hyper_subgrid.hpp) combines the weak volume
derivative with a single numerical flux per periodic interface. It
evaluates both traces at the same space-time face nodes, solves the
Riemann problem at each node, and projects the resulting flux. Keeping
time degree zero integrates the flux over the step after multiplication
by $\Delta t$. Both cells use that same flux with opposite signs. The
limiter reuses the space-time storage after all faces have been updated.

A bound using $|P_j|\leq 1$ first checks predicted density, total energy
and entropy tracer. If inconclusive, the solver checks the space-time
Bernstein coefficients. This covers intermediate nodes on the fine side
of an AMR interface. It scales troubled predictions toward the original
cell mean before evaluating fluxes. The spatial limiter then acts on
the corrected modes.

The method follows the local Picard predictor and one-step corrector in
[Dumbser et al., equations 5 and 11](https://www.mdpi.com/2075-1680/7/3/63).
The predictor check adapts the quadrature-based scaling in
[Felton et al., Algorithm 1](https://arxiv.org/pdf/1806.06756#page=17) to
the dual-energy positivity conditions.

### Hierarchical limiter

The hydro study, periodic shock tube and source-free benchmark use the
[spatial limiter](include/hyper_subgrid.hpp) after initial projection.
RK limits the state used for each stage and the final combination.
ADER checks positivity inside the predictor and limits the spatial
polynomial after the conservative correction. Order one has no spatial
moments to limit.

For each cell and primitive component, start at the highest total degree.
If **any** coefficient of degree $n$ changes beyond roundoff, test **all** coefficients
of degree $n-1$. For example, changing $xy$ at third order triggers both
slope tests. An unchanged group stops descent for that component, including
an entirely zero group. The limiter applies the correction to the current
mode, but descends only when its magnitude exceeds machine epsilon times
the original mode magnitude. This prevents a one-ulp change on a previously
limited bound from triggering a slope correction at a patch edge. The
constant mode is always preserved.

[Rossmanith, slide 16](https://faculty.sites.iastate.edu/rossmani/files/inline-files/lecture5.pdf#page=18)
shows the quadratic grouping and five-input mixed minmod.
[Gryngarten, Smith and Menon, Appendix A, Eqs. 54–55](https://msp.org/camcos/2012/7-2/camcos-v7-n2-p01-s.pdf#page=40)
give the multidimensional bounds for tensor-product elements. The total-degree
grouping at higher orders extends the quadratic rule.

[Primitive jumps](include/euler_state.hpp) use one linearization at the
central mean for all axes. For mean velocity $u$, the components are
$\delta\rho$, $\rho\,\delta u=\delta m-u\,\delta\rho$ and
$\delta(E-K)=\delta E-u\cdot\delta m+|u|^2\delta\rho/2$.
The entropy tracer jump is an independent component, including when
the pressure switch selects the tracer.
Positive component scales commute with minmod and maxmod. See
[Kuzmin, equations 71–72](https://www.mathematik.tu-dortmund.de/lsiii/cms/papers/Kuzmin2013.pdf#page=21)
for the velocity transform. All stencils read the original polynomials.

For each axis $d$ with $k=\alpha_d>0$, take $a$ from mode $\alpha$ and $b$
from $\alpha-e_d$. With neighbors $-$ and $+$ along that axis, form
$L_d=(b-b_-)/(2k-1)$ and $R_d=(b_+-b)/(2k-1)$. Combine all axes
in one minmod for the [ordinary moment bounds](https://www.sciencedirect.com/science/article/pii/0168927494900299)
and another for the [Burbeau, Sagaut and Bruneau face bounds, Eqs. 14–24](https://congress2.cimne.com/eccomas/proceedings/eccomas2000/pdf/93.pdf#page=8).
For $xy$, these are

$$
M=\operatorname{minmod}(a,L_x,R_x,L_y,R_y),\qquad
F=\operatorname{minmod}(a,L_x-a_{x-},R_x-a_{x+},L_y-a_{y-},R_y-a_{y+}).
$$

The $x$ differences use neighboring $y$ modes and vice versa. For $xyz$
each candidate has seven inputs from the central mode and the six
neighbors, using $yz$, $xz$ and $xy$ as lower modes. Apply the BSB
relaxation **once** by retaining the larger magnitude of $M$ and $F$
with the original sign. Transform the change back to conserved variables.

A final rescaling about the mean enforces positivity throughout the cell.
The [MrCharlie comparison](benchmark/hydro_comparison.md#total-degree-groups)
shows that the grouped limiter can clip slopes in the smooth manufactured
solution even though the off-center quadratic extrema tests pass.

## Time-dependent manufactured solution

The recorded refinement and diffusion results used Gauss–Legendre transport.
The solver now uses Gauss–Lobatto points for transport, manufactured forcing
and nodal gas–radiation exchange. Initial projection uses interior
Gauss–Legendre points.

The [refinement results](benchmark/results/mms_convergence.csv) use the same
periodic Fourier profile on 8³, 16³ and 32³ cells of the unit cube. FFTW3
generates the space-time coefficients once from seed 519. The forcing uses
analytic derivatives evaluated at each Runge–Kutta stage or at the
space-time quadrature points for ADER. The study uses total-degree DG,
matching time order and a default CFL factor of 0.8. Only the hydro
study uses the new spatial limiter. The radiation and coupled studies
retain their previous stage policies.

```sh
APEX_DISABLE=1 ./build/mms_convergence --fields --check --hpx:bind=none > mms.csv
```

Use `--filter=original` (default) or `--filter=wide` to choose the cosine taper.
The wider filter allows two spatial cycles per axis with unchanged temporal
bandwidth. It keeps the original phases on shared frequencies and matches
each primitive field's mean and RMS fluctuation over a full space-time period.
The [MrCharlie comparison](benchmark/hydro_comparison.md) reports errors
for both filters, RK and ADER timings, peak memory and timestep checks.

Use `--mode=hydro`, `--mode=radiation` or `--mode=coupled` and `--order=1`
through `--order=4` to select cases. Hydro and radiation share a single
timestep set by the tighter CFL bound. The coupled study uses explicit
transport and manufactured forcing, with implicit mixed-frame exchange.
Order one uses [ARS(1,1,1), equation 2.3](https://arxiv.org/pdf/1210.4761#page=4).
It advances transport and forcing from the old state, then applies
`solveImplicitRadiation` to the updated cell means for the full timestep.
Orders 2–4 solve each nonzero diagonal stage at the Lobatto points with
step `a_ii dt` and project the resulting exchange rate onto the DG modes.
The fixed means are `kappa = 0.2` and `chi = 0.4`, with the molecular
weight chosen to give equilibrium energy `(e/rho)^4` in code units.

Order two uses
[Giraldo, Kelly and Constantinescu's ARK2, equation 3.10](https://web.cels.anl.gov/~emconsta/Repository/Papers/Giraldo_et_al_SISC_2013_Final.pdf#page=5).
Orders three and four use [Kennedy and Carpenter's ARK3 and ARK4](https://ntrs.nasa.gov/citations/20010075154).
The four pairs require 1, 2, 3 and 5 local solves per point per timestep.
The [previous explicit results](benchmark/results/mms_coupled_explicit.csv)
use the same profile and grids. The explicit fourth-order method has a
larger stability coefficient and took 9 steps on the finest grid, compared
with 53 for ARK4. Cell optical depth is at most 0.05 in this study, so it
does not establish accuracy in the optically thick diffusion limit.

Errors compare the reconstructed polynomial with the exact solution at
five independent Gauss–Legendre points per axis after evolution. The aggregate relative L2 norm
divides the Euclidean norm of all field errors by that of the exact fields,
with both squared norms integrated over the cube. The two historical tables below give
`log2(error16 / error32)` at time 0.05 with Gauss–Legendre evolution. The optional `--check` flag requires
each aggregate L2 rate to reach at least the requested order minus 0.5.

| Order | Hydro | Radiation | Coupled |
| ---: | ---: | ---: | ---: |
| 1 | 0.987 | 0.986 | 0.986 |
| 2 | 1.887 | 1.950 | 1.913 |
| 3 | 2.887 | 2.999 | 2.938 |
| 4 | 3.883 | 4.013 | 3.944 |

The earlier [Gauss–Legendre hydro ADER results](benchmark/results/mms_hydro_ader.csv) use the same
initial data, forcing, grids and error quadrature as the Runge–Kutta runs.
The fourth-order Runge–Kutta step uses a ten-stage stability factor of six.
ADER uses a factor of one at every order.

| Order | ADER steps at 32³ | Relative L2 at 32³ | L2 rate from 16³ to 32³ |
| ---: | ---: | ---: | ---: |
| 1 | 8 | 1.4721e-3 | 0.991 |
| 2 | 23 | 6.0216e-5 | 1.878 |
| 3 | 38 | 1.4318e-6 | 2.879 |
| 4 | 53 | 3.3499e-8 | 3.888 |

## M1 interface flux

Choose the solver at compile time with `RadiationState<T, dimensions, solver>`.
The default is `RiemannSolver::hll`. As with Euler, pass the corresponding
state template to `HyperSubgrid` to select a solver for all its faces.

| State template | Solver |
| --- | --- |
| `RadiationStateLLF` | Local Lax–Friedrichs using the largest absolute M1 speed on either side |
| `RadiationStateHLL` | HLL using the outer M1 waves |
| `RadiationStateHLLC` | HLLC with a middle wave carrying transverse radiation flux |

The HLLC flux follows [Melon Fuksman & Mignone (2019), §3.3, equations 43–55](https://arxiv.org/pdf/1903.10456#page=7).
It matches radiation pressure and normal radiation velocity across the contact.
The solver uses HLL for separating free-streaming beams, an indeterminate
or out-of-bounds contact speed, or cell optical depth `tau > 1`. Each SIMD
lane makes this choice independently.

## Optically thick radiation diffusion

For cell optical depth `tau = chi * dx`, the M1 HLL and LLF solvers multiply the
radiation energy jump by `1 / tau^2` when `tau > 1`. The DG pressure traces,
signal speeds and jumps in the three flux components are unchanged. Pass
the uniform depth to `grid.stageDerivative(dt, stage, tau)` or
`grid.subStep(dt, stage, tau)`. Omitting it uses the selected solver with
`tau = 0`.

```sh
APEX_DISABLE=1 ./build/radiation_diffusion --hpx:bind=none > diffusion.csv
```

The [diffusion study](benchmark/results/radiation_diffusion.csv) evolves
`E = 1 + 0.1 cos(2 pi (x+y+z))` on a periodic unit cube with initial
`F = -grad(E)/(3 chi)`. It uses the same total-degree DG transport and
IMEX tables as the coupled MMS. Stationary scatterers give an exact modal
implicit solve, `F /= 1 + a_ii chi dt`. The timestep stays fixed as optical
depth increases at each order and resolution. Gas motion and absorption
are absent.

The table gives the measured decay rate of the cell-average energy mode
over steps 5–8 divided by the diffusion prediction `(2 pi)^2 / chi`. All
runs use 16³ cells except the last column. The HLL control retains the
full energy jump at the same scattering rate.

| Order | HLL at 10⁴ | Attenuated at 10² | Attenuated at 10⁴ | Attenuated at 10⁵ | Attenuated at 10⁴ on 32³ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 8822.002 | 0.957928 | 0.949724 | 0.949649 | 0.987300 |
| 2 | 206.585 | 0.988809 | 0.987873 | 0.987865 | 0.996835 |
| 3 | 1.266125 | 1.000217 | 1.000303 | 1.000304 | 1.000019 |
| 4 | 0.822029 | 1.000049 | 1.000040 | 1.000041 | 1.000003 |

`--quick` checks the first-step decay, the decay over steps 5–8 and the
stored flux amplitude against the diffusion law on 16³ cells at depths
10² through 10⁵. The first-order flux update divides the transported
flux by `1 + chi dt`. At depth 10⁴ the first-step ratio is 0.974584 and
the stored flux ratio is 0.974489. Both approach the centered difference
factor `sin(q)/q` for `q = 2 pi / 16`. The later decay ratio approaches
its square, 0.949641, because both the gradient and divergence use that
difference.

## Dual energy

Following [Marcello et al. (2021), equations 9–13](https://arxiv.org/pdf/2101.08226#page=3),
Euler states store the entropy tracer `tau = e^(1/gamma)` after total gas
energy `eg`. Here `e` is thermal energy per unit volume and the Euler solver
uses `gamma = 5/3`. Initialize the tracer from the known thermal energy
before adding kinetic energy, especially in cold, fast flows.

```cpp
state.setTau(state.entropyTracer(e));
state.setEnergy(e + kinetic);
```

At a contact with uniform pressure and velocity, `e` and `tau` are constant
even if the density jumps. A volume average across that contact therefore
recovers the same pressure from `tau` on either side and in the mixed cell.

The fluxes are `tau * v` and `(eg + p) * v`. Write `r = eg - |m|²/(2 rho)`.
The two existing switches control separate decisions.

* `--dualEnergyPressureSwitch=0.001` selects `p = (gamma - 1) tau^gamma`
  when `r <= dualEnergyPressureSwitch * eg`. Otherwise the pressure is
  `(gamma - 1) r`. Fluxes and signal speeds use
  this same choice independently at each state.
* `--dualEnergyUpdateSwitch=0.1` replaces the advected tracer with
  `r^(1/gamma)` where `r > dualEnergyUpdateSwitch * Emax` at the end of
  each accepted local step. The DG solver uses the maximum of the local
  nodal energy and the cell means in the periodic `3^D` neighborhood,
  including the center, edges and corners. It projects the resulting nodal
  tracer onto the DG basis. This step leaves all gas energy modes intact.

### Whole-cell hydro positivity

The hydro limiter requires positive cell averages of density, total gas energy
and the entropy tracer. These three conditions also suffice for positive
recovered pressure at a point. The energy branch uses a positive residual
and the tracer branch uses the positive quantity `tau^gamma`. Requiring
`r > 0` everywhere would interfere with the tracer in cold, fast flow.

After moment limiting, compute the [minimum Bernstein coefficient](#minimum-only-bernstein-kernels)
of each of these three scalar polynomials. For DG order `N` the
Bernstein degree is `N-1` per axis, giving `N^D` controls in
`D` dimensions. The basis is nonnegative and sums to one, so each polynomial
is bounded below throughout the closed cell by its smallest coefficient
([Titi & Garloff, §3.1, Eq. 5](https://www-home.htwg-konstanz.de/~garloff/reliable-computing-25-pp-024-037.pdf#page=3)).
The bound is sufficient and can limit a polynomial that is already positive.

For each field with mean `q0`, minimum control `b` and margin
`delta = sqrt(machine epsilon) * q0`, use `theta = 1` when `b >= delta`
and `theta = (q0 - delta) / (q0 - b)` otherwise. Multiply all nonconstant
Legendre modes of every hydro field, including momentum, by the smallest
of the three factors. This preserves the averages and moves each control
toward its field mean by the same fraction
([Zhang & Shu, §2](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf#page=12)).
For a spatial density bound below its margin, set `theta = 0` to retain
only the cell mean. Scaling density down to the margin while retaining
finite momentum generated extreme velocities in the Sedov blast. This
local fallback uses the flat expansion discussed by
[Cernetic et al., §3.1](https://arxiv.org/pdf/2401.06841#page=5).
Their §3.2 discusses the velocity problem. The Bernstein threshold here
is specific to AstroTiger.
After entropy synchronization, apply the Bernstein bound to the projected
tracer alone, using its new mean. Output includes `tau_0`, `tau_1`, etc.

The hydro driver calls `applyLimiter()` after initialization and
`advanceHydro(time, finalTime)` for each step. The latter returns the
accepted step size. An invalid initial mean is an error. If an RK stage or a corrected
solution produces a nonpositive mean, restart from the saved state with
half the time step. This also covers order 1.

### Whole-cell M1 realizability

In code units the M1 constraints are `E > 0` and `||F||₂ ≤ E`. For each
Bernstein index, the limiter checks the vector made from the energy and
all flux components **at that same index**. The [convex hull property,
Eq. (3)](https://arxiv.org/pdf/1909.03328#page=3) then covers the entire
element in exact arithmetic. In a slab this also bounds `E ± F`. Using
control values can reduce a smooth extremum more than an exact quadratic
minimum would.

For each inadmissible control `U`, the limiter follows
`mean + theta (U - mean)` to the positive sheet of the cone. It solves
the [quadratic intersection, Eqs. (4.2)–(4.4)](https://arxiv.org/pdf/1706.10174#page=11),
using `theta` as the fraction of the deviation retained. It backs off the
intersection by a factor of `1 - cbrt(machine epsilon)`. The smallest factor
in a cell scales all nonconstant energy and flux modes together. A valid
streaming beam may attain equality. Near the boundary the limiter also
checks the reconstructed Lobatto states and falls back to the cell mean
if roundoff leaves an invalid state. SIMD lanes are independent.

The checks run after projection of initial data or checkpoint loading,
before each transport derivative and on completed updates. Coupled IMEX
stages also check the inputs to local exchange. An invalid initial mean
is an error. A failed DG M1 mean during an update restores the saved
state, including the coupled gas when present, and halves the step.
Scattering substeps cover the originally requested time interval.
The separate first-order Marshak driver checks each cell after material
exchange and reports invalid moments immediately.

## Implicit gas–radiation exchange

`solveImplicitRadiation` takes `uR = (F/c, Er)` and `uG = (rho v, Eg)`.
It advances one backward Euler step with frozen opacity means. The
[OctoTiger M1 solver](https://github.com/STEllAR-GROUP/octotiger/blob/5a919c966e6a9e9f2bb7fa12b9386045d795858a/octotiger/radiation/source_solve.hpp)
iterates momentum at each trial radiation energy and safeguards Newton
steps with a bracket. The source limits the absorbing part of the flux
mean for streaming radiation and retries with common absorption if needed.

Pass `kappa, chi` directly for fixed coefficients, or use the
[opacity models](include/opacities.hpp) adapted from
[OctoTiger](https://github.com/STEllAR-GROUP/octotiger/blob/5a919c966e6a9e9f2bb7fa12b9386045d795858a/octotiger/radiation/opacities.hpp).

```cpp
auto const opacity = opacities(rho, e, mu, gamma, X, Z);
solveImplicitRadiation(uR, uG, rho, mu, opacity, gamma, dt);
```

Here `e` is gas thermal energy density, `mu` is the molecular weight in
atomic mass units, and `X` and `Z` are hydrogen and metal mass fractions.
The stellar fit combines free-free and bound-free absorption with electron
scattering. The returned Planck absorption, Rosseland extinction and
scattering coefficient are inverse code lengths. The other choices are
`shockOpacities(rho)`, `sphereOpacities(rho, absorptionFraction)`,
`kGaussianOpacities` and `kMarshakOpacities`. The Marshak benchmark
prescribes stationary matter and linear emission.

Pass `&tau` after `dt` for dual-energy exchange. As in OctoTiger's radiation
step, the input uses `tau^gamma` when the thermal residual is below
`dualEnergyUpdateSwitch * eg`. On return, the tracer is reset from the
updated thermal residual, using the solver's separately evolved heat when
the residual falls below `dualEnergyPressureSwitch * eg`.

The exchange holds density fixed. The implicit solve tracks thermal energy
using `Δe = -ΔEr - ΔK`, where `K` is the gas kinetic energy density. This
keeps momentum transfer from counting as heat. Higher-order IMEX stages
evaluate `d(tau)/dt = e^(1/gamma - 1) * (S_E - v · S_m) / gamma` at the
solved state, where `S_E` and `S_m` are the gas energy and momentum sources.
The manufactured solution includes tracer forcing and exchange while
retaining the original nine physical fields in its error norms.

## Euler interface flux

The Sod driver and subgrid benchmark use `EulerStateHLLC` with the
[Einfeldt bounds (equations 24–25)](https://www.clawpack.org/riemann_book/html/Euler_approximate.html#HLLE-Solver).
For the normal velocity `u` and sound speed `a`, the bounds are
`min(uL - aL, uRoe - aRoe)` and `max(uR + aR, uRoe + aRoe)`.
The Roe sound speed includes the velocity jump in every direction.

If both waves move to the same side, the solver returns the upwind physical
flux. Otherwise, it uses HLLE with those same bounds when the contact is
degenerate, lies outside the open wave interval, or has a nonpositive or
nonfinite HLLC pressure estimate. This estimate is the auxiliary pressure
in the flux. It can be negative even when the conserved state has positive
internal energy. Each SIMD lane makes its own choice. The fallback assumes
physical input states and the DG positivity limiter still applies.

## Box traversal

`box.hpp` adapts [astrolib's Box](https://github.com/dmarce1/astrolib/blob/83ba31c46c63c754df45bac99ab05184bcbbadcc/math/Box.hpp)
for row-major storage. For `Box<D, T>`, the coordinate
type defaults to `std::ptrdiff_t`. Each axis includes `lowerBound(d)` and
excludes `upperBound(d)`. Use `span(d)` for one extent, `span()` for all extents,
`volume()` for the product and `contains(point)` for membership. A zero or
negative extent gives an empty box. A zero-dimensional box contains one point.

```cpp
constexpr Box<2> kCells{{-1, 3}, {2, 18}};
static_assert(kCells.volume() == 45);
static_assert(kCells.strides() == Box<2>::Point{15, 1});

std::array<double, kCells.volume()> data{};
forEach(kCells, [&](auto const& i) { data[kCells.flatten(i)] = 1.0; });
forEachSimd<double>(kCells, [&]<typename V>(auto const& i) {
    auto* p = data.data() + kCells.flatten(i);
    if constexpr (std::is_same_v<V, double>) {
        *p *= 2.0;
    } else {
        constexpr auto kAlignment = std::experimental::element_aligned;
        V const x(p, kAlignment);
        (x * 2.0).copy_to(p, kAlignment);
    }
});
```

To visit a sub-box using its parent’s strides, call `forEach(inner, ...)`
and use `outer.flatten(i)` inside the callback.
`box.copyWithReversedAxes(first, last, output)` copies the row-major input to a
separate buffer with the first axis varying fastest.
Silo snapshots use `DB_COLMAJOR` to describe the solver's last-axis-fastest
order. Neither visualization nor restart needs an axis reversal.

`forEach` varies the last axis fastest. `revForEach` visits the points in reverse.
`forEach(a, b, body)` pairs corresponding points of equal-shaped boxes.
`forEachSimd<8>` calls `body.template operator()<width>(i)` with the first
coordinate of each pack. Each 15-cell row above uses widths 8, 4, 2 and 1.
With `<experimental/simd>`, `forEachSimd<double>` visits complete native packs
and uses `double` for each remaining cell in the row.

Build `box_benchmark` with `cmake --build build --target box_benchmark` and run
`./build/box_benchmark` in Release mode. It checks the output of each kernel
and reports median time per cell over seven samples. The compiler can
auto-vectorize both the scalar loop and the scalar cleanup in the comparison.

## DG operators

Include `dg/dg_transforms.hpp` and link `dg_transforms` for dimensions
`D = 1…4` and orders `N = 1…4`. Inputs and outputs use `std::array`.
The supported types are `float`, `double`, `stdx::native_simd<float>`
and `stdx::native_simd<double>`. The declarations define
`namespace stdx = std::experimental;`. The types match `forEachSimd<S>` for
each scalar `S`. Each lane holds one cell. An AVX2 build processes eight
floats or four doubles per pack.
All four axes use the same DG operators in 4D.
The Euler solver still supports up to three spatial dimensions.

The generator emits only `Degree::total` kernels. Standalone DG transforms
default to `Quadrature::gaussLegendre` and also support `Quadrature::gaussLobatto`.
Analysis, synthesis and weak derivatives take both enums
as `<T, D, N, rule, degree>`. Traces, lifts, basis changes and `DgModeTable`
take `<T, D, N, degree>` because they are independent of quadrature.
The free functions return a new array by default. The `InPlace` variants
reuse a writable array and return it by reference. Volume and basis
transforms also accept `Placement::inPlace` as the last template argument.

The compiled volume and basis kernels take a final function argument
defaulting to `Placement::outOfPlace` for disjoint buffers. Pass
`Placement::inPlace` when both arguments start at the same address and the
output buffer has room for the full workspace. For example, 3D order-3
Gauss analysis returns 10 modes in the total-degree space and needs 27
slots when it reuses the input.

```cpp
using V = stdx::native_simd<double>;
using Kernels = DgKernels<V, 3, 3>;
std::array<V, kNodeSize<3, 3>> nodes{};
std::array<V, kModeSize<3, 3>> modes;
Kernels::analyze(nodes, modes);
Kernels::analyze(nodes, nodes, Placement::inPlace);
```

The compiled `trace` and `lift` accept disjoint buffers or a shared prefix
without a placement argument. A trace can write directly into the first
face modes of a larger nodal buffer. A lift can read those modes from the
start of its volume output. Offset overlaps are unsupported. The previous
`dgTraceInverse` and `dgTraceInverseInPlace` names forward to the lift functions.

The Legendre basis retains products whose powers sum to less than `N`.
Modes are ordered by increasing total degree, then lexicographically.
There are `binom(N+D-1,D)` volume modes and `binom(N+D-2,D)` weak
derivative entries per axis.

The default calls below use total degree and Gauss–Legendre nodes.

| Call | Input | Output |
| --- | --- | --- |
| `dgAnalyze<T,D,N>(values)` | Gauss–Legendre nodal values | Mass-normalized modal projection |
| `dgSynthesize<T,D,N>(modes)` | Volume modes | Values at the Gauss–Legendre nodes |
| `dgAnalyzeDerivative<T,D,N>(axis, values)` | Nodal values | Mass-normalized weak derivative terms |
| `dgTrace<T,D,N>(face, modes)` | Volume modes | Face modes |
| `dgLift<T,D,N>(face, modes)` | Face modes | Volume lift, the mass-weighted adjoint of the trace |

Use `kNodeSize<D,N,rule>` for nodes, `kModeSize<D,N,degree>` for
volume modes, and `kModeSize<D-1,N,degree>` for face modes. Analysis and
synthesis accept `D = 0` as an identity for a point face.

`dg::Axis` and `dg::Face` alias `std::int_fast8_t` and range from zero through
`D-1` and `2*D-1`, respectively. `dg::Sign` aliases `std::int8_t`. The sign
is −1 on face `2*axis` and +1 on face `2*axis+1`, matching the grid's
`Face<D>` encoding.

```cpp
constexpr dg::Face face = dg::toFace(2, -1);
static_assert(face == 4);
static_assert(dg::face2axis(face) == 2);
static_assert(dg::face2sign(face) == -1);
```

The weak derivative acts on the test function. Its compact result has
`kDerivativeSize<D,N,degree>` entries and is empty at order 1.
With `Table = DgModeTable<T,D,N,degree>`, entry `j` corresponds to
the lower powers `p` at volume index `Table::lowIndex(axis,j)`.
`Table::pairs[axis][j]` gives the volume index `high` of `p + e_axis` and
the limiter factor `slopeFactor = 1 / (2 * p[axis] + 1)`.
`Table::directionCount[high]` counts the axes that can constrain a moment.

The `InPlace` calls take a mutable `std::array` and return a reference to
that same array. Bind the result with `auto&` or `auto const&` to avoid copying
the whole array. The compact representation starts at index zero and uses
the same ordering as the value-returning calls.

| Call | Array length | Result |
| --- | --- | --- |
| `dgAnalyzeInPlace<T,D,N,rule,degree>(data)` | `kNodeSize<D,N,rule>` | First `kModeSize<D,N,degree>` volume modes |
| `dgAnalyzeDerivativeInPlace<T,D,N,rule,degree>(axis, data)` | `kNodeSize<D,N,rule>` | First `kDerivativeSize<D,N,degree>` entries |
| `dgSynthesizeInPlace<T,D,N,rule,degree>(data)` | `kNodeSize<D,N,rule>` | All entries become nodal values |
| `dgTraceInPlace<T,D,N,degree>(face, data)` | `kModeSize<D,N,degree>` | First `kModeSize<D-1,N,degree>` face modes |
| `dgLiftInPlace<T,D,N,degree>(face, data)` | `kModeSize<D,N,degree>` | All entries become volume modes |

After a contraction only the indicated prefix contains results. The array
size stays the same. Before expansion only the input prefix needs initialization.
For example, this projects the nodal data onto the total-degree basis and
evaluates the projection on the original grid.

```cpp
std::array<double, kSquareSize<3, 4>> data{};
data[0] = 1.0;
auto const& modes = dgAnalyzeInPlace<double, 3, 4>(data);  // First 20 of 64 entries
double const mean = modes[0];
dgSynthesizeInPlace<double, 3, 4>(data);  // Overwrites the modes
```

### In-place scheduling

For Gauss–Legendre, the generator places even modes at the low end of each
line and odd modes at the high end. Analysis folds each reflected Gauss pair using `r - l`
and `fma(2, l, r - l)`. Each parity block has at most two rows. Saving one
result until the second dot product finishes preserves the FMA order without
factoring the block. Synthesis combines the even and odd contributions
from the center out so a single odd mode survives to its last use. With one
odd term the kernel fuses it into `E + O` and recovers the other node with
`fma(2, E, -(E + O))`. This reconstruction can round differently from a
direct difference.

The volume kernels read one line before overwriting it, as in
[Kronbichler and Kormann, §3.1](https://arxiv.org/pdf/1711.03590#page=11).
The following schedules apply to total degree. In 3D the two inner passes
run together on each plane up through order 3.
Order-3 analysis and weak derivatives process the two outer planes before
the center. Three intermediate values per plane stay in local variables
because their slots lie outside the retained modes. A compiler barrier on
the array limits how many results GCC keeps live across planes.

At order 4 each inner pass gets its own loop so the compiler can reuse
weights across planes. During order-4 synthesis in 3D, modes constant along the first
axis are stored once in the last plane and consumed there last.

In 4D, the second pass of synthesis works on one 3D slice at a time.
The last two passes work on 2D planes within the same buffer, sharing a
loop for lines of up to three entries. Analysis runs in reverse order.
This extends the [tensor contractions used in higher-dimensional DG](https://arxiv.org/abs/2002.08110)
without a second nodal array. For 4D order 4, the buffer holds 256 Gauss
values or Bernstein coefficients. The compact layouts use 35 volume modes,
20 modes per face and 15 weak derivative entries per axis.

The first axis reads or writes graded order directly. The generator orders
the lines to avoid overwriting unread inputs and saves individual values
to break cycles. Trace writes in ascending mode order and lift in descending
order. At 4D order 4, the generator keeps the eight-way face switch out of
line so GCC can load the modes after selecting the face. This avoids spilling
SIMD registers to the stack on AVX2. Out-of-place synthesis reads modes
directly into the first pass and uses the output for subsequent passes.
Out-of-place analysis and derivatives write the last pass directly into
the compact result. For multiple axes, the intermediate buffer only needs
space for the result of the first contraction.

### Basis changes

| Call | Input | Output |
| --- | --- | --- |
| `dgLegendre2Bernstein<T,D,N>(modes)` | Volume modes | Tensor Bernstein control net |
| `dgBernsteinMinimum<T,D,N>(modes)` | Total-degree volume modes | One minimum per cell |
| `dgBernstein2Legendre<T,D,N>(net)` | Tensor Bernstein control net | Volume modes |
| `dgLegendre2Taylor<T,D,N>(modes)` | Volume modes | Taylor coefficients |
| `dgTaylor2Legendre<T,D,N>(coefficients)` | Taylor coefficients | Volume modes |

For the basis conversions, append `InPlace` to transform the same array and return it
by reference. Both in-place Bernstein directions use `kSquareSize<D,N>` slots.
The Legendre coefficients occupy the first `kModeSize<D,N,degree>` slots.
Taylor uses `kModeSize<D,N,degree>` slots in both directions.

Bernstein uses the reference interval `[-1, +1]` in each coordinate.
For degree `n = N-1`, the basis is
`B_i(x) = binom(n,i) ((1+x)/2)^i ((1-x)/2)^(n-i)`.
Control points run in tensor order, last axis fastest. The inverse returns
the L² projection onto total degree less than `N`. In 3D at order 4 this
maps 64 controls to 20 modes.
Codegen forms the [Legendre–Bernstein matrices](https://doi.org/10.1016/S0377-0427(00)00376-9)
once per generated transform and uses [reflection symmetry](https://doi.org/10.1016/j.amc.2007.09.050)
to split each line into even and odd parts.

Taylor uses powers of `t = (x+1)/2` on `[0, 1]` in each coordinate, with the
same modal ordering as Legendre. For a polynomial `p(x)`, the coefficient
of `t^α` is `2^|α| (∂^α p)(−1,…,−1) / α!`. Codegen expands the
[shifted Legendre polynomials](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sh_legendre.html)
`P_k(2t−1)` and writes lower degrees before overwriting higher ones.
At order 2 in 1D, the linear mode `x` has Bernstein coefficients `[-1, 1]`
and Taylor coefficients `[-1, 2]`. Only order 1 is an identity for Taylor.

### Minimum-only Bernstein kernels

The total-degree polynomial has `binom(N+D-1,D)` modes. Every one of the
`N^D` tensor Bernstein controls can be the unique minimum. The generated
minimum kernels return one value per cell and never store the full net.
Order 1 returns the input. At order 2 subtract the absolute value of each
slope from the mean. For higher orders keep the target degree `N-1` on
every axis, sharing constant lines and using the same FMAs as the full
transform. By [Legendre reflection parity](https://doi.org/10.1016/j.amc.2007.09.050),
the last sweep combines even and odd contributions as `e ± o`. Reduce
each reflected pair directly to `e - abs(o)` and retain an unpaired
center. Earlier sweeps need both signs because later transforms have
signed coefficients.

Each entry gives **final candidates / full controls** per scalar field.
M1 checks the full set of vector controls. The order-1 DG limiter only
checks the mean.

| Order | 1D | 2D | 3D | 4D |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 / 1 | 1 / 1 | 1 / 1 | 1 / 1 |
| 2 | 1 / 2 | 1 / 4 | 1 / 8 | 1 / 16 |
| 3 | 2 / 3 | 6 / 9 | 18 / 27 | 54 / 81 |
| 4 | 2 / 4 | 8 / 16 | 32 / 64 | 128 / 256 |

The [MrCharlie results](benchmark/results/bernstein_minimum_mrcharlie.csv)
compare a disjoint transform plus reduction with the minimum-only kernel
on the same 32 input arrays. Each result is the median of 11 samples,
alternating execution order after warmup. Times are nanoseconds per cell,
including division by the SIMD lane count. The benchmark verifies equality
before timing. It measures the kernels alone on one Xeon Gold 5118 core,
GCC 13.3, Release, native instructions and explicit FMA. On x86-64 GCC
the SIMD minimum sources prefer 512-bit vectors where available.

```sh
cmake --build build --target bernstein_minimum_benchmark
taskset -c 19 ./build/bernstein_minimum_benchmark > bernstein_minimum.csv
```

### Gauss–Lobatto volume and faces

Pass `Quadrature::gaussLobatto` as a fourth template argument to
`dgAnalyze`, `dgSynthesize`, `dgAnalyzeDerivative`, their in-place forms,
or `getQuadraturePoint`. These functions default to `Quadrature::gaussLegendre`.
For either rule, `kNodeSize<D,N,rule>` gives the nodal buffer length.
Gauss–Legendre has `N` nodes per axis. Gauss–Lobatto has `N+1`, including
both endpoints, giving the same [degree of exactness](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Schaal_et_al_2015.pdf#page=21)
of `2*N-1`. The modal and weak derivative prefixes keep their original sizes.

One synthesis fills the cell and all faces. Use
`dgLobattoFaceIndex<D,N>(face, j)` to read the `j`th tangential point directly
in that array. Tangential axes keep their original order. Edges and corners
share storage across faces. For 3D order 4, the 125 volume entries already
include all six sets of 25 face values. In 4D at the same order, the 625
volume entries include all eight faces of 125 points each. Faces 6 and 7
are the negative and positive sides of axis 3.

```cpp
constexpr auto kRule = Quadrature::gaussLobatto;
std::array<double, kNodeSize<3, 4, kRule>> data{};
data[0] = 1.0;  // Set the constant Legendre coefficient.
auto const& nodes = dgSynthesizeInPlace<double, 3, 4, kRule>(data);
double const plusX = nodes[dgLobattoFaceIndex<3, 4>(1, 12)];
```

Read face values before reusing the array for analysis. The generator
uses signed sums for the endpoint factors `P_k(±1)`. On the five-node rule
it evaluates the center node before overwriting its even inputs. In 3D the two
inner passes use separate loops at widths four and five, reusing weights
across planes. Modal trace and lift are independent of quadrature.

## Characteristic jumps

For Euler and M1 radiation, build the eigensystem once from the cell mean
for each axis. Both maps operate on jumps and reuse the coefficients held
by the returned object. The M1 limiter applies these maps to each mode.
Hydro uses the common primitive basis described above.

```cpp
auto const system = mean.eigenSystem(axis);
auto waves = system.con2char(jump);
auto const reconstructed = system.char2con(waves);
```

`system.speeds[i]` and `mean.eigenvalues(axis)[i]` give the speed of
`waves[i]` in nondecreasing order. Euler starts with the minus acoustic
wave, followed by the `D-1` shear waves, the contact wave, an extra
advected wave and the plus acoustic wave. All interior waves share the
normal velocity, so only three speeds are stored. The extra wave carries
the independent tracer jump when pressure comes from total energy and
the independent energy jump when pressure comes from the tracer. The direct projection
uses the [ideal-gas jump decomposition in Gkeyll, equation 4](https://gkeyll.readthedocs.io/en/latest/dev/euler-eigensystem.html)
with AstroTiger's momentum-first ordering.

M1 stores the minus, transverse and plus speeds, omitting the transverse
speed in 1D. The transverse modes share a speed. At exact free streaming
the [M1 speeds coincide](https://www.math.sciences.univ-nantes.fr/~berthon/etudiants/these_dubois.pdf#page=26)
and there is no invertible characteristic basis. Both maps pass conserved
jumps through unchanged for those lanes. Other lanes in the same pack
still use the characteristic transforms. In both systems, `lower()` and
`upper()` give the two bounding speeds directly.

## Quadrature and SIMD in the transport solver

`HyperSubgrid` uses total-degree modes and Gauss–Lobatto quadrature for
both hydrodynamics and radiation. Initial conditions are projected at
interior Gauss–Legendre points so that sampling a
discontinuity on a cell face cannot bias the average. The scalar callback
receives one position at a time.

With Lobatto quadrature, each derivative evaluation synthesizes the state
once per cell. The CFL and positivity checks also include the endpoints.
The Riemann solver reads the two [endpoint traces](https://www.sciencedirect.com/science/article/pii/S0021999120307270)
from the neighboring volume grids using `dgLobattoFaceIndex`. It solves
each periodic interface once per tangential point. Analysis projects the
numerical flux into face modes and the two lifts apply it with opposite
signs. Order one uses the cell means directly.

The solver [interleaves cell and face work](https://arxiv.org/abs/1711.03590).
Along the contiguous axis it keeps one row of face values. On each slower
axis it retains the previous positive face for the next neighbor and the
first negative face for periodic closure. In 3D, each orientation needs
one plane and one row for the two slower axes. Volume nodes stay local
to a SIMD pack. Each field and mode has a contiguous array of cells.
`forEachSimd` restarts at native width on each row, with scalar cells
for any remainder.

The solver computes nodal values, primitive jumps, positivity limits,
Euler fluxes and DG contributions within each pack. Outside the limiter,
it loads modal data one field at a time. Traces go directly into the face
node array, where synthesis expands them in place. The Riemann flux
overwrites each consumed left face state. Analysis then projects those
fluxes in place. Both neighboring cells share the resulting modal flux.
The volume flux array doubles as the weak derivative workspace. A Runge–Kutta
increment buffer holds the conserved limiter corrections until the flux update
overwrites them. HLLC uses the same sign-bit decisions for scalars and packs, including
a contact speed of negative zero.

## Full-step benchmark

```sh
cmake --build build --target subgrid_benchmark
APEX_DISABLE=1 ./build/subgrid_benchmark --hpx:threads=1 --dump=step.bin
```

Use a Release build. The benchmark resets a periodic 64×64, order-3 HLLC Sod
problem before each sample. It reports the median of seven timed steps after
one warmup. Each step includes the CFL reduction, all three Runge–Kutta
stages, boundary exchanges and limiting. Initialization, the initial limiter
and file output are outside the timer. The optional `--dump` writes the final
interior state as native doubles in field, mode, cell order (5 × 6 × 4096).

On MrCharlie (Xeon Gold 5118, GCC 13.3, Release), the median step times
were 9.48 ms for the original Gauss–Legendre solver, 8.25 ms for Lobatto
with separate face transforms, and 7.27 ms for Lobatto with face reuse.
Each figure is the median of 12 runs of the benchmark above on CPU 21.
Each of the six possible execution orders ran twice. All three used the
same interior initialization. The largest absolute difference between
the two Lobatto results was 2.56e-17 over 98,304 coefficients. These
measurements apply to this periodic 2D problem on the four-field Euler
solver at base commit `980dccf`.

## DG buffer aliasing benchmark

The [3D order-3 total-degree comparison](benchmark/results/dg_face_restrict_3900x.csv)
varied only [GCC's `__restrict__`](https://gcc.gnu.org/onlinedocs/gcc/Restricted-Pointers.html)
on the separate-buffer trace and lift. Each entry below is the median of
four trials on CPU 11 of a Ryzen 9 3900X with GCC 15.2, AVX2, `-O3` and
`-ffp-contract=off`. Trial order alternated. Each trial sums the six
per-face medians in nanoseconds, with seven samples per face.

| Type | Trace | Trace restricted | Lift | Lift restricted |
| --- | ---: | ---: | ---: | ---: |
| `float` | 12.95 | 13.74 | 16.61 | 21.29 |
| `double` | 11.71 | 18.87 | 16.61 | 21.64 |
| Native SIMD float | 16.76 | 18.50 | 19.44 | 24.28 |
| Native SIMD double | 16.73 | 18.57 | 20.13 | 25.22 |

With restricted references GCC hoisted all ten SIMD double loads ahead
of the trace's face switch. It hoisted only one in the unrestricted version
and folded several loads into the arithmetic. Both face operators now
use unrestricted arguments.

A [separate comparison](benchmark/results/dg_internal_restrict_3900x.csv)
varied restricted references inside the disjoint volume and basis paths.
It timed the 254 kernels whose assembly changed, covering 338 cases with
individual derivative axes. Each case used six paired runs across two link
orders. For 3D order-3 total-degree scalar float, restricting the disjoint
path reduced median Lobatto synthesis time from 45.25 to 35.36 ns and
Legendre-to-Bernstein time from 13.51 to 10.70 ns. The generator limits the
qualifier to internal disjoint sweeps for synthesis and Legendre-to-Bernstein.
These measurements are specific to this compiler, processor and workload.

## DG coefficient benchmark

On Sagan (Ryzen 9 3900X, GCC 15.2, AVX2), scalar `constexpr` coefficients
gave the lowest median total time for each SIMD type. The alternative
pre-broadcast each distinct coefficient once per source file into a
file-scope `static` SIMD object qualified `const`. GCC 15.2's experimental
SIMD broadcast constructor cannot be used in a constant expression.

| SIMD type | Extra time with pre-broadcast coefficients |
| --- | ---: |
| `stdx::native_simd<float>` (8 lanes) | 33.5% |
| `stdx::native_simd<double>` (4 lanes) | 12.4% |

The [original measurements by order](benchmark/results/dg_constants_3900x.csv) covered
696 in-place cases per pack, including both degrees, both quadratures,
every axis and face, and basis changes. Each case times batches of fresh
inputs over five windows and reports the median per call. Refills are
excluded. The total sums one call per case, so larger transforms contribute
more. The table uses the median of eight paired packed-to-scalar time ratios
on logical CPU 11. Run order alternated and object link order varied between
pairs. The original study also included three narrower pack widths.
All 3,480 output checksums matched. The order-1 results varied with
link order and showed no consistent advantage for either representation.

The current `dg_constants_benchmark` covers only total-degree kernels. To compare
the two representations without replacing the repository sources, run the following
from the project root with a Release build. Each executable writes per-case
timings and checksums for both native packs.

```sh
cmake --build build --target dg_codegen dg_constants_benchmark
dir=$(mktemp -d)
for mode in scalar packed; do
    option=
    if [ "$mode" = packed ]; then option=--packed-constants; fi
    ./build/codegen --output-dir "$dir/$mode" $option
    g++ -std=c++23 -march=native -O3 -DNDEBUG -ffp-contract=off \
        -ffunction-sections -fdata-sections -Wl,--gc-sections \
        -I"$dir/$mode/include" -Iinclude benchmark/dg_constants.cpp \
        "$dir/$mode"/src/dg/dg_simd_*.cpp -o "$dir/$mode/bench"
    taskset -c 11 "$dir/$mode/bench" > "$dir/$mode.csv"
done
```

## DG benchmark

```sh
cmake --build build --target dg_benchmark
./build/dg_benchmark                    # 2D, order 3, all four types
./build/dg_benchmark 3 4 double         # one cell per call
./build/dg_benchmark 3 4 simd_float     # one native SIMD pack per call
./build/dg_benchmark 3 4 simd_double in_place
./build/dg_benchmark 4 4 simd_double in_place new
```

Use a Release build. The arguments are dimension, order and type. The type
can be `float`, `double`, `simd_float`, `simd_double`, or `all` (default).
The benchmark initializes inputs once, doubles the iteration count until a
warmup takes at least 5 ms, then reports the median of seven samples in CSV.
The `lanes` column gives the number of cells per call. Timings cover the DG
kernel and its result, excluding subgrid packing. The index column gives
the axis or face, or `-1` when neither applies. Order 1 skips the empty derivative.

Append `in_place` to time the reference-returning operators. The benchmark
refills eight independent arrays outside each timed batch. The reported
time includes one pair of clock reads per eight calls, which can be
significant for small orders. The default measures value-returning operators
with a single input reused across calls.

Append `new` to run the Bernstein, Taylor and Gauss–Lobatto operators.
The benchmark accepts an optional trailing `total` for compatibility.
The [1D–3D timings](benchmark/results/dg_transforms_3900x.csv) cover the `new`
operators. The [4D timings](benchmark/results/dg_4d_3900x.csv) also include
Gauss–Legendre, trace and lift. All files cover all four orders, all four
types, every derivative axis and both calling conventions.
The value-only `dgSynthesizeLobattoSeparateFaces` comparison computes the
volume and also materializes every face using trace and lower-dimensional
synthesis. Compare it with `dgSynthesizeLobatto`, which computes the same
points once and leaves them in the volume array. Neither timing includes
a subsequent flux calculation.

The 2026-12-18 timings predate the move to compiled kernels.
Those runs used one AMD Ryzen 9 3900X core (logical CPU 11),
GCC 15.2, Release `-O3 -DNDEBUG -march=native`, and AVX2.

### Total degree

The table gives median **ns per cell** in 3D with four double-precision
cells per pack.
The first six time columns use the in-place calls. The final two use the
value-returning calls to compare a single Lobatto synthesis with a volume
synthesis plus six separate face evaluations. Timing and call overhead
dominate the identity transforms at order 1.

| Order | Legendre → Bernstein | Bernstein → Legendre | Legendre → Taylor | Taylor → Legendre | Lobatto analysis | Lobatto synthesis | Single call | Separate faces |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.737 | 0.733 | 0.724 | 0.729 | 1.266 | 1.262 | 0.503 | 2.765 |
| 2 | 1.540 | 1.987 | 1.363 | 1.366 | 3.653 | 2.563 | 2.577 | 9.104 |
| 3 | 4.377 | 4.606 | 1.857 | 1.739 | 9.395 | 9.161 | 9.836 | 42.325 |
| 4 | 12.111 | 12.555 | 3.746 | 3.109 | 20.349 | 20.033 | 20.056 | 70.672 |

The 4D sweep used the same CPU, compiler and SIMD double type. Times are
median **ns per cell**. The first four columns of timings use in-place
operators. The last two compare value-returning Lobatto synthesis with and
without separate evaluation of all eight faces.

| Order | Gauss analysis | Gauss synthesis | Lobatto analysis | Lobatto synthesis | Single call | Separate faces |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.727 | 0.727 | 1.492 | 1.746 | 1.012 | 6.978 |
| 2 | 3.340 | 3.253 | 8.558 | 6.086 | 6.435 | 30.942 |
| 3 | 16.553 | 12.047 | 39.595 | 43.221 | 36.655 | 191.040 |
| 4 | 53.691 | 59.742 | 103.649 | 118.185 | 99.402 | 460.541 |

At order 4, in-place Lobatto synthesis writes eight different 625-entry
arrays per timed batch. Together they occupy 156.25 KiB. The value-returning
benchmark can reuse one output location, so its timings reflect a different
cache workload. The 4D basis changes below all use the in-place benchmark.

| Order | Legendre → Bernstein | Bernstein → Legendre | Legendre → Taylor | Taylor → Legendre |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.735 | 0.736 | 0.735 | 0.731 |
| 2 | 2.144 | 3.114 | 1.418 | 1.418 |
| 3 | 12.072 | 13.791 | 2.365 | 2.178 |
| 4 | 58.160 | 52.935 | 9.157 | 5.531 |

### Historical tensor-degree timings

The [archived results](benchmark/results/dg_tensor_3900x.csv) cover the
former tensor-degree kernels from 1D through 4D. These are median **ns per cell**
with four double-precision cells per pack.
The four in-place columns include the full tensor of modes. The last two
columns use the value-returning Lobatto calls to compare a single synthesis
with separate face evaluation. At 3D order 3 the tensor kernel processes 27
modes, while the total-degree kernel processes 10.

| D | Order | Modes | Gauss analysis | Gauss synthesis | Lobatto analysis | Lobatto synthesis | Single call | Separate faces |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1 | 1 | 0.727 | 0.731 | 1.712 | 1.345 | 0.507 | 2.768 |
| 3 | 2 | 8 | 3.615 | 3.166 | 4.938 | 4.970 | 4.638 | 23.503 |
| 3 | 3 | 27 | 8.613 | 7.729 | 12.439 | 11.386 | 13.576 | 55.014 |
| 3 | 4 | 64 | 20.517 | 17.324 | 27.549 | 24.838 | 30.139 | 101.531 |
| 4 | 1 | 1 | 0.741 | 0.743 | 3.149 | 2.162 | 1.103 | 11.451 |
| 4 | 2 | 16 | 6.819 | 6.462 | 12.757 | 14.568 | 14.588 | 80.159 |
| 4 | 3 | 81 | 26.887 | 22.626 | 55.110 | 57.367 | 51.666 | 244.126 |
| 4 | 4 | 256 | 99.162 | 97.591 | 174.022 | 154.426 | 175.545 | 727.734 |

### Reproducing the total-degree timings

Reproduce the sweeps on a single CPU by adjusting the CPU number as needed.

```sh
for d in 1 2 3; do
    for n in 1 2 3 4; do
        taskset -c 11 ./build/dg_benchmark "$d" "$n" all new
        taskset -c 11 ./build/dg_benchmark "$d" "$n" all in_place new
    done
done | awk 'NR == 1 || !/^dimensions,/' > dg_transforms.csv

for n in 1 2 3 4; do
    taskset -c 11 ./build/dg_benchmark 4 "$n" all
    taskset -c 11 ./build/dg_benchmark 4 "$n" all in_place
    taskset -c 11 ./build/dg_benchmark 4 "$n" all new
    taskset -c 11 ./build/dg_benchmark 4 "$n" all in_place new
done | awk 'NR == 1 || !/^dimensions,/' > dg_4d.csv
```

On a machine supporting both instruction sets, use separate GCC builds to
compare AVX2 and AVX-512. The default `-march=native` can prefer narrower
instructions even when AVX-512 is available.

```sh
cmake -S . -B build_avx2 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-mno-avx512f
cmake --build build_avx2 --target dg_benchmark
./build_avx2/dg_benchmark 3 4 simd_double
cmake -S . -B build_avx512 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-mprefer-vector-width=512
cmake --build build_avx512 --target dg_benchmark
./build_avx512/dg_benchmark 3 4 simd_double
```
