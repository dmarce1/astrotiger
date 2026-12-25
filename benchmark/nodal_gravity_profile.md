# Scalar surfaces and multigrid in the SIMD stellar solver

This profile used scalar surface treatment and scalar smoothing.
See the [SIMD surface comparison](nodal_gravity_surface.md) and
[SIMD smoother comparison](nodal_gravity_smoother.md) for direct timings
on the same cases.

On Sagan, the scalar surface path accounted for **74.6% of hydro time**
over the ten 8³ runs. The three groups of scalar face fluxes took
**40.4% of surface time** together. In gravity, **94.4% of stencil time**
went to the finest level. These results cover the isolated `gravity`
worktree based on `499aadd` with the stellar solver changes.

The 8³ column sums the ten [previous stellar cases](nodal_gravity.md#single-core-timings)
per repeat, or 440 Euler stages. The separate 16³ column covers one
HLLC step with recovered rotation, or 10 stages. Each column uses the
mean of four measured repeats. Times are milliseconds for these workloads.
The grid sizes refer to DG elements. Their finest gravity grids are 16³
and 32³ cells respectively.

The 8³ suite averaged 6.966 seconds of evolution in the control. The
fine-grid stencil accounted for 2.120 seconds (30.4% of all time), James
screening for 1.034 seconds (14.8%) and scalar face work for 0.802 seconds
(11.5%). These figures describe the scalar-smoother baseline.

## Where hydro time goes

Shares here use all hydro time, including gravitational work and RK mixing.

| Region | 8³ ms | 8³ share | 16³ ms | 16³ share |
| --- | ---: | ---: | ---: | ---: |
| Scalar surface treatment | 1985.4 | 74.6% | 431.0 | 63.0% |
| Other DG predictor work | 173.2 | 6.5% | 117.9 | 17.2% |
| DG flux correction | 26.5 | 1.0% | 12.4 | 1.8% |
| Gravity work and heat settlement | 152.4 | 5.7% | 31.0 | 4.5% |
| Momentum and angular momentum projection | 213.3 | 8.0% | 53.6 | 7.8% |
| Runge–Kutta mixing | 71.3 | 2.7% | 14.6 | 2.1% |
| Element classification and compaction | 17.9 | 0.7% | 9.3 | 1.4% |
| Stage setup, tracking and remaining repairs | 22.4 | 0.8% | 13.8 | 2.0% |

## Inside the scalar surface path

Here the denominator is the scalar surface row above. This includes the FV
path for surface and empty cells, plus scalar trace fluxes called from the
packed DG predictor. The trace fluxes include interior gas–gas interfaces.
Each element evaluates its own oriented trace. Even with LLF inside elements,
the shared faces use the HLLC setting with separate vacuum handling.

| Region | 8³ ms | 8³ share | 16³ ms | 16³ share |
| --- | ---: | ---: | ---: | ---: |
| FV interelement fluxes and surface penalty | 339.4 | 17.1% | 55.4 | 12.8% |
| FV internal Riemann solve, shock decision and drift | 325.9 | 16.4% | 69.1 | 16.0% |
| DG scalar trace fluxes, gather and packing | 136.3 | 6.9% | 77.5 | 18.0% |
| Hydrostatic and effective-potential lifts | 218.8 | 11.0% | 35.7 | 8.3% |
| Pressure balance, outflow control and diffusion | 121.8 | 6.1% | 23.6 | 5.5% |
| Subcell rates, first moments and state updates | 114.8 | 5.8% | 19.7 | 4.6% |
| Line setup and skips in gas-bearing FV cells | 162.2 | 8.2% | 22.8 | 5.3% |
| Predictor completion and local repairs in gas-bearing FV cells | 79.3 | 4.0% | 8.9 | 2.1% |
| Line setup, skips and completion in initially empty cells | 321.4 | 16.2% | 95.2 | 22.1% |
| Surface donor capacity and mass budgets | 81.4 | 4.1% | 10.1 | 2.3% |
| Directed surface mass transfer | 84.1 | 4.2% | 13.2 | 3.1% |

An empty cell has zero density at all 64 input nodes. Its setup and
completion still run. When a neighboring trace is wet, the actual flux and
update stay in their respective rows. The profile does not assume it is
safe to bypass those interfaces.

### By problem and flux

The last three columns are fractions of surface time. The face column sums
the first three rows of the preceding table. Empty refers to the setup and
completion row. Lifts include the effective-potential treatment.

| Case | Flux | Surface ms | Share of hydro | Faces | Empty | Lifts |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Static, 8³ | LLF | 118.1 | 68.4% | 33.8% | 19.2% | 10.2% |
| Static, 8³ | HLLC | 132.3 | 68.8% | 39.5% | 18.6% | 9.5% |
| Expansion, 8³ | LLF | 121.5 | 68.3% | 34.4% | 19.7% | 10.5% |
| Expansion, 8³ | HLLC | 127.4 | 68.2% | 40.4% | 17.8% | 8.8% |
| Translation, 8³ | LLF | 118.8 | 69.1% | 33.8% | 18.8% | 10.1% |
| Translation, 8³ | HLLC | 127.3 | 68.8% | 38.9% | 17.2% | 9.4% |
| Supplied spin, 8³ | LLF | 285.1 | 78.6% | 40.3% | 16.4% | 12.9% |
| Supplied spin, 8³ | HLLC | 313.2 | 78.0% | 45.1% | 14.5% | 11.5% |
| Recovered spin, 8³ | LLF | 296.3 | 79.4% | 39.0% | 15.3% | 12.0% |
| Recovered spin, 8³ | HLLC | 345.5 | 78.8% | 44.7% | 13.3% | 10.9% |
| Recovered spin, 16³ | HLLC | 431.0 | 63.0% | 46.8% | 22.1% | 8.3% |

## Where gravity time goes

Shares use the entire field update. The forward and reverse rows measure
colored relaxation with ghost fills separated out. The other parts of
the V-cycle are restriction, coarse potential zeroing, prolongation and
ghost refresh. James screening occurs between two grounded solves and
is outside the sweeps.

| Region | 8³ ms | 8³ share | 16³ ms | 16³ share |
| --- | ---: | ---: | ---: | ---: |
| Forward stencil passes | 1120.0 | 26.0% | 188.2 | 29.6% |
| Reverse stencil passes | 1126.6 | 26.2% | 189.9 | 29.9% |
| Active ghost refreshes | 120.2 | 2.8% | 7.1 | 1.1% |
| Fused residual, adjoint restriction and coarse zeroing | 401.3 | 9.3% | 62.9 | 9.9% |
| Prolongation and correction | 102.0 | 2.4% | 16.7 | 2.6% |
| James screening and boundary transforms | 1034.3 | 24.0% | 95.5 | 15.0% |
| Density deposition | 97.0 | 2.3% | 19.5 | 3.1% |
| Potential and acceleration gather | 292.4 | 6.8% | 53.1 | 8.4% |
| Source scaling, final residuals and other solver work | 9.7 | 0.2% | 1.7 | 0.3% |

The V-cycles together accounted for 66.7% and 73.2% of
the two gravity totals. The fine level uses a fourth-order 13-point stencil
with four colors. Coarser levels use second-order seven-point stencils
with two colors.

### By multigrid level

Times below are mean **microseconds per field update**. Stencil share is
relative to all forward and reverse passes, excluding active ghost fills.
A level's restriction includes the fused residual on the way down.
Prolongation is the correction back to that level on the way up. The 2³
bottom has neither operation.

| Finest | Level | Forward µs | Reverse µs | Stencil share | Ghost µs | Restrict µs | Prolong µs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 16³ | 16³ | 2404.8 | 2414.1 | 94.4% | 0.0 | 806.3 | 198.6 |
| 16³ | 8³ | 113.1 | 115.6 | 4.5% | 131.5 | 86.7 | 26.9 |
| 16³ | 4³ | 20.3 | 21.8 | 0.8% | 49.9 | 19.1 | 6.2 |
| 16³ | 2³ | 7.3 | 9.0 | 0.3% | 91.8 | 0.0 | 0.0 |
| 32³ | 32³ | 17994.1 | 17968.9 | 95.1% | 0.0 | 5653.3 | 1462.0 |
| 32³ | 16³ | 700.0 | 906.6 | 4.2% | 423.0 | 509.1 | 177.1 |
| 32³ | 8³ | 102.6 | 89.3 | 0.5% | 145.9 | 113.3 | 22.3 |
| 32³ | 4³ | 10.5 | 12.6 | 0.1% | 50.8 | 16.7 | 10.3 |
| 32³ | 2³ | 9.3 | 14.9 | 0.1% | 91.2 | 0.0 | 0.0 |

Each field calls two 24-cycle solves. Each nonbottom level receives 192
full sweeps per field and the 2³ bottom receives 768. Each color triggers
a ghost call. The finest level returns immediately to preserve the James
boundary. Coarse grids also refresh after prolongation. There are 2,400
active ghost refreshes per 16³ field and 2,832 per 32³ field.

## Measurement and checks

The [sampling target](nodal_profile.cpp) is built separately on Linux.
It marks one exclusive region at a time and samples it with a monotonic
POSIX timer during the outer `advance` calls. The same executable also
records the two coarse wall clocks. The approach follows
[HPCToolkit's motivation for statistical sampling](https://cs.rice.edu/~johnmc/papers/hpctoolkit-nlplss-2008.pdf#page=2)
to avoid reading a clock for every short face solve. Here the region
identifies the caller as well as the operation. The scalar solver on
a DG trace is distinguished from the same routine inside an FV element. The [FV path](../include/nodal_stellar.hpp),
[DG traces](../include/nodal_gravity_predict.hpp) and [V-cycle](../src/gravity.cpp)
carry the region markers. Normal builds compile them out.

One warmup pair per case preceded four measured pairs on Sagan's CPU 11
(Ryzen 9 3900X, GCC 15.2 Release, four double lanes, FFTW 3.3.10). The
profiled and control binaries alternated which ran first.
The sample periods were 113, 157, 127 and 149 microseconds. All 44
measured pairs agreed on every non-timing control column at CSV precision.
No stage was retried or switched to a fallback.

Each region's estimated milliseconds equal its fraction of samples in
hydro or gravity times that phase's measured **control** duration for
the same pair. Initialization, equilibrium recovery and diagnostics are
excluded. This normalization removes the overall cost of instrumentation
from the time scale. It cannot remove uneven local perturbations. Timings
of small regions, particularly on the coarsest levels, are approximate.
An overrun is a timer expiration without a separate sample. Overruns
are counted and excluded from attribution.

| Workload | Samples | Overruns | Control ms | Profiled ms | Overhead | Surface share of hydro | Finest share of stencil |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | 217,825 | 0 | 6965.8 | 7309.3 | +4.9% | 74.3–74.7% | 94.3–94.4% |
| 16³ | 40,192 | 4 | 1318.4 | 1353.3 | +2.6% | 62.6–63.6% | 94.4–95.5% |

Counts sum over all four repeats. The ranges are observed minima and
maxima. The [raw pairs](results/nodal_gravity_profile_sagan.csv) include
the control and profiled clocks and sample counts. In the
[per-case estimates](results/nodal_gravity_profile_summary_sagan.csv),
`hydro_ms`, `gravity_ms`, `surface_ms` and `stencil_ms` are subtotals.
A blank level is absent from that hierarchy.

## Reproduce

Build in Release with James gravity and FFTW3. Select one available CPU
and leave its hardware sibling idle.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_JAMES=ON
cmake --build build --target nodal_star_multigrid_simd nodal_star_profile
ASTROTIGER_SURFACE=scalar ASTROTIGER_GRAVITY_SMOOTHER=scalar OMP_NUM_THREADS=1 \
    taskset -c 11 python3 benchmark/nodal_gravity_profile.py \
    build/nodal_star_multigrid_simd build/nodal_star_profile samples.csv > regions.csv
```
