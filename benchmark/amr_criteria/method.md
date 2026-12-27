# Comparing DG indicators for adaptive mesh refinement

The four policies use the same Euler solver, two monitored fields (density
and total energy), dyadic patch builder, cell transfer, timestep rule and
refinement limits. Each policy takes the larger of its two field scores.
The scalar threshold has different units and meaning for each policy. Sweep
each independently before comparing memory or error.

## Indicators

* **Jump** calls [the production hydro adapter](../../src/amr_hydro.cpp)
  directly. Each face pair contributes `abs(left-right)/max(left,right)`
  from cell means to both cells. Its default threshold is 0.08.
* **Guillet** uses the directional derivative integrals of
  [Guillet et al., §4.4, Eq. 57](https://arxiv.org/pdf/1806.02343#page=12)
  on the 2D reference square. With unnormalized Legendre coefficients
  `a[i,j]`, the x score is
  `8*(a[1,0]^2 + 39*a[2,0]^2 + a[1,1]^2/3)`. Exchange x and y for
  the other direction and take the larger score. The 39 comprises 3
  from the first derivative and 36 from the second. The score retains
  its physical amplitude dependence. The input threshold is the split
  threshold, twice the paper's nominal smoothness parameter.
* **Persson** uses the square root of
  [Persson and Peraire, Eq. 7](https://persson.berkeley.edu/pub/persson06shock.pdf#page=4).
  The degree-two power is
  `Q = (a[2,0]^2 + a[0,2]^2)/5 + a[1,1]^2/9`.
  The score is `sqrt(Q / (a[0,0]^2 + (a[1,0]^2 + a[0,1]^2)/3 + Q))`.
  This measures the resolved quadratic content relative to the field.
  The original paper used the sensor for viscosity. [SpECTRE](https://spectre-code.org/classamr_1_1Criteria_1_1Persson.html)
  implements a related mesh criterion.
* **Combined** adapts [Basile et al., §4.1, Eqs. 29 and 32–35](https://doi.org/10.1016/j.compfluid.2021.105245).
  Calculate `sqrt(Q)` and the RMS of half the jump of polynomial traces
  over the cell boundary. Normalize each separately to [0,1] using its
  extrema over all leaves, then add. A range no larger than 1e-14 in
  these dimensionless problems contributes zero. Integrate traces by
  Legendre orthogonality, restricting a coarse trace to each fine half
  and weighting by face length. We use the same two scalar fields as
  the other criteria in place of the paper's momentum vector. This is
  a comparison of indicators in AstroTiger's h-adaptation machinery.

All policies split above or at threshold and keep the parent split at
half threshold (one quarter for Guillet's squared score). This uses
AstroTiger's leaf-to-parent tags and patch buffering throughout. The
Guillet paper also describes an alternative coarsening decision on a
projected parent. No geometry-specific forced refinement is used.
The three experimental policies are local to this benchmark.

## Two exact solutions

Run the serial, synchronized 2D DG3 hydro solver on a periodic unit square
with HLLC, third-order Runge–Kutta, gamma 5/3, the usual limiter, and a
24 × 24 base grid with two-cell tiles. Two additional levels allow up to 96 × 96 resolution.
All methods take the same base projection, then initially adapt up to twice.
Run the indicator again every four accepted synchronized steps, including
the final one if it falls on the interval. This measures the full effect
of each policy, including delayed detection and remapping.

* **Pulse** transports two smooth periodic density peaks at constant
  velocity (1, 0.5) and pressure 1 to time 0.04. The exact profile is
  the initial profile translated by (0.04, 0.02). See `pulse` in
  [run.cpp](run.cpp). The construction extends the project's
  [oblique contact test](../../tests/test_amr_hydro.cpp).
* **Sod** starts from the project's two planar discontinuities at x = 0.25
  and 0.75. At time 0.03 their fans are still separate. Reflect x about
  0.5 to evaluate the [exact Riemann solution](../../include/sod_shock_tube.hpp)
  on both halves. Purely cell-local indicators see piecewise constants
  initially. Their first opportunity to react to the waves is step four.

Score density by the integral of absolute error on a common physical grid
of midpoint samples, evaluating the full DG polynomials on each leaf.
The reported results use scale 2, or 768 × 768 samples for Pulse and
12288 × 384 for Sod to resolve the shock and contact. A second dataset
uses scale 1, halving each dimension for a sampling sensitivity check.

## Cost and comparison

Each process measures the increase in peak live C++ heap from just before
mesh construction through final regridding. The meter sums allocator usable
sizes on global new/delete, including arrays and aligned variants. The peak
includes solver stages, patch geometry, tagging scratch, old and new data
during regrids and allocator size-class rounding. It excludes the executable,
stack, untracked C or library allocations, free pages retained by the allocator
and error evaluation. Linux process peak RSS in KiB is a separate diagnostic,
including startup and retained pages. The meter also checks that measured
bytes cover at least five DG state arrays per peak leaf (1200 bytes per cell).
Runs reject any nonfinite integral or absolute drift over 1e-10 in mass,
either momentum component or energy.

For each fixed memory cap, select the smallest measured error among runs
at or below the cap. For each error tolerance, select the smallest measured
peak among runs meeting it. Ties favor lower consumption of the constrained
quantity. A missing match means the sampled settings did not reach the target.
A discrete set of AMR layouts can leave unused budget. There is no interpolation.

## Reproduce from the repository root

Use a fresh build directory. The optional registration file adds the
benchmark after the main project sets up its dependencies (CMake 3.19+).
The commands below use the full production library. For the measurements
we compiled only its 2D RK hydro explicit instantiation from the same
source in the build directory. No other instantiations enter these runs.
The run used local commit `3533d68` on a Ryzen 9 3900X with GCC 15.2,
HPX and jemalloc. The archived harness makes the conversion of the
flattened cell index to int explicit after a compiler warning in the
measured build. That spelling change was not recompiled. The largest
possible index in these runs is 9215.

```sh
d=benchmark/amr_criteria
cmake -S . -B build_criteria -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG" -DBUILD_TESTING=OFF \
  -DASTROTIGER_BUILD_MMS=OFF -DASTROTIGER_JAMES=OFF \
  -DCMAKE_PROJECT_INCLUDE="$PWD/$d/register.cmake"
cmake --build build_criteria --target amr_criteria -j1
export APEX_DISABLE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$d/sweep.py" build_criteria/amr_criteria build_criteria/results.csv --scale 2
python3 "$d/compare.py" build_criteria/results.csv
python3 "$d/sweep.py" build_criteria/amr_criteria build_criteria/coarse_samples.csv --scale 1
python3 "$d/verify.py" build_criteria
```

Run in the allocated CPU slot. The binary uses a single thread without
starting the distributed runtime. The sweep resumes by skipping keys
already present in its output, so choose a fresh output path whenever
the binary, machine, allocator or inputs change. Calling the executable
without arguments checks the modal formulas by independent quadrature,
tests both sides of each trace and their tangential restrictions, and
checks the constant and initial aligned-discontinuity decisions.

The CSV `cells` column is the maximum active cell count. `initial_cells`
follows initial adaptation. `changes` includes the initial changes.
The reported thresholds are the actual inputs. The original sweep
used seven per method per problem, then added five around changes in
the response, with all outcomes retained. The best measured point is
an empirical bound for this sweep. No threshold is claimed optimal on
other problems.
