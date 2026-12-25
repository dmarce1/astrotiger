# SIMD treatment of the stellar free surface

On Sagan the ten 8³ DG cases had a **2.07× surface speedup** and a
**1.24× speedup for the full advance**. The 16³ rotating-star check
gave **2.15×** and **1.28×** respectively. Both modes used four-lane
SIMD for interior DG elements and the finest gravity smoother.
The scalar control uses the original surface path, including its handling
of empty cells. The comparison includes the benefit of skipping lines
and cells with no work.

## Timings

The 8³ suite sums ten evolutions of 0.1 dynamical times per repeat.
It covers LLF and HLLC for hydrostatic equilibrium, a radial kick,
translation, supplied rotation and recovered rotation. Each suite has
440 Euler stages with 16³ gravity cells. The 16³ check is one HLLC step
with recovered rotation, 0.01 dynamical times and ten stages with
32³ gravity cells.

Times are median wall milliseconds over six paired repeats. Speedups
are medians of the six scalar/SIMD ratios. The range is the smallest
and largest observed ratio. Each column is summarized independently.

| DG workload | Region | Scalar surface (ms) | SIMD surface (ms) | Speedup | Range |
| --- | --- | ---: | ---: | ---: | ---: |
| 8³ suite | Surface | 1,992.4 | 957.7 | 2.07× | 2.03–2.11× |
| 8³ suite | Hydro | 2,650.7 | 1,611.5 | 1.64× | 1.60–1.67× |
| 8³ suite | Gravity | 2,741.9 | 2,745.6 | 1.00× | 0.99–1.02× |
| 8³ suite | Full advance | 5,392.6 | 4,355.3 | 1.24× | 1.22–1.26× |
| 16³ check | Surface | 422.7 | 196.4 | 2.15× | 2.07–2.19× |
| 16³ check | Hydro | 663.1 | 438.0 | 1.51× | 1.46–1.53× |
| 16³ check | Gravity | 355.8 | 356.3 | 0.99× | 0.97–1.01× |
| 16³ check | Full advance | 1,018.2 | 794.8 | 1.28× | 1.24–1.30× |

Surface work is included in hydro. Its share fell from 75.1% to
59.3% of hydro time on the 8³ suite and from 63.8% to 44.7%
on the 16³ check. Hydro plus gravity gives the full advance. With SIMD
surfaces, gravity accounted for 62.9% of the 8³ advance and 45.0% of
the 16³ advance.

The rotating cases benefited most. The four 8³ rotating runs saw
1.27–1.35× speedups in the full advance. The other six cases saw
1.14–1.17× speedups.
The [per-case summary](results/nodal_gravity_surface_summary_sagan.csv)
and [raw pairs](results/nodal_gravity_surface_sagan.csv) include timing
and speedup data for each flux and initial state.

## What runs in SIMD

* The [FV predictor](../include/nodal_surface_predict.hpp) compacts
  four-node lines of the same axis within one element. Either endpoint
  can receive gas from a neighbor, even in an initially empty element.
  Only valid lanes scatter from the final partial pack. A completely
  inactive vacuum element clears its predicted densities and heat
  reserves before returning.
* The [face kernels](../include/nodal_surface_flux.hpp) apply hydrostatic
  and rotating lifts, HLLC and LLF, one-sided rarefaction fans, shock masks
  and exact power-of-two rescaling of subnormal densities. Mixed packs
  mask out dry denominators. Both sides of the reference subtraction use
  the live shock decision and scatter energy at the live potential.
  [Packed DG traces](../include/nodal_gravity_predict.hpp) use the same
  oriented HLLC flux as the neighboring FV lines.
* The [transport kernels](../include/nodal_surface_transport.hpp) compute
  donor capacity and packet debits and credits on packed wet links.
  Local arrays hold one mass and one thermal energy per node of the
  current element. No additional mesh-sized field is allocated.
* The solver preserves scalar order for first moments, overlapping
  packet writes, boundary impulse and torque, outflow accounting and
  heat redistribution. A short DG tail uses a single lane. Fully wet
  DG elements at an open box boundary retain their scalar treatment.

[Kronbichler and Kormann, p. 18](https://arxiv.org/pdf/1711.03590#page=18)
organize SIMD batches across several faces. The [deal.II matrix-free
implementation](https://dealii.org/9.1.1/doxygen/deal.II/group__matrixfree.html)
groups faces with compatible orientation. Here the FV lanes run
through parallel lines of one element so that each lane can carry its
own interface flux to the next subcell. The [earlier profile](nodal_gravity_profile.md)
shows the original costs.

## Checks

The 60 Release tests passed, as did the six standalone tests for
positive heat, neighbor exchange, angular momentum, motion, momentum
and mass transport. The [stellar regression](check_recovery.cpp) also
passed with two double lanes, and under AddressSanitizer and
UndefinedBehaviorSanitizer with leak detection disabled. The 14 gravity
and transfer tests passed under the same sanitizers. A separate build
without FFTW passed nine gravity tests.

The regressions cover mixed wet and dry lanes, vacuum-fan branches,
subnormal states, shared shock decisions, a single incoming trace
followed by an empty stage, translated rotation, open-boundary losses
and full-step comparisons. The recovered discrete equilibrium retained
bitwise zero residual. The normal executables reproduced all eleven
previous cases at the recorded precision. Every timed pair also agreed
in every non-timing final output column except the surface width and
pack count. No run used a retry or reference fallback.

Peak relative mass and total-energy balance errors across the 8³ cases
were 8.04 × 10⁻¹⁷ and 3.32 × 10⁻¹⁵. The 16³ check gave 1.61 × 10⁻¹⁸
and 4.12 × 10⁻¹⁷. These short cases test numerical agreement and
performance on the stated grids.

## Reproduce

These measurements used the `gravity` worktree based on `499aadd`, GCC
15.2, Release, `-O3 -march=native`, FFTW 3.3.10 and one hardware thread
on a Ryzen 9 3900X. The stellar driver uses `-ffp-contract=off`.
CPU 11 was pinned and sibling CPU 23 reserved. Choose a corresponding
available core on another machine.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_JAMES=ON
cmake --build build --target nodal_star_surface
OMP_NUM_THREADS=1 taskset -c 11 python3 benchmark/nodal_gravity_surface.py \
    build/nodal_star_surface surface.csv --repeats 6 > surface_summary.csv
```

The [script](nodal_gravity_surface.py) sets
`ASTROTIGER_GRAVITY_SMOOTHER=simd` and alternates
`ASTROTIGER_SURFACE=scalar` and `simd` in one binary. It discards one
warmup per case and mode. The `surface_packs` column counts active FV
line groups, including partial groups. Each SIMD repeat processed
593,280 such groups for the 8³ suite and 64,320 for the 16³ check.
The existing `surface` column counts gas-bearing FV elements.

Only the benchmark target clocks surface work. It times the FV
predictor from the end of classification through local repairs, any
DG elements with open exterior boundaries, trace fluxes in the packed
DG predictor, surface capacities and packet transfers.
These timings include packing and unpacking. The hydro and advance clocks
include the cost of the inner timers in both modes. The timed advance
excludes initialization, equilibrium recovery, diagnostics and output.
Use `run.simdSurface = false` in the C++ SIMD solver for the scalar
control, or set `ASTROTIGER_SURFACE=scalar` with the normal
`nodal_star_multigrid_simd` benchmark.
