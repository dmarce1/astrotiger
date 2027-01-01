# An adaptive BSk24 orbital encounter

**Status.** The 2 ms adaptive calculation remains unverified. The
results below are short tests and failure diagnostics. The recorder
reserves `bsk24_6_orbit_dg_amr` for a complete run. It can produce a
plain movie and a second edition with the actual equatorial mesh. The
[earlier first-order calculation and independent fixed-grid control](ADAPTIVE.md)
retain their own IDs, recordings and notes.

## Initial failures

The original adaptive recorder omitted the polynomial order when constructing
the grid. This selected the first-order cell-average scheme. On the original
16³ base with five refinements, box width 512 and CTT half-width 28, the peak
density fell to 78.86% of its starting value after 60 steps to t = 9.6 even
with regridding disabled. With eight mesh changes it reached 78.85%. Thus
the early decline does not require a transfer between meshes. That control
does not isolate the effects of numerical diffusion, initial data, spacetime
evolution or resolution.

There was also a reproducible failure on coarsening. With the density tagger
and solver at 873b5d56, the DG3 orbit on an 8³ base, one refinement, length
48, CTT 24, CFL 0.55 and output interval 0.24 failed at the first regrid
after step two. Keeping that mesh unchanged admitted twelve steps to t = 0.96.
The [solver regression](../../../docs/relativistic_amr.md) also reproduced
the failure with both orders on a 12³ base.

Averaging the densitized conserved variables and projecting the geometry
can place the parent below the minimum energy of cold BSk24 matter.
The grid now tests the actual restricted state and its conservative
constant fallback before it changes the mesh. If both fail, it retains the
fine block. An existing atmosphere reset is allowed on qualifying positive
low-density traces. Only accepted corrections enter the mass and energy
accounts. The cold-curve tolerance and atmosphere threshold are unchanged.

## Evolution and diagnostics

- The default recorder instantiates `Grid<3, valencia::Coupled, 3>` with
  hybrid BSk24, thermal index 1.75 and limiting enabled. Material and the
  first-order CCZ4 spacetime share synchronized adaptive steps. Hybrid here
  means a cold EOS plus thermal pressure. Troubled elements can use the
  local fluid subcell limiter. Polynomial order does not imply a measured
  third-order convergence rate in this binary.
- At the initial time each isolated star has nominal gravitational mass
  1.4 M☉. The coordinate separation is 20, with equal and opposite transverse
  momenta of magnitude 0.29. As in the earlier adaptive calculation, the
  octant CTT solution sets the initial metric. A density adjustment targets
  twice the isolated baryon mass, excluding the atmosphere, to relative
  tolerance 10⁻⁵. It stops before the evolution starts. The orbital run has
  no stationary reference subtraction.
- The cube spans 384 geometrized units (567.0 km). An 8³ base with four
  refinements gives a finest element width of 3 (4.43 km). Lobatto points
  within it are 2.21 km apart. A block contains 2³ elements. Every fourth
  step the densitized mass thresholds 10⁻⁵ and 5 × 10⁻⁶ request the finest
  level and the base level respectively. In between, the current level is
  requested. Balance and admissibility can retain extra elements.
- The four-level test uses the padded initial tag from the reproducer.
  The default initial tag instead tests the nearest point of each element
  box against both spheres, including tangencies, following
  [Arvo](https://edelkas.github.io/n/files/bib/arvo.pdf). Both seeds
  placed every material node at the finest level. A separate check of
  intersecting leaf boxes and 2,864 matching matter samples found no initial
  omission. The tighter seed started with 4,096 elements and did not change
  topology in the first 22 steps of the 0.96-cadence control. No geometric
  tags are applied after initialization.
- The integrated mass includes every nodal quadrature weight and all
  atmosphere cells. The reference is zero for the change in baryon mass
  plus integrated outward boundary flux minus signed mass corrections.
  For every regrid the recorder subtracts just the change in cumulative
  corrections from the raw mass jump. An independent check reconstructs
  the total number of element updates from these mesh changes. Signed
  energy corrections refer to the densitized Valencia energy variable τ.
- The reported constraints are quadrature-weighted RMS values in
  max(|x|, |y|, |z|) < 19, in code units. The reduction measure compares
  derivatives of lapse, shift, conformal factor and conformal metric with
  their evolved auxiliary variables. A small mass residual does not bound
  these errors.

[Dumbser et al.](https://arxiv.org/abs/1707.09910) treat first-order CCZ4
with discontinuous Galerkin methods. [Fambri et al.](https://arxiv.org/abs/1801.02839)
combine ADER-DG, AMR and subcell limiting on a prescribed spacetime.
[Dietrich et al.](https://arxiv.org/abs/1504.01266) distinguish refinement
and atmosphere errors in neutron-star mergers. These are methodological
precedents. None supplies an analytic trajectory for this calculation.

## Reproduction

Use the complete project with HPX configured for the host and the included
BSk24 table. The early four-level tests below used d88c4de2,
merged as 4a091822 with the same source tree. The original comparison
on MrCharlie used GCC 13 in Release mode, native host instructions,
`-fno-fast-math -ffp-contract=off` and one locality. The commands
below target the current source. They stop after the comparison by
default. A complete calculation and a review of its constraints and
matter evolution are prerequisites for making the two movies.
Use an allocated socket with 12 physical cores for the parallel runs.
The calling thread participates in the 12. There is no second worker pool.
Set `fixed` to the [extended control](ADAPTIVE.md#fixed-grid-control)
directory containing `orb` and `p.0`.

```bash
set -eu
export TMPDIR=/var/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
m="$PWD/benchmark/movie_review/stars"
work=$(mktemp -d /var/tmp/octoII_bsk24.XXXXXXXX)
cmake -S "$m" -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DBSK24_ORDER=3
cmake --build "$work/build" -j1 --target bsk24_orbit
dt=$(cd "$m" && python3 -B -c 'from stellar_units import cadence; print(cadence(2, 424))')
cd "$work"
mkdir reference match evolve
for case in reference match; do
    workers=12
    if test "$case" = reference; then workers=1; fi
    build/bsk24_orbit "$case/orbit" 8 4 384 28 1 4 \
        "$dt" .55 orbit --padded-seed --shift=driver --workers="$workers" >"$case/orbit.txt"
    python3 -B "$m/dg_history.py" "$case/orbit"
    if test "$case" = match; then
        for f in reference/orbit.*; do cmp "$f" "match/${f#*/}"; done
    fi
done
```

For a fresh integration use a new directory with the same binary
and choose the shift explicitly. Both modes use 1+log slicing.
`--shift=driver` evolves the shift and is the default.
`--shift=frozen` holds the initially zero shift fixed. The latter leaves
the lapse, metric and fluid dynamical. The setup record includes
the shift, initial CTT resolution, regrid period, CFL and seed choice.
Older histories remain readable, but a new movie requires this record.

```bash
build/bsk24_orbit evolve/orbit 8 4 384 28 424 4 "$dt" .55 orbit \
    --padded-seed --shift=driver --workers=12 >evolve/orbit.txt
python3 -B "$m/dg_history.py" evolve/orbit
```

After independent review of a completed run, make and check both cuts.

```bash
python3 -B "$m/dg_movie.py" evolve/orbit "$fixed" bundle --fps 18
python3 -B "$m/verify_dg.py" evolve/orbit "$fixed" bundle
```

For the first-order control configure a separate build with
`-DBSK24_ORDER=1`. The optional `--audit-restriction` applies only to that
control. It counts trial failures without changing the tagging criterion.
Use a single worker for the first-order control.

The step-zero record and 424 equally spaced subsequent samples have
t = j × dt. The interval is computed from the nominal solar mass parameter
and speed of light in the generated PhysicalConstants bindings. The archival
controls below use their original interval of 0.9576673857982599 code units
to reproduce the recorded steps. The new 2 ms target uses the full-precision
conversion throughout. Output intervals can contain several CFL steps. Each numbered file records the
element centers of the first positive-z layer. Its companion `.dg` file
has the same seven-double header, then 22 native doubles per element
(x, y, width, level, nine pairs of rest density and thermal pressure at
z = 0⁺, y varying fastest). The renderer uses piecewise bilinear color
sampling confined to the nine nodes within each face. No temporal
interpolation or adaptive reconstruction of a uniform run is involved.

The graph uses the average of all eight origin traces divided by the
largest nodal rest density over the full volume. The 56³ stretched-grid
curve instead uses the fixed control's nearest positive cell and its
own 3D peak at its actual saved times within the plot. Sampling, domain,
gauge parameters, physics discretization and resolution differ. The
overlay is a comparison of diagnostics and cannot measure convergence.

## Validation

After the coarsening fix at e7264028 (merged as 6b34306b), the one-level
binary test above passed six steps and
changed from 3,200 to 1,408 elements. Debug and Release produced identical
histories, centers and face files on Sagan. On MrCharlie the production
configuration matched its one-worker reference byte for byte across all
saved quantities during the first 11 steps, including the regrid at step
four from 11,264 to 4,096 elements. All 12 workers showed simultaneous CPU
progress. The raw mass change at that regrid was +3.12351 × 10⁻¹⁰ M☉,
of which +3.12276 × 10⁻¹⁰ M☉ came from atmosphere resets. The residual
was 7.58 × 10⁻¹⁴ M☉.

## Subsequent failure analysis

**Fluid recovery.** With the transfer fix in place, the default HLLEM run
reached step 1,082. The subsequent fluid update failed at one of the 27
nodes of an element. The weighted conserved mean also failed recovery in
that point's metric. All nodes were above the atmosphere cutoff. This is
a different operation from restriction to a coarser grid.

[Wu](https://arxiv.org/abs/1610.06274) shows why the admissible set varies
with the spatial metric. [Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645)
use an energy-only positivity correction for a different system of gas
dynamics equations. The [OctoII limiter](../../../docs/relativistic_amr.md)
at 4a8a1dae adds a last resort for this unmagnetized hybrid model.
After ordinary recovery and contraction both fail, it redistributes
available energy among nodes in one element at fixed nodal mass, momentum
and geometry. It must have enough energy to meet the local cold minima.
The subsequent atmosphere pass has a separate signed budget.

We replayed the uncorrected run with diagnostic instrumentation. All
97 frame pairs and their histories through output 96 matched exactly.
A private single-host diagnostic saved the ordered 3D leaf layout, full
nodal fields, limiter and interface flags, accumulated counters, timestep
and output phase. Restoring the state after step 1,076 reproduced the
state after 1,082 byte for byte and the same error on 1,083. The movie
files alone cannot do this. The diagnostic checkpoint follows the idea
of [saving the layout and time separately from the state arrays](https://amrex-codes.github.io/amrex/tutorials_html/MultiFab.html).

The corrected solver matched through 1,082, then first used redistribution
on 1,083. Both restart points produced identical full states after 1,083
and at output 99 (step 1,114). The 120 element corrections moved a total
of 2.05014 × 10⁻⁸ in integrated energy units. Maximum relative imbalance
within one element was 3.69 × 10⁻¹⁷. The sum of absolute integrated energy
imbalances was 1.78 × 10⁻²². Over outputs 96 to 99 the separately accounted
energy change from atmosphere and recovery was −4.24 × 10⁻⁸.

**Spacetime.** The same HLLEM trajectory continued to output 103 at
0.485849 ms. Four further output intervals involved 448 more energy
redistributions. Baryon balance still closed to 1.70 × 10⁻¹³ M☉ at
output 103. The Hamiltonian RMS was already 0.05132, about 56 times
its initial value. The reduction RMS had reached 0.06956.

A second replay from output 99 reproduced all four output pairs and the
same energy corrections. The lapse minimum fell from 0.672 to 9.58 × 10⁻¹⁰
before step 1,175. At that step the spatial metric failed the positive
definiteness check during projection. Its smallest eigenvalue was −0.133
and determinant −2.025. The point was in a finest-level element at
coordinate radius 22.85. Its neighborhood included a change of level
and was away from the physical boundary. This locates the failure without
isolating its cause. We kept the failed history separate from the films.


## How much of the error comes from changing the mesh?

The solver team's independent one-level orbit at the same finest spacing
isolates individual operations on a shorter trajectory. With the original
HLLEM flux, at step 212 the solver replaced all fields by their parent
average in 28 of 32 families of newly refined elements because the
interpolated fluid failed recovery. During that transfer alone the
reduction RMS increased from 0.003575 to 0.004463. A similar jump at step
236 accompanied 56 replacements in 64 families. These changes are distinct
from the earlier coarsening veto.

The solver's [matched comparison](../../../docs/relativistic_amr.md) used
the same initial data, CFL 0.55, 242 steps and five mesh changes through
t = 21.06868. A separate negative control that applied Rusanov dissipation
to all 11 primary metric and gauge fields increased the Hamiltonian,
momentum and reduction errors to 0.000768, 0.000529 and 0.00544.
Separating the spacetime trace at coarse–fine faces reduced
them but left the jumps during refinement. [An earlier DG neutron star
study](https://arxiv.org/pdf/1804.02003#page=8) also treats the geometry
and matter separately when limiting fluid states. That work uses a
generalized harmonic formulation. It does not establish stability for
the FO-CCZ4 equations here.

When a fluid polynomial fails on a child, the revised split first tries
the parent's mean densitized fluid in each child's own projected metric.
The entire family must pass the admissibility checks. The original
full-state fallback remains available. With just that change, step 212
retained the metric polynomial for all 28 affected families. The jump
in reduction RMS fell from 24.86% to 0.22%. At step 236 all 56 affected
families also retained the polynomial.

The combined test retained the geometry for all 84 of those families
and produced the lowest errors in this comparison. The mass residual
was −1.13 × 10⁻¹³ M☉. This comparison is a short regression test. A
one-level result does not establish long-time stability with four levels
of refinement.


## Four refinements with the revised transfer and face treatment

The first interval was repeated from the same initial data on MrCharlie
using one worker and then twelve. The two initial sheets matched the
earlier run. With the revised treatment the two worker counts agreed
byte for byte on both sets of sheets, the diagnostic histories and a
full 3D checkpoint after step 11. All twelve threads accumulated CPU
time in the same predictor sweep. The 11,264 elements became 4,096
in one regrid. The maximum remap residual was 9.34 × 10⁻¹⁴ M☉. The
new run continued from this exact twelve-worker checkpoint. It uses
neither the failed trajectory nor a reconstruction from its images.

The 12-worker continuation crossed the old failure time of 98.6988
at frame 104. At the last shared output, frame 103, the Hamiltonian RMS
was 0.003989 instead of 0.05132. The reduction RMS was 0.02735 instead of
0.06956. The minimum lapse was 0.66127. We used the same physical output
times because CFL step counts can differ across calculations.

| Output | Time (ms) | Steps | Peak / initial peak | Center / peak | Minimum lapse | Hamiltonian | Reduction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 1 | 1.04 × 10⁻⁷ | 0.61546 | 0.000911 | 0.000768 |
| 22 | 0.103774 | 242 | 0.8887 | 0.0161 | 0.65717 | 0.000411 | 0.003827 |
| 96 | 0.452830 | 1,056 | 0.4409 | 0.7843 | 0.66519 | 0.002644 | 0.021927 |
| 99 | 0.466981 | 1,089 | 0.4056 | 0.9115 | 0.66476 | 0.003137 | 0.023981 |
| 103 | 0.485849 | 1,133 | 0.4249 | 0.8971 | 0.66127 | 0.003989 | 0.027350 |
| 105 | 0.495283 | 1,155 | 0.4345 | 0.8760 | 0.66019 | 0.004523 | 0.029348 |

At output 105 the run had made 17 mesh changes and applied the limiter
to 3,146,992 of 8,089,760 element updates. There were 212 retries and no
energy redistributions. The largest baryon balance residual was
1.93 × 10⁻¹³ M☉. Signed corrections to mass were −1.95 × 10⁻⁵ M☉ and
the net outward mass was −7.07 × 10⁻⁸ M☉. The large loss of peak density
and growing spacetime errors limit the interpretation. In particular the
center can approach the peak as the peak falls.

## What fails later

With the evolving Γ-driver, the last accepted output of the four-level
continuation was frame 118 (about 0.557 ms). The Hamiltonian RMS was
about 0.0177, the momentum RMS 0.0192 and the reduction RMS 0.0687. The
minimum lapse had fallen to about 0.084. Baryon accounting still closed
to within 2.5 × 10⁻¹³ M☉. The subsequent update lost a positive definite
spatial metric. The small conservation residual alone would have missed
the failure.

An independent run with zero shift and later solver changes also lost
metric admissibility, in the volume update at step 1,217. A diagnostic
replay with additional metric guards passed this step and step 1,235.
At frame 105 the Hamiltonian RMS was 3.76, the momentum RMS 2.04 and
the minimum lapse 0.000145. Passing the algebraic test did not restore
a trustworthy evolution. Neither trajectory justifies a merger time.

## Separating initial and evolution errors

Initial data follow the construction of
[Clark and Laguna](https://arxiv.org/abs/1606.04881), with a numerical
Hamiltonian solve on a separate stretched grid. At the initial instant
the lapse gradient comes from two isolated profiles. The conformal
gradient comes from differentiating the four-point interpolation of
the Hamiltonian solution. The recorder compares these fields with
derivatives of degree-two element polynomials. This can give a nonzero
reduction error before the first update. The shift and conformal metric
gradient contributions to that error are initially zero.

These initial samples use the same binary, box width 384 and four
refinements. CTT gives the number of points per positive axis in the
initial Hamiltonian solve. The width in the second column is the finest
element width in code units. H and M are the Hamiltonian and momentum
constraint norms. A and P are the lapse and conformal gradient errors.

| Base and CTT | Width | H | M | A | P | Combined reduction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ and 28 | 3 | 9.11e-4 | 7.29e-5 | 6.02e-4 | 4.76e-4 | 7.68e-4 |
| 8³ and 56 | 3 | 8.61e-4 | 7.26e-5 | 6.02e-4 | 4.68e-4 | 7.62e-4 |
| 16³ and 28 | 1.5 | 6.69e-4 | 3.51e-5 | 1.65e-4 | 1.52e-4 | 2.24e-4 |

The change in element width has the larger effect on the initial
gradient discrepancy. All three calculations retune the baryon mass.
The mask selects nodes, and its quadrature volume changes from 51,848
to 50,869 when the element width changes. These measurements neither
determine a convergence order nor explain the subsequent growth.

On the 8³ base, the two shift choices produce identical initial sheets.
The first output at the archival cadence follows 11 steps and one mesh
change from 11,264 to 4,096 elements. The evolving and frozen shifts
give reduction RMS 0.00077679 and 0.00077913 respectively. These numbers
are from a short regression with solver inputs at 23437da3. They do
not select a stable long-time gauge.

There is a further difference from the stretched 56³ control.
[Its right-hand side](../mergers/mesh.hpp) uses κ₃ = 1 and replaces
κ₁ with κ₁/α in an orbit, following
[Alic et al., equation 27](https://arxiv.org/pdf/1307.7391#page=13).
The adaptive runs here use κ₃ = 0.5 and a constant κ₁ = 0.1/2.8.
The effective damping ακ₁ therefore decreases with the lapse. The
fixed-grid trajectory also uses a different spatial discretization,
so comparing the movies cannot isolate the effect of damping.

## Recorder checks

With the solver inputs at 23437da3, GCC 15 Release and Debug
(`-Og -g1`, assertions enabled) matched byte for byte for each shift
through the first output at the archival cadence. This covers the
history, center slices and face traces. With 94518b73 and the new time
conversion, each Release run had 73,728 element updates through the
first output. The driver limited 5,172 updates and the frozen shift
limited 5,156. The maximum absolute balance residual across these two
runs was 1.44 × 10⁻¹³ M☉ or less. These tests end at about 0.00472 ms.

The verification script checks truncated and misregistered face
records. The history reader checks the mesh inventory, regrid schedule
and cumulative element updates at each recorded time. Tests with a
duplicate setup, a changed regrid period, a missing transfer and an
incorrect update count all failed as expected. A two-frame history
cannot pass the movie duration check.
