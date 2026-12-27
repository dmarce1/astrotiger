# Crossing beams and the emitting sphere with P2 DG

This study pairs 42 new runs with the 42 matching
[first-order controls](volume_study.md#crossing-beams). Every row of the
[DG error table](volume_figures/p2/results.csv) has the same closure,
domain, grid, light speed, initial state and physical end time as its
[finite-volume counterpart](volume_results.csv).

| Problem | Full grid | N | End time | Reference for E |
|---|---|---|---:|---|
| Crossing beams | N × 4N × N | 8, 16, 24, 32, 48, 64 | 6 | Cell averages of the two ballistic rays |
| Emitting sphere | N³ | 4, 6, 8, 10, 12, 16, 20, 24 | 5 | Steady angle-integrated intensity at cell centers |

At the finest common resolutions P2 reduces the volume error in all
six comparisons. The fractional improvement is relative to first order.

| Test | Closure | First order | P2 DG | Improvement | P2 rate on last pair |
|---|---|---:|---:|---:|---:|
| Beams, N = 64 | M1 | 0.03310 | 0.03213 | 3.0% | 0.007 |
| Beams, N = 64 | M2 | 0.03588 | 0.01995 | 44.4% | 0.084 |
| Beams, N = 64 | M3 | 0.03588 | 0.01995 | 44.4% | 0.084 |
| Sphere, N = 24 | M1 | 0.02755 | 0.01090 | 60.4% | 2.326 |
| Sphere, N = 24 | M2 | 0.03117 | 0.01465 | 53.0% | 2.402 |
| Sphere, N = 24 | M3 | 0.03145 | 0.01983 | 37.0% | 1.589 |

![Mean absolute error against transport](volume_figures/p2/dg_convergence.png)

The error is the volume mean of |E − Eref|. Each reported rate uses the
preceding grid and the actual width ratio. The two analytic references
solve transport. A finite set of angular moments can differ from the
transport solution even on a very fine grid. The beam edges and the
emitting mask are discontinuous, so the polynomial degree alone does
not predict the measured order.

## Separating grid changes from closure differences

The [field comparisons](volume_figures/p2/refinement.csv) use full 3D
cell means. A grid change compares the N/2 solution with the average
of each group of eight children at N. A closure gap is the volume mean
of |Eᵢ − Eⱼ| at the same N. Neither difference is a bound on continuum
error. Both measures include any change in numerical limiting.

![Grid changes and closure gaps](volume_figures/p2/dg_refinement.png)

## Crossing beams

The [DG profiles](volume_figures/p2/beam_profiles.csv) and [finest FV profiles](volume_figures/p2/fv_beam_profiles.csv) average over
0.45 ≤ y, z ≤ 0.55, just downstream of the first crossing. This is a 3D
extension of the test in [Jiang, Stone & Davis](https://arxiv.org/pdf/1403.6126#page=10).
The incident light also has finite extent in z. In the ray solution
the mean energy vanishes between x = 0.4 and 0.6. Sampling partly
overlapping cells can contaminate that band on coarse meshes.

With P2 at N = 64 the M2 and M3 dark-band signal falls to 0.00514
from 0.05626 with first order, an elevenfold reduction. For M1 that
signal rises from 0.08910 to 0.13284. The M1 beams merge. Faint downstream structure remains visible
in the P2 M1 slice. The M1–M3 field gap of 0.02910 is over five times either change from
N = 32 to 64 (0.00522 for M1, 0.00473 for M3). The merger persists
with refinement. Over the last interval from N = 48 to 64 even the
higher moments improve by only 2.4% in volume error. The improved
separation after the first crossing is a local result.

![Beam profiles and energy between outgoing beams](volume_figures/p2/dg_beam_cut.png)

## Emitting sphere

The unit sphere starts in vacuum. Inside cells with center radius below
one the opacity is 8 and the equilibrium energy is one. The reference
uses [Murchikova et al., equations 29–30](https://arxiv.org/pdf/1701.07027#page=7).
Light can reach every detector by t = 5. The discrete moment solutions
may still be evolving. The [profile table](volume_figures/p2/sphere_profiles.csv)
uses a line along +x through y = z = h/2, the positive central z plane
of the movie.

The 20³ to 24³ decrease in error is substantial, but the sequence is
irregular. Between 16³ and 20³ both M1 and M3 errors rise. Relative
to the exact volume the emitting mask is too large by 20.25% at 12³,
4.45% at 16³, 5.42% at 20³ and 0.80% at 24³. Changes on doubling
from 12³ to 24³ are 0.03041, 0.02963 and 0.02503 for M1 through M3.
All exceed the largest closure gap at 24³ (0.01835 between M1 and M3).
The M2–M3 gap changes little between 20³ and 24³ (0.00796 to 0.00794).
These grids do not establish a limiting closure difference or asymptotic
rate. M1 has the smallest error here, which need not persist under further
refinement. In the 24³ slice M1 also shows more angular variation just
outside the source than M2 or M3. A single line cut does not capture
that variation.

![Energy and signed differences across the source](volume_figures/p2/dg_sphere_cut.png)

## Numerical method

The [first-order solver](volume_radiation.md#update-and-diagnostics)
uses forward Euler transport. For the sphere it follows this by a local
backward Euler source update. The [P2 solver](../include/volume_radiation_dg.hpp)
advances transport and the sphere source together in each explicit SSPRK3
stage. Both use global Lax–Friedrichs fluxes with the same optical-depth
correction on thick faces, subject to the donor realizability check.
The comparison changes space and time discretization together.

* Each cell stores ten total-degree Legendre coefficients per independent
  variable. Each face has 3 × 3 Gauss points. The six face centers form a
  volume rule exact through degree three, sufficient for a linear flux of
  a quadratic state multiplied by a linear basis derivative. Nonlinear
  flux integrals use the same quadrature approximation.
* Following the realizability approach of
  [Alldredge & Schneider](https://arxiv.org/abs/1501.03660) and
  [Chidyagwai et al.](https://arxiv.org/abs/1706.10174), a failed evaluation
  at the center or any face node triggers scaling of all nine nonconstant
  modes together. Halving is repeated as needed, with a final constant
  reconstruction. This preserves the mean. A non-realizable mean beyond
  roundoff is an error.
* The cube identity for P2 is mean = 0.4 × center + 0.1 × sum of six face
  means. This can be checked on the ten basis functions. For background on
  positive decompositions see [Cui et al.](https://epubs.siam.org/doi/10.1137/23M1549365).
  At unit light speed we enforce Δt (10/h + κ) ≤ 1. The step is h/15
  except for the N = 4 and 6 spheres, which use 4h/75. The last step is
  shortened as needed. Boundary fluxes and source terms enter the energy
  balance with stage weights 1/6, 1/6 and 2/3.
* The symmetric apertures and periodic transverse directions permit
  reflection reduction in x and z. The sphere uses octant symmetry.
  Reflection reverses odd normal moment components and output covers
  every cell in the full domain. These runs require even N and the
  default problem mode.
* For the beams, M2 and M3 both determine the two incident directions
  exactly. Each DG run advances the two intensities in that invariant
  subspace and reconstructs the requested moments. The identical M2 and
  M3 energies are expected by construction. This test does not exercise
  two independent nonlinear inversions. M1 uses its own closure. For the
  sphere the higher ranks use full angular inversions.

## Reproduce

Use a CPU build of AstroTiger. The run script takes an HPX thread count
within an assigned process mask. Run in a fresh directory tree for each
binary. Analysis uses the [original study dependencies](volume_study.md#reproducing-the-runs).
For a single run use, for example,

```sh
./build/astrotiger --run.problem=emitting_sphere_3d_m3 --grid.cellsPerAxis=24 --grid.order=3
```

To compare the entire set with an existing first-order data directory
`fv`, including final volumes, run records and movie slices, use

```sh
python3 benchmark/volume_dg_study.py run build/astrotiger dg --threads 8
python3 benchmark/volume_dg_study.py measure dg measured --exe build/astrotiger --pack-movies
python3 benchmark/volume_dg_plots.py dg measured/results.csv measured/refinement.csv fv plots --sphere-cut
python3 benchmark/volume_dg_movies.py fv measured crossing_beams_3d plots/crossing_beams_p2.mp4 --width 64
python3 benchmark/volume_dg_movies.py fv measured emitting_sphere_3d plots/emitting_sphere_p2.mp4 --width 24
```

New controls require matching `--fv-results` and `--fv-refinement` tables.
For a distributed campaign split the plan with `--select`, `--beams` and
`--sphere` into disjoint runs. Analysis reports skipped incomplete triples.
A complete study contains 42 scalar rows and 14 refinement rows.

The comparison movies show cell means in the first z plane above the
midplane. Each movie shares one square-root color scale across all six
panels and times. The first-order output intervals are 24 steps for the
beams and two for the sphere. The respective DG intervals are 96 and
eight. A duplicate floating-point endpoint is collapsed. No frames are
interpolated. The true final slice is checked against the full volume.

## Run provenance

The DG campaign used the solver changes in `39a6096` on `ebdbb6d`,
integrated locally as `1f12c5b`. Queen Bee used the Release CPU build,
GCC 13.2, James enabled, MMS and Helmholtz disabled. The M2 and M3
angular rules used 64 polar nodes and 128 azimuths. Each job ran on one
HPX locality. Job 1292194 produced the smallest grid of each series with
eight HPX threads. Arrays 1292195 and 1292196 used 64 and 24 threads
respectively. Every grid ran to its specified end time. The largest
reported normalized energy residual was 4.11 × 10⁻¹⁴. The profiles,
movie slices and scalar errors use the same finest runs.

| Binary | SHA-256 |
|---|---|
| First-order controls | `7dc1b2961093a181a3208299f395ce53e27e3dfab85596b4e14c23c7b8a647d8` |
| P2 DG and SSPRK3 | `095a019c840bf3cb0ea5c44bb0ea6c75c16af98c7bfa0af7d09d316784223c0f` |

## Extending the emitting sphere to 64³

For the higher-resolution P2 study, start with the same executable and
the existing sphere run directories (4³ through 24³). The original
default run plan is unchanged. To add the nine fine runs and compare
all eleven widths, use

```sh
python3 benchmark/volume_dg_study.py run build/astrotiger dg --threads 64 --sphere-only --sphere 32 48 64
python3 benchmark/volume_dg_study.py measure dg extended --exe build/astrotiger --sphere-only --require-complete --pack-movies
python3 benchmark/volume_dg_sphere_plots.py extended plots
python3 benchmark/volume_dg_sphere_movies.py extended plots/sphere_energy.mp4 --poster plots/sphere_energy.png
python3 benchmark/volume_dg_sphere_movies.py extended plots/sphere_gaps.mp4 --gaps --poster plots/sphere_gaps.png
```

Use an assigned thread count and optionally split the launch into
disjoint jobs by width and by `--select` as above. The measurement step
requires the complete older fields to compute 16³ → 32³ and 24³ → 48³
by conservative restriction. The 32³ → 64³ comparison uses two new grids.
The change between 48³ and 64³ in the scalar error gives a rate against
the reference. Those two grids do not give a 2:1 field comparison.

* The 32³, 48³ and 64³ runs take 600, 900 and 1200 steps respectively.
  The movie cadence is 10, 15 and 20 steps respectively. This gives
  61 common times from 0 to 5 at intervals of 1/12. The original 24³
  movie has a different cadence. Each new row shows the central plane
  just above z = 0, hence z = 2/N. Gaps are computed between closures
  within each row. One color scale covers all panels and times for each
  movie.
* The profiles include both the near-axis line and x = y = z, as in the
  diagonal comparison by [Radice et al., §4.5 and Fig. 6](https://iris.unitn.it/retrieve/e3835199-d5e7-72ef-e053-3705fe0ad821/stac589.pdf#page=10).
  We retain the original κ = 8 and t = 5. Each cell is compared to the
  same steady transport reference used for the volume errors. The cuts
  sample different radii and help identify directional errors.
* The optical depth of one emitting cell is κh = 32/N. At N ≥ 32 this
  is at most one, so the thick-face correction is inactive. The emitting
  mask still changes with resolution. Only P2 is extended beyond 24³.
