# Binary puncture movies

This is a single-process, vacuum movie experiment using OctoII's
`fo_ccz4::rhs`, `project` and `constraints`. It does not change the production
problem registry or the single-puncture solver. There is no prescribed orbit,
substitution of an analytic exterior during evolution, or inferred refinement.
The result is a demonstration. The finite box, coarse outer zone and coordinate
gauge limit its use for quantitative waveform or final-mass estimates.

## Physics and coordinates

* In the head-on case, start from time-symmetric Brill–Lindquist data at
  x = ±0.5 with bare masses 0.5. Total ADM mass M = 1. The scale and
  separation follow [Dumbser et al., IV.F](https://arxiv.org/pdf/1707.09910#page=21)
  after changing the mass unit. We use the initial lapse W = ψ⁻², so the
  coordinate time of this run is not their benchmark.
* The orbital binary uses the equal-mass, nonspinning
  [QC-0 parameters, Table 1](https://arxiv.org/pdf/gr-qc/0601026#page=3).
  Positions are (±1.17,0,0), bare masses 0.453, momenta (0,±0.333,0).
  Total linear momentum is zero, angular momentum is 2 × 1.17 × 0.333.
  These are **code units**. The orbit covers a short final plunge.
* [Brandt and Brügmann](https://arxiv.org/abs/gr-qc/9703066) give the puncture
  split ψ = 1 + Σ mᵢ/(2rᵢ) + u. We solve Δu = −Â²/(8ψ⁷) on a reflection
  octant with the Bowen–York momentum tensor, shared face fluxes and a
  monopole Robin outer boundary. The initial conformal A is ψ⁻⁶ Â.
  A separate pass over the frozen iterate checks residual and update norms.
  The logged ADM value integrates the source only over the finite box.
* The driver advances the 25 primary fields, including the lapse α and W.
  At each stage the physical first and second derivatives give the auxiliary
  fields and gradients for the repository's Einstein operator. This is a
  second-order-in-space reduction. It does not evolve the full 58 fields
  independently. See [Cao et al.](https://arxiv.org/pdf/0812.0641)
  for W, [Alic et al., III.B](https://arxiv.org/pdf/1106.2254#page=7)
  for the head-on κ₁ = 0.1, κ₂ = 0, κ₃ = 0.5, and
  [Radia et al.](https://arxiv.org/abs/2112.10567) for numerical practice.
  The orbital run uses κ₁ = 0.1/α, κ₂ = 0, κ₃ = 1 so that the damping
  stays active even at small lapse
  ([Alic et al., Eq. 27](https://arxiv.org/pdf/1307.7391#page=13)).
  The gauge is advected 1+log with a live Gamma driver, f = 3/4, η = 1.
  Both punctures follow dX/dt = −β(X) with cubic interpolation, evolving
  one and recovering the other by exact half-turn symmetry.
* The map in each direction is x = hq + (L−nh)(q/n)⁹. Centers use
  q = i+½, faces q = i. Metric components stay Cartesian. The midplanes
  reflect polar vectors and rank-two tensors. The orbit needs both signs of
  x, half-turn symmetry in the xy plane and reflection across z = 0.
  Exterior ghost cells hold initial values from the nearest boundary cell.
  This boundary prescription is intended for short, central evolutions.
  There is no excision or positivity repair. Nonpositive lapse or W stops
  the calculation. Use fourth-order centered differences, fourth-order
  biased advection, sixth-order Kreiss–Oliger dissipation (0.32), and
  SSPRK3. The last two log columns are unweighted sample RMS values for
  the Hamiltonian and momentum constraint on 1.5 ≤ r ≤ 3.

## What the outlines and trace mean

The equatorial plane uses even reflection and cubic interpolation of the
first two positive z samples. The main panel displays the lapse. The inset
uses the trace K of the extrinsic curvature. Both cuts use the same data,
color scales, pixel locations, timestamps and frame count. Every line in
the mesh cut is a face of the actual fixed, stretched grid.

`horizon.py` expands a star-shaped surface about a chosen center in real
spherical harmonics, using [Lin and Novak, equations 26–29](https://arxiv.org/pdf/gr-qc/0702038#page=5).
For tangent vectors Xₐ and induced metric q, the outgoing expansion is
Θ₊ = −qᵃᵇ [s · ∇ₐXᵦ + K(Xₐ,Xᵦ)], with outward unit normal s and
Kᵢⱼ = −£ₙγᵢⱼ/2. We reconstruct the physical
geometry from the three-dimensional fields. Reflection and half-turn
symmetries restrict the modes of the orbital common surface. The head-on
solve uses axial modes with additional azimuths in its error check.
We seed an enclosing surface late and follow it backwards, then follow
individual horizons forward. The tests require positive radius,
containment, a small spectral step, agreement of two area quadratures
within 0.2% and a maximum |Θ₊| × √(area/4π) ≤ 0.02 on both angular grids.
A blank frame has no accepted surface. Neither the absence of a root nor
the first successful solve proves an exact formation time. The contours
are marginally outer trapped surfaces on the numerical time slices.

`weyl.py` estimates a local complex Ψ₄ on the positive z axis using the
physical ADM metric and extrinsic curvature on a 6³ stencil. It uses the
vacuum electric and magnetic parts of the Weyl tensor in the constraint
satisfying limit, with the x axis setting the polarization direction
([Radia et al., Appendix A](https://arxiv.org/pdf/2112.10567)).
For total mass 1 at rest and x = ±d the exact initial value is real,
−3d² / [2(√(r²+d²)+½)⁵]. Nonzero initial curvature illustrates the
near-field contribution. This single finite-radius measurement includes
gauge, initial-data and discretization effects. It cannot measure
asymptotic gravitational-wave energy.

## Reproduce from the repository root

Use a coordinated CPU reservation. Choose a fresh scratch directory. Dependencies
are a C++20 compiler, Python 3.10+, NumPy, Pillow with DejaVu Sans, FFmpeg
with libx264 and FFprobe. With OpenMP, only independent cell loops
are parallel and all diagnostics remain serial. The commands below use
one worker. On three reserved cores set OMP_NUM_THREADS to 3 and set
OMP_PLACES and OMP_PROC_BIND to the reserved physical cores. Set an appropriate temporary directory on the
build host. On Sagan both scratch and TMPDIR for builds must be under
`/var/tmp`. There are no network, MPI or GPU calls in these programs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR=/var/tmp
m=benchmark/movie_review/mergers
work=$(mktemp -d "$TMPDIR/octoII_movies.XXXXXXXX")
mkdir "$work/head" "$work/orbit"
g++ -flto=1 -fopenmp -std=c++20 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off \
    -Iinclude -Isrc src/fo_ccz4.cpp "$m/evolve.cpp" -o "$work/evolve"
python3 "$m/check.py"
"$work/evolve" "$work/head/s" 36 .0375 16 .5 .5 0 700 5 .32
"$work/evolve" "$work/orbit/s" 64 .04375 38 1.17 .453 .333 1440 10 .35
for name in head orbit
do
    if [ "$name" = head ]; then
        degree=16
    else
        degree=12
    fi
    python3 "$m/measure.py" "$work/$name" --degree "$degree" --order 6
    python3 "$m/audit.py" "$work/$name"
    python3 "$m/render.py" "$work/$name" "$work"
done
python3 benchmark/movie_review/build.py "$work/octoII-movies.html" "$work/movies" --mesh "$work/mesh"
```

Arguments after the output prefix are half the full cell count per axis,
central spacing, outer half-width, half separation, bare mass per hole,
positive x hole's y momentum, steps, output interval and Δt/h. The two
runs require roughly 5 GB of snapshot space combined. Each native-endian
file contains seven float64 header values (n, minimum i, h, L, t, X, Y),
then one block of float32 data in (k, j, i, field) order. Field order is
W, K, six conformal metric components, six trace-free conformal extrinsic
curvature components, and α. Tensor order is xx, xy, xz, yy, yz, zz.
Times must increase. Choose a cadence dividing the final step for uniform
playback. Keep each sequence in its own fresh directory.

`check.py` tests the flat limit, both propagation directions of a weak
plane wave, the two-puncture initial Weyl value, a Schwarzschild throat,
and common-horizon positive and negative controls. The near-critical
test uses bare masses 1, d = 1.532 and the published area 196.4163
([Brill–Lindquist comparison, Table 3](https://arxiv.org/pdf/2404.16511#page=14)).
`audit.py` checks late common surfaces with a larger seed and higher
harmonic degree, plus the head-on initial curvature or sense of orbit.
The standalone HTML command is a two-film preview. Pass the generated
movie and mesh directories to the standard review build for the full list.

## Head-on verification

At h = 0.0375 and Δt = 0.012, we sampled every 0.06 through t = 8.4.
Degree 16 with six-point interpolation accepted 31 pairs of individual
surfaces and 110 common surfaces. The first accepted common surface was
at t = 1.86. The degree-12 finder first passed at 1.92. An independent
degree-20 search recovered the surface at 1.86 and found no root at 1.80.
The largest scaled expansion for the displayed common surfaces was
0.00872. The late area at 8.4 was 50.3201 against the mass-one
Schwarzschild value 16π ≈ 50.2655. The small overshoot is a numerical
limitation. The area alone cannot resolve the radiated energy.

A coarser h = 0.05 pilot gave common areas 48.55 and 50.59 at t = 2.4
and 7.2, versus 48.56 and 50.27 on the display grid. That pilot predates a
correction to the mixed-derivative exterior symmetry ghosts. A matched
fine-grid repeat changed the final tracked x by 3.4 × 10⁻¹¹. These comparisons measure
sensitivity to the grid and boundary treatment. At z ≈ 1.496 the
initial Re Ψ₄ was −0.00979266 versus the analytic −0.00970023.

## Orbital verification

The first orbital attempt used n = 40, h = 0.0625 with the head-on
damping parameters. Its common surface passed the expansion test at late
times but grew to area 76.16 by t = 24. The initial mass estimate was
1.0089. We rejected this sequence. The display and audit code now check
for three consecutive detections and flag any common area exceeding
16π times the squared starting mass by more than 1%. This is a movie
quality check against the Schwarzschild scale. There are
[known limitations to applying such a bound to arbitrary apparent
horizons](https://arxiv.org/abs/gr-qc/0408066). The mass is estimated
independently from the initial W and A data using the same finite domain.

The published orbit uses n = 64, h = 0.04375, κ₃ = 1 and lapse-adjusted
damping. The initial discrete elliptic residual was 3.99 × 10⁻⁹ or less.
The two mass estimates, 1.00818605494 from the solver and 1.00818605496
from the saved fields, agree to the precision relevant here. The adjusted
run has smaller late constraint norms. Both spacing and damping changed,
so this comparison does not isolate the effect of either change.

Sampling every 0.153125 up to t = 22.05 yielded 127 individual pairs and
18 common surfaces, with no gaps. The first accepted common surface in
this cut is at t = 19.446875, after 0.556 turns in coordinates. The largest
scaled expansion on a displayed common surface is 0.01604. Increasing
the degree from 12 to 14 and starting outside the candidate gave areas
42.32966 and 43.66123 versus 42.32951 and 43.66124 in the movie at frame
indices 133 and 144. This short sequence ends while the area is changing.
It describes a late inspiral and plunge. It does not establish a settled
Kerr remnant or a converged merger time.

The short three-step orbital control on a 40³ full grid (h = 0.12, L = 32,
CFL = 0.35) was byte identical on one and three physical cores. A five-step
head-on snapshot also matched the earlier serial driver exactly. Both films
and their mesh editions were fully decoded. The combined private review
page includes playback position preservation, two charts and persistent
review notes tested in an offline browser profile.

## Production QC-0 companion

For the separate N64 film, start with the saved 58-field
[binary_inspiral](../../binary_inspiral.md) run. Set `run` to the directory
holding `64.csv` and `snap/s.0` through `snap/s.1536` in increments of 32.
Use a separate output directory. The source run remains read-only.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 benchmark/movie_review/mergers/production.py "$run" "$out"
```

The script checks the 49 snapshot headers against the trajectory before
applying the same six-point interpolation, degree-12 horizon finder and
degree-14 cross-check as the original QC-0 cut. It requires nine consecutive
common detections at t = 19.60 through 23.52 and compares the endpoint
areas with the production study. The unresolved common surface at 19.11
does not exclude one already being present. The original first detected
one at 19.446875 with more frequent sampling. The difference cannot
establish a shift in merger time.

Place the new `black_hole_orbit_n64` files in the same movies and mesh
directories as `black_hole_orbit` when assembling the full form.
Both use the same crop and lapse scale. The smaller K map and the
curvature graph are scaled to each run. No intermediate frames are
generated. The original samples every 0.153125 code units at 10 fps and
production samples every 0.49 at 25/8 fps. Multiplying each interval
by its frame rate gives 1.53125 code units per playback second.
The review slider compares original frame 16k with production frame 5k
at t = 2.45k, for k from 0 to 9. Each movie has its own saved review.

### N80 and N96 production cuts

Run the same tool on each completed refinement, with its own output directory.

```sh
for n in 80 96; do
    python3 benchmark/movie_review/mergers/production.py \
        "$root/refine$n" "$out/n$n" --n "$n"
done
```

The input includes the horizon study (`ah80.csv` or `ah96.csv`),
`dense.csv` with 385 rows at t = 0.06125 i and native
`snap/s.<step>` files at step = i N / 16. The 53 slices cover i = 0,
then 256 through 384 in increments of 8, plus every index from 288 to
328. Each frame corresponds to one recorded slice. The opening jumps
to t = 15.68 and playback slows eightfold between t = 17.64 and 20.09.
The renderer matches each common surface's time, area and scaled expansion
to the degree-12 dense search. The caption also gives the first accepted
degree-14 continuation time from the study.
The amber tracks use every recorded position through the frame time.
The local curvature graph starts at 15.68 to avoid drawing through the
gap. Both cuts in each pair use identical times and actual solver spacing.

The comparison uses the same lapse crop in all four runs. The selector
offers all runs, all production runs and each pair. The slider visits the
intersection of saved simulation times, with a separate MP4 timestamp for
each panel. All four runs share 0, 17.15, 19.60 and 22.05. The N80 and N96
pair alone shares all 53 slices. The original and N64 retain all ten
matches. The comparison script in `mergers/compare.js` is embedded by
`build.template()` for offline use.

As in the [QC-0 study](https://arxiv.org/abs/gr-qc/0411149), the common
apparent horizon is a merger diagnostic. Its first detection depends on
the slicing, search tolerance and sampling. The viewer matches coordinate
time and makes no estimate of the exact instant of formation.

In the production angular study for these N80 and N96 recordings, both
degree-22 searches were unresolved at t = 19.17125 and passed at 19.2325.
Both degree-12 searches first passed at 19.66125. The comparison links to
the earlier pair of snapshots with the **degree-12** contours still displayed.
Both searches use the same simulated data.

### N112 and N128 production cuts

Use the verified, closed outputs of each high-resolution run. Run from the
repository root with a separate output directory for each resolution.

```sh
for n in 112 128; do
    python3 benchmark/movie_review/mergers/production.py \
        "$root/fine$n" "$out/n$n" --n "$n"
done
```

Each run supplies `steps.csv` with every puncture position, `surfaces.csv`
with the angular study, a full initial `snap/s.0`, and central
`snap/c.<step>` recordings. Their header adds one binary64 value m to the
seven-value full header. It gives the saved half-width in cells, 71 and 80
respectively. The payload has shape (m, m, 2m, 15) in C order. The
display uses the full stretched coordinate map indexed over the saved
region. The renderer checks every component of the initial crop against
the full data, uses the latter for the ADM estimate and rejects out-of-range
interpolation stencils.

The 53 epochs used for N80 and N96 are retained. In addition, each movie
uses every native step satisfying 19.035 ≤ 0.98 step / N ≤ 19.42.
After removing duplicates, N112 has 90 frames and N128 has 96. Each
frame lasts 0.32 seconds. The first cut jumps to 15.68 and the time
label gives the actual step to the next frame. No dynamical states are
interpolated across gaps.

The movie fits the degree-12 common surfaces from the fields. It checks
time, area and scaled expansion against accepted dense samples at the
shared cadence, and checks two common surfaces again at degree 14 with
a different seed. An absent outline denotes an unresolved search.
A finer angular fit can find a surface earlier on the same data.

The viewer uses integer ticks of 10⁻⁸ in code time. With all six movies
installed, all runs share four epochs, the five production runs share 18,
and the four finer production runs share 53. The original four-way choice
and all 15 pairs remain available. The original and N128 also match at
19.140625. The viewer never substitutes a nearby sample.
