# The moving shock, the magnetic wave, Jeans modes and a binary

The review titles live in `build.review_titles`. Display names apply equally
to archived metadata and to fresh encodes. The file stems, comparison keys
and per-film review keys stay unchanged. The existing BSk24 orbital AMR
diagnostic remains a diagnostic. The longer isolated star is a different run.

## What is measured

* **Sedov.** The OctoII spherical problem deposits unit energy in eight
  central cells of an ideal gas with γ = 5/3. Each initial refinement
  reevaluates that compact deposit at the new width. Subsequent adaptation
  transfers the solution. On the first slice above the equator, the measured
  radius is the center of the densest annulus of width one finest cell.
  The gold ring uses the strong-shock estimate R ≃ 1.15 t²⁄⁵ in problem units.
  See [Springel, Fig. 25](https://arxiv.org/pdf/0901.4107#page=40)
  and the [spherical similarity coefficient](https://link.springer.com/article/10.1007/s41115-026-00033-7).
  Early times resolve the finite energy deposit. The chart begins once
  the predicted radius exceeds four fine cells. Shock width and binning
  both affect the ridge estimate.
* **Alfvén.** The CT solver evolves a periodic circular wave on the
  three-dimensional diagonal. The exact phase is 2π(x+y+z−√3 t).
  As in [Gardiner and Stone](https://arxiv.org/pdf/astro-ph/0501557#page=22)
  we compare with one period. Density and energy are constant in the exact
  solution, so a density tag would miss the wave. We prescribe a moving
  refinement band around the predicted positive transverse crest.
  OctoII remaps and advances the actual DG state on these leaves. The
  probe uses the leaf containing the center on its positive side.
  Projection onto (−1,1,0)/√2 and (−1,−1,2)/√6 removes the background.
  The pointwise magnitude is 0.1. A cube average multiplies each harmonic
  by sinc(πh)³, where sinc(z) = sin(z)/z. Each white curve integrates
  dy/dx = By/Bx in the slice using midpoint steps and periodic bilinear
  interpolation. The curves show the instantaneous in-plane field.
* **Jeans.** Both fixed, periodic boxes have side 3 and the same initial
  density mode with wave vector 2π(1,2,2)/3. The two velocity modes differ.
  The code sets G = π/4 and 9π/4 with unit background density and sound
  speed. Following [Mullen et al., §4.2](https://arxiv.org/pdf/2012.01340#page=14),
  use ω² = cₛ²k² − 4πGρ. The expected normalized sine projections are
  cos(π√3 t) and exp(π√5 t). Both measurements use the volume, and
  color uses the same fixed asinh of 16 times the density contrast in parts per
  million in both panels.
* **First contact?** This benchmark uses the original polytropic SCF
  pair, rotating frame, isolated James solve and driving torque, with
  a separate unforced control. It is inspired by the rotating stellar
  binary calculations in [Octo-Tiger](https://arxiv.org/abs/2101.08226).
  The fluid grid has two levels from `amr::makeLayout<3>`. Each coarse
  fluid cell has one independent state. Its eight equal quadrature slots
  on the finest lattice allow direct reuse of the current flux, source and
  gravity routines. At each midpoint and corrector, average those updates
  into that one state before solving for the field and again before thermal
  recovery. Interior fluxes cancel and each coarse face sees the sum of
  its four fine subfaces. The [RAMSES discussion of conservative AMR](https://ramses-organisation.readthedocs.io/en/dev/dev_docs/lecture/general.html)
  describes the flux matching principle. This recorder uses one common
  timestep, piecewise constant coarse reconstruction and full-size work
  arrays. It does not claim a speedup. Only hydrodynamics adapts.
  The Poisson solve and auxiliary donor tracer use the uniform fine lattice.
  The same cell-average projection applied to the endpoint potential makes
  the gravity work consistent with the density entering that solve.
  The energy defect accounts separately for the existing dual-energy
  repairs and frame change. Control, drive, net angular momentum error,
  raw energy drift and topology changes all matter. The torque signal is
  too small to infer contact from early movement of the density contours.

## Reproducing the comparison cuts

Use Bash, GCC with C++23, FFTW, the serial HDF5 libraries and HPX as for
[MESH.md](MESH.md). Set `HPX` and `MATHLIB` to the HPX prefix and mathlib
checkout. Use a dedicated CPU build, never a shared build directory.

```bash
set -eu
export TMPDIR=/var/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 APEX_DISABLE=1 UCX_VFS_ENABLE=n CUDA_VISIBLE_DEVICES=""
m="$PWD/benchmark/movie_review"
work=$(mktemp -d /var/tmp/movie-fields.XXXXXXXX)
bash "$m/build_fields.sh" "$work"
python3 -B "$m/test_field_films.py"
cd "$work"
mkdir -p inputs/{sedov,alfven,jeans_stable,jeans_unstable,control,driven}
(cd inputs/alfven && ../../three_d alfven 12 1 120 0.5773502691896258)
(cd inputs/sedov && ../../three_d sedov 16 1 120 .06)
for mode in jeans_stable jeans_unstable; do
    (cd "inputs/$mode" && ../../grav "$mode" 64 120 1.1547005383792517 fixed)
done
for mode in control driven; do
    mkdir -p "check/$mode"/{fixed,full,amr}
    for mesh in fixed full amr; do
        (cd "check/$mode/$mesh" && ../../../grav "$mode" 32 4 .006 "$mesh")
    done
    cmp "check/$mode/fixed/log.csv" "check/$mode/full/log.csv"
    for frame in {0..4}; do
        cmp -n 4096 "check/$mode/fixed/$frame.bin" "check/$mode/full/$frame.bin"
    done
    (cd "inputs/$mode" && ../../grav "$mode" 64 80 .025 amr)
done
cmp inputs/{control,driven}/0.bin
for film in sedov alfven jeans binary; do
    python3 -B "$m/field_films.py" "$film" inputs bundle
done
python3 -B "$m/build.py" bundle/review.html bundle/movies --mesh bundle/mesh
```

The proof compares the full density section at each time. Only the
second array differs, since level one everywhere in a two-level tree
is the same spacing as level zero on the reference grid. Each mixed run
tags the initial stellar material above the density floor. It retags every
four accepted steps at 1.02 times that floor. Each new child starts at its
parent mean. A sidecar stores the leaf footprint at every movie sample.

### Isolated star

Build `ns` and run the initial-condition checks in
[stars/README.md](stars/README.md). Give the run its own output directory.
Use the same grid, CFL number, zero separation and zero transverse momentum
as the original TOV film. Save every eighth step rather than every second
step for the longer film. Check the common diagnostic samples against
the original. The renderer derives physical units from the shared constants.

```bash
mkdir long
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE OMP_MAX_ACTIVE_LEVELS=1 \
    fine/ns long/t 46 .285 72 0 0 3040 8 .32 >long/tov
python3 -B "$m/stars/oscillation.py" long/t long/tov bundle
```

[Radice et al., §4.2](https://arxiv.org/pdf/1312.5004#page=18)
exclude initial relaxation and subtract a linear trend before studying
stellar modes. [Löffler et al., §6.3](https://arxiv.org/pdf/1111.3344#page=46)
track central density and constraint errors together. Here the two equal
sample windows start after the short movie. Compare RMS and peak-to-peak
changes in the central cell on the detrended trace, with raw mean offsets
quoted separately. The web chart retains every measured value. This is a
finite interval on one mesh. It cannot establish an instability or a
converged normal mode.

## Recorded checks

The 121-frame Sedov run reached t = 0.06 in 769 accepted steps. The
density ridge ended at 0.359375, compared with 0.373214 from the
similarity estimate. Eleven mesh changes occurred in the volume, seven
visible between saved slices. The Alfvén case changed mesh 21 times,
18 visible between slices. Over one period the transverse field returned
within 0.000326 of its initial value in Euclidean norm. The maximum
reported magnetic divergence was 2.71 × 10⁻¹⁶. The stable Jeans mode
returned to 0.99075 of its initial sine projection. The growing mode
reached 3233.20 against a linear prediction of 3332.76.

For the 0.025-orbit binary both runs began with 38,816 fluid cells and
ended with 43,744 after ten layout changes. All entries below are in
simulation units. The signed angular error includes outgoing flux and
subtracts the applied torque integral.

| Quantity | Undriven | Driven |
| --- | ---: | ---: |
| Escaped mass | 2.62843e-7 | 2.62783e-7 |
| Escaped angular momentum | 5.67274e-7 | 5.67054e-7 |
| Imposed angular momentum change | 0 | −5.93729e-5 |
| Angular error | +4.30178e-4 | +4.30121e-4 |
| Raw energy change | +3.34162751057e-4 | +3.34116379691e-4 |
| Thermal repairs | +3.34162749616e-4 | +3.34116378276e-4 |
| Energy residual | +1.44e-12 | +1.42e-12 |

The angular error is 7.24 times the imposed change in magnitude.
The separation differs by only 1.98 × 10⁻⁶ between runs at the end.
Treat the binary as a numerical diagnostic.

The 3,040-step isolated star reached 1.36558 ms. The 39 diagnostic
samples in common with the original were identical. The 171-sample
windows covered 0.14015–0.75107 ms and 0.75466–1.36558 ms.
The detrended RMS fell from 0.3314% to 0.1662% of initial central
density. Mean offsets changed from −0.2358% to −0.3884%.
The largest absolute baryon balance residual was 1.49 × 10⁻¹³
after atmosphere and boundary accounting.
