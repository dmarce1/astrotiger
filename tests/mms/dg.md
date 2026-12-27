# Manufactured solutions in the 3D DG solvers

`mms_dg` advances a periodic cube with the production solver classes on
one HPX locality. It shares the Fourier and burn helpers with the
[planar study](README.md), which has its own mesh and Heun update.

[Measured convergence at all four orders](dg_validation.md) includes the
individual and coupled results, coarse-grid misses and extra refinements.

## Run

Use double precision and the [HPX 2 configuration](README.md#build-and-run).
For the full set, enable the Helmholtz EOS and a network containing helium
and carbon. The measured runs use aprox13.

```sh
git submodule update --init --recursive -- hpxfft
./hpxfft/hpx/prepare-codelets.sh
cmake -S . -B build-dg -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR" \
  -DASTROTIGER_BUILD_PHYSICS_MMS=ON -DASTROTIGER_BUILD_MMS=ON \
  -DASTROTIGER_NUCLEAR_NETWORK=aprox13 -DASTROTIGER_HELMHOLTZ=ON
cmake --build build-dg --target mms_dg
dg=build-dg/tests/mms/mms_dg
"$dg" --physics=single --order=0 >individual.csv
"$dg" --physics=coupled --order=0 >combined.csv
"$dg" --physics=hydro+gravity --order=3 --min-width=8 --max-width=16 --check
```

Use `--order=0` (the default) for orders 1 through 4, or select one.
Order p denotes polynomial degree p−1. Order 1 has constant cell states
and FO-CCZ4 uses its finite-volume Euler step. Width counts cells per
axis. Use `--physics=all` for singles followed by combinations. The order
of the module names within a selection is immaterial. Unsupported
combinations fail before evolution.

`--check` requires a finite relative L2 order of at least p−0.5 for each
block on every doubling. It prints all results before returning failure
on a missed rate. L2 order means log₂ of the coarse error divided by
the fine error. L1 and L2 use volume weights. Linf is the maximum sampled
component. Each norm is relative to the corresponding exact block.

## Equations and discretizations

* `hydro`, `radiation` and `hydro+radiation` call the existing
  [3D MMS evolution](../../src/mms_run.cpp). It uses `HyperSubgrid`,
  HLLC for Euler, HLL for M1 and either explicit RK or IMEX with implicit
  exchange. The test measures gas and radiation separately. The periodic
  time-dependent profile contains mixed harmonics and distinct variation
  along all three axes. It uses the local FFTW library bundled in hpxfft.
  Compare the modal polynomial at an independent 5³ Gauss–Legendre rule.
* `mhd` uses the uniform `HyperSubgrid` MHD solver with HLL and GLM.
  Cyclic transverse waves give a divergence-free exact magnetic field.
  The prescribed source expands the Maxwell stresses, magnetic work and
  induction terms. Magnetic errors include the cleaning field.
* `gravity` projects the exact density as in the production DG initializer,
  samples the polynomial at cell centers and runs periodic 3D multigrid.
  There is no time stepping in this elliptic test. The stencil is second
  order for DG1–2 and fourth order for DG3–4. Measure potential and
  acceleration at the cell centers. The original unbroadened profile
  is band-limited to −1, 0 and 1 along each axis. A 3³ HPX FFT resolves
  the exact density spectrum. Remove its spatial mean, multiply by
  −1/(π |k|²) for G=1 and differentiate the series for the acceleration.
* `hydro+gravity`, `mhd+gravity` and `hydro+gravity+radiation` solve
  gravity from the evolving density at every RK stage. Interpolate the
  numerical acceleration to the Lobatto nodes, add momentum and energy
  sources, subtract the analytic sources and project the difference into
  the DG stage. This exercises the production spatial solvers with
  test-specific stage coupling. AMR kicks, isolated boundaries and the
  stellar Hermite operator have separate tests.
* `gr`, `hydro+gr` and `mhd+gr` advance the path-conservative
  FO-CCZ4 ADER-DG solver with its vacuum, Valencia and GRMHD systems.
  Rotate the harmonic gauge wave to (1,1,1)/√3 on a cube of side √3.
  Its prescribed speed is 1/2. All three face directions contribute.
  The additive forcing acts in the local predictor and corrector. The
  smooth matter tests disable shock limiting. Sample the nodal polynomial
  on a tensor product of p-point Gauss rules, which reduces to the cell
  center for p=1. Measure geometry and fluid fields separately. In GRMHD
  the fluid block includes the magnetic and cleaning fields.
* `nuclear` isolates the production DG reaction operator. It measures
  spatial convergence of a local reaction update without transport.
  Use a fixed 10⁻⁸ s burn on a nonuniform profile, with initial density,
  temperature and He/C fractions varying along the diagonal. Compare
  projected heat and isotope density changes, as well as final isotope
  densities, to pointwise temperature-input network burns. The numerical
  operator must recover temperature from the conserved state.
  `hydro+nuclear` uses `HyperSubgrid::advanceHydro` with Helmholtz
  hydrodynamics, species transport and the native split reaction steps.
  The transverse shear advects at constant speed. Its density, thermal
  energy and composition stay spatially uniform in the exact solution
  even while burning changes the pressure. A homogeneous network burn
  supplies the reference. To separate compression from composition error,
  measure the gas, partial densities ρXᵢ, density ρ and fractions Xᵢ at
  the same quadrature points. This special solution has zero additional
  forcing. It cannot determine the general time order of operator splitting.
  Both cases require Helmholtz and a nuclear network.
* `hydro+passive` is the [matched shear control](dg_shear.md). It initializes
  the same uniform mixture and keeps the species transport, with both
  reaction steps off. It checks zero heat and constant mass fractions to
  10⁻¹², then reports gas, partial densities and density. Request this
  control explicitly. The routine single and coupled sweeps are unchanged.
  With `--initial-rate` the driver prints absolute L2 norms of the initial
  density error and spatial derivative terms instead of advancing in time.
  This diagnostic does not accept `--check`.
* `hydro+gr+nuclear` uses a **test adapter** in the FO-CCZ4 solver.
  It appends D Xᵢ to the five Valencia fields, shares HLL bounds with
  the gas and applies D α Rᵢ/W and isotropic comoving heat release.
  Rates come from the same [fixed-interval probe](README.md#reference-and-convergence-criterion)
  as the planar test. This adapter uses a gamma-law gas and requires
  a nuclear network. The burn kernel is shared with the reference, so
  common errors still need independent microphysics tests.

## Background

[Schlottke-Lakemper et al.](https://kups.ub.uni-koeln.de/12197/1/CDS_TR-2020-6.pdf)
verified gas and gravity operators separately before coupling them.
[Hindenlang and Gassner](https://arxiv.org/abs/1901.05812) show how the
interface flux can affect the observed rate.
[Dumbser et al.](https://arxiv.org/abs/1707.09910) describe FO-CCZ4 ADER-DG
and the harmonic gauge wave.
[O'Connor and Ott, Appendix A](https://arxiv.org/abs/0912.2393) give a
conservative composition equation and comoving source transformation.
[Zingale et al.](https://arxiv.org/abs/2103.13193) discuss convergence
in split reactive hydrodynamics. No close precedent was found for this
specific oblique FO-CCZ4 and nuclear-network manufactured solution.
