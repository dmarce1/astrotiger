# Gravity benchmarks

Use `--run.problem=NAME` with a power-of-two `--grid.cellsPerAxis` of at least
8. The binary evolution needs at least 32. The default meshes favor quick
checks. Refine the mesh to draw conclusions about accuracy.

```sh
./build/octoII --run.problem=maclaurin_spheroid --run.mode=multipole --gravity.multipoleDegree=8
./build/octoII --run.problem=maclaurin_spheroid --run.mode=james --grid.order=4
./build/octoII --run.problem=jeans_stable --grid.cellsPerAxis=32
./build/octoII --run.problem=evrard
./build/octoII --run.problem=synchronized_binary --run.mode=driven --run.finalTime=0.02
```

| Problem | Width | End | Boundary conditions |
|---|---:|---:|---|
| `binary_potential` | 32 | static | isolated |
| `maclaurin_spheroid` | 32 | static | isolated |
| `gravity_prism` | 32 | static | isolated |
| `jeans_stable` | 16 | 2/√3 | periodic |
| `jeans_unstable` | 16 | 0.4 | periodic |
| `gravitating_slab` | 16 | 3π | periodic |
| `evrard` | 32 | 0.8 | James gravity, reflecting gas |
| `cloud_freefall` | 32 | 0.7 | James gravity, outward flow only |
| `synchronized_binary` | 32 | 0.01 orbits | James gravity, outward flow only |

## Static comparisons

The static cases take the box length L from `--grid.boxLength` and stencil
order 2 or 4 from `--grid.order`. James boundaries require FFTW3 and
`-DOCTOII_JAMES=ON` at configure time. They are used if available.
Select `--run.mode=multipole` to test the multipole expansion instead.
Compare both relative L2 errors, for Φ and the acceleration vector. With
output enabled each experiment writes a CSV of cell-center fields and
references. All use G = 1 and Φ → 0 at infinity.

* **G1** follows [Tomida & Stone §4.2](https://arxiv.org/pdf/2302.13903#page=18).
  Two uniform spheres of radius R = L/8 and mass 2 and 1 have centers at
  R and −2R along x. Cut-cell fractions are normalized per body. Compare
  both integrated forces to 2/(3R)², their sum to zero and net torque to
  zero. The `_oblique` case uses direction (1,2,2)/3. The `_single` case
  isolates self-force on the heavier sphere following
  [Moon, Kim & Ostriker §5.1](https://arxiv.org/pdf/1902.08369#page=12).
* **G2** uses eccentricity 0.9 and equatorial radius 3L/8. The exact field
  of the homogeneous oblate body uses
  [Couch et al. §4, Eqs. 21–25](https://arxiv.org/pdf/1307.3135#page=5).
  Polar and equatorial cuts include the cells abutting each axis.
  Surface errors use cells with strictly fractional occupancy.
* **G3** uses the eight-corner integral of
  [Seidov & Skvirsky, Eqs. 8–11](https://arxiv.org/pdf/astro-ph/0002496#page=2)
  for a unit-density box with half-sizes (1,2,1)L/8, a copy translated by
  L/4 in x and a cube with half-size L/8. All faces coincide with mesh
  faces. The continuum cube center has Φ/(Gρa²) ≈ −9.52017. The grid
  samples are displaced from the center.

## Smooth companions for G1 and G2

Use `--run.mode=smooth` with `binary_potential` or `maclaurin_spheroid`.
This selects isolated multipole boundaries and appends `_smooth` to the
output case and CSV names. The uniform-grid defaults and the original
sharp profiles are unchanged. On AMR the log reports the boundary algorithm
as `mode=multipole`. The case label identifies the density.

Both profiles sample the compact Ferrers law
ρ = ρ₀ max(1 − m², 0)⁶ at cell centers. The density has five continuous
derivatives across the surface. This matches the radial taper of the
existing centered `gravity` benchmark.

* G1 uses m = r/R for each body, preserving radii, centers and mass ratio.
  Normalize each sampled component to its prescribed mass on the actual
  leaves. Sum the exact spherical potentials and accelerations obtained
  from the enclosed-mass polynomial. The exterior of each body is Keplerian.
* G2 uses m² = (x²+y²)/a² + z²/c² with the original axes. The central
  density 15015/1024 gives the same continuum mass as the unit-density
  spheroid. The reported mesh mass is the midpoint integral. This is a
  stratified static density test with its own exterior field. See
  [Lanzoni & Ciotti (2003), Eqs. 4–6 and Appendix A](https://arxiv.org/pdf/astro-ph/0303553)
  for the Ferrers model and [Terzić & Sprague (2007), §2.2](https://academic.oup.com/mnras/article-pdf/377/2/855/3503308/mnras0377-0855.pdf)
  for the confocal integral. The reference uses 32-point Gauss–Legendre
  quadrature in t = 1/√(c²+u), stopping at the surface for exterior points.
  The sharp-only fractional-occupancy subdivisions do not apply here.

To repeat the comparison with a CPU build configured with
`-DOCTOII_DISTRIBUTED_GRAVITY=ON`, run

```sh
python3 -B benchmark/smooth_gravity.py ./build/octoII --output gravity_profiles
```

The script runs one HPX locality at base widths 16, 32, 64 and 128.
The central half along each axis is refined once by two. The second-order
multigrid solve uses an auxiliary mesh of width 2N and a degree-8 boundary
expansion. Use `--degree 16` and a new output directory to check for a
boundary error floor. The raw logs, `measurements.csv` and `orders.csv`
contain volume-weighted relative L2 errors over all leaves and successive
orders log₂(E(N)/E(2N)). The acceleration norm includes all three components.

## Time-dependent comparisons

The gas uses OctoII's γ = 5/3 HLLC Euler state on a uniform Cartesian
mesh with second-order limited linear reconstruction and explicit midpoint
time stepping. Each stage solves Poisson's equation for the current density
with the second-order stencil. The periodic solve removes the mean.
An acceleration limit supplements the acoustic step during collapse,
following [Bryan et al. Eq. 91](https://arxiv.org/pdf/1307.2265#page=30). The
gravitational work uses the face mass flux and endpoint-averaged potential
difference, following [Mullen et al. §§2–3](https://arxiv.org/pdf/2012.01340).
At open faces the energy leaving includes the corresponding potential term.
The control volume budget includes gas energy and half the integral of ρΦ.
For cells with nonpositive thermal residual, the dual-energy variable
restores the internal energy following the strategy reviewed in
[Bryan et al. §4.1](https://arxiv.org/pdf/1307.2265#page=16).
This adds energy. Inspect `energy_repair` separately from the remaining
`energy_residual`. Both are normalized by the initial sum of the magnitudes
of the energy components. The history records dimensional values. Output
includes the final Cartesian field in `NAME.csv` and budgets after each
step in `NAME_history.csv`. Disable both with `--output.enabled=false`.

* **G4** adapts [Mullen et al. §4.2](https://arxiv.org/pdf/2012.01340#page=14)
  to a cube of length 3. The mode (1,2,2) has wavelength one. For unit
  density and sound speed, G = π/4 and 9π/4 give frequency π√3 and
  growth rate π√5. The amplitude starts at 10⁻⁶. Compare the measured
  Fourier phase and amplitude, and the unstable log-amplitude slope
  through the final time. The reference is linear.
* **G5** uses the complete pressure series in
  [Hanawa & Mullen §4.3, Eqs. 75–79](https://arxiv.org/pdf/2502.18794#page=9)
  with amplitude 0.3 and velocity (0.8,0.6,0). The cubic box has length
  6π and 4πG = 1. Check the full velocity error and the finite-amplitude
  conserved-variable errors against the moving solution.
* **G6** evolves the [Evrard sphere](https://arxiv.org/pdf/0901.4107#page=53)
  in a cube of length 4 with unit mass, radius and G, density 1/(2πr)
  and specific internal energy 0.05. Volume quadrature resolves the
  central cusp. The surrounding gas has density 10⁻⁴ as in
  [Mandal et al. §4.3](https://arxiv.org/pdf/2306.05332#page=10).
  Follow the central density peak and the strongest compressive jump in
  shell-averaged radial velocity. Before bounce the latter is only a
  compression marker. `evrard_radial.csv` compares density, radial velocity
  and p/ρ^γ in shells of one Cartesian cell width to spherical finite-volume
  solves on [0,2] at two resolutions (normally 512 and 1024). These use
  enclosed mass for gravity and a reflecting outer wall. Velocity and
  entropy are mass weighted. The printed differences between references
  estimate radial resolution sensitivity. Interpret Cartesian errors only
  when that difference is small.
* **G7** tests an early-time cold ideal-gas variant of
  [Mandal et al. §4.4.1, Eq. 46](https://arxiv.org/pdf/2306.05332#page=12)
  in a cube of length 4. The unit cloud has specific internal energy 10⁻⁴
  in an atmosphere of density 10⁻⁵. The eight central cells are compared to
  pressureless collapse. Choose an end time before the surface rarefaction
  reaches the center. Times at or beyond π/(2√2) are rejected.
* **G8** follows [Marcello et al. §4.1](https://arxiv.org/pdf/2101.08226#page=23).
  The cube has length 2.5. A self-consistent field iteration alternates
  isolated gravity solves with the rotating Bernoulli integral for two
  n = 3/2 polytropes. G = M = 1, the masses are 2/3 and 1/3 and Ωa² = 1
  for center separation a. The donor fills the critical surface through
  L1. Its mass sets the common polytropic constant. A scalar solve sets
  the accretor's Bernoulli constant at fixed mass. After convergence the
  corotating gas starts at rest, with density and pressure floors 10⁻⁶
  and 10⁻⁸ at initialization. The evolution includes
  centrifugal forces and the budget includes the centrifugal potential.
  Following [Hanawa's treatment of Coriolis forces](https://doi.org/10.1088/1742-6596/1031/1/012004),
  half of each Coriolis source uses the numerical mass flux and half uses
  the cell momentum. Angular momentum errors remain possible on a
  Cartesian mesh and are tracked separately.
  Time here counts initial orbits. The default `control` has no driving.
  With `--run.mode=driven` a separate 0.01-orbit control must first keep
  the separation and donor mass within 5%. Then the initial data are
  restored and a torque removes 1% of the inertial angular momentum per
  orbit as a logarithmic rate until 2.7 orbits. Inspect the imposed torque,
  work, escaping material, separation, orbital angular momentum and stellar
  spins. The default short control checks initialization and evolution.
  A comparison of merger histories requires a much finer mesh and a longer
  integration.

### Tracking the orbital period

After each accepted step, the mesh rotates at the measured orbital
frequency of the two stars (see below). The axis stays at its SCF location.
If the two stars can no longer be identified, the frame keeps its last
rate. Both midpoint stages and all retries use one rate. This tracks
frequency without forcing the line of centers back to the x axis.
The stopping time, history time and driving schedule still use the
**initial** orbital period.

Following [Benítez-Llambay & Masset (2016), Eq. 44](https://arxiv.org/pdf/1602.02359#page=7),
a change ΔΩ in frame frequency shifts the rotating velocity by
Δv = (y, −x, 0) ΔΩ, with x and y measured from the rotation axis.
We adjust the gas energy by the kinetic energy difference so that
internal energy and inertial momentum are unchanged. Including the
centrifugal potential, the change in rotating energy is −ΔΩ J_total.
The history records the new rate in `omega_frame` and the cumulative
energy change in `work_frame`. The energy defect subtracts this term
separately from `work_drive` and `energy_repair`.

### Identifying the two stars

The `synchronized_binary` diagnostic follows
[Marcello, Shiber et al. (2021), §4.2.1, equations 55–61](https://arxiv.org/pdf/2101.08226#page=27).
The initial L1 plane labels the gas by origin. A passive donor fraction
travels with the accepted face mass fluxes using first-order upwinding.
The accretor fraction is its complement. This keeps the two partial fluxes
consistent with the gas flux, following the principle of
[Plewa & Müller (1999)](https://arxiv.org/abs/astro-ph/9807241).
The tracer reuses potential scratch space and can subcycle independently
when a full transfer would produce a fraction outside [0, 1].

On pass one, each cell contributes its full mass and inertial momentum
to the star with a majority of the material. An equal mix seeds neither.
Passes two through five each recompute the stellar regions using the
previous centers and orbital frequency. For separation vector Δx and
relative inertial velocity Δv, Ω = (Δx × Δv)ᶻ / |Δx|². Add Ω² times the
displacement from the grid barycenter in the orbital plane to the
gravitational acceleration. Project this effective acceleration on the
outward unit vector from each stellar center. The more negative projection
wins, with an inward tie going to the donor. Two nonnegative projections
leave the cell outside both stars. A cell within one quarter of its star’s
[Eggleton Roche-lobe radius](https://articles.adsabs.harvard.edu/pdf/1983ApJ...268..368E#page=1)
always belongs to that star.

The final profile records the fifth-pass `component` as 0 for neither,
1 for the accretor and 2 for the donor. The history reports `omega_orb`
and counts gas outside both stars separately. While the gas remains on the
grid, it contributes to `mass` and `J_total` according to

```text
mass    = accretor_mass + donor_mass + outside_mass
J_total = J_orb + spin_a + spin_d + J_outside
```

Only boundary crossings contribute to `mass_out` and `J_out`. If either
component disappears or the two centers coincide, the diagnostic reports
zero separation, zero stellar quantities and all remaining gas as outside.
The separate movie flux check still integrates both fixed half-spaces
at the initial L1 face.
