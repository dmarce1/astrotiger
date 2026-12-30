# Relativistic adaptive meshes

Build the standalone CPU driver in an existing OctoII build tree. These examples
use one HPX worker and the default dyadic ratio.

```sh
cmake --build build --target relativistic_amr check_relativistic_amr
build/relativistic_amr --problem=gauge_wave --width=8 --levels=1 --regrid=1 --end=0.15 --hpx:threads=1
build/relativistic_amr --problem=grhd_rotating_star --width=8 --levels=1 --omega=0.01509 --perturb=0.001 --end=0.25 --hpx:threads=1
build/relativistic_amr --problem=grhd_tov --width=8 --levels=2 --length=80 --hpx:threads=1
build/relativistic_amr --problem=grmhd_tov --width=8 --levels=1 --hpx:threads=1
ctest --test-dir build -R '^(RelativisticAMR|AmrSpacetime)\.' --output-on-failure
```

`--width` counts base cells along each axis. `--block` (default 2) is an
even divisor of that width. Each additional level halves the cell size.
The finest permitted spacing is `length / (width * 2^levels)`. Use
`--levels=0` for uniform evolution, `--regrid=0` for fixed initial refinement,
and a positive `--regrid` for the number of synchronized steps between tag
sweeps. The initial layout is constructed from analytic samples and may
already contain several levels. The reported `changes` counts subsequent
topology changes only. A stationary star may retain its initial mesh even
when tagging is enabled. The gauge wave supplies a moving feature.

Each output line summarizes the active leaves. Mass is the coordinate
volume integral of densitized baryon mass. `floor_mass` separately counts
signed changes from post-step atmosphere treatment, excluding initialization.
Open stellar boundaries permit material to leave. Central values average the
cell centers immediately adjoining the box midpoint. The Hamiltonian,
momentum, Z4 scalar and magnetic divergence norms are coordinate-volume RMS
values. The constraint gradients use centered face differences, interpolating
normally between adjacent centers and summing the subfaces of a coarse face.
At a hanging face the centers can also be offset tangentially. These are
discrete diagnostics. The magnetic divergence uses the densitized magnetic
field and divides by the local volume factor. `cleaning_l2` is the RMS of
the undensitized cleaning scalar.

## Method and limits

This is a first-order finite-volume method in two or three spatial dimensions
with three-component tensors. The executable uses 3D. It shares the
cell-centered Euler limit of `fo_ccz4::Dg<D,1>`. The physical box is periodic
for the unit gauge wave and uses zero-gradient exterior traces for stars.
The CFL step uses the global maximum over leaves of the sum of coordinate
speed bounds divided by local cell width. All levels take that same step.

* [Dumbser et al., §§III–IV](https://arxiv.org/pdf/1707.09910#page=10)
  give the FO-CCZ4 path fluctuations and algebraic projection. Their mesh
  examples used fixed refinement. Each oriented subface here contributes
  distinct left and right HLLEM fluctuations. The first eleven fields have
  only volume terms. Projection enforces unit conformal determinant and
  removes the conformal traces of curvature and all three metric derivatives.
  Transfer preserves the evolved first-order auxiliary fields in the mean
  before projection. It does not solve the elliptic constraints.
* [Dietrich et al., §III and §V](https://arxiv.org/pdf/1504.01266#page=5)
  compare conservative reflux and stellar atmosphere errors. Here each
  subface uses one HLL flux for both sides, weighted by its area divided by
  each receiving volume, as in the synchronized flux matching of
  [Stone et al., §2.1](https://doi.org/10.3847/1538-4365/ab929b).
  The active coarse cell receives the sum of the fine fluxes directly.
  There is no separate covered coarse update or time-subcycling register.
* [Fambri et al., §§2.2 and 3.4](https://arxiv.org/pdf/1801.02839#page=8)
  describe hyperbolic divergence cleaning and separate refinement and
  coarsening thresholds for GRMHD. This implementation evolves all nine
  densitized GRMHD fields with the existing light-speed cleaning modes
  and damping. Magnetic flux and cleaning scalar are transferred with the
  other cell averages. This does not guarantee machine-zero divergence.
* [Gaburro et al.](https://doi.org/10.1137/21M1399154) subtract equilibrium
  contributions from fluxes, products and sources. Here the stellar update
  uses the difference of two discrete residuals, caching the reference
  residual until regridding. The unmagnetized [rotating star](rotating_star.md)
  or TOV solution supplies this reference. Magnetic stress and the optional
  fractional pressure perturbation act on the evolved state alone.

The octree enforces a one-level neighbor difference. A tag sweep permits
one split or sibling merge per block. Children inherit the parent cell
average and restriction averages all children by coordinate volume.
Changed stellar cells transfer their equilibrium reference by the same rule.
The mesh tracks log lapse on the wave and densitized mass on the stars,
with central blocks kept refined even in a large initially unresolved box.
A missing stellar interior or magnetic seed at final initialization is an
error. Projection and primitive recovery failures stop the run.

Root blocks belong to fixed x slabs. Descendants keep that owner, so
regridding only exchanges two-bit tag decisions packed in 32-bit words.
HPX exchanges deduplicated boundary cells through the existing AMR
partition. Owners independently evaluate identical cross-rank fluxes.
`halo_bytes` and `packets` count outbound state payloads including reference
and diagnostic halos. They exclude tag, reduction and reporting traffic.
A configured `OCTOII_AMR_LAUNCHER` adds the two-locality owner test. One
driver per locality enters the same collectives.

The regular `octoII` dispatch, fixed 1D vacuum GaugeLine and existing
periodic RK SRHD AMR remain separate. The standalone driver supports the
four names above with the cold gamma-two polytrope for stars. It does not
enable black holes, rotating magnetic initial data, BSk24, local time
stepping, checkpoint restart, or coupled pulsar emission. FFE currently
uses orthonormal fields and a different mesh. A curved-space transfer would
need magnetic divergence control and electric-field projection. GR radiation
stores densitized energy and covariant momentum and would need realizability
checks in the transferred metric and a consistent radiation source update.
Neither pathway is silently mapped onto the Valencia variables.

## Validation

The 2D one-step uniform comparison against `Dg<2,1>` at width 8 and
$\Delta t=0.001$ covers all fields on a periodic grid. The maximum absolute
differences for vacuum, dynamical GRHD and dynamical GRMHD were
$6.94\times10^{-18}$, zero and $8.88\times10^{-19}$, respectively.

For the following **fixed** 2D refinement experiment, the right half has
twice the base resolution in both directions. The gauge wave has amplitude
0.01 and reaches $t=0.125$ in as many steps as the base width. The two
interfaces are at 0.5 and the periodic seam. The lapse column is the RMS
error in log lapse. Reduction measures $\partial_x\log\alpha-A_x$.

| Base width | Lapse | Hamiltonian | Momentum | Reduction |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 2.874e-4 | 1.402e-4 | 1.491e-4 | 3.213e-3 |
| 16 | 1.537e-4 | 1.457e-4 | 8.069e-5 | 2.098e-3 |
| 32 | 7.988e-5 | 9.989e-5 | 4.749e-5 | 1.216e-3 |
| 64 | 4.079e-5 | 5.930e-5 | 2.684e-5 | 6.802e-4 |

The Hamiltonian norm rose from 8 to 16. All four decreased from 16 to
32 and again to 64. The uniform width-16 and width-32 lapse errors were
1.912e-4 and 9.867e-5. The mixed width-16 result lies between them.

On prescribed Minkowski space, the density pulse moves from 0.46 to
0.535 across the cut. At base widths 16 and 32 the integrated absolute
error in densitized mass was 0.00568 and 0.00348. For a circular Alfvén
wave the transverse field error was 0.0676 and 0.0349. Across these four
runs the largest absolute change in any integrated fluid component was
6.36e-14. The normal magnetic field is constant in this test.

The 3D stellar comparison uses three steps of 0.01 in a box of length 40.
The central refined cube uses 960 total active cells versus 4096 at
uniform width 16. At angular velocity 0.01509, both rotating models
retained their sampled central density 0.001060609385. Their baryon
masses differed by 7.34e-10 and their Hamiltonian RMS values were
5.87e-4 and 5.55e-4. A 0.1% pressure perturbation changed central density
by −7.70e-10. For magnetized TOV the two divergence RMS values were
1.564e-7. Forcing a derefinement, one further step of 0.005 and renewed
refinement raised that norm to 1.949e-7. The rotating Hamiltonian RMS
rose to 2.39e-3 after the same forced cycle. Coarsening loses resolved
structure even when the mass budget closes. These short tests do not
establish long-term stability, pulsar-scale accuracy or rotation-period
convergence.

The moving 3D gauge example above changed from 2,304 to 3,200 active
cells in 15 steps with one accepted layout change. The owner regression
uses a separate deterministic sequence of splits and sibling merges over
two levels. It compares every owned field and cell position against the
single-owner mesh after each update and transfer, checks all integrated
matter components across transfers and requires actual remote coarse–fine
interfaces when run on two localities. It also injects a bad metric and
a bad fluid state on one side and checks collective rejection.
