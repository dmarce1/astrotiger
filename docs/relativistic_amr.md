# Relativistic adaptive meshes

Build the standalone CPU driver in an OctoII build tree with tests enabled.
Set `build` to your build directory under `/var/tmp` on Sagan. The example
commands use one HPX worker and a refinement ratio of two.
The driver defaults to third-order ADER-DG. Select `--order=2`, `3` or `4` for linear, quadratic or cubic
polynomials. Use `--order=1` to reproduce the cell-average regression.

```sh
build=/var/tmp/octoii_build
export TMPDIR=/var/tmp
cmake --build "$build" --target relativistic_amr check_relativistic_amr check_amr_spacetime check_relativistic_bsk24
```

For a second-order example with state-dependent regridding, run the
periodic gauge wave. Check `changes` in the final line for the number of
accepted mesh changes.

```sh
"$build"/relativistic_amr --problem=gauge_wave --order=2 --width=4 --levels=1 --regrid=1 --end=0.09 --hpx:threads=1
```

For the stellar examples, omit `--order` to use third-order ADER-DG.
For a uniform comparison at the same finest spacing and order, replace
`--width=8 --levels=1` with `--width=16 --levels=0`.

```sh
"$build"/relativistic_amr --problem=grhd_rotating_star --width=8 --levels=1 --regrid=1 --omega=0.01509 --perturb=0.001 --end=0.005 --hpx:threads=1
"$build"/relativistic_amr --problem=grhd_tov --width=8 --levels=1 --regrid=1 --end=0.005 --hpx:threads=1
"$build"/relativistic_amr --problem=grmhd_tov --width=8 --levels=1 --regrid=1 --end=0.005 --hpx:threads=1
ctest --test-dir "$build" -R '^(RelativisticAMR|AmrSpacetime)\.' --output-on-failure
```

`--width` counts base elements along each axis. `--block` (default 2) is an
even divisor of that width. Each additional level halves the cell size.
The finest permitted element width is `length / (width * 2^levels)`. Use
`--levels=0` for uniform evolution, `--regrid=0` for fixed initial refinement,
and a positive `--regrid` for the number of synchronized steps between tag
sweeps. The initial layout is constructed from analytic samples and may
already contain several levels. `changes` counts subsequent changes to the
mesh topology. A stationary star may retain its initial mesh even
when tagging is enabled. The gauge wave supplies a moving feature.

Each output line summarizes the active leaves. `cells` counts active
elements, with $N^3$ spatial nodes per element in 3D for order $N$.
`dg_elements` counts element updates since initialization, including
`limited_elements` updates using subcell matter fluxes. `predictor_retries`
counts the subset requiring a frozen predictor after an inadmissible
iterate. Mass is the coordinate volume integral of densitized baryon mass.
`floor_mass` tracks signed changes from atmosphere treatment during
stepping and transfer, excluding initialization.
Open stellar boundaries permit material to leave. DG central values average the
traces at the box midpoint. Order one averages adjacent cell centers. The Hamiltonian,
momentum, Z4 scalar and magnetic divergence norms are coordinate-volume RMS
values. DG uses the strong element derivatives, as in the uniform solver. The
resulting divergence measure omits jumps between elements. The order-one
constraint gradients use centered face differences, interpolating
normally between adjacent centers and summing the subfaces of a coarse face.
At a hanging face the centers can also be offset tangentially. These are
discrete diagnostics. The magnetic divergence uses the densitized magnetic
field and divides by the local volume factor. `cleaning_l2` is the RMS of
the undensitized cleaning scalar.

## Method and limits

The C++ driver `amr::relativistic::Grid<D,Model,N>` supports $D=2,3$
with three-component tensors. The executable uses 3D. Specify $N$
explicitly in C++ for DG. Omitting it retains the prior cell-average API.
The physical box is periodic for the unit gauge wave and uses zero-gradient
exterior traces for stars. The global CFL bound divides the maximum sum
of coordinate signal speeds per element width into $\mathrm{CFL}/(2N-1)$.
With matter limiting the Courant factor is also bounded by the smallest
Lobatto subcell fraction $1/[N(N-1)]$. All levels take that same step.

The adaptive and uniform drivers use the same local space-time predictor,
Picard iterations, Gauss time quadrature and strong-form volume update.
Each block uses the uniform Valencia limiter to check the completed
elements and detect jumps. Balanced stars use the existing face-only
shock sensor so a resolved equilibrium gradient within an element does
not by itself switch the fluid update to subcells. Predicted pressure, mass and energy jumps across
blocks also flag adjacent elements for the next step. A flagged element
uses internal HLL subcells for the matter update, keeping the space-time
geometry predictor. A failed fluid predictor can retry with the original
trace frozen in time. Recovery failure aborts the step. The limiter stencil
at a block edge differs from the uniform shock detector. Smooth parity
tests disable limiting to isolate the DG update.

* [Dumbser et al., §§III–IV](https://arxiv.org/pdf/1707.09910#page=10)
  give the FO-CCZ4 path fluctuations and algebraic projection. Their mesh
  examples used fixed refinement. Each oriented subface here contributes
  distinct left and right HLLEM fluctuations. The first eleven fields have
  only volume terms. Projection enforces unit conformal determinant and
  removes the conformal traces of curvature and all three metric derivatives.
  Transfer preserves the means of the evolved auxiliary fields
  before projection. It does not solve the elliptic constraints.
* [Friedrich et al., §§1.2–1.3](https://arxiv.org/pdf/1712.10234#page=5)
  describe nonconforming nodal mortars. At each time node $P_s$ interpolates
  the coarse trace onto fine subface $s$. The return map is
  $R_s=2^{1-D} M_c^{-1}P_s^T M_f$ with **exact** tangential mass
  matrices, as in [Teukolsky, §4.2](https://arxiv.org/pdf/1412.2276#page=7).
  Both exact and lumped mass integrate the constant test function identically.
  Only the exact projection reproduces all modes of a continuous polynomial
  on the coarse face. No nonlinear entropy stability claim is made. A coarse left state receives
  $\sum_s R_s F^*_s-F(U_c)$ in strong form. The coarse physical flux is
  evaluated at its original nodes, since interpolating a nonlinear flux
  and computing a flux from interpolated states generally differ. Path
  fluctuations are returned separately. An inadmissible interpolated
  fluid trace falls back to a donor node for the common HLL solve.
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
  other densitized fields. This does not guarantee machine-zero divergence.
* [Gaburro et al.](https://doi.org/10.1137/21M1399154) subtract equilibrium
  contributions from fluxes, products and sources. Here the stellar update
  uses the difference of two discrete residuals. Following
  [Dumbser et al., §3.1](https://arxiv.org/html/2307.06629v2#S3.SS1),
  DG subtracts the frozen reference in the predictor, volume and
  surface terms, including hanging faces. Order one caches its residual. The unmagnetized [rotating star](rotating_star.md)
  or TOV solution supplies this reference. Magnetic stress and the optional
  fractional pressure perturbation act on the evolved state alone.

The octree enforces a one-level neighbor difference. A tag sweep permits
one split or sibling merge per block. DG prolongation evaluates the parent polynomial
at child nodes. Restriction sums exact tensor-product $L^2$ child
projections, including the highest mode where the Lobatto quadrature mass
differs from the exact mass ([Teukolsky, §4.2](https://arxiv.org/pdf/1412.2276#page=5)).
If a transferred fluid state fails recovery, the complete affected family
uses a common conservative fluid mean before atmosphere treatment. Order one
copies parent averages and restricts by volume.
Changed stellar cells transfer their equilibrium reference by the same rule.
The mesh tracks log lapse on the wave and densitized mass on the stars,
with central blocks kept refined even in a large initially unresolved box.
A missing stellar interior or magnetic seed at final initialization is an
error. Projection and primitive recovery failures stop the run.

Root blocks belong to fixed x slabs. Descendants keep that owner, so
regridding only exchanges two-bit tag decisions packed in 32-bit words.
HPX exchanges deduplicated outgoing space-time traces through the
existing AMR partition. A spatial equilibrium trace is sent at setup
and after regridding. No volume predictors cross owners. Owners independently evaluate identical cross-rank fluxes.
`halo_bytes` and `packets` count outbound state payloads including reference
and diagnostic halos. They exclude tag, reduction and reporting traffic.
A configured `OCTOII_AMR_LAUNCHER` adds the two-locality owner tests,
including `RelativisticAMR.DGOwners`. One driver per locality enters
the same collectives. To run the standalone driver on two localities,
use the same launcher and HPX flags as the owner test, including
`--hpx:localities=2`. The `--sites` option belongs to the test executable only.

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

## ADER-DG checks

These results use the Release build on Sagan. The one-locality DG
regression also passed in Debug and produced byte-identical output.
The two-locality test uses a separate two-dimensional fluid problem.

The one-locality DG regression (`check_relativistic_amr --sites=1 --dg`)
compares two steps of length 0.001 at width 4
with the existing uniform `Dg<2,3>` solver on the same periodic mesh.
It compares every field, including distinct traces at coincident Lobatto
points. The maximum absolute differences were zero for vacuum,
$2.78\times10^{-17}$ for dynamical GRHD and zero for dynamical GRMHD.

The next table uses **fixed** 2D refinement of the right half of the
periodic unit box. A wave crosses both the internal interface and the
periodic seam. Each run takes as many equal steps as the base width,
ending at $t=1/32$. These are volume-weighted nodal RMS errors at order
three. The vacuum gauge wave has amplitude 0.01. The entropy wave has
velocity $(0.375,0.125,0)$ and sinusoidal density varying along both
axes. The circular Alfvén wave travels in $x$. Both fluid waves use a
prescribed Minkowski metric, so all densitized integrals should be
constant.

| Base width | Gauge log lapse | Entropy densitized mass | Alfvén transverse field |
| ---: | ---: | ---: | ---: |
| 4 | 6.856e-6 | 3.085e-4 | 5.935e-3 |
| 8 | 1.729e-6 | 7.691e-5 | 1.516e-3 |
| 16 | 3.764e-7 | 1.843e-5 | 3.612e-4 |
| 32 | — | 3.907e-6 | — |

The mixed entropy error fell with observed order 2.24 from width 16 to 32.
Uniform errors at those widths were 2.558e-5 and 5.476e-6 (order 2.22).
These short runs do not establish asymptotic third-order convergence.
The vacuum RMS of $\sqrt{H^2+\Theta^2}$ fell from 1.361e-4 to 2.597e-5
over widths 4 to 16. Magnetic divergence stayed below 6e-15 in the
constant-normal-field wave. The largest absolute change in any integrated
fluid component in these runs was 3.23e-13.

On the fixed mixed gauge mesh at base width 8, changing from quadratic
to cubic elements reduced the log-lapse RMS error from 1.729e-6 to 9.731e-8.
The constraint norm fell from 8.241e-5 to 1.238e-5.

For **dynamic** refinement the entropy-wave test exchanged the refined
and coarse halves at half time and restored the original split at three
quarters of the run. It used the same final time and step count as the
fixed-mesh test. The error fell from 1.063e-4 to 1.972e-5 as the base
width rose from 8 to 16. All component drifts were below 1.96e-14.
The test prescribes both mesh changes. The command-line wave example uses
a state-dependent tagger.

### Regridding across two HPX localities

The order-three owner test starts with half the width-4 box refined.
An interface between coarse and fine elements crosses the owner boundary.
Each locality evolves its slab and a full single-owner reference for four
synchronized steps of $\Delta t=0.0002$. Three prescribed tag changes
refined part of the mesh to a second level, moved the refined region
and coarsened back to 16 base elements.

Both owners matched the reference exactly after each update and transfer.
The comparison includes every field and distinguishes multiple traces at
the same position. The test measures mass drift on the reference grid.
Each owner sent four state packets per problem.

| System | Fields | Mass drift | Owner 0 bytes | Owner 1 bytes |
| --- | ---: | ---: | ---: | ---: |
| GRHD | 63 | 0 | 217,728 | 272,160 |
| GRMHD | 67 | $-4.22\times10^{-15}$ | 231,552 | 289,440 |

Both HPX localities shared a single CPU. The owner count and slab
boundaries stayed fixed throughout the test. APEX reported the named
halo, exchange and maximum phases. Ten other profile rows contained
non-UTF-8 labels. We verified the four numerical records and six ASCII
phase labels directly in the original logs.

### Three-dimensional checks on one locality

A separate 3D test uses linear elements with one refined octant and
nonlinear fluxes varying along both face tangents. Across all five
Valencia components the maximum absolute integral change in one step
was 6.89e-15. A stationary trilinear density profile also checks the
node ordering on all three orientations. A sharp surface test forces
the conservative family fallback on prolongation, then coarsens again.

For the rotating model at $\Omega=0.01509$, the order-two test refines
half of a width-4 box of length 40. With 288 active elements, central
density 0.00128 and lapse 0.6604062343 agreed with the uniform 512-element
reference after one step of 0.005. Hamiltonian RMS was 6.258e-3 on the
mixed mesh and 3.013e-3 on the fine mesh. After coarsening, refining again
and taking a further step, the mass change after subtracting atmosphere
adjustments was $-3.71\times10^{-14}$. In a separate run a 0.1% pressure
increase changed central density by $-5.13\times10^{-11}$ at $t=0.001$.
Both initial steps used DG in every element.

### Three-dimensional runs with the standalone driver

The order-two gauge-wave command above took 14 steps to $t=0.09$.
Tagging the evolved lapse changed the mesh once, from 288 active
elements to 512. A separate order-four run at the same base width with
`--regrid=0 --end=0.001` kept all 288 elements for one step.

The three order-three stellar examples each took **one step** to
$t=0.005$. They used 960 elements on the initially refined mesh and
4,096 on the uniform reference. Both had a finest element width of 2.5.
The final step skips tagging, so these comparisons test fixed refinement.
No element needed subcell limiting or a predictor retry. Central density
and lapse agreed within the printed precision in each pair. The table
gives the final values and the Hamiltonian RMS on each mesh.

| Problem | Central density | Central lapse | Refined RMS | Uniform RMS |
| --- | ---: | ---: | ---: | ---: |
| GRHD TOV | 0.00128 | 0.669861223362 | 2.18841e-4 | 2.04353e-4 |
| Magnetized TOV | 0.00127999999996 | 0.669861223362 | 2.18841e-4 | 2.04353e-4 |
| Rotating GRHD, 0.1% pressure increase | 0.00127999999987 | 0.660406234279 | 2.20981e-4 | 2.05593e-4 |

Both magnetic runs ended with divergence RMS 1.47647e-7 and cleaning
scalar RMS 4.94897e-10. For the rotating star the atmosphere changed
baryon mass by −8.09014e-11 on the refined mesh and −5.05026e-10 on the
uniform mesh. Across all six runs the absolute mass change after subtracting
`floor_mass` was below 1e-14 using the printed values. These comparisons
do not establish stability over a rotation period.

## BSk24 restriction and binary regression

The [orbital benchmark](../benchmark/movie_review/stars/ADAPTIVE.md)
supplies the binary initial data. The standalone driver examples above
use a different stellar EOS. For BSk24 use
`Grid<3, valencia::Coupled, 3>` explicitly, with `hybrid = true` and
the thermal index 1.75. Omitting the third template argument selects
the historical cell-average path.

The EOS has a density-dependent lower energy bound
([Kastaun et al., Eq. 12](https://arxiv.org/pdf/2005.01821#page=3)).
Consider a static cold exterior with constant proper density. Averaging
the volume factor $\exp(-3\log\phi)$ gives a larger value than evaluating
it at the averaged log conformal factor. Thus the restricted densitized
mass can imply a higher proper density without increasing the specific
internal energy. Both the high-order projection and its constant fallback
can fail ordinary recovery even though all donors are admissible.

Before publishing a coarsening tag, the owner now tests the proposed
hybrid transfer with the same metric projection, interpolation weights
and summation order as the transfer itself. If neither representation
recovers, the block stays fine. This is a local veto before sibling and
balance closure. `rejectedCoarsenings()` counts such block decisions,
which need not correspond one-to-one to final mesh changes. The decision
does not repair material by adding energy.

The DG transfer retains the usual unmagnetized atmosphere policy for
positive projected mass at or below its unconditional reset cutoff.
A trial on a copy checks that the reset works before accepting a sub-cold
trace. Only the accepted transfer affects the budget. No threshold or
cold-curve tolerance changes. Following the separation of atmosphere
and transfer effects in
[Dietrich et al., §III](https://arxiv.org/pdf/1504.01266#page=5),
measure a remap by $\Delta M-\Delta M_{\mathrm{floor}}$.
For a whole evolution, set `mesh.trackOutflow = true` before constructing
the grid and check `M - M_initial - floorMass() + outwardMass()`.
Outward mass uses the actual boundary predictor, tangential Lobatto
weights and Gauss time integration. `floorEnergy()` reports the signed
integral of atmosphere and cold-curve changes to densitized $\tau$.
It excludes provisional predictor changes. These counters are local and
reset on initialization.

A single-locality regression used a box of length 48, base width 12, one
refinement level, CTT half-width 24, CFL 0.55 and tagging every two steps.
The equal-mass binary used separation 20 and opposite transverse momenta
of magnitude 0.29. A separate isolated star used the same EOS and atmosphere.
With a stateless density tagger, both orders one and three had failed
at the first regrid. Holding the mesh fixed passed the same time steps.

After the correction the binary DG3 run changed from 5,760 to 3,072
elements at step two and reached $t=0.366662$ in six steps. The maximum
sampled absolute baryon residual was $7.03\times10^{-14}$. The signed
energy correction was $4.55\times10^{-6}$. Of 23,808 element updates,
4,888 used subcells and 436 required the frozen predictor. Peak density
went from 0.000959107 to 0.000959170 and the Hamiltonian RMS inside
the central box of half-width 19 went from 0.000616 to 0.000606.
The isolated DG3 control changed from 3,520 to 2,176 elements.
This short test exercises transfer and subsequent evolution. It does
not establish a physical merger or long-term stability.

### Preserving spacetime when siblings coarsen

For three-dimensional ADER-DG with three Lobatto nodes per axis,
dynamical FO-CCZ4 and hybrid Valencia GRHD, a failed fluid restriction
used to replace the entire parent by its mean. This erased the spatial
variation of the metric, lapse and conformal factor while keeping the
averages of their evolved derivatives. Even a smooth lapse could then
have a large first-order reduction error.

The full L2 restriction still runs first. If preparation returns false,
the same admissible donor mean is required before any retry. A rejected
mean still vetoes coarsening. We reconstruct the parent from the original
children because preparation may already have projected some nodes.
Only the five densitized fluid fields are replaced by the mean. Every
node must pass the original metric and fluid checks. If this alternative
fails, we use the validated whole-state mean. Exceptions from the first
projection still propagate. The approach follows the separate treatment
of metric and matter in [Dietrich et al., §III](https://arxiv.org/pdf/1504.01266#page=4)
and uses the same retry policy as the DG split here.

A paired BSk24 binary diagnostic used width 16, four refinement levels,
box length 384, a 28³ initial-data solve, padded stellar tags, frozen
shift, 1+log slicing, CFL 0.55 and regridding every four steps. The
first remap reduced 21,120 elements to 15,296 with 832 accepted joins
and no vetoes. Twelve level-three parents lost their geometry in the
original transfer. All twelve recovered it in the retry. The table gives
volume-weighted RMS residuals at step 4 within a centered box
$\lVert x\rVert_\infty < 19$. Lobatto sampling changed the mask volume
from 50,869 to 51,848, identical between runs.

| Step 4 | Hamiltonian | Momentum | First-order reduction |
| --- | ---: | ---: | ---: |
| Before remap | 6.47052e-4 | 1.25168e-4 | 2.24340e-4 |
| Original remap | 6.42358e-4 | 1.24509e-4 | 1.71667e-3 |
| Geometry retry | 6.42505e-4 | 1.24069e-4 | 2.38679e-4 |

The atmosphere-adjusted absolute mass defect was 1.159e-13 in both
runs. The regression in `check_relativistic_bsk24` checks the lapse
polynomial, the five fluid integrals, fallback and atmosphere accounting.
This comparison isolates the first coarsening. It does not establish
long-term constraint stability or convergence of the merger.

### An inadmissible node during evolution

A separate failure occurred in the completed ADER-DG update at step
1,083, between regrids, on the padded binary run with base width 8,
four refinement levels, length 384, CTT half-width 28 and CFL 0.55.
Restoring the full step-1,076 state reproduced step 1,082 and the
exception exactly. One of 27 nodes failed primitive recovery even with
the standard cold correction enabled. The conservative mean also failed
in that node's metric. This dependence on the local metric is discussed
by [Wu](https://arxiv.org/abs/1610.06274).

For unmagnetized BSk24 matter with atmosphere enabled, if ordinary
contraction fails in the completed update, the limiter tries a local
energy transfer. Each node retains its geometry, densitized mass and
three momentum components. Let $q^2=\gamma^{ij}S_i S_j/D^2$. The
kinetic lower bound $D q^2/(1+\sqrt{1+q^2})$ seeds the existing cold
primitive solve at fixed mass and momentum. At rest the minimum is
$D\epsilon_{\mathrm{cold}}$. The physical bound uses the local metric
and EOS at every node.

With Lobatto weights $w_i$ and cold minima $c_i$, the deficit is
$L=\sum_i w_i\max(c_i-\tau_i,0)$ and the surplus is
$U=\sum_i w_i\max(\tau_i-c_i,0)$. For $0<L\le U$ donors give up
the fraction $L/U$ of their surplus. Deficient nodes receive exactly
their shortfall. The candidate must pass ordinary recovery everywhere
and conserve the element's integrated energy to roundoff before any
write. A failed attempt leaves all inputs intact for subsequent limiting,
atmosphere and rejection checks. The subsequent atmosphere budget is
separate. The procedure leaves the predictor and mesh transfer unchanged.

[Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645) treated an
energy-only correction of DG cell averages in compressible Navier–Stokes.
Here the redistribution stays within one relativistic element and uses
the BSk24 cold branch. A direct replay of the failed element recovered
all 27 nodes with relative energy residual $1.49\times10^{-17}$,
unchanged mass and momentum, and no atmosphere resets.

In a 12-thread check, restoring either step 1,076 or 1,082 reproduced
the original trajectory up to the fault with no early redistribution.
The corrected runs matched each other byte for byte at steps 1,083
and 1,114, including full fields and limiter state. Across 120 affected
element updates the largest relative energy residual was
$3.69\times10^{-17}$. This checks a short continuation. The growing
spacetime constraint residuals require separate stability assessment.

### Spacetime at the surface of a BSk24 star

In a longer binary run, the metric lost positive definiteness during
projection at step 1,175. The Hamiltonian and first-order reduction
residuals had grown before that step. This was a separate failure from
the cold-energy deficit. A short paired experiment exposed two ways
in which a fluid recovery failure could introduce spacetime errors.

* At a hanging face, replacing all fields by a nearby coarse donor
  could create a jump even for a continuous spacetime polynomial.
  The HLL fluid solve still takes the donor's conserved state and its
  own metric together. The FO-CCZ4 fluctuation now uses the interpolated
  geometry when its fields are finite, its metric is positive definite,
  and lapse and volume are finite and positive. Otherwise both solves
  use the donor.
* When splitting an element, a single failed fluid interpolation could
  flatten the metric across all siblings. We now try the same conservative
  fluid mean in each projected child metric. Every node must pass the
  existing recovery or atmosphere rule. If that trial fails, all siblings
  use the previous constant-state fallback. Atmosphere corrections enter
  the budget only on the accepted transfer.

These two changes apply to DG with dynamical, unmagnetized Valencia
hydrodynamics and the hybrid EOS. They follow the separation of
spacetime and fluid limiting in [Hébert et al., p. 8](https://arxiv.org/pdf/1804.02003#page=8).
That work uses generalized harmonic evolution. The projection and
paired HLL donor treatment here are specific to the FO-CCZ4 coupling.

The reduced binary control used base width 8, one refinement level,
length 48, CTT half-width 24, DG order three and CFL 0.55. Every four
steps the tagger refined for densitized mass above $10^{-5}$ and
coarsened below $5\times10^{-6}$. All four variants made five mesh
changes in 242 steps and ended at $t=21.06868$. The table gives
coordinate-volume RMS errors inside the central box of half-width 19.
The reduction error combines the lapse, conformal factor, shift and
independent metric derivative residuals.

| Treatment | Hamiltonian | Momentum | Reduction |
| --- | ---: | ---: | ---: |
| Original coupled fallback | 6.86646e-4 | 4.86149e-4 | 5.38682e-3 |
| Separate face only | 5.76620e-4 | 4.42225e-4 | 5.05501e-3 |
| Separate split only | 5.29382e-4 | 3.86947e-4 | 4.02641e-3 |
| Both | 4.23773e-4 | 3.52524e-4 | 3.82076e-3 |

The combined run retained projected spacetime on all 84 affected splits.
Its final absolute baryon residual was $1.13\times10^{-13}$ after
atmosphere and outflow accounting. The reduction error still grew from
$7.68\times10^{-4}$ initially. These short checks do not establish
long-term constraint control or a physical merger.

### An upper density bound in the frozen-shift binary

The frozen-shift, $1+\log$ binary with four refinement levels stopped
at step 746 during the atmosphere pass of a completed DG3 update.
A replay from frame 64 matched frames 65–67 and reproduced the error.
At one node the momentum was too small for any physical rest density
in the BSk24 table. Retrying recovery with more iterations cannot
extend its domain. The usual constant mean of the densitized fields
also failed in a nodal metric.

The last limiter attempt for this case uses proper volume. Write
$V_i=\sqrt{\det\gamma_i}$ and let $U_i$ denote the five **densitized**
Valencia fields. For the same Lobatto weights as the corrector, define

$$
C_i = V_i \frac{\sum_j w_j U_j}{\sum_j w_j V_j},
\qquad U'_i = C_i + \theta (U_i-C_i).
$$

One contraction factor $\theta\in[0,1]$ applies to every node and
component. Since $\sum_i w_i C_i=\sum_i w_i U_i$, this preserves
the element integrals of mass, all three momenta and energy up to
roundoff. The geometry is unchanged. [Wu, §III](https://arxiv.org/pdf/1610.06274#page=7)
describes conservative scaling in metric-dependent GRHD. The local
volume weighting and tabulated EOS checks here are specific to this
fallback.

The limiter tries this only for unmagnetized hybrid matter with an
atmosphere, after ordinary contraction and energy redistribution fail.
In the original step-746 fix, at least one unrecoverable node had to
have $D/V$ above the table maximum. A recoverable flow can exceed this
density threshold at a large Lorentz factor without needing a correction.
The last fallback no longer needs this density gate (see step 1226 below).

At step 772 the volume-weighted center also failed. At fixed $D/V$
and $S_i/V$, the local inverse metric still determines the kinetic
energy needed to carry that momentum. The last attempt applies the
cold-energy redistribution above to the center $C_i$. This changes
only its energy component and preserves the weighted energy integral.
The limiter then contracts toward that adjusted center. Both the chosen
center and the final state must recover at every node without a cold
correction or an atmosphere change. If the center cannot supply the
deficit, the original rejection path remains in force. Initialization,
predictors, mesh transfers and the EOS table are unchanged.

The synthetic regression in `check_relativistic_bsk24` exercises both
centers and checks rejection for an overdense mean and insufficient
integrated energy. A valid boosted state above the densitized mass
threshold passes unchanged.

In each failing element at steps 746 and 772, all 27 nodes recovered
without an atmosphere adjustment and the geometry was unchanged. The
absolute change in each conserved integral was at most $16\epsilon$
times the weighted sum of absolute values of that component, where
$\epsilon$ is double precision machine epsilon.

The 24-core replay used ADER-DG3, base width 8, four refinement levels,
length 384, CTT half-width 28, CFL 0.55 and regridding every four steps.
Starting from frame 64 reproduced the original six sheets and
diagnostics for frames 65–67. The full states at steps 745 and 746
matched the run with just the volume center. Steps 771 and 772 matched
an independent restart from step 771 byte for byte. Frames 68 and 69
matched the earlier fluid-limited runs, and the mass and remap budgets
passed.

Both restarts stopped at step 776 when the FO-CCZ4 spatial metric
failed its positive definiteness check. Frame 69 was the last completed
output with that version.

### A metric check between the DG nodes

The failure at step 776 occurred during algebraic projection of the
completed DG update, before regridding. At step 775 the affected element
still had positive definite metrics at every node. Its quadratic metric
polynomial could no longer be certified positive between the nodes.
The predictor fell back to a constant state in time. With zero shift,
no determinant relaxation and HLLEM faces, this leaves the conformal
metric with the explicit update
$\tilde{\gamma}^{n+1}=\tilde{\gamma}^n-2\Delta t\,\alpha\,\tilde A_{\rm TF}$.
The wave speed bound alone does not ensure that this matrix stays
positive definite. Two half steps crossed that interval but failed
at the following step.

For limited three-dimensional DG3 evolution with the hybrid Valencia
fluid and frozen shift, the solver checks the metric **after successful
nodal projection and before fluid limiting**. Fixed metrics, balanced
equilibria and magnetic models bypass this filter. The quadratic
Bernstein control matrices along each axis are

$$
L,\qquad 2M-\tfrac12(L+R),\qquad R,
$$

where $L,M,R$ are the Lobatto values along that line. The tensor-product
basis functions are nonnegative and sum to one. If all 27 control
matrices are positive definite, so is every interpolated metric.
A failed certificate flags possible underresolution. The interpolant
may still be positive definite.

Only a flagged element gets a tensor-product filter on its 58 spacetime
fields. In each direction the new controls are
$(L+M)/2,M,(M+R)/2$. Sampling them at the original nodes gives

$$
L'=(L+M)/2,\qquad M'=(L+6M+R)/8,\qquad R'=(M+R)/2 .
$$

These convex averages preserve the Lobatto sum $L+4M+R$ before
algebraic projection. The solver then enforces the determinant and
trace constraints again. A single pass does not guarantee a positive
Bernstein net after the nonlinear projection. The filter leaves the
five densitized fluid fields untouched. The usual recovery and
atmosphere checks follow. Invalid nodal metrics still raise an error.

[Hébert et al., §IV.D](https://arxiv.org/pdf/1804.02003#page=8) filter
high modes after complete DG steps in neutron star evolution.
[Džanić](https://doi.org/10.1016/j.jcp.2024.113010) treats bounds over
the whole DG polynomial. The matrix test and the averaging rule above
are specific to this implementation.

With this filter, the 24-core frozen-shift replay from frame 64 passed
step 776 and completed frame 76. At frame 69 the Hamiltonian, momentum
and first-order reduction residuals were each no larger than in the
unfiltered run. The mass and remapping checks passed. A restart from
frame 72 reproduced both sheets and the diagnostic rows for frames
73–76 and the full frame-76 checkpoint byte for byte.

A separate comparison used the smaller box (width 8, one refinement
level, length 48, CTT half-width 24) with frozen shift, CFL 0.55 and
regridding every four steps. The recorded diagnostics were identical
through step 672. At step 719, both meshes had made 16 changes and
had 2,080 active elements. The central-box RMS residuals at that time are
shown below.

| Treatment | Hamiltonian | Momentum | Reduction |
| --- | ---: | ---: | ---: |
| Unfiltered | 0.0118021 | 0.00436373 | 0.0588218 |
| Filtered | 0.00901689 | 0.00222462 | 0.0457356 |

The absolute baryon residual after floor and outflow accounting was
below $1.6\times10^{-13}$ in both cases. Both smaller-box runs then
failed the BSk24 momentum or energy check. The metric filter does
not resolve this separate fluid failure. Neither comparison establishes
long-term stability.

### A momentum-cone failure within the EOS table

The continuation of the four-level frozen-shift binary failed at step
1226. Replaying the original executable on 24 cores from the saved
frame 96 reproduced the remap history and ten sheet files through
frame 101 (step 1200), and reserialized the frame-101 checkpoint
byte for byte. The separately instrumented replay reproduced the time,
timestep, and failure at 17 digits. A focused replay from the state
before step 1224 reproduced the fatal element and confirmed the update
ordering. All raw states and traces remain on the test host.

The predictor input was recoverable, but a Picard slice failed recovery.
The constant-in-time fallback predictor was recoverable. This fallback
selects the first-order HLL Lobatto subcell volume operator, rather than
the unlimited DG volume derivative. The failing node first became
inadmissible during that volume corrector, before the exterior faces,
and remained inadmissible after faces and algebraic projection. The Bernstein metric filter did not trigger. The exception
was raised later in the atmosphere pass. The metric remained positive
definite; independent extended-precision Cholesky evaluation agreed with
the production calculation of the violated momentum bound.

For densitized unmagnetized Valencia variables $U=(S_i,D,\tau)$ the
necessary condition on the conserved state is

$$
D>0,\qquad \tau>0,\qquad
S_i\gamma^{ij}S_j \leq \tau(2D+\tau).
$$

See [Wu (2017), Eq. 14](https://arxiv.org/abs/1610.06274). With a
positive definite metric, Cholesky factorization of its inverse norm
maps this cone to a common Euclidean cone; the map depends on the
metric at each node. [Cao, Peng and Wu (2024), Eqs. 17–19 and
Sec. 3.3](https://arxiv.org/abs/2410.05000) use this idea to construct
physical-constraint-preserving GRHD DG schemes. Their cell-average
stability proof is not a proof for coupled ADER-DG3 with BSk24.
The necessary momentum condition also does not guarantee strict
recovery on the cold curve or within the tabulated EOS domain.

In the failing element, all $D/V$ were below the table maximum, all
nodes had $D$ above the atmosphere cutoff and positive $\tau$, yet the
coordinate mean and proper-volume center both failed recovery in a
nodal metric. The original nodal cold-energy deficit exceeded the
available surplus. Redistributing momentum through either common
center reduced the total cold-energy requirement enough to balance
its energy conservatively. Using the actual production quadrature
weights, the energy-balanced proper-volume center and ensuing
contraction passed strict recovery and unchanged-atmosphere checks
at every node, preserving all five weighted integrals to roundoff.
The original `rescaleTable` fallback did not reach this calculation:
it was gated on an unrecoverable node above the table maximum.

The `rescaleVolume` fallback removes only that density gate. It uses
the same proper-volume center $C_i$ as for steps 746 and 772. At fixed
$D_i,S_{i,j}$ of that center, let $T_i$ be the minimum cold-energy
solution and define the weighted deficit and surplus

$$
A=\sum_i w_i\max(T_i-C_{i,\tau},0),\qquad
B=\sum_i w_i\max(C_{i,\tau}-T_i,0).
$$

When the direct contraction fails, the existing `balanceEnergy`
requires $0<A\le B$ and distributes exactly $A$ from donors. Deficient
nodes receive $T_i-C_{i,\tau}$ and donors contribute the fraction $A/B$
of their surplus. Thus $\sum_i w_i(C'_{i,\tau}-C_{i,\tau})=0$. The
other components of the center do not change. Contraction toward the
balanced center $C'_i$ preserves $\sum_i w_i U_i$ for all five fields,
with the same factor at every node. Strict EOS recovery and no change
under the atmosphere operation are required at each candidate node.
A failed center or inadequate surplus still rejects the fallback. No
metric, EOS recovery tolerance, atmosphere threshold, predictor,
face flux, AMR transfer, or timestep is changed. The correction is not
attempted on already admissible elements.

The `momentumLimit` regression in `check_relativistic_bsk24` tests a
positive definite varying metric and a cone violation with all $D/V$
inside the table. It checks that original-node energy redistribution
is impossible, that the coordinate mean fails, and that the repaired
state is strictly recoverable with all five integrals preserved and
no atmosphere adjustment. Insufficient integrated energy must still
be rejected, and already valid states must be unchanged. The regression
failed with the original limiter in a Release build, with the same
momentum/energy exception as the production run. Both corrected GCC 15
Release and ASan/UBSan Debug focused tests passed on the development host.

The GCC 13 Release checkpoint replay from the state before step 1224
on all 24 physical cores reproduced the original whole states through
step 1225 byte for byte. The corrected run accepted step 1226 and
completed frame 102 at step 1227, passing the finite, mass-budget and
coverage checks. The minimum lapse was already below 0.1. **The next
failure was the same momentum/energy exception at step 1238, before
frame 103.** The correction establishes a conservative local remedy
for the identified step-1226 limiter gap, not a stable merger trajectory.
The original failure and both replays remain preserved on the test host.

### Limited fluid update in a common physical frame

The step-1238 replay exposed a second problem. In flat space with
stretched coordinates, the same moving gas has different densitized
conserved components at adjacent nodes. Applying the internal HLL
dissipation directly to their difference can change a stationary state
enough to make recovery fail. This construction isolates a defect in
the operator. It cannot establish the cause of the lapse and constraint
growth in the binary.

The correction applies to the limited 3D, three-node Lobatto volume
update for hybrid Valencia hydrodynamics with dynamic geometry and
frozen shift. At each end of a subcell interface, factor the spatial
metric as $\gamma=C^T C$. In normal-first order the first row of $C$
is $(n,0,0)$ with $n>0$. Use the symmetric positive square root of
the tangential metric for the tangential block. With $V=\det C$,
hold $D/V$, $\tau/V$, $C^{-T}S/V$ and the physical velocity $Cv$
fixed while mapping each endpoint to one face. Interpolate $C$,
lapse and shift linearly at fractions $1/3$ and $2/3$ along the two
successive node pairs. Each endpoint has already passed recovery.
Its physical pressure and sound speed carry over to the face without
a second EOS inversion at a rounded table endpoint.

One HLL flux enters the two adjacent updates with opposite signs.
Integrate the spatial source separately on the two paths from the
left node to the face and from the face to the right node. Holding
the local primitive fixed makes the integrands polynomials of degree
at most four because $VC^{-1}$ is the adjugate. Three-point Gauss
quadrature suffices. The curvature work, spacetime update, predictor,
external DG and mortar fluxes, recovery and rejection rules stay
unchanged. The common-frame calculation draws on
[Pons et al., equations 12–16](https://arxiv.org/pdf/astro-ph/9807215#page=5)
and [White et al., pp. 6–7](https://arxiv.org/pdf/1511.00943#page=6).
The subcell arrangement follows the Lobatto construction of
[Hennemann et al.](https://arxiv.org/abs/2008.12044). These references
do not establish a stability theorem for this combined update.

The `ValenciaFramePath` tests cover stationary stretched and sheared
coordinates, mean consistency, conservation on mixed faces, unchanged
predictor and unlimited behavior, invalid real inputs and a causal
table endpoint. Exact balance on the stationary examples does not
extend to general curved coordinates. In a separate polar-coordinate
test the central nodal mass rate retained a defect as the mesh was
refined, while integrated mass error decreased at roughly first order
on the finest pair. Forced limiting also retained the old first-order
time behavior in homogeneous expansion and contraction. A short
restart through frame 103 tests recovery at the old failure, whereas
the binary evolution must be assessed independently from its initial
data.

### A timestep bound for the frozen metric predictor

With the common-frame fluid update, an independent four-level run from
the initial data reached frame 104 (step 1215). An exact replay from
that frame failed during the nodal projection at step 1217. The same
metric had already lost positive definiteness in the volume corrector.
The face terms left those six components unchanged. An independent
higher-precision factorization confirmed the loss. The mesh did not
change at step 1216.

When the Valencia predictor failed, the coupled solver switched to
a constant-in-time predictor. For zero shift and shift gradient,
without algebraic relaxation, [Dumbser et al., Eq. (12a)](https://arxiv.org/pdf/1707.09910#page=5)
gives the conformal metric rate

$$
R = -2\alpha \left(\tilde A - g\,\mathrm{tr}(g^{-1}\tilde A)/3\right).
$$

Here $g$ denotes the conformal metric. The corrector for this fallback
is $g+\Delta t R$. Its positivity depends on the **source** as well as
the wave timestep. [Drumetz et al., Theorem 1](https://arxiv.org/pdf/2210.08842#page=12)
give eigenvalue tests for positive definite Euler updates. We use a
generalized eigenvalue test in the starting metric. In an orthonormal
frame $g+\Delta t R$ is congruent to
$I-\Delta t\,g^{-1/2}(-R)g^{-1/2}$. Let $\lambda$ be the largest
eigenvalue of the latter compression tensor $g^{-1/2}(-R)g^{-1/2}$.
For $\lambda>0$ the step must satisfy $\Delta t\,\lambda < 1$.

For DG3 define $w$ as the sum of the three directional speeds divided
by cell width and $C=\min(\mathrm{CFL}/5,1/6)$. The new inverse step
contribution is the larger of $w$ and $\lambda/5$, with the latter
rounded toward the admissible side. In particular
$\Delta t\,\lambda \le 5C \le 5/6$. The test of $g+R/(5w)$ uses
Sylvester's criterion. If it succeeds the old contribution is returned
unchanged. Otherwise bracket by doubling and bisect to adjacent
floating-point values. This keeps the old wave limit and single maximum
reduction, independently of element or locality ordering. The common
case adds one metric inverse, exponential, trace and trial matrix test
per node with no new stored fields, mesh pass or communication.

Only the three-dimensional, three-node, limited hybrid Valencia AMR
solver with dynamic geometry, frozen shift, zero shift and shift
gradient, zero determinant relaxation and no equilibrium subtraction
uses this bound. It covers the first Picard iterate and constant
fallback, with or without a fluid shock flag. It does not guarantee
positivity for later Picard sweeps or control growing constraints.
The nodal projection, spatial Bernstein filter, fluid checks and
rejection of an oversized caller-supplied step remain in effect.

The homogeneous test uses $g=I$, $\alpha=1$,
$\tilde A=\mathrm{diag}(1,-1/2,-1/2)$, cell width 24 and CFL 0.55.
The wave step of about 0.622 exceeds the collapse time 0.5. The
unmodified executable reproduced the positive-definiteness exception
after predictor fallback. The bounded step is 0.275. A separate
test uses sheared coordinates, a nonzero trace and three orientations
of compression to check the bound independently.

### Checking the time-integrated metric before face exchange

The timestep bound alone let the replay pass step 1217. At step
1235 the metric again failed during projection, before frame 105.
A second replay confirmed the volume endpoint was already invalid
and its metric was bit-identical at projection. In this element
the predictor varied in time. Positive definiteness at the Gauss
times does not imply positive definiteness of the initial metric
plus the quadrature of its rates.

Following [Dumbser et al. (2014)](https://arxiv.org/abs/1406.7416),
the solver rejects an inadmissible local trial and recomputes from
the old state. In this case the check can precede **all** face work for
the element because the HLLEM fluctuations leave the first 11 metric
and gauge variables untouched. The solver uses OctoII's existing
constant predictor and Lobatto subcells for this retry. The published
ADER-WENO subcell resolution and reconstruction are different.

In the same regime as the strain bound, save each old nodal state as
the first time slice is accumulated. Test the updated metric at the
last slice. An unsuccessful time-dependent trial restores the whole
element and recomputes both the spacetime and the Valencia volume
update once. Only the accepted predictor supplies traces. A rejected
fluid predictor is already on the constant path and gets no extra
attempt. The ordinary projection and recovery checks still apply.
This uses the worker's existing incoming face buffer until the first
face copy. It adds no mesh pass, stored element, extra face solve or
message. The successful time-dependent path incurs a local copy and
a three-minor test per node, with no repeated rate evaluation.

In the homogeneous stress test, $g=I$, $\alpha=1$, $\Theta=6.75$,
$\tilde A=\mathrm{diag}(2.5,-1.25,-1.25)$, $K=0$ and $\Delta t=0.1$.
All three final predictor samples are positive definite. The candidate
$g_{xx}$ is about $-0.0204$. The regression checks one retry per
element, the projected frozen rate, scratch reuse and unchanged fields
and traces on a shorter accepted step. It exercises both initially
limited and unlimited elements. An oversized constant step must still
fail.

The focused BSk24 regression and the six Valencia frame tests passed
with GCC 15 in optimized and Debug builds. Both used strict floating
point. Debug used AddressSanitizer and UndefinedBehaviorSanitizer with
leak detection off. All 43 general FO-CCZ4, Valencia and GRMHD tests
passed with the same settings.

Two replays of the frozen-shift binary with four refinement levels
used 24 CPU workers on MrCharlie. One started at frame 104 and the other
just before step 1235. Both produced byte-identical full states and
frame output at frame 105 (step 1238). The earlier replay passed
both failure points. The continuation is unsuitable as a physical
reference. The
Hamiltonian, momentum and first-order reduction RMS errors had
already reached 1.976, 0.909 and 0.180 respectively at frame 104.
At frame 105 they were 3.763, 2.044 and 0.2845. The minimum lapse
was about 0.000145, despite a baryon balance residual of only
$1.67\times 10^{-13}$. These safeguards address metric admissibility.
They do not establish constraint control or a stable merger.

### Local CPU predictors

For the standalone binary calculation, set `mesh.distributed = false`
before constructing `Grid<3, valencia::Coupled, 3>`. Call
`grid.stepLocal(dt, workers)` with a positive count that includes the
calling thread. The normal `step(dt)` keeps a serial predictor on each locality.
`stepLocal` rejects distributed grids. It uses at most one worker per block
and inherits the process CPU set. Reserve physical cores for the team.

Following the separation of predictors and Riemann solves in
[Charrier et al., Algorithm 1](https://arxiv.org/pdf/1806.07984#page=6),
each worker advances a disjoint set of blocks with private predictor
storage. Faces inside a block use the same worker. Workers join before
the ordered cross-block fluxes, boundary mass sum and final limiter pass.
A worker exception is rethrown after all joins. As with `step`, reinitialize
the grid after a failed in-place update.

The orbital regression above also ran with one, two and four local threads
through the first three steps. Binary comparisons against the original
serial path covered initialization, each step and the mesh change at step
two. All 63 fields in visitation order, quadrature weights, positions,
levels, times, mass and energy adjustments, outward flux and limiter
counters matched byte for byte. These are correctness checks on one
machine, with no scaling or multi-locality claim.

Run `ctest --test-dir "$build" -R '^RelativisticAMR[.]BSk24$' --output-on-failure`
after building `check_relativistic_bsk24` to exercise the cold deficit,
safe coarsening next to retained material, refinement, atmosphere
budgets and open-boundary fluxes without requiring a movie run.

## Cell-average regression (order 1)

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

The order-one 3D gauge run at width 8 and time 0.15 changed from 2,304 to 3,200 active
cells in 15 steps with one accepted layout change. The owner regression
uses a separate deterministic sequence of splits and sibling merges over
two levels. It compares every owned field and cell position against the
single-owner mesh after each update and transfer, checks all integrated
matter components across transfers and requires actual remote coarse–fine
interfaces when run on two localities. It also injects a bad metric and
a bad fluid state on one side and checks collective rejection.
