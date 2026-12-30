# Finite-distance white dwarf front tests

**Phase B remains open.** The strong planar front speeds changed by less
than 2.5% on the last refinement. The shock-to-burn separation still
tracks the grid, and neither ignition bracket survives the timestep
check. The reported 25.5% helium speed difference is reproducible,
but compares an accelerating wave to equilibrium.

These tests ask whether a finite thermal perturbation continues into initially
stationary fuel, and which measurements survive changes in the discretization.
They do not set a physical ignition radius or classify a binary merger.
[DETONATION.md](../DETONATION.md) defines the initial profiles, boundary
conditions, guard and finite-distance test. The relaxation models for the
binary have no measured impact mixture or velocity history. The optional
90/5/5 He/C/O case is a prescribed sensitivity experiment.

In the [128³ equilibrium pilot](merger_stability.md) for the isolated
primary, the first pure He zone above the
interface had ρ = 263,257 g/cm³ and T ≈ 10⁷ K. The 20 µs binary check
had no impact. Neither the upstream density of 10⁶ g/cm³ in the He
benchmark nor its hot launch follows from those data. A replay needs
the resolved incoming profiles, abundances, velocities and their time
history. A cell spanning the initial interface can mix pure He and C/O
by averaging alone. See the [separate shell tests](helium_shell_detonation.md)
for stratified helium and converging carbon shocks.

## Which speed is being compared?

[Kushnir (2019), §4.2, Table 8](https://arxiv.org/pdf/1806.01286#page=15)
gives a pure helium equilibrium Chapman–Jouguet speed of 1.5342 × 10⁹ cm/s
at 10⁶ g/cm³ and 0.2 GK. The upstream state matches the thermal slab. The
travel distance, reaction age, network and endpoint definition differ.
[Kushnir & Katz (2020), §5.2 and Fig. 14](https://arxiv.org/pdf/1912.06151#page=14)
use 178 species and a slightly overdriven wave. They find that equilibration
extends beyond a dynamical scale and the piston condition matters.

[Townsley et al. (2012), §§3–4 and Fig. 5](https://arxiv.org/pdf/1205.6517#page=5)
compare an accelerating, freely propagating aprox13 helium wave against a
truncated shock-frame calculation at its measured speed. Their upstream
density and temperature are half ours. We found no published free-wave
speed matching this slab, network and age. Following their comparison,
we separate three questions.

1. At fixed upstream state, network, launch and probe window, measure the
   change in speed with resolution. Use the finest free run as a numerical
   reference. A last-grid difference is neither an extrapolation error bound
   nor a statistical uncertainty.
2. At fixed spacing move the probes farther into untouched fuel, extending
   the domain while retaining the two-radius buffer. Check changes in
   consecutive speeds and energy. Deliberately turning the source off after
   the first passage at 4R is a separate control.
3. Test reaction structure at the measured last-interval speed. The shock
   calculation takes this speed as input. It cannot determine the velocity
   error. A second network at identical spacing tests sensitivity to input
   physics, with numerical error still present in both runs.

## Diagnostics

`tests/detonation/front.hpp` gives the planar and shell experiments a common
four-passage convention. The planar front is the outermost interpolated
crossing of twice the upstream pressure. Its reported speed is already
relative to the upstream fluid. A moving flow needs the integrated upstream
motion removed. A curved wave also needs the appropriate swept column.
The observed coordinates and times enter all three interval speeds and
the end-to-end speed. Missing transit gives zero speed and a probe count
below four. The CSV field `failed` lists failed checks by probe number
starting at one. A failure may indicate variable speed or contamination
by seed material even when the wave releases substantial heat.

The separation uses the nearest cell centre behind the shock with less than
1% initial seed, over 10¹⁷ erg/g of tracked heat and He < 0.75 or C < 0.25.
If no qualifying cell lies within 1.5R, the driver reports the front
coordinate as a sentinel. Divide a measured lag by the local cell width
before interpreting its trend. A constant lag in cells means a shrinking
distance in cm. The original band 0.5–1.5R behind the shock is mass
weighted. Its heat per gram and residual fuel sample several reaction ages.
The difference of global heat between two probes per swept mass includes
burning of older ash.

For the slab only, record the shock position x and time on first passing
9.5R. Integrate density from the reflecting wall to x, including the
partial cell at the crossing. At the 10R passage locate the cell containing
the same column. No mass flux at the wall and planar symmetry make this
a material coordinate. Report its initial offset from ρ₀x in units of
upstream fine cell mass, initial and final fuel and heat, and the speed
over this shorter interval.
Use the measured time difference as the age since shock passage. The
extended domain shifts both positions by the same amount. Numerical
mixing and the finite thickness of the pressure jump limit this estimate.
The parcel may still be in a cell vetoed by the source guard. The final sensor
state and fuel in both adjacent cells show the scale of sampling sensitivity.
Adjacent cells have different reaction ages.

`steady` starts with the same fuel, Helmholtz EOS, 0.2 GK upstream state,
network and measured 8R–10R speed. The one-zone calculation holds the
immediate post-shock density fixed and follows self-heating for this age.
The shock-frame calculation enforces mass, momentum and energy conservation
along its subsonic branch. Repeat with 0.005 and 0.0025 limits on accepted
increments. If the strong root is lost, `truncated=1` marks the last
accepted state at the reported earlier age. Exclude it from matched-age
residuals. No sonic continuation or replacement speed is imposed.

## Reproduction

Use a fresh standalone build per network, with the pinned dependencies
listed in [NUCLEAR.md](../NUCLEAR.md) and an appropriate mathlib path.
The groups are independent and serial. Each writes CSV to stdout and
the literal planar arguments to stderr.

```sh
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoii_front_XXXXXX)
for net in aprox13 he-burn-19am; do
    cmake -S tests/detonation -B "$b/$net" -DCMAKE_BUILD_TYPE=Release \
        -DMATHLIB_INCLUDE_DIR="$MATHLIB_INCLUDE_DIR" -DOCTOII_NUCLEAR_NETWORK="$net" \
        -DCMAKE_CXX_FLAGS="-fno-fast-math -ffp-contract=off"
    cmake --build "$b/$net" --target planar steady -j1
    ctest --test-dir "$b/$net" -R '^Detonation[.](Guards|Structure)$' --output-on-failure
    python3 tests/detonation/convergence.py "$b/$net" network --network "$net" > "$b/$net.csv"
done
for group in front controls control_policy policy gradient distance; do
    python3 tests/detonation/convergence.py "$b/aprox13" "$group" > "$b/$group.csv"
done
```

Repeat the aprox13 build with Debug in a separate directory. The original
eight planar arguments retain their meanings. `edge6` and `edge8` replace
`amr` with a fixed transition from fine to twice as wide cells at 6R
or 8R. The optional ninth argument `unmask` allows reactions in captured
shocks while retaining the sensor for classification. This is a sensitivity
test only. [Papatheodore & Messer (2014)](https://doi.org/10.1088/0004-637X/782/1/12)
show how shock burning can alter propagation in unresolved carbon.
A final integer changes domain length in R. The probe window always ends
2R before the outer boundary.

## Production DG comparison

The optional target uses the production 3D RK3 Helmholtz solver, modal
limiter, isotope transport, Strang half steps and subcycling, without gravity
or forcing. The production mesh validates complete cubic coverage. Place
a thin slab across the periodic seam of a cube of side 8R. Two fronts move
away from the seam. Resolve R with the same number of fine cells in both
runs. The mixed mesh is fine out to 2R on each side, then coarse. The
control is fine throughout. Initialize identical species before disabling
the network for the inert runs. Use the default crossing cap 0.1 for the
reacting runs.

```sh
cmake -S . -B "$b/mesh" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
    -DOCTOII_BUILD_MMS=OFF -DOCTOII_HELMHOLTZ=ON -DOCTOII_NUCLEAR_NETWORK=aprox13 \
    -DCMAKE_PROJECT_octoII_INCLUDE="$PWD/tests/detonation/slab.cmake" \
    -DCMAKE_CXX_FLAGS="-fno-fast-math -ffp-contract=off"
cmake --build "$b/mesh" --target detonation_slab -j1
ctest --test-dir "$b/mesh" -R '^Detonation[.]Slab$' --output-on-failure
```

The first two optional arguments are fine cells per R (1 through 4) and
duration in units of R/(10⁹ cm/s), up to 2. A third can select `he`, `co`
or `both`. A fourth selects `live`, `inert`, `both` (the default pair) or
`coast`. An optional fifth argument selects `mixed`, `uniform` or `both`
for independent runs. A run lasting at least 0.02 in these units
synchronizes at 0.02 on either mesh. The coasting test requires a longer run, disables
burning at that synchronization and checks the remaining fuel integral
on every subsequent step. Compare the same launch on the two meshes.

```sh
for source in inert coast live; do
    "$b/mesh/detonation_slab" 1 2 he "$source"
done
```

The short default checks the initialization and first synchronized steps.
The reported front uses transversely averaged pressure.
The initial threshold location need not equal R. The 2R and 2.5R passage
times interpolate first outward crossings between synchronized solutions.
Their difference gives a local speed relative to stationary upstream fuel.
A missing crossing or speed is zero. The final mask count is for live runs
only. It counts cells, including both sides, at the last synchronization.
`depleted_R` is the outermost cell centre beyond R passing the fuel cut,
zero when absent. This 3D indicator has no seed tracer or transported heat.
Depleted cells may contain displaced seed.
`consumed` and `heat` integrate the two sides and divide by twice the area,
in g/cm² of He or C lost and erg/cm² respectively. The opposite plane is
only 4R away. The transit interval is narrower than a single fine cell
when R spans one fine cell. In this regime an interpolated speed is
only a measure of pressure motion. No such measurement can satisfy the
4R–10R planar criterion.

### Three-dimensional startup and interface checks

On Sagan at `2ae93f6f`, GCC 15, we checked the optional CMake target
generation and compiled the driver against existing production CPU
libraries with the same flags and dependencies as `amr_detonation`.
Release used `-O1 -DNDEBUG`, strict floating point and one HPX worker.
The solver was built with APEX support, profiling disabled at runtime.
Neither a GPU path nor multiple localities were tested. We added the
mesh selector at `7740e989` to finish the interrupted uniform live run.
All other driver dependencies matched. The filtered mixed helium inert
startup reproduced the original output exactly.

At one fine cell per R, the mixed layout has 288 cells and the
uniformly fine layout has 512. The default duration is 0.4 ms in He
and 4 µs in C/O. All eight Release cases completed one synchronization,
with two fine steps on the mixed mesh and one on the uniform mesh.
The absolute energy residual after subtracting integrated heat was
below 8.1 × 10⁻¹⁵ of initial energy. The inert runs conserved the
fuel column and added no heat.

| Fuel | Mesh | Initial x/R | Inert x/R | Live x/R | Fuel consumed (g/cm²) | Live heat (erg/cm²) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| He | Mixed | 1.273695 | 1.276354 | 1.276512 | 9.58534 × 10⁹ | 5.71453 × 10²⁷ |
| He | Uniform | 1.273695 | 1.276355 | 1.276513 | 9.58544 × 10⁹ | 5.71458 × 10²⁷ |
| C/O | Mixed | 0.909934 | 0.909504 | 0.909797 | 2.12105 × 10⁹ | 4.02317 × 10²⁶ |
| C/O | Uniform | 0.909934 | 0.909504 | 0.909796 | 2.12105 × 10⁹ | 4.02317 × 10²⁶ |

The C/O pressure marker initially retreats despite positive heat release.
Neither fuel reached 2R or met the depletion cutoff outside R in this
short test.

Extending He to 40 ms puts the threshold near the coarse–fine interface.
The pulse stops at 0.4 ms. Its heat and consumed column stayed equal to
the corresponding live startup values to the precision shown above.

| Source | Mesh | Synchronized steps | Fine steps | Final x/R | First 2R (ms) |
| --- | --- | ---: | ---: | ---: | ---: |
| Inert | Mixed | 9 | 18 | 2.00328 | 39.879 |
| Inert | Uniform | 17 | 17 | 1.86131 | — |
| Pulse | Mixed | 9 | 18 | 2.00541 | 39.799 |
| Pulse | Uniform | 17 | 17 | 1.86196 | — |
| Live | Mixed | 16 | 32 | 2.04116 | 38.493 |
| Live | Uniform | 32 | 32 | 1.89556 | — |

In the mixed live case the source added 3.90817 × 10²⁹ erg/cm² and
consumed 4.13968 × 10¹¹ g/cm² of He. At the final synchronization 160 of
288 cells were masked. The uniform live case released 4.90204 × 10²⁹
erg/cm², consumed 4.97166 × 10¹¹ g/cm² and masked 256 of 512 cells.
The mixed case thus released 20.27% less heat and consumed 16.73%
less helium, even though its pressure marker advanced farther.

Burning advanced the marker by 0.038R on the mixed mesh and 0.034R
on the fine mesh relative to each inert run. Changing the mesh in
the inert case alone moved the marker by 0.142R. This comparison
includes differences in interpolation, spatial discretization and
local time stepping. The mixed inert and
pulse markers both passed 2R when their uniformly fine controls did
not. They demonstrate that crossing this interface does not establish
reactive propagation. None of the six waves reached 2.5R or met the
depletion cutoff beyond R. The speed and shock-to-burn separation in
three dimensions therefore remain unmeasured. The C/O tests cover
startup only. A propagation study needs more cells per R, more distance
in untouched fuel and measurements at successive spacings.

### Combined check after the species transport update

At `f98d04cc`, Debug with ASan and UBSan completed seven of the eight
startup runs. The output matched Release exactly for the four He runs,
both inert C/O runs and the reacting mixed C/O run. The uniform live
C/O run was still computing when the 30-minute allocation ended. The
earlier Debug pilot on older libraries also ended at its allocation
limit after the four He runs. Neither incomplete set counts as a pass
of the full Debug suite.

After `4842bb14` changed species storage, flux computation and AMR
stepping, we rebuilt the driver at `37ccf062` with the updated CPU
libraries. We checked 256 source inputs, the generated network headers,
the compile and link recipes, and the ten project archives per build.
The new libraries used GCC 15 without APEX, strict floating point,
Release `-O2 -DNDEBUG` and Debug `-O0 -g0` with ASan and UBSan. The
eight Release startup rows matched the earlier Release output exactly.
The six default He and inert C/O cases matched in both new builds.

For an additional bounded live C/O check, run the following in each
configuration. The first two lines select the six default cases above.

```sh
"$b/mesh/detonation_slab" 1 0.02 he
"$b/mesh/detonation_slab" 1 0.02 co inert
"$b/mesh/detonation_slab" 1 2e-6 co live
```

At 0.4 ns both live C/O meshes gave the same printed values in Debug
and Release, with 2.12124 × 10⁵ g/cm² of carbon consumed and
4.02250 × 10²² erg/cm² of heat. This short interval checks the split
reaction update. It is 10,000 times shorter than the 4 µs default
and does not resolve the earlier timeout. The 40 ms helium results
above were obtained before the species update. We have no updated
long-transit comparison or 3D resolution trend.

## Audit of the original aprox13 controls

Recomputing the 4R–10R speed from the archived 48-cell helium passages
gives (200122754.059 − 80130130.9761) cm divided by
(0.177209023485 − 0.0722225367388) s, or 1.142933979 × 10⁹ cm/s.
Relative to Table 8 this is −25.503%. The 4–6, 6–8 and 8–10R speeds
are 1.09754, 1.14972 and 1.18489 in the same units. The wave is still
accelerating. Band He falls from 0.4182 at 4R to 0.3554 at 10R.
Heat per gram of helium consumed in those bands ranges from 1.512 to
1.514 × 10¹⁸ erg/g. The low band heat per gram of *total* material tracks
the incomplete consumption. That correlation alone gives no velocity law.

The table uses the same adaptive slab launches, CFL 0.7 and cap 1 as
the original survey. Speed is in 10⁹ cm/s. Heat is the total per unit
area at the last passage. Consumption is the fraction of initial He or
C depleted in the last band. The lag is the first fresh reacted cell
behind the pressure crossing, measured here in finest cells and cm.

| Fuel | Cells/R | Speed | Lag/dx | Lag (cm) | Consumption | Heat (erg/cm²) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| He | 12 | 1.08054 | 3.64 | 6.063 × 10⁶ | 0.62270 | 1.9223 × 10³² |
| He | 24 | 1.11971 | 3.88 | 3.230 × 10⁶ | 0.63935 | 1.9905 × 10³² |
| He | 48 | 1.14293 | 3.79 | 1.581 × 10⁶ | 0.64458 | 2.0192 × 10³² |
| C/O | 12 | 1.02520 | 3.56 | 5.936 × 10⁴ | 0.999918 | 1.1549 × 10³¹ |
| C/O | 24 | 1.07525 | 3.57 | 2.974 × 10⁴ | 0.999923 | 1.2058 × 10³¹ |
| C/O | 48 | 1.10261 | 2.91 | 1.212 × 10⁴ | 0.999921 | 1.2336 × 10³¹ |

Relative to the finest result, the last speed changes are 2.03% (He)
and 2.48% (C/O). The total heat changes by 1.42% and 2.26% respectively.
The lag in cm changes by over 100% for both fuels even as it stays within
a few cell widths. The measured separations are grid dependent. In
particular the small last speed change cannot be subtracted from the
25.5% difference and the rest assigned to network physics.

## Repeat on the current implementation

On Sagan, at base `ef80402c`, GCC 13, strict floating point as above,
Release `-O3 -DNDEBUG` and Debug `-O0 -g0`, both Guards and Structure
passed in both builds. The 6-cell/R helium inert blast with a fixed
transition at 6R produced identical text. The six Release runs reproduced
the speeds, lags, band consumption and integrated heats in the table
above to the precision shown. The 48-cell helium speed was
1,142,933,979.43 cm/s. Both fuels passed at every spacing.
All six source shutoffs and all six inert blasts at 6, 12 and 24 cells/R
failed the propagation test. Heat added after shutoff was zero in every
case. Inert helium reached all four probes at 0.3391, 0.3482 and 0.3533
× 10⁹ cm/s respectively. Inert C/O never reached 4R. The shutoffs
reached 10R with mean speeds between 0.6165 and 0.6632 × 10⁹ cm/s.
A pressure crossing alone would misclassify these controls.

### What a material element actually burns

The following comparison uses the measured 8R to 10R speed as input to
the shock calculation. Ages are in ms, heat in 10¹⁷ erg/g. X denotes the
absolute mass fraction of He or C. The free and constant-density columns
sample the same elapsed time. The final two columns give the earlier end
of the shock-frame calculation at the tighter step limit.

| Fuel | Cells/R | Age | Free X | Free heat | Fixed density X | Fixed density heat | Last age | Last X |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| He | 12 | 8.489 | 0.8932 | 1.616 | 0.3329 | 10.098 | 5.821 | 0.5365 |
| He | 24 | 8.714 | 0.5775 | 6.395 | 0.3282 | 10.170 | 7.103 | 0.5066 |
| He | 48 | 8.465 | 0.5346 | 7.044 | 0.3312 | 10.124 | 8.187 | 0.4856 |
| C/O | 12 | 0.09258 | 0.2631 | 2.638 | 0.0000646 | 5.230 | 0.00629 | 0.000911 |
| C/O | 24 | 0.08990 | 0.0000945 | 6.172 | 0.0000604 | 5.086 | 0.00623 | 0.000962 |
| C/O | 48 | 0.09081 | 0.0000655 | 6.247 | 0.0000568 | 4.995 | 0.00795 | 0.000806 |

At 12 cells/R both tracked cells are still flagged as shocked at the
last sample. At 24 and 48 neither is flagged. The finest He marker
started at X = 0.999999 with an offset of −0.018 upstream cell masses.
Its neighbors finish at 0.518 and 0.555. The finer mesh changes the
tracked He by 0.043 compared with the 24-cell result. This sensitivity
is much larger than the 0.005 difference in band He. A fixed-density
burn omits expansion and the grid reaction guard, so its additional
He consumption cannot all be assigned to numerical delay.

The strong branch failed to continue to the sampled age in all six cases
at both increment bounds. On the finest meshes, halving the bound changed
the last accepted age by 0.021% for He and 2.58% for C/O relative to the
tighter integration. Comparing the last shock-frame state to the later
free state as if they had the same age would bias the result. The
pressure marker speed over its own shorter transit differed from the
8R to 10R speed by +0.90% for He and −0.26% for C/O.

### Matching the speed over the parcel's own transit

Repeat the reference calculation using `free_D_local` and `free_age`
from every row in `front.csv`, without changing the initial slab or
any guard. For example, for He at 48 cells/R,

```sh
for bound in 0.005 0.0025; do
    "$b/aprox13/steady" he 1195533219 0.00846517745202 "$bound"
done
```

Only this one of the six trajectories reaches the target age, at both
increment bounds. The tighter-bound result gives the following comparison
at 8.46518 ms and 1.19553 × 10⁹ cm/s. The distance is from the shock
to the tagged mass coordinate. It differs from the threshold lag above.

| Model | X(He) | Heat (10¹⁷ erg/g) | Distance (km) |
| --- | ---: | ---: | ---: |
| Free wave | 0.53458 | 7.0438 | 37.072 |
| Steady, same network and age | 0.47830 | 7.8953 | 43.368 |
| Constant density, same age | 0.33070 | 10.1312 | — |

Halving the step bound changed the steady X(He) by 0.000144 and both
heat and distance by less than 0.04%. The free calculation releases
10.79% less heat at this mass coordinate and places it 14.52% closer
to the shock than the steady solution. Even the free cell on the
more processed side has X(He) = 0.518. This is evidence for a difference
in the reaction history at fixed network. The reference assumes a
constant shock speed and steady downstream flow, while the free run
accelerates and has a broadened, partially masked front. The 0.90%
speed change between measurement windows decides whether the steady
comparison even reaches this age. No part of this test independently
predicts the terminal speed.

### Changing the measurement window and network

For pure He at fixed resolution, the mean speed increases when the
measurement moves from 4–10R to 10–16R. The later interval speeds are
still rising. All speeds below are in 10⁹ cm/s.

| Cells/R | Early mean | Late mean | Change | 10–12R | 12–14R | 14–16R | Last band He |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 1.08054 | 1.19301 | +10.41% | 1.17031 | 1.19346 | 1.21613 | 0.35682 |
| 24 | 1.11971 | 1.21931 | +8.89% | 1.19959 | 1.22132 | 1.23759 | 0.34144 |

The later 24-cell result is still 20.53% below the equilibrium reference.
The time and distance dependence is larger than the last grid change
in the original window. For example, gas in the 48-cell band at 10R
has released only about 65% of the reference equilibrium heat per gram.
Neither the late-window speed nor the 4–10R measurement is a terminal
velocity.

The following trials change only the network for a given composition,
using the same 12-cell/R AMR slab, mask, CFL 0.7, cap 1 and 4–10R
interval. The 19-isotope network includes the proton bypass. Swept
heat is in 10¹⁸ erg/g.

| Fuel | Network | Speed | Swept heat | Last band He |
| --- | --- | ---: | ---: | ---: |
| He | aprox13 | 1.08054 | 1.10924 | 0.37730 |
| He | he-burn-19am | 1.07872 | 1.11384 | 0.37646 |
| He/C/O | aprox13 | 1.08046 | 1.06115 | 0.34579 |
| He/C/O | he-burn-19am | 1.07798 | 1.06266 | 0.34429 |

All four pass. The network change shifts the mean by −0.17% and
−0.23% respectively. This tests only two reduced networks on a coarse,
strongly ignited slab. It cannot bound the error relative to a large
network, or the effect on a marginal ignition.

### Timestep, reaction and mesh dependence

One change per row from the 12-cell/R reference. A failed row still
has a measured speed when all four passages occur. A pass tests only
this finite distance.

| Change | He speed | He verdict | C/O speed | C/O verdict |
| --- | ---: | --- | ---: | --- |
| Reference | 1.08054 | pass | 1.02520 | pass |
| CFL 0.35 | 1.06425 | pass | 0.99424 | pass |
| Cap 0.1 | 0.56356 | fail | 0.50141 | fail |
| Cap 0.2 | 0.84202 | fail | 0.57324 | fail |
| Cap 0.5 | 1.07747 | pass | 0.98251 | pass |
| Allow shock burning | 1.13958 | pass | 1.09106 | pass |
| Fixed transition at 6R | 1.05024 | pass | 0.97755 | pass |
| Fixed transition at 8R | 1.09761 | fail | 1.02176 | pass |
| Uniform fine | 1.08054 | pass | 1.02328 | pass |

The moving mesh and fine control agree in speed to 0.2% for both fuels.
This agreement does not extend to a fixed transition. He at 8R narrowly
fails the 15% spread test (16.17%) with X(He) = 0.484 in the last band.
The 6R transition passes with 10.16% spread. Changing the location of
coarsening also changes the length of the coarse part of the trajectory.

With the mask off, He and C/O speeds rise by 5.46% and 6.42% and the
measured gaps shrink to 0.157R and 0.054R. Halving the CFL lowers speeds
by 1.51% and 3.02%. At cap 0.1 neither strong reference slab passes.
At 0.2 the He speed spread reaches 67% despite substantial final
consumption. These runs change the numerical treatment of burning while
keeping the network and initial data fixed. They show resolution and
source-treatment bias. Do not select a cap or a mask by whether a run
ignites.

The remaining 20 negative controls repeat the inert and shutoff
experiments with half CFL, each fixed transition, or uniform fine cells,
plus source shutoff at cap 0.1 or without the shock mask. All fail.
The inert C/O waves still do not reach 4R. All other negative controls
reach 10R. The largest absolute normalized conservation residual across
all 76 planar runs was 2.79 × 10⁻¹³ or less. There were 28 passes, counting
the repeated pure-He reference case in both of the
independent groups. A failed propagation criterion is a measured outcome.
An integration or conservation failure would stop the sweep.

### Marginal linear gradients

The coarse cell widths are 5 km for He and 25 m for C/O. The timestep
check keeps the coarse mesh fixed. Both refinements keep CFL = 0.7.
Each column compares the two radii at a common physical spacing.

| Fuel | R | Coarse | Coarse, CFL 0.35 | Half width | Quarter width |
| --- | ---: | --- | --- | --- | --- |
| He | 60 km | fail | fail | pass | fail |
| He | 70 km | pass | fail | fail | fail |
| C/O | 300 m | fail | fail | fail | fail |
| C/O | 400 m | pass | fail | pass | pass |

The coarse He ordering reverses at 2.5 km and both endpoints fail at
1.25 km. All He gradients reach 10R. At 2.5 km and 70 km radius
the first probe lacks a compressive shock, even though subsequent speeds
satisfy the spread test. On the finest grid the 60 km wave travels at
0.214, 1.137 and 1.146 × 10⁹ cm/s over successive intervals. The latter
two alone would obscure the first interval. Even the coarse 70 km case
fails the half-timestep test with 15.158% spread. No monotone ignition
bracket survives.

C/O at 300 m never reaches the first probe. The 400 m case passes at
all three spacings at CFL 0.7. At CFL 0.35 its pressure crossing advances
only to 1.596R on the coarse grid. Thus 300–400 m is a conditional
bracket at CFL 0.7 and remains unresolved under timestep variation.
There is no evidence here for transferring either radius to a merger.
