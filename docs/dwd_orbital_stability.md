# Detached Double_Det endpoint budgets

The [coupled smoke controls](merger_stability.md#coupled-smoke-mesh) fail
both the surface temperature and angular momentum checks. The [historical
pilot](supernova_validation.md#historical-pilot) used the 338f224c base
with 41 overlaid files. The first two budgets below use its saved
Release outputs. The [new controls](#fresh-passive-control-on-23437da3)
use the shared constants. The runs are too short to demonstrate an
independent orbit or measure production performance.

## Reproduction

Use the Python environment described in [the stability
guide](merger_stability.md#reproduce-the-diagnostics). The native reader
uses the pinned Microphysics sources for the tracer isotope names. Set
`OCTOII_VALIDATION_ARCHIVE` to the directory containing `Release`. The
archive remains private. The optional archive test verifies the manifest
and the 20 files it uses before analyzing each case. These files predate
the [shared constants](physical_constants.md). Only in this hash-pinned
test, integrate the two radial density profiles to recover their original
mass unit in grams and require agreement. The ordinary command-line
reader always validates new profiles against the current shared solar mass.
With no archive the analytic tests run alone.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B tests/check_orbital_budget.py
python3 -B -O tests/check_orbital_budget.py
```

For **new runs** set `cases` to the output of the matching reduced CPU
controls. Keep the archival outputs separate.

```sh
python3 -B -m tools.supernova.orbital_budget "$cases/passive_one" --drive-km-s 0 --passive --tracer 11
python3 -B -m tools.supernova.orbital_budget "$cases/passive" --drive-km-s 0 --passive
python3 -B -m tools.supernova.orbital_budget "$cases/active" --drive-km-s 0
python3 -B -m tools.supernova.orbital_budget "$cases/reference" --drive-km-s 100
```

These are expectations on a closed history. They do not change the solver.
The default sample follows the ID with the greatest increase over its
own initial temperature. The report distinguishes the peak cycle from
the last checkpoint. Use `--tracer` to compare the same ID through
different endpoints. Both ID numbers and storage offsets are zero based.

## What changed at the hot seed

In the passive, undriven run seed 11 started at (−7500, −7500, 2500) km.
Its initial temperature was 10.00004 MK. At 20 µs its sampled temperature
was 45.22655 MK. The density rose from 72.14946 to 78.59101 g/cm³.
The endpoint has the same cell center and volume as the initial seed.
The recorded sample comes from the evolving **cell mean** in
[`captureHydro`](../include/supernova_hydro.hpp), while the saved seed
fractions remain those at time zero. The endpoint cell now has
91.94326% He, 4.02837% C and 4.02837% O. The change in temperature
therefore cannot be interpreted as following a parcel of pure helium.

For an endpoint density gain Δρ > 0, compare the signed changes in
partial density and internal energy density divided by Δρ with the
densest equally sized face neighbour at seeding. Seed 12 was at
(−7500, −2500, 2500) km with ρ = 1.205764 × 10⁶ g/cm³ and T = 10.00005 MK.

| Quantity | Net gain per gram | Initial neighbour 12 |
| --- | ---: | ---: |
| He mass fraction | 0.017026 | 0.016945 |
| C mass fraction | 0.491487 | 0.491528 |
| O mass fraction | 0.491487 | 0.491528 |
| Internal energy (erg/g) | 4.53601 × 10¹⁶ | 4.58907 × 10¹⁶ |

A comparison with a two-parcel mixture separates the energy already
carried by the dense gas from conversion of relative kinetic energy.
Let subscript 0 denote the seed, 1 the endpoint cell and d the initial
neighbour. Compare the observed excess \(\rho_1(e_1-e_0)\) to

\[
  \Delta\rho(e_d-e_0) +
  \frac{\rho_0\Delta\rho}{2\rho_1}\,|v_d-v_0|^2.
\]

The first term alone is 101.19% of the observed excess. Both initial
temperatures are close to 10 MK, yet the neighbour carries about 49
times as much specific internal energy. Averaging conserved quantities
across a steep density jump and then recovering a single temperature
can produce a large apparent rise. The initial [restriction
routine](../src/dwd_merger.cpp) already reevaluates the cold curve for
that reason. For related sensitivity of stellar mapping to the equation
of state see [Katz et al. §3.1](https://arxiv.org/pdf/1512.06099#page=13).

This comparison uses **net** changes. Inflow and outflow, pressure work,
gravity work and the changing upstream state are unresolved in these
snapshots. The remainder can have either sign. No term is removed
from the temperature, energy or ignition checks.

The tracer moved 21.44 m in a 5,000 km leaf. At 10 µs the first term
accounts for 100.37% of the excess at the same ID. At 20 µs the observed
excess is 2.86160 × 10¹⁷ erg/cm³. The two terms give 2.89578 × 10¹⁷ and
4.99450 × 10¹⁵ erg/cm³, leaving −8.41269 × 10¹⁵ erg/cm³.

## Angular momentum

The [DG mode ordering](../include/dg/dg_tables.hpp) starts with 1, z, y, x.
For a leaf of width \(h\), centered at \((x_c,y_c,z_c)\), with momentum
density coefficients \(s_{i,m}\), its contribution is

\[
  J_z=h^3(x_c s_{y,0}-y_c s_{x,0})
       +\frac{h^4}{6}(s_{y,3}-s_{x,2}).
\]

The factor 1/6 follows from \(x-x_c=h\xi/2\) and
\(\langle\xi^2\rangle=1/3\). Higher Legendre modes are orthogonal
to the position weight. The first term measures the contribution of
cell means, the second the contribution within cells. Neither is the
binary's orbital or spin angular momentum alone.

The [regression restriction](../src/dwd_merger.cpp) sets all nonconstant
coefficients to zero initially. This allows the initial total to serve as
the initial mean contribution **for these cases only**. Each entry below
is in 10⁴³ g cm²/s. The last column includes outward flux and subtracts
the signed drive impulse.

| Case | Time (µs) | Change from means | Linear modes | Drive | Residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| Passive | 10 | +4.03677 | −12.28021 | 0 | −8.24345 |
| Passive | 20 | +8.07300 | −24.39579 | 0 | −16.32278 |
| Reacting, undriven | 20 | +8.07300 | −24.39579 | 0 | −16.32278 |
| Reacting, 100 km/s | 20 | +6.04421 | −24.39579 | −2.02879 | −16.32278 |

The largest outward angular momentum integral was 9.434 × 10²⁸ g cm²/s. The reacting and passive histories show zero integrated
nuclear heat. The driven ratio is 8.045575. A zero impulse has no ratio.
All four final patch tables match. The archive does not establish the
layout at every internal stage.

Substituting \(s_{i,0}\rho_m/\rho_0\) for each linear momentum mode
separates the part from translating the density polynomial at the mean
velocity. In the passive endpoint that part contributed −3.36913 × 10⁴⁴
and the remaining momentum slopes contributed +9.29552 × 10⁴³ g cm²/s.
The low-density gas below 1 g/cm³ accounts for only −1.04508 × 10⁴²
g cm²/s of the final linear contribution. Omitting slopes would
reverse the sign of the inferred drift.

[Schaal et al. §2.6](https://arxiv.org/pdf/1506.06140#page=5) derive the
angular momentum identity for DG transport and explain how changes to
linear modes can break it. [Angular Momentum Conserving Limiters for the
Euler Equations](https://doi.org/10.1080/10618562.2024.2361722) describes
a correction for two Euler limiters. I found no demonstration of this
correction with a Helmholtz mixture and OctoII's subcycling and
gravity-work limiter. In OctoII the
[AMR step](../src/amr_hydro_step.ipp) gates moment restoration on
[`hasTracer`](../include/amr_hydro.hpp), which excludes Helmholtz.
The [gravity kicks](../include/amr_gravity.hpp) correct the resultant
force and torque, then [gravity work](../include/amr_gravity_work.hpp)
can trigger further limiting. The stored linear contribution is a
net moment. Measuring the amount removed by a limiter requires
before-and-after samples.

## Fresh passive control on 23437da3

The shared constants changed between the archived run and this build.
At the original seed location, for example, the new starting density
is 72.307 g/cm³. Keep comparisons on one build. I used GCC 15 Release
with `-O1 -DNDEBUG -fno-fast-math -ffp-contract=off`, local HPX with
one worker, APEX compiled in but disabled, the aprox13 network,
Helmholtz EOS and James boundaries. The SCF width is 64, hydro widths
are 8 and 16, gravity width is 16, the box is 80,000 km across and
there are 1,184 leaves. Starting from the repository root, use a fresh
directory for each run.

```sh
export APEX_DISABLE=1 OCTOII_CUDA=0
"$build/dwd_merger" --hpx:threads=1 --hpx:use-process-mask \
    --run.configFile="$PWD/benchmark/dwd_merger/smoke.ini" \
    --dwd.directory="$cases/passive" --run.finalTime=2e-5 --dwd.dt=1e-5 \
    --dwd.steps=2 --dwd.comparison=true --dwd.driveKmS=0 --dwd.burning=false
```

The largest temperature rise was **35.171654 MK** (ID 4). To compare
the same volume with the historical result, follow the cell centered at
(−7500, −7500, 2500) km. That cell gained 6.44089758 g/cm³. The dense
neighbour at (−7500, −2500, 2500) km contributed 6.44036298 g/cm³,
or 99.992% of the net gain. Summing all six signed face transfers
recovers the change in the cell mean. Internal energy density rose by
2.92155 × 10¹⁷ erg/cm³. Settling gravity work **removed** about
4.11 × 10¹³ erg/cm³. Neither gravity kick appreciably changed the
internal energy. Neither regridding nor burning contributed to the
increase in this run.

The tracer and mean measurements thus show actual changes to the
conserved gas in this volume, with a different mixture after transport.
A displacement of metres does not let a cell-mean tracer distinguish
adiabatic compression, pressure work, shock heating and mixing on
scales below 5,000 km. In particular, these observations do not justify
resetting the temperature or subtracting a donor estimate.

### Accepted angular momentum budget

A separate test build sampled the same accepted steps in a private
instrumented copy of the three-dimensional Helmholtz RK operator and
driver. Its profiles, CSV, tracers and every checkpoint dataset and
attribute matched the normal executable bit for bit. There were no
retries. The measurement sums the two terms in the DG identity with
extended precision, converting code units by multiplying by
`densityUnit * velocityUnit * length^4`.

For each fine substep, compare **only** the completing levels before
and after the endpoint slope limiter, then again after admissibility
checks. Waiting parents have not reached their endpoints. Include both
fine substeps, and count the parent once. Only after synchronization
compare the final species update and its plasma check. Subtract all
these changes from the total hydro update to isolate the remaining
transport contribution. Intermediate RK predictor changes are not
endpoint impulses.

| Operation over both 10 µs steps | Signed change in Jz (g cm²/s) |
| --- | ---: |
| First and second kicks combined | +6.70 × 10³⁴ |
| Hydro transport excluding endpoint limits | −1.86 × 10³⁴ |
| Endpoint slope limiter | −1.63229670 × 10⁴⁴ |
| Substep admissibility | −1.00538 × 10⁴¹ |
| Species update including its final plasma check | +1.24562 × 10⁴¹ |
| Gravity work, regrid requests, burning and drive | 0 |
| **Net** | **−1.63205646 × 10⁴⁴** |

The outward angular momentum was 9.40 × 10²⁸ g cm²/s. Differences at
the 10³⁴ scale are near roundoff against an initial 6.16 × 10⁵⁰.
The net relative angular momentum defect is 2.6502 × 10⁻⁷.
Peak relative mass and energy residuals were 1.82 × 10⁻¹⁶ or less
and 8.04 × 10⁻¹⁶ or less, respectively. The run covers 2.478 × 10⁻⁷
turns. It cannot establish orbital stability.

## Independent isolated-star checks

I used the separate shell mapper under development by the
`dwd_shell_resolution` team (source SHA-256 beginning `561b18de`,
declaration `dbb895f5`). Its mapping is different from the regression
driver above. For each of two gravity widths and two limiter treatments,
I solved the binary once at SCF width 64. I tagged the same 1,184 leaves
from **both** stars even when retaining only one component. For the
single-star checks I kept the position and internal motion and either
retained or subtracted the component's bulk velocity. An isolated
component of this distorted binary is not a newly relaxed spherical star.

The following are maxima of the final minus initial **cell-mean** EOS
temperature over fixed leaves with initial density at least 1 g/cm³,
after two undriven, reaction-free 10 µs steps. There were 92 such leaves
in the binary, 28 in the primary and 64 in the secondary. The gravity
comparison changed only the field width. The no-gravity column used
hydro alone. All columns used the original limiter.

| Retained material | No gravity (MK) | Gravity 16 (MK) | Gravity 32 (MK) |
| --- | ---: | ---: | ---: |
| Both stars | 33.806510 | 33.801983 | 33.803013 |
| Primary | 33.806510 | 33.801930 | 33.802953 |
| Primary, bulk subtracted | 29.936316 | 29.932476 | 29.933133 |
| Secondary | 0.513832 | 0.512848 | 0.512824 |
| Secondary, bulk subtracted | 0.513833 | 0.513148 | 0.513157 |

In the binary, the leaf with the largest rise went from 72.307 to
78.302 g/cm³ at gravity width 16. Its temperature rose within 54 K of
the primary-only result. Removing bulk motion changed the worst leaf,
which then started at 52.800 g/cm³. The binary atmosphere contributed
5.00 × 10²⁴ g initially. The two isolated configurations had
5.085 × 10²⁴ and 5.035 × 10²⁴ g of atmosphere. The respective measured
outflows were included in the residuals. All 40 fixture runs passed
relative mass and energy checks of 10⁻¹⁰ and 10⁻⁸.

Gravity and the companion have small effects on this initial transient.
The temperature change survives removing bulk motion and burning and
is consistent with the independently measured face transfer. The
[Helmholtz HLLC solver](../include/helmholtz_state.hpp) sees a pressure
jump between coarse cells. The [regression mapping](../src/dwd_merger.cpp)
restricts the initial state to cell means and recomputes cold energy.
It does not reconstruct a common equilibrium pressure at the face.
A contact solver can resolve a stationary pressure-balanced contact
while still transporting mass when the two pressures differ.

[Käppeli and Mishra](https://www.aanda.org/articles/aa/pdf/2016/03/aa27815-15.pdf)
reconstruct a local hydrostatic profile and balance the gravitational
source against the corresponding pressure flux.
[Zhang, Xing and Endeve](https://doi.org/10.1093/mnras/stac1257)
balance a DG discretization and conserve energy in spherical symmetry.
I found no validated counterpart for this rotating, subcycled,
three-dimensional mixture with split gravity kicks. A pressure subtraction
on the suspect face alone would also affect real expansion into the
outer layer. These experiments do not justify it.

## Angular limiter comparison

Use `--dwd.comparison=true --dwd.rotationLimiter=true` on a single
CPU locality. The reference driver and ordinary comparisons keep
checkpoint versions 1 and 2 respectively. This option uses version 3
and records `dwd_rotation_limiter=1`. A restart must use the same mode.

For momentum component b and linear basis direction a, write the
endpoint limiter's proposed change as C(b,a). Replacing the two
off-diagonal changes by their average preserves the incoming
difference of momentum slopes. This is the orthogonal projection of
the change onto symmetric matrices. It preserves all three angular
components of the cube, up to rounding, at the slope-limiting stage.
The added correction δp also contributes v̄·δp to the corresponding
energy slope, using the cell's mean velocity. This leaves the linear
change of internal energy about the mean zero. All conserved cell
means are unchanged. No global moment buffer or reduction is needed.

An invalid plasma polynomial still requires a separate check. On a
failing lane only, try retaining the antisymmetric part of the incoming
linear momentum on the otherwise flattened mixture, with its companion
energy slopes. Re-evaluate **every** volume node with the flattened
composition. If this fails, discard the slopes as before. The mean and
gravity-work tests remain in force. This procedure permits a residual
angular impulse on inadmissible cells. It does not guarantee exact
angular conservation.

The private, instrumented projection trial reduced the fresh passive
residual from −1.63206 × 10⁴⁴ to +1.72417 × 10⁴² g cm²/s.
Including the admissibility retry reduced it to +1.17141 × 10⁴².
On the independent shell fixture the latter treatment gave
+1.88373 × 10⁴² in place of −2.03365 × 10⁴⁴ at field width 16.
The largest temperature rise fell by just 7.4 K there. The field-width
32 test gave a corrected residual of +1.88373 × 10⁴².

### Reproducing the comparison

Build `dwd_merger` with aprox13, Helmholtz and James boundaries.
Set the same Python and network paths as for the endpoint budget and
supply a **new** output directory. CPU binding depends on the host.
The harness defaults to compact HPX placement on the assigned CPU.
`--bind none` retains inherited placement where required.
An optional `--baseline` takes a second, untouched executable compiled
with the same settings for an exact passive comparison.

```sh
export APEX_DISABLE=1 OCTOII_CUDA=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B tests/check_dwd_rotation.py "$build/dwd_merger" "$cases/rotation" --extended
```

The short comparison checks the maximum relative angular residual
against 10⁻⁸, the driven residual against 0.1 of the imposed change
at 100 km/s and both improvements against the original limiter on this
mesh. It checks that an angular change alone leaves the surface
transient visible. These are regression tests for this intervention.
The [physical criteria](merger_stability.md) still apply.

The following are results of the instrumented 23437da3 comparison
at 20 µs. Signed Jz residuals account for measured escape and imposed
driving. The drive ratio uses the **maximum absolute** residual in
the time series divided by the magnitude of the final drive integral.

| Control | Jz residual (g cm²/s) | Drive ratio | Max tracer rise (MK) |
| --- | ---: | ---: | ---: |
| Original passive | −1.632056 × 10⁴⁴ | — | 35.171654 |
| Original driven at 100 km/s | −1.632056 × 10⁴⁴ | 8.04442 | 35.171654 |
| Rotation, passive | +1.171413 × 10⁴² | — | 35.171651 |
| Rotation, active without drive | +1.171413 × 10⁴² | — | 35.171651 |
| Rotation, driven at 100 km/s | +1.171414 × 10⁴² | 0.05774 | 35.171651 |
| Rotation, driven at 50 km/s | +1.171414 × 10⁴² | 0.11548 | 35.171651 |
| Rotation, passive 4 × 5 µs | +6.810197 × 10⁴¹ | — | 35.171577 |
| Rotation, passive base 16 | +4.184260 × 10⁴¹ | — | 42.905765 |

With the original limiter, halving and quartering the step yielded
35.171582 and 35.171534 MK. Requesting regrids every two half steps
instead of every step did not change the result. The base-16 control
doubled the gravity width along with the hydro resolution. Its original
limiter gave +3.538901 × 10⁴³ g cm²/s and 42.905766 MK. There is no
evidence here for a converged temperature rise.

### Combined verification

MrCharlie ran the actual CLI with the candidate on top of `324c43ec`,
including the intervening gravity-work changes. The Release build used
GCC 13, `-O3 -g0 -DNDEBUG -fno-fast-math -ffp-contract=off`,
HPX with one worker and APEX compiled in but disabled. The driver
SHA-256 starts with `a8de856b`. No timing comparison was attempted.

The host lacked NumPy, SciPy and h5py. I ran the same
`tests/check_dwd_rotation.py` case list with a private validation
adapter using the standard-library CSV audit, a binary tracer reader
and a native HDF5 comparator. It compared dataset and attribute names,
types, shapes and bytes, plus both stellar profiles, binary history
and tracer file. It detected a signed zero change and a metadata-only
change in separate negative controls. The full Python endpoint
postprocessor was checked separately on Sagan. The run confirmed the
table's angular residuals and temperature rises for the cases covered
by the script. The passive two-step restart was exact. Enabling or
disabling the limiter at restart failed, as did using the new option
outside comparison mode.

For default-path equivalence I rebuilt from unmodified `324c43ec` on
the same machine under the same flags (driver `cb7549a8`). With the
option omitted, the 20 ns reference and the 20 µs passive comparison
each reproduced the corresponding original profiles, tracer bytes,
CSV and checkpoint contents exactly. Comparing the passive runs with
the option off and on detected a difference, as expected. The
assertions-enabled compiler checks on Sagan covered the options,
driver and 3D Helmholtz RK instantiation. Runtime controls used
optimized binaries. There is no sanitized runtime result here.

On top of `73962c69`, the new magnetic paths changed two gravity
headers. Recompiling the affected merger, distributed and orbit
translation units and relinking reproduced the exact verified
Release executable, SHA-256
`a8de856b987a567f72d77803c11277a589623ef447af1df0c1ab7f9fcd7c2d0c`.
The default comparison and the opt-in tests therefore apply to this
combined executable.

Across the ten completed runs, the largest relative mass and energy
residuals were 1.09 × 10⁻¹⁵ and 1.76 × 10⁻¹⁵ respectively.
The maximum measured L1 density was 0.002703 g/cm³ or less.
The recorded nuclear heat was zero, including the reacting cases.
The unforced run with rotation covered 2.477806 × 10⁻⁷ turns in
20 µs with a maximum relative angular defect of 1.90219 × 10⁻⁹.
The 5,216-leaf fine run covered 2.786911 × 10⁻⁷ turns, with a
6.86075 × 10⁻¹⁰ maximum relative angular defect.

**The detached-orbit criterion remains open.** These cases exercise
restart and repeated tag requests. They do not establish a changed
layout, a restart across a change of mesh, a rejected step, convergence
of the surface temperatures, actual mass transfer or a full orbit.
Surface heating increased under refinement, so I stopped before any
long continuation. The result supports the local angular correction
as a comparison and leaves its long-term stability untested.
