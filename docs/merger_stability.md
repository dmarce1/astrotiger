# Double_Det stability and restart controls

These checks cover the reconstructed 1.0 + 0.6 solar-mass binary. Each mass
includes 0.01 solar masses of helium. Use cgs except for the positive shrink
rate in km/s and the mass column of the isolated profiles in solar masses.

## Reproduce the diagnostics

Use Python 3 with NumPy and h5py for the tests. The tracer option also uses
SciPy and the pinned Microphysics tree from the nuclear build. From the
repository root, with the solver's output directory in `run` and the
independently restarted counterpart in `split`, run

```sh
export TMPDIR=/var/tmp
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B -Xdev tests/check_merger_stability.py
python3 -B -O tests/check_merger_stability.py
python3 -B -m tools.supernova.merger_stability "$run" --profiles-only
export OCTOII_MICROPHYSICS="$build/_deps/microphysics-src"
python3 -B -m tools.supernova.merger_stability "$run" --stream --peer "$split"
```

Set the last path to the actual source override when the build used one.
Use `--checkpoint` instead of `--peer` for one complete run. Omit both to
analyze a completed CSV without h5py. The command reads consecutive accepted
cycles from zero. It checks source accounting and reports the residuals.
A large physical residual can agree perfectly with the recorded error column.
A successful exit alone gives no stability verdict.

### Reduced CPU experiment

Use the focused CPU executable with its matching smoke config. The short
cold test exercises the real hydro, nuclear, gravity and tracer machinery.
The restricted mesh has only 8 cells per base dimension. Use a fresh
scratch directory and keep the step count bounded. From the repository root

```sh
exe="$build/dwd_merger"
ini="$PWD/benchmark/dwd_merger/smoke.ini"
out=$(mktemp -d "$TMPDIR/phase_A.XXXXXXXX")
function run_sample {
    local name=$1
    shift
    "$exe" --hpx:threads=1 --hpx:use-process-mask --run.configFile="$ini" \
        --dwd.directory="$out/$name" "$@"
}
run_sample cold
run_sample split --dwd.steps=1
run_sample split --dwd.restart=true
python3 -B -m tools.supernova.merger_stability "$out/cold" --stream --peer "$out/split"
run_sample full --dwd.dt=1e-5 --run.finalTime=2e-5 --dwd.steps=2
run_sample half --dwd.dt=5e-6 --run.finalTime=2e-5 --dwd.steps=4
run_sample quarter --dwd.dt=2.5e-6 --run.finalTime=2e-5 --dwd.steps=8
for name in full half quarter; do
    python3 -B -m tools.supernova.merger_stability "$out/$name" --stream --checkpoint \
        > "$out/$name.json"
done
```

Check the three final times before comparing. Halving the cap changes the
number of synchronization intervals and the frequency of regrid requests
per physical second. Check the actual layouts. To isolate hydro timestep
sensitivity from changes in tagging cadence, repeat with matched physical
tagging times. Neither pilot reaches a useful fraction of an orbit.

### Local CPU comparisons

The comparison driver uses the published CPU solver from `669c1982`
with the stability changes in this branch. Use a single locality. The
default run retains the reference drive, reactions and version 1 restart.
Set `--dwd.comparison=true` to opt into these controls.

| Driver option | Effect |
| --- | --- |
| `--dwd.driveKmS=0` | Disable the inspiral impulse starting at cycle zero. Keep measuring L1. |
| `--dwd.driveKmS=50` | Halve the reference shrink rate until release. |
| `--dwd.burning=false` | Evolve the same species with no reaction source or burn timestep constraint. |
| `--dwd.testL1Cutoff=0.002` | Exercise a synthetic release on the regression mesh only. |

The speed is a nonnegative magnitude up to 100 km/s. The default is
100 km/s with burning on. [Pakmor et al. §§3.2–3.3](https://pure.uva.nl/ws/files/69085302/Thermonuclear_explosion_of_a_massive_hybrid_HeCO_white_dwarf.pdf#page=4)
used 50 km/s for a different binary. Here it tests sensitivity to forcing.
Prepare identical isotope slots, equilibrium,
mapped cells and tracer seeds before selecting passive evolution. On
restart select the evolution mode before validating the Helmholtz state.
Comparison files use version 2 and record the burn mode, signed drive
speed and release density. Keep those settings fixed on continuation.
Zero drive has no physical switch event.

The focused test expects independently built Release and Debug executables
and the Python environment above, including the Microphysics source.
Use a fresh directory. Keep its first-step and synthetic switch prefixes
intact for the Debug continuations.

```sh
cases=$(mktemp -d "$TMPDIR/dwd_controls.XXXXXXXX")
export APEX_DISABLE=1 OCTOII_CUDA=0
python3 -B tests/check_merger_controls.py "$release/dwd_merger" "$cases"
python3 -B tests/check_merger_controls.py "$debug/dwd_merger" "$cases" --mode debug
python3 -B tests/check_merger_controls.py "$release/dwd_merger" "$cases" --mode separation
python3 -B tests/check_merger_controls.py "$release/dwd_merger" "$cases" --mode mesh
```

Each case keeps its own log and output directory. A completed audit writes
a sibling JSON file. Compare `passive` with `active` to isolate reactions,
then `active`, `slow` and `reference` to isolate forcing. Each ends at 20 µs.
The regression trigger was chosen between the densities measured at the
first two endpoints of the previous pilot. Compare `before`, `at_release`
and `after` with `uninterrupted` to test the latch and restart through 30 µs.
Only this regression sequence uses the lower threshold. The separate
separation case changes the SCF input from 28,800 to 30,000 km. The mesh
case doubles the base width to 16. The Poisson width is inferred from
the leaf count, so this last test can change both gravity and hydro.

## Isolated and mapped stars

[Zingale et al. §2.1](https://arxiv.org/pdf/astro-ph/0208031#page=5) discuss
cell averages in hydrostatic initialization. [Gronow et al. §3.1 and Fig. 1](https://pureadmin.qub.ac.uk/ws/portalfiles/portal/242725640/double.pdf#page=4)
compare composition profiles across relaxation. Follow helium isotope mass
and the subset in helium-dominated cells separately. The latter uses
X(He) > 0.5 and density ≥ 1 g/cm³ as in the binary CSV. The reported depth
sums qualifying radial widths. A missing base means the mask is empty.

The profile check reconstructs each shell volume from successive outer
radii and tests mass, composition and the sharp interface. It integrates
density, helium density and density times temperature over spherical
overlaps. The last bin can include vacuum. Compare direct initialization,
a half-cell shift and subdivision of a twice-coarser parent with the same
final spacing. Subdivision cannot recover mixed-away gradients.
The separate gravity sweep compares enclosed mass at the original inner
helium faces. At fixed radius its relative error equals that of the
spherical acceleration. These are radial sensitivity tests. The full SCF,
three-dimensional AMR interpolation and James solver require independent
measurement with the actual meshes. A mass-weighted temperature projection
does not measure the energy error in a degenerate equation of state.

## Binary measurements

[Katz et al. §§4.1–4.4](https://arxiv.org/pdf/1512.06099#page=17) tested
stellar expansion and translation, gravity boundary accuracy, orbital
separation and conservation. Use actual center trajectories to unwrap the
angle in the orbital plane at every synchronization (less than half a turn
per sample). The point-mass osculating eccentricity is a diagnostic of
the measured relative state. Tides and changing component assignments can
also change it. Axis drift measures the mass-weighted center of the two
assigned components. Monitor unassigned mass and residual motion separately.
The period test uses two point masses and a second-order leapfrog integrator
to test these measurements without a hydro mesh.

Following [Mehta et al. §II.1](https://arxiv.org/html/2602.23414v1#S2.SS1),
inspect L1 at every accepted step, stop the imposed 100 km/s shrink at
the first density ≥ 10⁴ g/cm³ and never re-enable it. Compare 50 km/s and
zero forcing. For synchronized interval Δt define q = −u Δt / a. The
post-impulse transverse velocity is √(1+q) times its pre-impulse value.
Using reduced mass μ and measured post-impulse velocity v, independently
recompute

- ΔW = μ |v⊥|² q / [2(1+q)]
- ΔJz = μ (r × v)z q / [√(1+q)(1+√(1+q))].

The release endpoint itself receives zero impulse. The checker rejects
a missed crossing, relatching, an absent saddle while driving or an
unexpected impulse. Discard runs with a point-mass fallback for physical
switch measurements. The zero-rate convention is inactive at time zero
with no measured switch. A passive check requires zero nuclear heat.
Neither condition in isolation proves that the intended physics ran.
Use `--drive-km-s 0 --require-detached-orbit` for the long unforced control,
adding `--passive` when burning is off. This rejects shorter histories
and missing, approximate or overflowing L1 samples. These are expectations
for the analysis command. They cannot change the solver configuration.

Use signed cumulative boundary integrals, positive outward. Total energy
includes half the integrated self-potential term. Escaped energy includes
the full potential carried by lost mass. With A denoting cumulative signed
changes *added* by atmosphere adjustments after initialization, evaluate

- M − M₀ + Mout − Aₘ
- E − E₀ + Eout − Qnuc − Wdrive − Aₑ
- Jz − Jz₀ + Jout − ΔJdrive − Aⱼ.

The original floor is included in the evolving totals on both sides.
Subtract the checkpoint's original helium atmosphere once for the initial
stellar inventory. The driver adds no separate time-dependent floor source.
An augmented CSV may supply all three `atmosphere_delta_g`,
`atmosphere_delta_erg`, `atmosphere_delta_Jz` columns with the corresponding
corrected error columns. Signed-flux unit tests include inflow. The diode
history itself must have nondecreasing escaped mass.

## Transfer and checkpoints

[Seitenzahl et al.](https://arxiv.org/abs/1005.5071) studied how variable
tracer masses affect sampling of the outer layers. Weight primary-side
seeds by their original helium mass. At initialization and the last sample,
bin these same IDs around the instantaneous primary center. The four
right-inclusive edges are the original base, shell midpoint, outer radius
and one shell depth above the surface. The fifth bin contains the exterior.
The bins follow the initial material, even if it burns. Compare with the
current grid isotope inventory separately. A single tracer represents an
entire seed cell, so underresolved cell centers can miss a thin layer.

[Marcello et al. §4.2](https://arxiv.org/pdf/2101.08226#page=27) account
for changing stellar partitions when estimating transfer. Treat the secular
donor loss rate as an interval average. Inspect the first crossings of
initially donor-side tracers through the moving plane normal to the line
of centers at L1. The reported free crossing mass counts only IDs crossing
for the first time strictly after switch-off. Material moving with the
plane or already in the stream can bias this proxy.

The first inward sample within the original primary radius after a crossing
is a candidate for closer inspection. Its speed is relative to the moving
primary and its abundances are the original seed fractions. Confirm the
actual surface, shock, current composition and stream continuity on the
grid, including the upstream state. Compare dense peaks, fuel-selected
peaks and individual tracer temperature increases. A changing peak cell
can mimic heating. Compression and unresolved kinetic or degeneracy energy
can dominate even at zero nuclear heat.

Keep the last accepted checkpoint before release, the first with driving
off, both sides of candidate impact and the last uncontaminated pre-ignition
state. During short event windows save each accepted cycle in a separate
directory before the next checkpoint replaces it. Preserve both profiles,
all config overrides, source and build identities, binary.csv and the entire
matching tracer prefix. Check cycle, time, cell count, floor, binary and
tracer lengths, drive, burn and latch metadata. Compare all restart
attributes and datasets including species and correction fields in bounded
slices, then require identical profiles, CSV and tracer bytes. Repeat across
a verified layout change, rejected attempt and switch. A regrid request
alone proves no change. Equal cell counts can also hide a changed layout.

Advance only after an unforced, unburned pair and the corresponding reacting
pair survive several dynamical times and a full orbit. Require the drift,
unforced transfer and surface heating to fall under independent refinement
and be small compared with the measured driven signal. Repeat from a fresh
start at a different separation. Confirm continued free transfer and
reproducible impact without artificial heating before considering ignition.

## Reduced results

These CPU measurements use the independent reconstruction in
`dwd_merger` at `a4a85ef4`, GCC 15 Release with
`-O1 -DNDEBUG -fno-fast-math -ffp-contract=off`, Helmholtz, aprox13
and one HPX worker.
The isolated radial relaxations ran for five dynamical times. The primary
and secondary finished with maximum Mach numbers of 1.523 × 10⁻⁵ and
2.238 × 10⁻⁶. The reported maximum relative temperature changes were
5.119 × 10⁻⁶ and 2.467 × 10⁻⁶ respectively.

For the isolated profiles of the 128³ equilibrium pilot the primary helium
base was at 4,816.706 km, with an outer radius of 5,478.656 km. The first
pure helium zone above the interface had ρ = 263,257 g/cm³ and T =
10,000,045 K. Immediately below, the equal-mass C/O mixture had ρ =
285,705 g/cm³ and T = 10,000,041 K. The original shell therefore spans
1.059 cells at the reference 625 km spacing.

The table shows the percentage of primary helium isotope mass in
helium-dominated radial bins. The last column is a separate maximum
relative error in radial shell gravity at the indicated spacing. The
projection uses `--radial-length-cm 8e9`.

| Spacing (km) | Direct | Half-cell shift | Subdivided parent | Gravity error |
| ---: | ---: | ---: | ---: | ---: |
| 1250 | 41.8% | 0% | 41.8% | 0.01695 |
| 625 | 41.8% | 100% | 41.8% | 0.005591 |
| 312.5 | 41.8% | 89.5% | 41.8% | 0.001467 |
| 156.25 | 89.5% | 100% | 41.8% | 0.000310 |
| 78.125 | 89.5% | 100% | 89.5% | 0.000113 |

All projections retained the 0.01 solar masses of helium within a relative
tolerance of 10⁻¹². At 625 km, the unshifted and shifted basal bin densities
were 37,432 and 162,121 g/cm³ respectively. The change in mask membership
shows why the total and the basal profile must both be checked on actual
three-dimensional leaves.

In the reduced orbital test, 128, 256 and 512 steps per period gave peak
absolute relative separation errors of 1.2041 × 10⁻³, 3.0115 × 10⁻⁴ and
7.5296 × 10⁻⁵. These measure the point-mass control only.

### Coupled smoke mesh

With 1,184 leaves, 5,000 km minimum spacing and a 16³ Poisson grid, the
initial atmosphere contributed 5.06914 × 10²⁴ g. Only 13.08% of the
binary helium mass was in helium-dominated cells. Of the 1.98847 × 10³¹ g
of helium in the primary-side seeds, 2.97878 × 10³⁰ g (14.98%) passed the
same mask. The coarse mapping loses the helium-rich surface even when
the floor-corrected integrated helium inventory agrees. Of the initial
primary-side helium carried by tracers, 33.65% lay inside the isolated
shell base, 51.37% in its inner half and 14.98% beyond one shell depth
above the original surface. Both intermediate outer bins were empty.

For the 20 ns test, restarting after 10 ns reproduced the uninterrupted
run exactly across both profiles, both histories and all HDF5 attributes
and dataset values. Relative residual maxima were 1.09 × 10⁻¹⁵ in mass,
8.53 × 10⁻¹⁶ in energy and 2.69 × 10⁻¹⁰ in angular momentum. The solver
requested tagging every step. No change in cell count, finest level or
Poisson width was observed. This comparison leaves layout changes,
rejected steps and restart across a real release untested.

In two 10 µs steps, the maximum reconstructed mass and energy residuals
relative to the initial magnitudes were 5.44 × 10⁻¹⁶ and 1.75 × 10⁻¹⁵.
The angular momentum residual reached 1.63228 × 10⁴⁴ g cm²/s, 8.05 times
the imposed change of magnitude 2.02879 × 10⁴³ g cm²/s. Separation grew
by 35.35 cm. This mesh fails to distinguish the drive from numerical drift.
The trajectory covered only 2.48 × 10⁻⁷ turns. L1 density reached
0.0026992 g/cm³, the drive remained active and no donor seed crossed L1.

The helium-selected peak of 65.449 MK occurred at (−2500, −2500, −2500)
km, 9,203 km from the primary center, in gas of density 4.3321 g/cm³,
X(He) = 0.016947 and X(C) = 0.49153. The dense peak stayed below
10.001 MK. Tracer 4 had the largest temperature increase, 35.227 MK.
Nuclear heat was zero. This low-density excursion calls for a surface
energy audit before using these states in any ignition analysis.
The initially pure-helium seed for tracer 4 went from 72.15 g/cm³ and
10.000 MK to 78.59 g/cm³ and 45.227 MK.

Each row ended at 20 µs with zero nuclear heat. The ratio divides the
largest absolute angular momentum residual by the magnitude of the final
cumulative drive torque integral.

| Step (µs) | Steps | Δa (cm) | Ratio | Peak He-selected T (MK) | Max tracer ΔT (MK) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 2 | 35.347 | 8.04558 | 65.448898 | 35.226502 |
| 5 | 4 | 35.343 | 8.04490 | 65.448874 | 35.226430 |
| 2.5 | 8 | 35.293 | 8.04510 | 65.448861 | 35.226382 |

Neither the excess angular momentum loss nor the heating disappears
with timestep reduction on this mesh. No run reached release or impact.
These tests establish neither orbital stability nor ignition convergence.

### CPU comparison results on the 669c1982 base

The private controls used GCC 15.2 with the strict Release flags above,
one HPX worker, the 64³ equilibrium solve and two 10 µs steps. The reference
reproduced the earlier 20 µs pilot in both profiles, CSV, tracer history
and all checkpoint attribute and dataset values. The initial CSV fields
other than drive state and switch time agreed exactly in the four cases
below. All recorded zero nuclear heat.

| Reactions | Drive (km/s) | Δa (cm) | Drive ΔJz (10⁴³ g cm²/s) | Max absolute Jz residual (same units) | Max tracer ΔT (MK) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Off | 0 | 35.347 | 0 | 16.323 | 35.227 |
| On | 0 | 35.347 | 0 | 16.323 | 35.227 |
| On | 50 | 35.347 | −1.0144 | 16.323 | 35.227 |
| On | 100 | 35.347 | −2.0288 | 16.323 | 35.227 |

The angular momentum residual also appears without forcing. With both
sources off, tracer 11 rose from 10.000 to 45.227 MK as its density rose
from 72.15 to 78.59 g/cm³. The source of the temperature excursion remains
unresolved. The passive and reacting unforced runs each covered only
2.48 × 10⁻⁷ turns. Each gave maximum relative mass and energy residuals
of 5.44 × 10⁻¹⁶ and 2.09 × 10⁻¹⁵ after accounting for outflow.

The two additional passive, unforced starts show sensitivity to mapping.
The helium column counts the fraction of primary-side helium seed mass
initially in helium-dominated cells.

| SCF target (km) | Base / Poisson widths | Leaves | He fraction | Peak L1 density (g/cm³) | Max absolute Jz residual (10⁴³ g cm²/s) | Max tracer ΔT (MK) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 28,800 | 8 / 16 | 1,184 | 14.98% | 0.0026992 | 16.323 | 35.227 |
| 30,000 | 8 / 16 | 1,184 | 2.28% | 318.07 | 19.680 | 44.422 |
| 28,800 | 16 / 32 | 5,216 | 24.61% | 0.000010087 | 3.536 | 42.932 |

At the wider separation the measured distance between component centers
fell from 30,179.82 to 29,710.27 km in the **first** 10 µs. Assigned donor
mass increased by 0.00715 solar masses with no donor tracer crossing L1.
The partition is recomputed at each endpoint. Treat this jump as a failed
center-tracking control and inspect the assignment before inferring motion.
Even at 2,500 km spacing the 662 km shell is unresolved. Doubling the base
and Poisson widths reduced the angular momentum defect, while the largest
tracer temperature rise increased. Separate three-dimensional gravity,
base and shell refinement tests are still required.

Both unforced restarts matched their own continuous endpoints exactly.
For the **synthetic** trigger, L1 density rose from 0.0013541 at 10 µs
to 0.0026992 g/cm³ at 20 µs. Driving stopped at cycle 2. Cumulative drive
ΔJz stayed at −1.0144 × 10⁴³ g cm²/s from cycle 1 through cycle 3.
Restarting before and again at the switch reproduced the continuous 30 µs
result. The physical threshold of 10⁴ g/cm³ was never reached. There was
no detected tracer crossing or impact in any case. These checks leave
the detached orbit, real switch, free transfer and impact tests open.

The strict Debug build used `-O0 -g0` with ASan and UBSan on the linked
hydro code. It advanced the saved Release first steps for both unforced
cases and the synthetic switch through cycle 2. All three matched Release
bit for bit in both histories, both profiles and the HDF5 data and
metadata. Debug reused the equilibrium and first step. It did not repeat
the fresh starts, the wider and finer cases or the entire trajectory.
