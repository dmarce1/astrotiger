# Double_Det, a detached double white dwarf in OctoII

`dwd_merger` sets up the helium-triggered D⁶ experiment in
[Mehta et al. (2026), ApJ 1007, 129](https://doi.org/10.3847/1538-4357/ae8788).
It starts with two cold stars. Neither a hotspot nor a detonation is inserted.
This is a reconstruction using OctoII physics. No original MESA profiles or
four-seconds-before-ignition mapping file were located. The clock starts at
the detached binary, earlier than the start of the FLASH calculation.

## Build and run

Use the [normal dependencies](../README.md), FFTW3, HPX, and the
[pinned nuclear source](NUCLEAR.md). The focused executable and the
`octoII --run.problem=dwd_merger` entry call the same evolution function.
The focused executable avoids building unrelated problems. The example
below runs on one HPX locality. For multiple localities or GPU execution,
see [distributed evolution](distributed_reactive_gpu.md). The driver
partitions the mesh using the HPX locality count. Set `OCTOII_CUDA=1` on
each worker with a CUDA build and an assigned visible GPU.
Pass the input with `--run.configFile`. Explicit options override file values.
Only `run.problem`, `run.configFile`, `run.finalTime` and `dwd.*` apply.

```sh
export TMPDIR=/var/tmp
build=/var/tmp/octoII_double_det
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DOCTOII_BUILD_MMS=OFF -DOCTOII_JAMES=ON -DOCTOII_HELMHOLTZ=ON \
  -DOCTOII_NUCLEAR_NETWORK=aprox13
cmake --build "$build" --target dwd_merger amr_detonation -j1
ctest --test-dir "$build" -R '^(DWD.Merger|Detonation.AMR)$' --output-on-failure

# Short integration test retaining physical outputs in a NEW directory.
exe="$build/dwd_merger"
cfg=benchmark/dwd_merger
"$exe" --hpx:threads=1 --run.configFile="$cfg/smoke.ini" --dwd.directory=sample
```

[smoke.ini](../benchmark/dwd_merger/smoke.ini) solves the real 64³ equilibrium,
then conservatively restricts mass, momentum, isotope masses and ρT onto a
tiny mixed-level mesh. It recomputes the degenerate energy at the restricted
state to avoid interpreting unresolved density variance as heat. Its short
trajectory tests coupling and restart only. Never use this mesh to assess
Roche overflow, contraction rate, ignition, or ejecta.

[**Double_Det.ini**](../benchmark/dwd_merger/Double_Det.ini) requests the
resolution study target. Check capacity before launching. For example,
first reduce the resolution and limit the number of accepted steps.

```sh
# Generate and check the two 1D inputs and target SCF without allocating hydro
"$exe" --hpx:threads=1 --run.configFile="$cfg/Double_Det.ini" \
  --dwd.equilibriumOnly=true --dwd.directory=equilibrium
"$exe" --run.configFile="$cfg/Double_Det.ini" --dwd.width=64 --dwd.levels=1 \
  --dwd.steps=1 --dwd.directory=pilot
# Only on a system sized for the target, after equilibrium and convergence tests
"$exe" --run.configFile="$cfg/Double_Det.ini" --dwd.directory=double_det
"$exe" --run.configFile="$cfg/Double_Det.ini" --dwd.directory=double_det \
  --dwd.restart=true --run.finalTime=150
```

The time cap is in seconds. `dwd.steps` is an absolute cycle cap, zero for
unlimited. `dwd.dt` caps the synchronized step, subject to stability and
source controls. The end time is a user limit and carries no prediction of
the time to ignition. A fresh run refuses an existing output directory.

## Initial data and reference calculation

| Component | Total mass (M☉) | ¹²C | ¹⁶O | ⁴He | Assumed initial T |
|---|---:|---:|---:|---:|---:|
| Primary | 1.000 | 0.495 | 0.495 | 0.010 | 10⁷ K |
| Secondary | 0.600 | 0.295 | 0.295 | 0.010 | 8 × 10⁶ K |

The shells count toward the totals. The core to helium jump is sharp in
enclosed mass. The temperatures and the 28,800 km seed separation are
reconstruction choices. [Mehta §2.1](https://arxiv.org/html/2602.23414v1#S2.SS1)
relaxes the individual stars for five dynamical times in moving-mesh AREPO
with a target cell mass of 10⁻⁷ M☉. Its 10¹² cm box is much larger than
the compact OctoII cube. [Pakmor et al. (2022), §2](https://arxiv.org/pdf/2203.14990#page=2)
also use layered hydrostatic models. [Pakmor et al. (2021)](https://doi.org/10.1093/mnras/stab686)
describe damping and orbital driving. No close precedent was found for this
exact combination of radial relaxation, binary SCF, reactive DG and James gravity.

* The [generator](../src/dwd_profiles.cpp) solves radial hydrostatic balance in
  120 fixed-mass C/O and 24 helium zones per star. The pressure force at
  each shell face balances Gm/r², with zero exterior pressure. For the
  staggered mass coordinate see [Paxton et al. (2011), §6.2](https://arxiv.org/pdf/1009.1622#page=40).
  Relaxation uses the local Helmholtz EOS for five times √(R³/GM), with
  radial velocity damped for the first four. It rejects final Mach number,
  maximum relative temperature drift or final acceleration residual ≥10⁻³.
  This is a radial test. A three-dimensional equilibrium still needs its own check.
* Optionally pass both `--dwd.primary=path1` and `--dwd.secondary=path2`
  using [MESA columns](WHITE_DWARF.md) including T or logT, he4, c12 and
  o16. These inputs must match the table with one sharp interface. Each
  star's T(m) is mass averaged into its own shells, and density and radius
  are rebuilt in hydrostatic balance. The driver writes the actual relaxed
  `primary.data` and `secondary.data` it uses in the run directory.
* [Binary SCF](WHITE_DWARF.md) solves for corotation with separate hot
  barotropes and a common rotation rate. The hydro velocities are inertial.
  At width 64 use a 5 × 10⁻⁴ defect tolerance because of the grid phase of
  the centers. Larger grids use 10⁻⁴. Check the logged pressure and virial
  residuals, actual separation, final shell masses and initial L1 density.
  Budget checks subtract the helium atmosphere (10⁻⁵ g/cm³, 10⁵ K).
  The isotope totals in the CSV include it.

## Evolution and measurements

Code density and velocity units are 10⁶ g/cm³ and 10⁸ cm/s. With side
length L cm the time unit is L/10⁸ s, so G in the solver is
6.67430 × 10⁻⁸ × 10⁶ × (L/10⁸)². The subcycled RK DG hydro uses the
[Helmholtz aprox13 coupling](NUCLEAR.md), isolated James multigrid gravity
and conservative face work. The [diode](../src/amr_hydro_diode.ipp) disconnects
opposite faces and admits outward flux only. An inward state exerts normal
pressure. See the [FLASH boundary conditions](https://flash.rochester.edu/site/flashcode/user_support/flash_ug_devel/node58.html).
Other problems retain their original boundary conditions.

[Katz et al., §2](https://arxiv.org/pdf/1512.06099#page=7) and
[Mullen et al.](https://arxiv.org/pdf/2012.01340#page=8) use the continuity
flux in the gravity work. For mass Δm crossing from left to right the
two cells together receive Δm(ΦL − ΦR), using time-centered potentials.
On this diode mesh each side receives a fraction ρᵢ/(ρL + ρR) of the
extensive work, divided by its own volume. This is a local choice for the
stellar surface. I found no exact precedent for this split. Equal shares
at the abrupt gas–atmosphere transition exhausted the local energy in
the coarse test. A bound using the sum of the absolute modal amplitudes
can also report zero available heat in cells with positive mean thermal
energy. On this diode mesh only, allow a debit up to half the mean
internal energy, less a roundoff margin, before requesting help from
neighbors. This is a transfer budget, not an EOS guarantee. Check the
actual Helmholtz mean and limit inadmissible gas and isotope modes together
while preserving their means. An inadmissible mean or insufficient
neighboring heat stops the run. [Zhang and Shu (2011)](https://www.sciencedirect.com/science/article/abs/pii/S0021999110006017)
discuss positivity about cell averages with source terms. The half-energy
budget is an OctoII choice. Test surface temperatures under changes in
resolution and timestep.

The [orbit update](../src/dwd_orbit.cpp) partitions stellar gas above 1 g/cm³
using the effective acceleration and predicted centers, following
[Marcello et al., §4.2.1](https://doi.org/10.1093/mnras/stab937). At each
synchronized endpoint it measures both masses, centers, velocities and
angular speed. It brackets an effective-force zero along the line of centers,
interpolates gravity and samples the leaf density there. Loss of the saddle
during driving stops the run. Only the coarse regression allows a flagged
point-mass approximation for a missing bracket.

For a circular binary with fixed masses, Jorb ∝ √a. While driving, apply
equal and opposite impulses to change the relative transverse velocity by
the factor √(1 − 10⁷ Δt/a), with a in cm and Δt in s. This targets
da/dt = −100 km/s. The separation evolves freely. All modal momenta and
energies receive a consistent Galilean boost. At the first measured
ρ(L1) ≥ 10⁴ g/cm³, latch driving off **before** the endpoint impulse.
A subsequent decline in density cannot restart driving. Mass transfer,
stream impact, burning, shock convergence and secondary survival then
depend on the solution.

`binary.csv` records physical units at every accepted synchronization.
Positions are box-centered, angular speed is in rad/s, and Jz is in
g cm²/s. The conservation columns are

* M − M₀ + Mout,
* Egas + ½∫ρΦ dV − E₀ − Qnuc − Wdrive + Eout,
* Jz − Jz₀ − ΔJdrive + Jout.

The artificial work and integrated torque are signed and separately
reported. Outgoing energy includes the midpoint potential carried by the
escaping mass. Component masses exclude gas left unassigned by the
partition. The provisional bound masses use internal plus kinetic energy
in the previous component frame and the **full** isolated potential including
the companion. After disruption, check the secondary density maximum,
velocity, bound mass, separation and later ejecta independently before
claiming a surviving or escaping star.

## Resolving the two ignition stages

[Mehta §2.2](https://arxiv.org/html/2602.23414v1#S2.SS2) maps AREPO to
a 55,000 km FLASH box with 128³ base cells about four seconds before
helium ignition. FLASH uses PPM and HLLC with its own alpha network,
26.8 km stellar/burning cells and 13.4 km for converging shocks. OctoII
instead evolves directly from corotation, with no phase reset or mapping
of an explosion. See [detonation controls](DETONATION.md) for compression
and pressure-jump vetoes and the local crossing-time cap on both nuclear
heat and fuel conversion (`dwd.fraction=0.1`).

* For L = 80,000 km with width 128 and six dyadic refinements, the minimum
  hydro spacing is 9.77 km. Octree blocks near either star (within 6000 km
  and above 10⁵ g/cm³) and cold helium layers above 100 g/cm³ target
  19.53 km. The L1 neighborhood is refined even in the detached gap.
  Helium near L1, in the primary stream or heated to ≥10⁸ K, hot fuel,
  any gas above 10⁹ K and compressed material above 5 × 10⁷ (primary)
  or 6.4 × 10⁶ (secondary) g/cm³ can request the finest level. A tag
  changes the resolution, never the fuel or heat. Refinement can grow by
  one level per regrid. Check cadence against the fastest front.
* **Initial resolution matters independently.** The reconstructed isolated
  shells are about 662 and 1237 km thick. The 128³ base has 625 km cells.
  Mass integration preserves the thin layers, but prolonging constant
  means cannot reconstruct unresolved profiles. Increase base width along
  with depth studies, monitor He-dominated mass, thermal drift, virial
  error and the actual Poisson width, and repeat with different grid phase,
  timestep, regrid interval, crossing limit and domain. Check several
  dynamical times before trusting mass transfer. The initial stellar radii
  must each span ≥4 base cells. Increasing L alone eventually fails this check.
* Budget for a full synchronized mesh on the console, even with multiple
  localities. The console also hosts the isolated gravity hierarchy, orbit
  diagnostics and checkpoint buffers. Remote owners exchange gas and species
  modes with it once in each direction per coarse step. Even one 18-field,
  ten-mode binary64 state costs 1440 bytes per cell before work arrays,
  stages, halos and gravity. A billion cells need 1.44 TB for that state.
  The multigrid mesh uses a power-of-two width chosen from active cell
  count, typically coarser than the maximum hydro level. Both resolutions
  are recorded. Workstation feasibility and numerical convergence at the
  study resolution remain unverified.

Follow peak T, ρ, fuel fraction, position and primary radius for both
helium-bearing and carbon-bearing gas, together with dense peak T, Qnuc,
abundances and the candidate table below. The fastest hot cell can change
between steps. A mixed cell can appear in both peak columns. Compare
spatially advancing fuel consumption to the leading pressure shock and
the upstream sound speed. Require sustained propagation across independent
cells, ignition outside a captured shock, and convergence under resolution
and limiter changes. A peak, isolated flash, or tracer replay alone does
not establish a detonation.

[Mehta §3.1](https://arxiv.org/html/2602.23414v1#S3.SS1) provides comparison
points on the **FLASH clock**. Look for helium consumption near the primary
surface around 4.25–4.3 s, lateral propagation to the antipode roughly
1.3 s later, and a distinct converging shock followed by C/O burning near
6.08 s. Reported heights relative to the orbital plane are about +1100 km
and −550 km respectively. Their core reaches about 1.1 × 10⁸ g/cm³ and
5.5 × 10⁹ K. Compare primary disruption and survival of a stripped
secondary as outcomes. [Table 1](https://arxiv.org/html/2602.23414v1#S3.T1)
compares the two simulations at matching phases shortly after core ignition.
Their yields can still change.

| Quantity | FLASH | AREPO |
|---|---:|---:|
| Nuclear energy (10⁵¹ erg) | 1.315 | 1.258 |
| ⁵⁶Ni (M☉) | 0.4305 | 0.2504 |
| Ejecta (M☉) | 1.001 | 1.003 |

## Tracers, restart and physical postprocessing

The driver seeds mass-weighted tracers on occupied leaves through the
second initial refinement, excluding the atmosphere and reporting omitted
mass. It samples the final initial hierarchy before burning and then every
accepted synchronized endpoint. This choice bounds the count independently
of later shock refinement. Analyze sampling convergence separately from
Mehta's million equal-mass tracers. Each O2TRAC01 frame costs 8 + 80 N
bytes. Read [SUPERNOVA.md](SUPERNOVA.md) for fields and units.

`restart.h5` stores the reacting DG hierarchy, scales, gravity, diode,
drive state including switch time and integrated work, initial budgets,
losses, regrid settings and sizes of both flushed histories. Resume in
the same directory with identical physics. Omit profile paths on restart,
since the checkpoint supplies the composition and state. The checkpoint is published
by rename at cycle zero, every `dwd.checkpoint` steps and the final step.
If interrupted with partial or extra history, stop all writers and copy
only the matching prefixes. The originals stay intact.

```sh
"$exe" --run.configFile="$cfg/Double_Det.ini" --dwd.directory=recovered \
  --dwd.restart=true --dwd.recoverFrom=double_det
```

The clocks and sizes are checked on restart. Keep each run together,
since these files have no content checksum. A tracer leaving the domain
at either predictor or corrected position stops the calculation. No tracer
wraps or acquires an invented trajectory. The compact box can lose ejecta
well before homologous expansion. A late-time calculation needs a larger
domain or a separately validated remap. Recovery alone cannot extend it.

Use actual output and the pinned network sources from the build. For the
cold regression only, explicitly allow frozen composition below 10⁷ K.

```sh
export OCTOII_MICROPHYSICS="$build/_deps/microphysics-src"
python3 -B -m tools.supernova.double_det sample --freeze-cold > candidates.csv
```

[The scanner](../tools/supernova/double_det.py) uses the measured centers,
thermodynamic histories and fixed-Ye sn160 replay. It reports the first
≥20% consumption over up to five intervals per tracer per fuel, with
initial fuel ≥1%, T ≥0.3 GK for helium, and T ≥1.5 GK, ρ ≥10⁶ g/cm³ and
little helium for carbon. Compare neighboring histories over the paper's
350 km scale and inspect O and Ne changes. These are screening criteria.
The replay uses different rates and does not reproduce the hydro shock
veto. Histories exceeding the replay limits require a suitable extended
network. In particular the reported core peak exceeds the 10⁸ g/cm³ limit.
Do not clip the data.

For an actual complete expanding history, supply the measured explosion
epoch, position, and rest-frame velocity in cgs. Select bins covering the
full unbound material. Set the network path to the actual pinned source
if it was provided outside the build.

```sh
python3 -B -m tools.supernova.example observables --history double_det/tracers.bin \
  --explosion-s "$t0" --origin "$x0" "$y0" "$z0" --bulk "$vx" "$vy" "$vz" \
  --edges 0 6e8 1e9 1.5e9 2e9 3e9 --freeze-cold
```

Only use the freeze approximation when justified. Keep the standard
[homology and binding checks](SUPERNOVA.md#check-expansion-and-process-recorded-data).
The detached regression must not produce a light curve or ejecta yields.

## Equilibrium checks on Sagan

The strict optimized CPU build (GCC 15, -O1, NDEBUG, no fast math or
floating-point contraction) gave the following results with the supplied
thermal profiles. The binary residuals are dimensionless.

| SCF width | Iterations | Defect | Pressure error | Virial error | Separation (km) |
|---:|---:|---:|---:|---:|---:|
| 64 | 23 | 4.9204 × 10⁻⁴ | 2.9845 × 10⁻³ | 5.2162 × 10⁻³ | 28740.1 |
| 128 | 138 | 9.9412 × 10⁻⁵ | 2.1349 × 10⁻⁴ | 1.0807 × 10⁻³ | 28677.0 |

The 64³ run with a 10⁻⁴ tolerance had a residual of 1.55 × 10⁻⁴ at
iteration 400 and failed that stricter criterion. The 128³ test stopped
at the accepted equilibrium. Both mass and isotope checks passed on both
accepted grids. The primary and secondary radial relaxations lasted 5.566
and 14.415 s, respectively. Final peak Mach numbers were 1.52 × 10⁻⁵
and 2.24 × 10⁻⁶. The corresponding maximum relative temperature changes
were 5.12 × 10⁻⁶ and 2.47 × 10⁻⁶.
