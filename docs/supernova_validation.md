# Double_Det validation from a detached pair to ejecta

**Independent reconstruction. The physical outcome is unresolved.** The target is
1.0 + 0.6 solar masses, each including 0.01 solar masses of helium. There is
no original pre-ignition snapshot here. The current evidence ends before the
physical drive release. Neither a detonation nor a failed ignition can be
inferred from these short runs.

## What the evidence supports

| Phase | Demonstrated | Still needed |
| --- | --- | --- |
| A | [Short coupled controls](merger_stability.md), drive latch regression, radial projections, matched restart data | Surface heating audit, angular momentum closure, orbit with and without burning, independent mapping, slower drive and observed free impact |
| B | [Planar controls](detonation_convergence.md) and [curved controls](helium_shell_detonation.md) | Resolved shock and burn separation, threshold brackets stable under timestep changes, measured mixture and incoming flow |
| C | A small coupled fixture | Measured integrated cost for detached, mixed stream and hot front, production capacity with margin |
| D | [Expansion transfer checks](expanding_ejecta.md) and [tracer ownership](distributed_tracers.md) | Complete restartable histories through actual compression and outflow, validated rates, sampling and remap studies |
| E | Event order and mesh comparison on synthetic probe data | An unseeded sequence including a physically confirmed impact and independent core propagation, or a documented null through a specified interval |
| F | Prescribed shell and grey transport checks | Physical ejecta, validated yields, multidimensional transfer and matched observations |

The Python module always emits `scientific_status = unresolved` and the
open requirements. A zero exit means the requested analysis ran. Read the
individual results. No input flag promotes engineering data to physics.
Malformed data raise an error. Missing events remain censored at `until_s`.
Do not treat an unobserved event as a negative detection.

## Reproduce the checks

Run from the repository root with Python 3 and NumPy. The native reader also
uses SciPy, h5py and the [pinned Microphysics data](../tools/supernova/NETWORK.md).
Use closed files and set `OCTOII_MICROPHYSICS` to that source tree. Do not
analyze a changing checkpoint. All examples are offline.

```sh
export TMPDIR=/var/tmp OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B tests/test_supernova_validation.py -v
python3 -B -m tools.supernova.validation replay
python3 -B tests/check_source_size.py
```

The optional archive test requires `OCTOII_VALIDATION_ARCHIVE` pointing at
the preserved joint fixture parent containing `Release/Release.saved.sha`,
`Debug/Debug.saved.sha` and the corresponding `cases/` directories. The test
pins both manifests and the base config, verifies 48 selected inputs, then
recomputes the passive and active audits and compares with the recorded JSON.
It skips the archive case explicitly if the variable is unset. Keep the
archive private. Repository tests do not download or recreate it.

### Historical pilot

The historical inputs came from the 338f224c base with the 41-file joint
integration overlay, subsequently integrated at 63bcc7c3. The analysis base
is 00154e70. The stability modules, history reader path, network data and
smoke configuration match the archived analysis. Later remap arithmetic and
847 keV binning changes do not enter these checks. The archival input
description includes the overrides in [check_merger_controls.py](../tests/check_merger_controls.py).
Use the config and **all** overrides when reproducing a case. The base file
alone specifies different steps and forcing.

The offline reanalysis verified all 48 selected file hashes. Each unforced
case covered two 10 µs steps. Both the Release restart and Debug
continuation of the saved Release first step matched the uninterrupted
endpoint in all compared fields and histories. The recomputed binary
diagnostics matched the archived JSON. No scan returned a hot candidate.

| Diagnostic | Burning off | Burning on |
| --- | ---: | ---: |
| Maximum relative mass residual | 5.44 × 10⁻¹⁶ | 5.44 × 10⁻¹⁶ |
| Maximum relative energy residual | 2.09 × 10⁻¹⁵ | 2.09 × 10⁻¹⁵ |
| Maximum absolute Jz residual (g cm²/s) | 1.63228 × 10⁴⁴ | 1.63228 × 10⁴⁴ |
| Maximum relative Jz residual | 2.65 × 10⁻⁷ | 2.65 × 10⁻⁷ |
| Largest tracer temperature rise (MK) | 35.2265 | 35.2265 |
| Peak L1 density (g/cm³) | 0.0026992 | 0.0026992 |
| Initial primary shell depth / minimum spacing | 0.13239 | 0.13239 |

These measurements cover only 2.48 × 10⁻⁷ turns. Heating persisted at zero
nuclear heat with both sources off. The cause is unresolved. Neither
control reached impact. In the [separate driven control](merger_stability.md#coupled-smoke-mesh)
the angular momentum residual reached 8.05 times the imposed change.
The 0.002 g/cm³ test cutoff checks latch logic only. The historical
reanalysis here used the two unforced families exclusively.

All 11 validation tests passed with this archive. The synthetic successful
path met the front targets. Removing post-compression propagation from
only the half-step case flagged resolution dependence. Truncating all
four at impact left the sequence incomplete. The transport control passed
both homology thresholds and the peak luminosity changed by less than 10%
under integration step halving. These are tests of the reporting workflow.

For a closed native pair, set `run`, `peer`, `config` and `revision` to
the run directory, restarted directory, exact INI and 40-digit solver base
revision. Here is the active unforced smoke case. Add `--passive` for its
no-burning counterpart.

```sh
python3 -B -m tools.supernova.validation pilot "$run" --peer "$peer" \
    --config "$config" --source-revision "$revision" --origin synthetic \
    --drive-km-s 0 --scan
```

Record separate build flags, overlays and command lines. The output hashes
the input INI, profiles, binary ledger, tracer prefix and checkpoint.
`source_revision`, backend, locality count and origin are caller declarations.
Default backend and locality count are CPU and one. Use `--fixture-id`
with `detached`, `mixed_stream` or `hot_front` as in the phase C manifest.
Quantities use cgs unless the name specifies km, days, angstroms or solar
masses. The SHA-256 values identify file bytes. HDF5 packing may differ.
The restart comparison checks all datasets and attributes, including
corrections, plus exact profile, CSV and tracer bytes. It does not establish
that a rejected step, layout change or drive switch occurred.

The native analyzer delegates to the [stability audit](merger_stability.md)
while both centers exist. It checks every accepted synchronization and
reconstructs signed mass, energy and angular momentum budgets with escaped
material, atmosphere, nuclear heating, drive work and torque. The residual
divided by drive impulse is undefined at zero drive. The shell thickness
divided by the finest **initial** spacing is an upper bound, since the shell
may span coarser leaves. Compare the radial inventory, helium-rich fraction
and thermal drift separately. Compare both profiles, direct fine starts
versus subdivided parents, gravity, grid phase and box before trusting the
surface gradient. [Katz et al.](https://arxiv.org/abs/1512.06099) used
equilibrium and orbital diagnostics to test stellar hydrodynamics.

Use 100 km/s and 10⁴ g/cm³ for the unseeded reference. Measure L1 at each
accepted step and keep the drive off from the first threshold crossing.
Record a separate slower-drive case and zero-drive controls. The smoke mesh
and any lowered threshold require `synthetic` origin. Keep snapshots before
and after release, at first impact and before suspected ignition. The
optional [scanner](../tools/supernova/double_det.py) gives earliest
fuel-consuming candidates per fuel. Its fixed-electron-fraction network can
reject cold and dense trajectories. An omitted scan produces null and
an empty successful scan produces an empty map. Neither proves quenching.

## Event and convergence report

`python3 -B -m tools.supernova.validation study matrix.json` accepts four
reduced records. Generate the **synthetic input example** with

```sh
python3 -B -c 'import json; from tools.supernova.validation.controls import runs; print(json.dumps(runs(), indent=2))'
```

The top-level keys are `coarse`, `middle`, `fine` and `half_dt`. Embed each
pilot result in its matching `pilot` field. Supply a directly measured
initial mesh digest, the timestep, common observation endpoint, source and
numerical controls. The matched mesh series holds timestep fixed. The
fourth case halves it on the fine mesh. Require three independent direct
initializations, matching profiles, distinct output hashes, a shared fine
initial mesh and consistent control metadata. Digests and declarations
cannot prove ancestry. Archive the initializer inputs and mesh dumps and
check output cadence, regrid times and actual accepted steps independently.
A coarse restart discards the gradients being tested. Keep seeded controls
out of this matrix. For sensitivity to limiter, gravity, phase, network or
drive, retain separate matched comparisons.

After permanent release, the tracer must cross freely and enter the primary
sphere. Supply grid evidence of a continuous stream and surface shock at
that ID and time. A tracer entry alone leaves an entry candidate. Later
measurements are supplied reductions, not quantities extracted automatically
from a global temperature maximum. Archive the underlying masks, profiles,
incoming composition, compression history and probe tracks with the matrix.
The four-passage convention follows the [front tests](detonation_convergence.md).
Each probe gives path distance, integrated upstream motion along that path,
time, fresh fuel flag, pressure ratio, local fuel fractions before and after,
heat and a measured shock-to-burn separation. Intervals use
Δ(path − upstream displacement) / Δt. The screening thresholds are a
pressure doubling, at least 20% fuel consumption and positive heat and lag.
The shell path runs from onset to the antipode. The inward shock must
focus, then a distinct outgoing C/O sequence must persist in fresh fuel
after compression ends. Compare multiple late secondary measurements with a
stable track ID. A donor tag or a bound mass alone cannot establish survival.

The report retains coarse-to-middle, middle-to-fine and fine-to-half-step
differences. Relative changes use the finer value. Zero has an absolute
difference only. The planning target is unchanged event order and under
5% change in each strong-front speed and shell-to-core delay on the last
mesh and timestep comparisons. A reversal sends the physical problem back
to phase B. Keep all nulls, upper limits and unresolved intervals.
[Katz and Zingale](https://arxiv.org/abs/1903.00132) found ignition highly
resolution-sensitive. [Shen and Moore](https://arxiv.org/abs/1409.3568)
showed why composition and the network must be varied separately.

## Comparison epoch and late evolution

`python3 -B -m tools.supernova.validation aperture snapshot.json` takes the
format of `aperture.intermediate` in the replay. Use the phase of primary
ejecta reaching the secondary. Supply the aligned pre-ignition FLASH time
origin, 7.5 s snapshot, binary center-of-mass cube of side 55,000 km,
network, isotope masses inside and total stellar mass outside. Compare all
13 species with [Mehta et al. Table 1](https://arxiv.org/html/2602.23414v1#S3.T1)
only when over 99% remains and the full 1.6 solar masses close. Subtract
the atmosphere first. This is a declared aperture reduction. Retain the
grid integration and frame transformation separately. The FLASH approx13
and AREPO alpha-chain nickel inventories are 0.4305 and 0.2504 solar masses.
FLASH includes additional side channels. Report signed discrepancies for
each network independently. At 7.5 s burning continues. The 14 s endpoint
does not demonstrate freeze-out or homology.

For an independently measured explosion epoch, position at explosion and
bulk velocity in the remnant frame, use

```sh
python3 -B -m tools.supernova.validation expansion "$run" \
    --explosion-s "$t" --origin "$x" "$y" "$z" --bulk "$vx" "$vy" "$vz"
```

The native check verifies contiguous tracer frames against the binary
clock, scans all samples for thermodynamic coverage and tests two late
intervals at 5% and 2.5% using [expansion.py](../tools/supernova/expansion.py).
Check outflow and unique IDs across remaps separately. Density and
temperature extrema can veto reaction coverage. They cannot validate a
network. Require the independent screened and weak-rate comparison, high
temperature equilibrium and residence limits, cold intervals, electron
fraction and heating budgets on **every** path. Rerun with finer tracer
mass, cadence, substep sampling, velocity bins and reaction tolerances.
[Seitenzahl et al.](https://arxiv.org/abs/1005.5071) varied tracer sampling
independently. [Röpke](https://arxiv.org/abs/astro-ph/0408296) followed
expansion before evaluating homology.

The synthetic transport control prescribes products for two expanding
shells and one bound parcel. Speeds equal the RMS speeds of the uniform
shells. It checks mass, abundance fractions, binding, binned kinetic energy,
radioactive power, deposition, escape, stored and radiated energy and work.
It samples the grey curve daily and halves the integration step, reporting
rise, bolometric decline and a Planck continuum at peak. The timestep
difference measures numerical sensitivity of this control only.

No physical replay, ARTIS packets, lines, colors or observational residuals
are supplied. With qualified ejecta, compare the same velocity and isotope
inventory in [grey transport](../tools/supernova/TRANSPORT.md) and
[ARTIS](../tools/supernova/ARTIS.md). Record packet count and independent
realizations, bandpasses, distance, extinction and time zero. Separate
numerical changes from progenitor, rate and transport uncertainty. The
proposed 10% targets on ejected nickel and peak luminosity require matched
physical refinements. Radial averaging loses viewing-angle information.
[Pakmor et al.](https://arxiv.org/abs/1201.5123) performed a merger-to-light-curve
calculation for a different binary.
