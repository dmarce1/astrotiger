# Keeping late ejecta in the computational domain

[The retention API](../include/expanding_ejecta.hpp) extends a synchronized
local reacting Helmholtz octree. The default tracer and DWD paths still use
a fixed box. No production run, ignition, yield or homologous age follows
from these controls.

## When to enlarge

Start with a stationary control box large enough for the estimated shock
radius, the fastest ejecta and their full trajectories over the interval of
interest. Use the same original cell sizes, physical timestep caps, material,
ambient medium and tracer IDs in both runs. Confirm containment from the
calculation. A mean or percentile ejecta speed cannot bound the fast tail.

Before a candidate synchronization interval, bound the extent of stellar
material **and** shocks, even where there is no tracer. Use the largest
absolute Cartesian coordinate from the box center, in cm. Bound the normal
speed of any wave and both tracer stages throughout the interval, in cm/s.
Include acceleration in this bound. Supply both numbers to `Extent`, then
call `includeHistory`. For a distributed history all owners enter together.
One HPX maximum combines their extents and velocities. The serial history
exposes positions only. Neither sample set establishes a wave-speed bound.

Call `retain` on the quiescent console hierarchy with the next maximum
interval in seconds, a physical buffer in cm, the exterior state, a relative
binding budget and the active detonation policy. Grow when

    R∞ + vmax Δt + buffer ≥ L/2.

This test is conditional on the supplied bounds. Check boundary budgets
independently. A violation at the old boundary requires an earlier clean
checkpoint. A step that cannot fit in one doubling must be shortened or
started from a larger box. Out-of-domain predictors and correctors still
raise errors. Never wrap, delete, reseed or extrapolate a missing trajectory.

[Endeve et al. (2012), p. 4](https://doi.org/10.1088/0004-637X/751/1/26)
added a layer of blocks and restarted before shock contact.
[Ono et al. (2013)](https://doi.org/10.1088/0004-637X/773/2/161) extended
the domain as the shock propagated. [Röpke (2005), §§2 and 5–6](https://arxiv.org/abs/astro-ph/0408296)
used a continuously expanding grid and tracked the convergence of velocity
and energy measures. These precedents do not validate the combined DG,
isolated gravity and tracer transfer here.

## Transfer and accounting

Require physical diode faces, ratio two, an aligned octree with a multiple
of four root blocks on each axis and room for one more level. No rotating
or cosmological frame is accepted. With base width N, a level-l cell with
index i moves to level l+1 with index i + N 2^l / 2 on each axis. The box
side doubles, so the physical cell bounds and basis are identical. The AMR
builder balances the new collar. Every interior donor must map to precisely
one patch. Copy all gas fields and all partial-density means and higher
modes in transport order. Discard the temporary destination on failure.

Only the added volume 7 L³ receives uniform stationary gas. Its density,
gas energy density and partial densities are supplied in the original
hydro units, with a positive pressure required from the EOS. No atmosphere
seeds are added. [Boos et al. (2021), §2.3](https://doi.org/10.3847/1538-4357/ac07a2)
show why a low total ambient mass alone cannot exclude a reverse shock.
Vary its density, temperature and the enlargement time independently.

The solver uses a unit cube. Density and velocity scales D and V stay fixed.
The new code second is 2 L/V. Code time halves at fixed physical time.
The code gravitational constant is G D (L/V)² using the **current** L.
The code mass and energy units D L³ and D L³ V² grow eightfold. Compare
cumulative budgets in cgs, including heating, boundary losses, driving and
any earlier atmospheric adjustments. Do not carry old integrated code-unit
values across a doubling unchanged.

The new James solve uses the complete enlarged density. `Addition` returns
the introduced mass, gas energy, transport-order isotope masses, old and
new Poisson widths and both negative binding energies in cgs. Check

    M' − M = M_shell                  P' − P = 0
    M'_k − M_k = M_shell,k
    (E'_gas + W') − (E_gas + W) = E_shell + (W' − W).

The last term includes changes in gravitational discretization. It is
never deposited as heat. Reject growth if |W' − W| exceeds the supplied
fraction of |W|. The gravity grid uses the active cell count and may lose
physical resolution, particularly after repeated growth. Record both
widths and compare with the fixed control even if the energy check passes.
The old and new meshes and fields coexist during transfer. Budget for this
peak and for the new Poisson width before starting.

## Histories and restart

Keep the original `Units` of the O2TRAC01 writer and its initial species
order. After a successful transfer use the new code time, domain length
and gravity constant for subsequent advances. The shared options change
only after the solve and acceptance check. Synchronize any worker settings
before the next advance. Call local `captureHydro` with the growth count
after an accepted endpoint. At a remap alone write **no** frame.

For the [distributed tracer interface](distributed_tracers.md), keep the original units and
configuration, use `redistribute(owner)` if ownership is needed immediately,
and pass the accepted flag and growth count to its hydro adapter. The
adapter routes predicted and corrected positions. Pair the saved prefix
from `checkpoint(physicalSeconds)` with the matching synchronized mesh,
growth count, original units, cycle, active settings and cgs ledgers.
The mesh checkpoint checks the burn unit, gravity and layout. Reopen the
history at exactly the corresponding physical time. The distributed API
owns prefix integrity. The serial clock and size checks alone cannot
detect every possible corruption.

This is an opt-in library operation. The DWD driver does not automatically
resize its grid, convert its orbit and budget metadata, or publish an
enlarged DWD restart. Never feed a modified size to an old DWD restart.

## Successive homology checks

Use the pinned Microphysics source as in [SUPERNOVA.md](../SUPERNOVA.md).
Run from the repository root with the physical frame at explosion.

```sh
export OCTOII_MICROPHYSICS=/path/to/pinned/Microphysics
python3 -B -m tools.supernova.expansion tracers.bin \
  --explosion-s "$epoch" --origin "$x" "$y" "$z" --bulk "$vx" "$vy" "$vz"
```

The tool reads bounded chunks of the memory-mapped history. It does no
reaction replay. It compares the final age t with the latest positive age
s ≤ 0.9 t, then uses s as the next endpoint, working backwards. The
search excludes the endpoint and checks the measured time gap after
rounding the absolute cutoff. This matters on large-offset clocks. Use
`--intervals` for more than two intervals. Each interval reports all
[seven homology checks](../SUPERNOVA.md#check-expansion-and-process-recorded-data),
the bound and unbound masses, the fastest outgoing ID and speed and the
kinetic energy. The command requires every interval to pass the tighter
limit for exit status zero. Defaults are 5% and 2.5%. These are engineering
thresholds. A failed interval must not be discarded. Verify thermal coverage,
binding sensitivity, isotope replay and velocity binning separately.

## Reproduce the controls

Use a DWD-enabled build including the diode boundary, James gravity, HPX,
Helmholtz and aprox13. Add the following to its CMake configuration for
each of Debug and Release, using separate build directories. Use strict
floating point and the same physics inputs for both.

```sh
export TMPDIR=/var/tmp
cmake -S . -B "$build" -DBUILD_TESTING=ON \
  -DCMAKE_PROJECT_octoII_INCLUDE="$PWD/tests/expanding_ejecta.cmake"
cmake --build "$build" --target check_expanding_ejecta
ctest --test-dir "$build" -R '^DWD[.]ExpandingEjecta$' --output-on-failure
```

For the offline checks only, run `python3 -B tests/check_expanding_ejecta.py -v`.
Pass the path to the native executable before `-v` to include the solver.
The native test uses a single HPX locality. The compressive case advances
the production DG equations across a box change and an HDF5 restart.
The independent free-expansion case supplies prescribed cell means at
five epochs and measures the accepted tracer samples with the EOS and
isolated field. It checks containment and the homology analysis against a
known trajectory. To run the separate tracer compatibility checks in
the same build, set `CMAKE_PROJECT_octoII_INCLUDE` to a file that includes
both `tests/expanding_ejecta.cmake` and `cmake/distributed_tracers.cmake`
by absolute path. Configure the HPX launcher as in the
[tracer instructions](distributed_tracers.md) and enable
`OCTOII_WITH_APEX`. Build `check_distributed_tracers` and run the
`Tracers.OneOwner` and `Tracers.TwoOwners` tests separately.

## Controlled results on Sagan

The [native control](../tests/check_expanding_ejecta.cpp) uses one CPU
worker on one HPX locality, RK, aprox13, Helmholtz, isolated James gravity
and diode faces. Both builds used GCC 15, APEX instrumentation and
`-fno-fast-math -ffp-contract=off` on the combined tree based on
`2ae93f6f`. Release used `-O1 -DNDEBUG`. Debug used `-O0 -g0` with address
and undefined-behavior sanitizers in the hydro library. All six checks
passed in each build. The reported step budgets, binding energies, shock
counts, field comparison and expansion metrics agreed at the printed
precision. The tables below use the Release output.

### Shock and budgets

The comparison starts with a 4 × 10⁹ cm cube and an independent fixed
8 × 10⁹ cm cube. Advance 100 μs, enlarge the smaller domain at the accepted
endpoint, then advance another 100 μs. The original 512 cells remain at
5 × 10⁸ cm resolution. The 448 added coarse cells contain 1 g/cm³ helium
at 10⁷ K. The isolated solve goes from 8³ to 16³. The 5% relative binding
budget accepts the transfer. A zero-budget control rejects it and retains
the original clock and units.

| Quantity | Result |
|---|---:|
| Added mass | 4.48 × 10²⁹ g |
| Added gas energy | 4.52616 × 10⁴⁴ erg |
| Binding energy before → after | (−3.60704 → −3.61651) × 10⁴⁷ erg |
| Absolute binding change divided by initial magnitude | 0.2624% |
| Final relative Poisson residual, worst case | 5.41 × 10⁻¹⁵ or less |
| Compressive cells after the first advance, both layouts | 176 |
| Largest absolute mass residual divided by step-start mass | 1.12 × 10⁻¹⁵ or less |
| Largest absolute energy residual divided by gas energy plus absolute binding | 2.91 × 10⁻¹⁶ or less |
| Largest absolute isotope change divided by step-start mass, before outflow adjustment | 2.14 × 10⁻¹⁰ or less |
| Final sum of absolute cell-mean differences divided by the fixed-box absolute sum | 2.254 × 10⁻⁸ |

The final comparison sums all five conserved fields in code units, with
equal weight per cell. It is a discrete overlap diagnostic. The separate
integral tests use cell volumes, check each momentum component and all
isotopes, and account for outflow and source heat during the two steps.
In this cold case, each absolute isotope change is bounded by the total
escaping mass plus 10⁻¹⁰ times the step-start mass. A separate
refined-corner case retained nonzero higher modes through two transfers
(71 → 176 → 365 blocks). These short steps test compression and accounting.
They do not measure a converged shock speed or rule out later reverse shocks.

### Fast trajectories

At 0.70 s the prescribed front occupies cells out to 1.5 × 10⁹ cm. A
0.20 s bound at 2 × 10⁹ cm/s plus 1.1 × 10⁸ cm of clearance triggers
enlargement before the outer layer is reached. At that instant all modes
match the independently initialized fixed box. Two moving tracers cross the
original boundary, reaching ±2.5 × 10⁹ cm by 1.25 s. The stationary tracer
remains bound. The seed weights give 3 × 10³⁰ g unbound, 10³¹ g bound
and 6 × 10⁴⁸ erg kinetic energy in the unbound sample. They are fixture
weights, independent of the Eulerian shock budget. Restarted and uninterrupted
history files match byte for byte in both the shock and prescribed cases.

| Unbound sample diagnostic or total mass fraction | 0.90 → 1.05 s | 1.05 → 1.25 s |
|---|---:|---:|
| Relative rms velocity residual | 1.19 × 10⁻¹⁶ | 0 |
| Relative rms velocity drift | 0 | 0 |
| Density scaling error | 6.66 × 10⁻¹⁶ | 0 |
| Internal / kinetic energy | 0.000194 | 0.000162 |
| Absolute potential / kinetic energy | 0.008273 | 0.008269 |
| Changed binding fraction | 0 | 0 |
| Ambiguous fraction | 0 | 0 |

Both box histories give the same seven metrics and pass at 0.05 and 0.025.
The results test the estimator and the sampling of a prescribed flow. Establishing
homology of evolved stellar ejecta still requires complete physical histories
and sensitivity checks. Multi-locality hydro enlargement, live GPU state,
a production DWD restart and a merger calculation are outside this control.

### Tracer compatibility

The [tracer controls](../tests/check_distributed_tracers.py) passed with
one and two HPX localities in both builds on the same host. APEX on and
off produced identical histories. The restarted files matched the serial
reference byte for byte, including the portable prefix in the two-owner
case. The remote action label appeared once per instrumented two-owner
run. In the separate 8,192-particle, five-frame traffic check, 2,048 movers
used four data buffers carrying 114,688 bytes in total, excluding votes
and transport overhead.

These tests exercise ownership changes, prefix integrity and the enlarged
sampling geometry. The actual DG hierarchy enlargement and isolated solve
above run on one locality. A multi-locality end-to-end expansion remains
unverified.
