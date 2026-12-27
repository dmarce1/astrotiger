# Quokka and PLUTO CPU comparisons

Reference AstroTiger `1d7c55a44329cdcd9d8f8a9c08e087bfe882cdd4`.
These compare builds of AstroTiger. The other solvers supplied ideas for
avoiding two computations whose results are discarded.

## CPU Euler HLLC

[Mignone et al., §2.3](https://arxiv.org/pdf/astro-ph/0701854#page=6)
describe the approximate Riemann solvers in PLUTO. The
[PLUTO HD implementation](https://github.com/JohannesBuchner/PLUTO/blob/9356273b66309fd84778aa981344a2faeae9c756/Src/HD/hllc.c#L61-L109)
computes both physical fluxes and the outer wave bounds, then handles
one-sided fans before solving for the contact. [Quokka's HLLC implementation](https://github.com/quokka-astro/quokka/blob/ee7e2ed807e8f7ff9354918d82c668881687a2c3/src/hydro/HLLC.hpp#L135-L163)
uses the same upwind identity to restrict the HLL blend to the fan interior.
[Wibking and Krumholz, §2.2.1](https://arxiv.org/pdf/2110.01792#page=5)
explain the role of shock stabilization.

AstroTiger widens its bounds for normal shocks first. If no lane satisfies
`sL < 0 && sR > 0`, the original contact and two-wave masks are both false.
Every such lane previously reset the contact speed to positive zero, choosing
the right flux when `sR <= 0` and the left otherwise. The shortcut makes that
selection directly, even when the two directions share a pack. It returns
from the individual solve so the outer pressure-ratio blend can still request
a second solve. A single interior lane retains the general pack path.
No additional array, interface transfer or change to LLF/HLL is needed.

## Implicit radiation exchange

[He, Wibking and Krumholz, pp. 8–9](https://arxiv.org/pdf/2407.18304#page=8)
describe the Newton iteration and its Jacobian. [Quokka's single-group source step](https://github.com/quokka-astro/quokka/blob/ee7e2ed807e8f7ff9354918d82c668881687a2c3/src/radiation/source_terms_single_group.hpp#L283-L309)
checks convergence before computing the heat capacity and derivatives.
AstroTiger instead eliminates the momentum equation and solves a scalar
energy equation. The trial tests its own residual criteria as soon as the
energy residual is available. An accepted Newton probe no longer evaluates
the squared reduced flux or the scalar Jacobian. The thin-cell first-probe
test, near-cone condition, nonfinite rejection, bracketing, opacity retry,
and final gas and radiation updates retain their original rules.

These are separate from [the earlier failed species arithmetic trial](../castro_amrex/followup.md)
and [the hydro collective and stage fusion study](../hydro_vote.md).
Neither touches distribution, checkpoint format, GPU code or compiler flags.

## Paired measurements

On 2026-12-27 we ran on MrCharlie, a Xeon Gold 5118 system with GCC
13.3.0, using `-O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off`
for both builds. The HPX tests used one worker. This was a shared-host pilot.
CPU 20 was pinned and its sibling 44 reserved. A one-second preflight measured
48.78% host activity, 0.99% on CPU 20 and 1.01% on CPU 44. Other cores ran
independent work throughout. All four binary hashes matched before and after.

The [raw data](pairs.csv) contain 20 paired rounds with alternating first
build. We ran the probe followed by the step driver in fresh processes for
each build. The time columns store total elapsed nanoseconds for `calls`
face solves, source updates or complete steps. The table shows individual
medians per call and the median of **baseline/trial within each pair**.
Wins count pairs in which the trial was faster. All 340 paired output
signatures matched, including across repetitions.

| Face flux | Baseline (ns/face) | Trial (ns/face) | Speed ratio | Wins / 20 |
|---|---:|---:|---:|---:|
| `scalar_wind` | 65.99 | 60.41 | 1.0927 | 20 |
| `scalar_slow` | 82.68 | 81.11 | 1.0158 | 16 |
| `pack_wind` | 32.69 | 23.11 | 1.4141 | 20 |
| `pack_slow` | 33.01 | 33.13 | 0.9914 | 7 |
| `pack_mixed` | 32.93 | 32.96 | 0.9947 | 8 |
| `moving_opposite` | 29.15 | 19.98 | 1.4604 | 20 |
| `moving_slow` | 29.57 | 29.19 | 1.0001 | 10 |

| Radiation source | Baseline (ns/cell) | Trial (ns/cell) | Speed ratio | Wins / 20 |
|---|---:|---:|---:|---:|
| `balanced` | 229.37 | 191.74 | 1.1878 | 20 |
| `thin` | 487.76 | 451.43 | 1.0769 | 20 |
| `moving` | 1047.04 | 1016.51 | 1.0343 | 18 |
| `stiff` | 1549.06 | 1528.30 | 1.0134 | 18 |
| `beam` | 625.73 | 590.82 | 1.0601 | 18 |
| `no_source` | 70.83 | 71.15 | 1.0016 | 12 |

| Euler advance | Baseline (ms/step) | Trial (ms/step) | Speed ratio | Wins / 20 |
|---|---:|---:|---:|---:|
| `rk_wind` | 4.027 | 3.696 | 1.0800 | 19 |
| `rk_slow` | 4.900 | 4.797 | 1.0178 | 16 |
| `ader_wind` | 5.921 | 5.477 | 1.0805 | 18 |
| `ader_slow` | 6.805 | 6.741 | 1.0097 | 13 |

The strongest face gains came when the entire pack was outside the fan.
The slow and mixed stationary packs were 0.86% and 0.53% slower at the
median. Treat differences around 1% cautiously on this host. The supersonic
periodic steps improved in 19/20 RK3 pairs and 18/20 ADER pairs. The
balanced scattering test skips the only Jacobian evaluation. For a stiff
source the last derivative costs less relative to all preceding iterations.
The zero-opacity case bypasses the implicit solver and serves as a control.
We retained both changes. These workloads do not establish performance
for a complete astrophysical simulation.

## Checks and reproduction

Place this directory in both source trees at `benchmark/quokka_pluto`.
Use the same Release compiler, HPX installation and CPU affinity.
The standalone CMake file builds only the two drivers.

```sh
cmake -S benchmark/quokka_pluto -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j1
build/probe --check > check.bin
build/steps --hpx:use-process-mask --dump steps.bin
```

Compare both files with `cmp` between builds and against a second run.
For the timed commands run `build/probe --time` and
`build/steps --hpx:use-process-mask`. The output fields are case, calls,
total ns and an untimed output signature. The source and face loops use
4,099 cells, including a scalar remainder for packed sweeps. They warm up
once and time 6 and 48 passes respectively. Radiative exchange checks gas
plus reduced-speed-weighted radiation, including the momentum units, and
records all eight conserved components, the tracer and the iteration count.
The inputs include a streaming beam, weak exchange and a stiff case with
reduced light speed. Face tests include scalar and packed 3D stationary
faces, and 2D moving faces with opposite supersonic donors in one pack.

The periodic 35 × 35 Euler driver uses three modes per direction. The
density is a smooth oblique wave with velocities (4, −4) or (0.125, −0.125).
A warm-up step precedes four measured steps, including the CFL snapshot
and limiter. Each run checks conservation of both momenta, mass and energy,
and records all five timesteps and all final coefficients. Initialization,
output verification and process startup are outside the measured intervals.

Both strict builds on CPU 15 passed all 71 tests in `test_physics.cpp`
and `test_moving_flux.cpp`, including the new opposite-donor test, the
normal shock blend, stiff exchange and invalid inputs. Both drivers gave
identical dumps on two runs per build. The full step dump has 1,176,160
bytes and the probe dump has 3,279,200 bytes.

```text
b21212dbd234b407cc3b80883b45aed43ca5a96a9102d25b12e87ab177543755  check.bin
a9b976d3c40c9f5b393d4adb65275b12de1c865f39e2d7495f1b72e84c0d8d1d  steps.bin
```

No new persistent state or grid-sized scratch is required. The probe's
executable text increased by 312 bytes (102,916 to 103,228). Step driver
text fell by 532 bytes (347,741 to 347,209). Their data and BSS sizes
were unchanged. No process performance counters or peak RSS measurements
were taken in the pilots.
