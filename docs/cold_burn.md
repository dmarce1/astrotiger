# Cold helium and carbon–oxygen fuel in Double_Det

A cold, degenerate parcel can contain a great deal of electron energy.
Small net heating can also hide compensating nuclear heating and neutrino
cooling. The CPU hydro path checks isotope rates and the energy source at
each quadrature point.

[Kushnir & Katz, §4.3](https://arxiv.org/pdf/1912.06151) constrain energy
and composition changes over a sound crossing. OctoII keeps that limiter
and its retry loop. [Shen & Moore](https://arxiv.org/abs/1409.3568) show
the sensitivity of helium ignition to composition and network choice.
No close published skip criterion was found for this combination of
aprox13, DG projection and Helmholtz inversion.

## What can be skipped

The screen runs after composition validation, unit conversion and EOS
inversion. It uses the pinned [aprox13 rates](https://github.com/AMReX-Astro/Microphysics/blob/99b9b47cdb6d0d459deefeacdd4d78639bbd5f93/networks/aprox13/actual_network.H)
and [RHS](https://github.com/AMReX-Astro/Microphysics/blob/99b9b47cdb6d0d459deefeacdd4d78639bbd5f93/networks/rhs.H#L1210-L1356),
including screen5 and sneut5. Only the first attempt at a hydro point can
qualify. The [shared predicate](../src/nuclear/cold_burn.hpp) takes cgs
quantities, native mass fractions and the smaller active fractional limit.

* Candidates require 10⁻⁶ to 5 × 10⁷ g/cm³ and 5 × 10⁴ to 8 × 10⁷ K.
  The upper temperature is the end of the low-temperature branch of the
  pinned triple-alpha fit. The interval covers the intended atmosphere
  and cold stellar fuel.
* The sum of mass fractions beyond He-4, C-12 and O-16 must be at most
  10⁻²⁴. This admits the 10⁻³⁰ floors left by a previous full solve.
  Durations above one second or active fractional limits below 10⁻¹⁰
  force a full solve.
* Let `M = sum_i A_i |dY_i/dt|` and let `q` be net specific power from
  the same RHS. The screen requires
  `max(dt, 0.01 s) (|q| + 2e21 M) <= 1e-15 min(e, 1e6 T)`
  in cgs units. Here `e` is specific internal energy, excluding bulk motion.
  Nuclear rest energy per gram is below 10²¹ erg/g. The triangle
  inequality thus bounds the sum of absolute nuclear power and absolute
  cooling by the expression in parentheses even when the two cancel.
  The right-hand side caps the scale below the ideal ion energy of
  He/C/O. At the hottest eligible point this requires estimated L1
  abundance change at most 4 × 10⁻²³ per step. The 0.01 s minimum horizon
  also limits the estimated change per second for tiny steps.

These are conservative **initial rate estimates**. They do not bound a
nonlinear trajectory mathematically. Each half step, restart or new
thermal state gets a fresh decision. A skipped solve returns zero heat
and the incoming normalized partial densities. The existing shock veto,
DG projection and species limiter retain their order. Shortened retries,
other networks, and the public one-zone and conserved network interfaces
use full integration.

## Reproduction

Use the standalone detonation project with a C++23 compiler and mathlib.
On Sagan use a dedicated build directory under /var/tmp and set TMPDIR
there. Run the benchmark separately from correctness checks.

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoII_cold.XXXXXXXX)
cmake -S tests/detonation -B "$build" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -fno-fast-math -ffp-contract=off" \
    -DMATHLIB_INCLUDE_DIR="$HOME/workspace/mathlib/include"
cmake --build "$build" -j1
ctest --test-dir "$build" --output-on-failure
"$build/cold_benchmark"
```

The reference in the tests uses a zero screening limit for individual
parcels and `react<1, 2, Degree::total, Reject, false>` for a CPU DG
sweep. The pinned integrator normalizes absent species to a tiny positive
floor, so a zero final Ni-56 abundance in these initially Ni-free parcels
identifies a skipped solve without a production counter.

## Reduced verification on Sagan

With GCC 15, strict Release and Debug with UBSan gave the same printed
results. The sweep used densities 10³, 10⁵, 10⁶, 3.4 × 10⁷ and 5 × 10⁷
g/cm³, eight temperatures from 8 to 80.1 MK (including both sides of
10 and 80 MK), and durations of 10⁻⁸, 10⁻³ and 0.1 s.

| Initial mass fractions | Skipped / tested |
| --- | ---: |
| He | 82 / 120 |
| Equal C and O | 99 / 120 |
| 50% He, 25% C, 25% O | 74 / 120 |

Six of the 120 thermodynamic states changed eligibility with duration.
The maximum absolute mass-fraction difference was 9.70 × 10⁻²⁵ or less.
All skipped points had zero **returned** heat in the full calculation.
VODE subtracts two floating-point energies, so a zero result can hide
a small physical rate. The mixed DG test with a hot endpoint and a
masked neighbor differed in isotope modes by at most 10⁻³⁰ in code units.

For the ignition check, 128 cold steps of 0.01 s precede identical heat
pulses up to 1 GK at 10⁶ g/cm³. With the external source off, both paths
crossed 1.05 GK on step 96 (0.96 ms). The largest absolute mass-fraction
difference through the sequence was 1.01 × 10⁻³⁰ or less. No temperature
or energy difference was resolved. This tests a return to self-heating
in one parcel. A merger detonation requires separate hydrodynamic evidence.

A separate read-only replay used the initial 1,184 cell means from the
reduced Double_Det smoke checkpoint (width 8, one refinement level,
80 s per code time). It removed bulk kinetic energy and applied a half
step with the local sound-crossing limit and no shock veto, testing every
mean. For hydro steps of 10⁻⁵, 10⁻⁸, 10⁻¹⁰ and 10⁻¹² s the numbers
skipped were 1,184, 20, 0 and 0. The largest absolute mass-fraction
difference was 9.06 × 10⁻¹⁷ and the heat agreed exactly. Both paths
accepted all initial means. This excludes higher modes, gravity and
subsequent hydro steps. The standalone tiny-step regression separately
checks the rejection of an abundance repair exceeding the crossing limit.
