# Pulsar evolution controls

`pulsar::v1::Evolution` advances one GRFFE exterior at a time. The aligned
and tilted cases sample a rotating relativistic star once. They hold its
angular velocity and metric fixed. The source control evolves spacetime,
magnetized gas and radiation together in a separate homogeneous problem.
It contains no surface, exterior or spatial transport.

## Reproduction

From the repository root, use a separate build directory for each configuration.

```sh
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_pulsar.XXXXXXXX)
for mode in Release Debug
do
    cmake -S tests/pulsar_evolution -B "$b/$mode" -DCMAKE_BUILD_TYPE="$mode" \
        -DCMAKE_CXX_FLAGS="-Wall -Wextra -Wpedantic -ffp-contract=off" \
        -DCMAKE_CXX_FLAGS_DEBUG="-O0 -g1 -fsanitize=undefined -fno-sanitize-recover=all"
    cmake --build "$b/$mode" --parallel 1
    ctest --test-dir "$b/$mode" -j1 -V
done
"$b/Release/pulsar_example" aligned 12 32
"$b/Release/pulsar_example" tilted 12 32
"$b/Release/pulsar_example" wind 12 32
"$b/Release/pulsar_example" sources 32
"$b/Release/pulsar_heating"
"$b/Release/pulsar_current"
```

The exterior arguments are an even angular count N and a step count.
The grid has (N+1) × N × N points. Each step uses the mesh CFL limit.
The stellar models use the Γ = 2 rotating equilibrium with 128 radial
intervals, six harmonics and Ω = 0.01509. The outer radius is 42. Tilts
are 0° and 60°. The dipole moment of one is a numerical normalization
on a prescribed background. Reported power and torque are instantaneous
at the last sample. Injected energy, escaped energy and impulse are time
integrals over the entire run. These short runs measure startup behavior.

The flat Michel control has inner radius 1, outer radius 3, magnetic flux
4πq with q = 0.8, and Ω = −0.1. Checks also reverse Ω. The analytic
outward torque is 8πq²Ω/3. Power is Ω times that torque. The analytic test
refines the polar quadrature at fixed radial and azimuthal resolution.
It does not establish convergence of the time-dependent dipole.

## Whole-step exchange

All public driver quantities use G = c = M☉ = 1 except explicitly named
CGS values. `Scale::solar()` uses the repository constants without changing
global units. With L = GM☉/c² and U = M☉c², coordinate seconds per code
time are L/c. Multiply a physical triad field by B₀ = √(4πU/L³) for gauss
and code charge by B₀L²/(4π) for statC. A tube points away from the star
at either magnetic pole. Its current is signed statC per coordinate second.
A local proper interval is α times the coordinate interval for the Eulerian
observer. Return energies already include redshift. Never multiply by
lapse a second time.

`advance(dt, owner)` calls the owner with the exterior and an `Interval`.
Its `Step` must carry the same sequence, start and duration. Commit once
after every stage and subcycle. The shell clock must reach the end of
that interval. A failed owner may have modified state. Discard that run
or restore all components at the last synchronized boundary. The parity
test copies the small in-memory state at such a boundary and continues
both copies. There is no persistent GRFFE checkpoint reader on the
baseline. Production stepping keeps one shell with its own RK workspace.

For the prescribed spinning conductor the RK-integrated impulse is the
surface work divided by the constant nonzero Ω. Torque is positive outward,
so an isolated star would lose that angular momentum. The prescribed case
reports no measured stellar loss. A responding surface supplies its own
integrated impulse and independent rotational energy and angular momentum
losses through `SpinLoss`. This contract alone cannot evolve a star.

`Patches::add` consumes the agreed version-one gap return fields and a
pre-step charge in statC. Only `exteriorWork` is already in code energy units.
For a patch let C be its net cost. The following equations use one common
energy unit after conversion.

```text
C = Δunresolved_storage + returned + escaped + photonsIn + photonsOut − supply
R_kinetic = C + Δresolved_parallel_field − driver
R_coupling = driver − Δresolved_parallel_field − exteriorWork
R_shell = ΔEM + escaped_EM + killingLoss − injected_EM + exteriorWork
R_surface = injected_EM − spin_loss                (zero if prescribed)
R_total = ΔEM + escaped_EM + killingLoss + C − input
input = spin_loss if measured, otherwise injected_EM
R_charge = ΔQ + returned_charge + escaped_charge − supplied_charge
```

Thus R_total is the sum of the four energy residuals. Neither the patch
driver nor the surface flux is an additional energy source in the live
budget. Resolved parallel field energy belongs to the exterior. Storage
contains particles, photons and only the unresolved field. Return heating
excludes rest mass and is a subset of the energy carried back to the star.
An incident photon travels
inward to the star and leaves the patch exactly once. The number of pairs is a diagnostic.
The Eulerian correction categories describe the same repairs already
included in the Killing loss. The independent Gauss integral uses the
difference between outer and inner densitized electric fluxes, including
the tilt of the inner surface. It is separate from the local tube charge.

## Dynamical source control

The homogeneous test uses the production `fo_ccz4::rhs`, `grmhd::sources`,
`grrad::Frame::geometry`, both matter stress hooks and the implicit magnetic
`grrad::exchange`. Each explicit update uses the same old slice. Project
the geometry once, then exchange on the new slice. This first-order
split advances to t = 0.04. The initial slice has flat spatial metric,
zero momentum, isotropic extrinsic curvature and K = −√(24π E_total).
The magnetic stress drives shear. The Hamiltonian and momentum diagnostics
include radiation with the same sign as matter. The energy balance subtracts
the integrated geometric work from the change in densitized gas plus
radiation energy. Internal absorption cancels. No stationary Killing energy
is assumed for this problem.

## Returning particles and feedback

The heating control places a stationary receiver on the rotation axis at
90% of the stellar polar coordinate radius. It uses the prescribed metric
there. A single weighted electron packet returns along four one-centimeter
links with uniform lapse and no imposed current. During the coordinate
interval 0.25/(αc), its rest energy goes to a separate sink. Deposit only
the redshifted kinetic energy into a supported magnetized gas cell of
one proper cubic centimeter. For coordinate volume ΔV the increment in
densitized τ is Q_heat / (α U ΔV). The support takes momentum without work.

This is a calorimeter with prescribed density, magnetic field and opacity.
Its initial M1 field is in thermal equilibrium. A single implicit exchange
after deposition splits the heat into retained gas energy and increased
radiation energy. A matched run without deposition must stay in equilibrium.
The combined test checks the independent changes in
the tube, gas and light plus the rest sink. It does not add heat again,
transport the photons, or compute a stellar atmosphere model.

## One-way wind, kinetic current and thermal response

The standalone `pulsar_current` control uses the published
[gap feedback](gap_feedback.md) site, tube and return APIs. It advances a
flat Michel wind with Ω = ±0.1, a radial surface field of five gauss and
one northern column on the first interior ring of a 9 × 12 × 12 mesh.
For this stationary solution curl E vanishes and curl H is radial with
component −2Ω B_r cos θ. The test computes the imposed current from these
curls and independently checks it against c A ρ_corotation s_r in CGS.
Each exterior step triggers one tube update with four kinetic substeps
on eight links, followed by one magnetic M1 exchange.

Two initial packets approach opposite ends. A single surface supply enters
at the start. Each packet contains 2% of the absolute corotation charge of
the column in units of the elementary charge. Reversing spin exchanges
electrons and positrons. The signed current and voltage must reverse while
the returned heat stays invariant. Only the kinetic part of the return
heats the gas. The receiver is one centimeter thick and has the column
footprint. Its initial rest energy is 100 times the rest energy of one
packet. The absorption coefficient is 50 per code length and the initial
radiation is in thermal equilibrium. The parameters define a numerical
control with fixed support.

The exterior stays ideal and sees no returned current. Its energy check
therefore stands alone. The kinetic driver is external and all longitudinal
field storage remains in the tube. The second balance checks tube storage,
returned rest energy, escaping particles and the measured gas and radiation
gains against supply and driver work. The tube has no emission or
conversion. Its voltage diagnoses charge starvation in this control and
does not change the global torque.

## Precedents and limits

[Paschalidis and Shapiro](https://arxiv.org/abs/1310.3274) match ideal
GRMHD to a force-free exterior. [Carrasco, Palenzuela and Reula](https://arxiv.org/abs/1805.04123)
studied relativistic pulsar magnetospheres. [Timokhin and Arons](https://arxiv.org/abs/1206.5819)
imposed currents in polar-cap discharge calculations.
[Soudais et al.](https://arxiv.org/abs/2406.14512) restricted kinetic work
to selected flux regions around reconnecting lines.
[Harding and Muslimov](https://arxiv.org/abs/1111.1668) estimated heating
from returning positrons. The exact combination of polar patches, live
stellar torque and evolving spacetime here has no close precedent identified
in this review. [Dumbser et al.](https://arxiv.org/abs/1707.09910) give
the FO-CCZ4 formulation. [Kuroda et al.](https://arxiv.org/abs/1501.06330)
split explicit gravitational and transport terms from implicit radiation
interactions in a different, multienergy neutrino problem.

An interface accounting test with manufactured transfers exercises all
channels, including charge and nonzero heat. It cannot measure a physical
pair yield. The source check cannot establish rotating-star stability,
magnetic equilibrium, surface matching or radiation transport. The fixed
GRFFE mesh has no dynamical FO metric update. No light curves, AMR,
distributed exchange, secular spin prediction or coherent radio model
are inferred from these controls.

## Measured controls

GCC 15.2, serial CPU, baseline `2ae93f6f`. With the flags above the first
six CTest entries passed in both Release and Debug with UBSan. The driver and
direct untracked GRFFE runs had identical field bits for both inclinations
after 24 steps. Continuing an in-memory copy from step eight reproduced
the fields, accumulated impulse and energy residual in each build.

For the same final time t = 4, the check uses a constant step no larger
than the CFL bound on each mesh and an initial azimuthal phase of 0.3.
Torque is the integrated outward impulse divided by four. The residual
has the sign of excess final energy. The penultimate column uses the
initial EM reservoir and the last uses the injected work.

| Tilt | N | Steps | Mean torque | Residual / initial EM | Residual / injection |
|---|---:|---:|---:|---:|---:|
| 0° | 8 | 13 | 0.000164758 | +0.05766% | +39.10% |
| 0° | 12 | 23 | 0.000215027 | +0.04565% | +22.31% |
| 0° | 16 | 37 | 0.000248163 | +0.03505% | +14.51% |
| 60° | 8 | 13 | 0.000296598 | +0.02668% | +9.54% |
| 60° | 12 | 23 | 0.000380530 | −0.01358% | −3.57% |
| 60° | 16 | 37 | 0.000431221 | −0.02830% | −6.43% |

The last refinement changes mean torque by about 15% and 13% relative to
the middle mesh. The tilted residual changes sign across the sequence.
Even after including measured projection losses (1.26% and 0.71% of
injection at N = 16), the budget remains open. This window covers less
than 1% of a rotation. The outer boundary lies inside the flat-space
light-cylinder radius. The
torques are unresolved. A settled spin-down prediction requires a larger
domain, longer runs and independent mesh and boundary studies.

For both signs of spin, the Michel relative impulse error at 8, 16 and
32 polar samples was 2.71e−4, 1.64e−5 and 1.02e−6. The homogeneous
Hamiltonian residual magnitude fell from 2.05e−7 to 1.02e−7 to 5.11e−8
over 16, 32 and 64 steps. At 32 steps the gas plus radiation energy
residual after geometric work was −5.68e−20 in code units.

The supported return at lapse 0.8132001 carried 9.4154762 erg including
rest energy. Of 2.7577210 erg thermalized, the gas retained 2.7561891 erg
and M1 gained 0.00153195 erg. The residual was 9.82e−16 erg. The test
includes no photon propagation, secondary conversion or surface torque.

### One-way current results

On `f98d04cc` with the seventh test added, all seven checks passed in
both configurations. The table uses Ω = +0.1 at fixed final t = 0.016.
Current is the time average of the transported current. Voltage averages
the end samples. Radiation gain is retained M1 energy in the receiver.

| Steps | Mean current (statC/s) | Mean voltage (statV) | Heat (erg) | M1 gain (erg) |
|---:|---:|---:|---:|---:|
| 8 | −5.24191466e10 | −209.408 | 1.07982511e8 | 159886 |
| 16 | −5.24190928e10 | −197.803 | 1.07982757e8 | 162406 |
| 32 | −5.24190775e10 | −191.996 | 1.07982782e8 | 160313 |

At 32 steps the signed transported charge residual was zero. The kinetic
and receiver energy residual was −4.68e−14 of the heat. Reversing spin
and particle signs reversed the current and voltage, preserving returned
heat. The last two voltage differences shrink by a factor of two. The
radiation gain is nonmonotone. These values measure exchange cadence at
fixed coverage, footprint and link count. They provide no evidence for
pair screening or a torque response to the kinetic current.
