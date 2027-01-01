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
"$b/Release/pulsar_feedback"
"$b/Release/pulsar_responding"
"$b/Release/pulsar_responding" radial
"$b/Release/pulsar_responding" reaction
"$b/Release/pulsar_discharge"
```

The default suite includes the stellar surface and kinetic volume
policies. To run just the seven independent reference tests, configure
with `-DPULSAR_COUPLED=OFF`. Full validation requires the default ON setting.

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

## Coupled controls

`pulsar::v1::Volume<Backend>` binds a sparse set of ordered, distinct
interior sites to the final exterior object. The scale is fixed at
`Scale::solar()`. Record the signed initial charge in statC **before** the first particle
supply. Pass this charge alongside the seeded backend at registration.
A wrong mesh, scale, duplicate index or late registration is a protocol
error. The driver stores one additional charge scalar per active site.
Both volume and surface stepping use the existing owner solvers.

| Program | Initial state | Exchange |
|---|---|---|
| `pulsar_current` | Flat Michel wind | Analytic driver, no feedback to fields |
| `pulsar_feedback` | Same prescribed wind | One or two active columns return charge and current |
| `pulsar_responding` | Wind, dipole or rotating magnetic star | Live torsional cells and surface stress, with a heated receiver for the active wind |

For a prescribed rigid wind, `Volume::advance` calls the GRFFE volume
hook. For a responding star, `Coupled<Backend>` owns a
`stellar::System` and advances the surface and volume policies in the
same three RK stages. Its timestep is bounded by both owners. The
exterior drives the kinetic backend on the first stage. Every active
cell skips the ideal parallel current and electric projection through
all three stages. The resolved longitudinal field stays on the grid.
The reporting callback receives each patch once at the end of the
interval with coordinate and proper durations checked. Failed steps
invalidate the coupled run. Sites hold references to the exterior, so
the bound system cannot be copied, moved or partially restarted.

`balance()` reduces the endpoint state on demand. In live mode the
energy and angular momentum losses are the negatives of the signed
changes held in the stellar cells. The work and impulse are independent
time integrals of the outward surface stress. The stellar energy includes
winding and internal energy in this model. It is not a measurement of the
rotational kinetic energy alone. The prescription branch reports no
stellar loss. The exterior angular momentum remainder includes the change
in field angular momentum, outgoing angular momentum and measured ideal
projection corrections, minus the stellar loss or supplied impulse.
There is no transverse kinetic angular momentum flux in this return API,
so a nonzero remainder cannot be assigned wholly to discretization.

The active wind uses 5 gauss at the surface, one returning and one
outgoing seed population, then a single outward electron supply. The
prescribed control uses t = 0.016, the original one-way pilot duration.
The live control continues through t = 0.32, longer than the 0.25 radial
light travel time from the site to the inner boundary. The same grid,
surface, source and supply are used at every timestep refinement.
For the weak wind the stellar density is 16q² to preserve the reference
wind magnetization. This is a numerical fixture with a responsive annulus.
Its radius and density have no neutron-star interpretation.

The thermal receiver in this flat case is a supported one-centimeter
column at the footprint. Both the heated and unheated controls evolve
the same implicit GRMHD–M1 exchange. Differences in integrated gas and
radiation energy measure retained heat. For this combined volume the
residual is R_total + Δgas + Δradiation − heat. Returned rest energy
remains an outward cost. The supported receiver is separate from the
torsional cells. Neither a second thermal source nor a second stellar
reaction is applied. The geometry is stationary throughout. The
magnetic case uses a rotating relativistic equilibrium from the
rotating GRMHD owner, then evolves only the torsional response.

## Strong-field discharge

`pulsar_discharge` uses the same stellar and volume driver with
`ffe::gr::gap::Cascade` in one interior polar cell. The site has length
4,000 cm, a guide field near half the quantum critical field, a curvature
radius of 10 km and 32 links. The slow rotation rate sets a corotation
charge density near −0.8 E₀/(4πL) for L = 4,000 cm and e E₀ L = 5×10⁶ mₑc².
One initial supply of outward electrons carries 20% of the unsigned
corotation charge, with momentum 1.6×10⁶ mₑc per electron. The evolving
exterior supplies the required current.

[Timokhin and Harding](https://arxiv.org/abs/1803.08924) follow
curvature photons and magnetic conversion to estimate polar-cap
multiplicities. This control adopts the [local cascade](polar_cap_cascade.md)
with the [gap policy](gap_feedback.md) and an explicitly restricted
small-electric-field regime. A transverse field fraction of at most
10⁻⁵ is allowed in the frozen guide-field model. The magnetic conversion
electric-ratio bound is also 10⁻⁵. The existing backend enforces its
own additional validity checks. The guide field and tube curvature are
prescribed locally. This model does not trace photons through the global
magnetosphere.

The control compares conversion enabled and disabled at seed 42,
then halves the exchange interval with conversion enabled. The kinetic
cadence stays fixed at 72 source ticks in 1.125 tube crossings. In-flight
photons belong to storage. The upward and downward boundary energies
leave the column. Absorbed photons enter pair energy and contribute no
additional outgoing energy. The integrated supply, charge, work,
voltage, stellar change, field corrections, thermalizable part of the
return and both residual normalizations are reported. Here the
return remains an energy sink. Only the flat weak-field receiver
control follows the resulting heat through gas and M1.

## Localizing the responding-wind residual

The controlling measurement is the signed global residual divided by
the measured stellar energy loss. It remains visible even if the local
transfer is small. To find a spatial error we partition that balance
without changing the update. [Paschalidis and Shapiro](https://arxiv.org/abs/1310.3274)
match stellar and force-free solutions at the conducting surface.
[Mahlmann and Aloy](https://arxiv.org/abs/2109.13936) show that electric
field corrections can affect the charge distribution and Poynting
flux. We keep measured projection losses and kinetic work distinct.

For the centered radial derivative and one-sided endpoint stencil,
use discrete integration by parts as in [Sarbach and Tiglio, §8.3](https://link.springer.com/article/10.12942/lrr-2012-9).
The radial derivative has endpoint weights 1/2 and unit interior
weights. On summing the energy equation, contributions from each
neighbor pair cancel except at a cut. For the first two radial nodes
the outward power through that cut is

```text
P₀₁ = ½ Σⱼₖ Δθ Δφ [(E₀ × H₁)ˢ + (E₁ × H₀)ˢ].
```

E and H here are the covariant coordinate fields used in the discrete
curls. The Jacobian is already accounted for. The test integrates P₀₁
by the trapezoidal rule on accepted step endpoints to obtain F. This is
independent of the RK quadrature used for the physical surface work.
Let ΔU₀ be the change in the half-weighted boundary node energy. The
reported terms obey

```text
R_boundary = ΔU₀ + F − injected_EM
R_bulk = ΔEM − ΔU₀ + escaped_EM + killingLoss + exteriorWork − F
R_shell = R_boundary + R_bulk
```

The first kinetic site belongs entirely to the bulk. The boundary
measurement includes replacing the electric field by the conducting
value and any time quadrature error. The bulk includes the outer
boundary treatment. Neither term is subtracted from the global result.
The test also checks the separate kinetic, field coupling, stellar work
and thermal receiver balances against the global result.

Run `pulsar_responding radial` to refine only the exterior radial grid.
The annulus has four stellar shells, the angular grid is 12 × 12 and
320 steps reach t = 0.32. The kinetic site is disabled so that its
position, occupied volume and payload cannot change during refinement.

### Results on the original conductor

On `23437da3` with the integrated driver, GCC 15.2 Release, the following
numbers are percentages of the measured stellar loss. The final column
uses the complete energy accounting with receiver heat. The displayed
columns are rounded independently.

| Active site | Radial nodes | Steps | Boundary | Bulk | Global |
|---|---:|---:|---:|---:|---:|
| no | 9 | 320 | −4.67082 | +0.00154 | −4.66929 |
| no | 17 | 320 | −1.46117 | +0.00095 | −1.46022 |
| no | 33 | 320 | −0.12384 | +0.00005 | −0.12379 |
| yes | 9 | 80 | −4.67467 | −0.00338 | −4.67789 |
| yes | 9 | 160 | −4.67454 | −0.00349 | −4.67796 |
| yes | 9 | 320 | −4.67451 | −0.00352 | −4.67799 |

For the last row, the half-cell loses 8.93813% and the net flux through
its outer face is 104.26363% of the stellar loss. Physical injection
accounts for 100%. The mismatch localizes to the half-cell where the
conductor sets the electric field. The stellar work and impulse match
the stellar state changes to roundoff. Turning off the patch changes
the normalized global residual by only 0.00871 percentage points.
The normalized local transfer mismatch falls from 0.718 to 0.262 to
0.115, but the global residual barely changes with timestep.

With no patch, radial refinement reduces the error while changing
impulse by −2.35% and then −1.73% relative to each preceding grid.
This short refinement test cannot establish a converged torque or
a general order of accuracy. In particular the small difference
between active and inactive impulses should not be interpreted as
a measured pulsar spin-down correction.

The original coupled source snapshot on `85f48376` passed its ten
tests in GCC 13 Release and GCC 15.2 Debug with UBSan. All 89 source
inputs matched the archived list. Updating to `23437da3` changed 12
dependencies, including the constants and pair rates. This implementation
uses the shared solar scale and half the derived critical field. The
original and updated strong-field trials are separate numerical controls.

| Source | Pairs per primary at 2 ticks | Pairs per primary at 1 tick | Global / loss at 1 tick |
|---|---:|---:|---:|
| Archived | 3.69388577 | 3.69387045 | −0.56778% |
| Updated | 3.69388477 | 3.69386940 | −0.63154% |

Conversion disabled produced no pairs in either trial. The updated
driver passed all eleven checks in Release and Debug with UBSan.
The 31 reported coupled and refinement rows agreed at printed precision.
The change in the small strong-field residual deserves particular care
because the storage difference subtracts two large EM energies.

### Optional conductor reaction

With the [stellar interface](stellar_magnetosphere.md) published in
`d369efb9`, run `pulsar_responding reaction` to enable
`stellar::Setup::surfaceInertia`. The default is still off. The surface
owner updates the torsional motion using the electromagnetic reaction
from the conductor's half-cell. This changes the stellar state during
the integration. `Balance::reaction` is a signed subset of the surface
work and impulse and is never added to them.

The physical flux sampled on the last grid plane remains in
`total.fields.escaped` and `escapedAngular`. The outgoing characteristic
trace is reported separately in `outgoing`. To use it, call
`numericalEnergyError` or `numericalAngularRemainder`. Each replaces one
outer term and leaves the other transfers intact. All angular
remainders still include any unresolved kinetic angular momentum.

At t = 0.32 on the 9 × 12 × 12 wind with 320 steps the signed results
are as follows. Energy columns give percentages of that run's measured
stellar loss. The final column uses the nodal flux and is normalized
by the integrated outward torque.

| Site | Reaction enabled | Boundary / loss (%) | Global / loss (%) | Characteristic global / loss (%) | J remainder / impulse |
|---|---|---:|---:|---:|---:|
| off | no | −4.67082 | −4.66929 | — | −0.04623 |
| on | no | −4.67451 | −4.67799 | — | −0.04627 |
| off | yes | −0.00000935 | +0.001506 | +0.001506 | +5.43e−9 |
| on | yes | −0.00000941 | −0.003728 | −0.003729 | −1.67e−9 |

The reaction accounts for −4.68457% of stellar work in the active
run. Replacing only the outer trace changes the normalized energy
result by about 2 × 10⁻⁹. In this fixture the surface treatment
dominates the original residual. Activating the patch now changes
impulse by −3.73 × 10⁻⁵ relative to the inactive run, while the
relative mismatch of the two local energy transfers remains 0.1153.
The latter is normalized by |driver − fieldChange| + |exteriorWork|.
A small global residual cannot establish local transfer accuracy.

With the published stellar update, all twelve checks passed in both
GCC 15.2 Release and Debug with UBSan. The 64 printed measurement rows
agreed between builds. All 58 rows from the original eleven checks
matched the pre-reaction results with the same shared physical constants.
The new control also compares the direct solver and the driver on an
aligned, reacting dipole without any active kinetic sites.

## Validation boundary

The torsional controls can test the signed work and torque exchange on
a stationary metric. The global energy balance also needs a resolved
exterior volume integral. Agreement across the two surface receipts
alone cannot establish global closure. Compare the changes with both
the stellar loss and the numerical residual, particularly for the
strong-field, slow-rotation case where the initial field energy dominates.
Refining the exchange interval tests time discretization at fixed
footprint. Changing the number of active sites also changes the model.
Neither substitutes for spatial refinement, a kinetic reference or a
long-window study.

A live FO-CCZ4 exterior would need a time-dependent mesh and metric,
EM stress feedback, geometric work and suitable gravitational fluxes.
The stationary exterior API has no such update. The separate homogeneous
source example exercises the existing matter, geometry and M1 coupling
without an exterior. These controls have no restartable discharge archive,
AMR handoff, resolved spin-down prediction, light curve or radio model.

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
