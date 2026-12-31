# Local polar-gap feedback

The [exchange](../include/gap_feedback.hpp) maps a caller-selected open field
element to a short, constant-area [kinetic tube](polar_cap_gap.md). The
[volume policy](../include/gap_feedback_volume.hpp) supplies its current and
voltage to a three-stage Maxwell update. Only active elements store kinetic
state. The star, the outer boundary and all other volume cells keep their
usual closures. All data remain on one CPU locality with zero inter-locality
messages and zero network bytes.

## Reproduction

From the repository root with a C++23 compiler, use a coordinated CPU slot.

```bash
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_gap_feedback.XXXXXX)
for mode in Release Debug; do
    cmake -S tests/gap_feedback -B "$b/$mode" -DCMAKE_BUILD_TYPE="$mode" \
        -DCMAKE_CXX_FLAGS="-Wall -Wextra -fno-fast-math -ffp-contract=off" \
        -DCMAKE_CXX_FLAGS_DEBUG="-O0 -g1 -fsanitize=undefined -fno-sanitize-recover=all"
    cmake --build "$b/$mode" --parallel 1
    ctest --test-dir "$b/$mode" -V -j1
done
```

* [check](../tests/gap_feedback/check.cpp) exercises both magnetic poles,
  corotation and Gauss initialization, the starved and matched limits,
  absorption at both ends, injection, energy and charge accounting. An
  independent RK4 calculation evolves the uniform cold electron and positron
  momenta and Ampère field until before the first boundary crossing.
* [pairs](../tests/gap_feedback/pairs.cpp) prepares a single perpendicular
  ray with parallel polarization and energy 2.05 mₑc² in a static, initially
  screened volume. Conversion at mid-link creates equal counts of both
  species with opposite momenta in the ground channel. Only the surviving
  photon or the daughters contribute to the starting energy. The magnetic
  field takes transverse recoil at zero work. Compare the two polarities,
  a weak-field control and the explicit rejection of a second conversion
  after the induced current generates an electric field. This is a prepared
  state for a discharge. It does not predict cascade multiplicity.
* [pilot](../tests/gap_feedback/pilot.cpp) runs the full 3D GRFFE stencil
  in an isotropic Schwarzschild Michel wind. An empty patch list must
  reproduce the ordinary fields and budgets exactly. A matched beam, an
  empty tube and partially supplied tubes test the voltage, current,
  torque, work and charge response. Vary exchange cadence, kinetic links,
  cap area and mesh resolution. The 1 cm length unit and 10⁴ G field
  scale define a numerical control. See [Lyutikov, Eq. 30](https://arxiv.org/pdf/1104.1091#page=14)
  for the wind solution.
* [cascade](../tests/gap_feedback/cascade.cpp) compares a discharge below
  the emission threshold with the bare kinetic solver, then follows a
  radiating column through a global wind update. Run
  `"$b/Release/gap_feedback_pilot"` and `"$b/Release/gap_feedback_cascade"`
  directly for CSV output. Both use the existing fixed conductor. The
  driver can also supply a dynamical surface policy.

## Component measurements

On Sagan with GNU C++ 15.2.0 and published dependencies at `2ae93f6f`,
both components passed in Release and Debug with UBSan. In the cold
single-link pair test the initial density per sign was 10¹¹ cm⁻³,
the imposed current density was 0.8 nec and the proper duration was
0.2 cm/c. The reference used 4096 RK4 steps.

| Kinetic substeps | Relative error in the end field |
|---:|---:|
| 4 | 1.46111 × 10⁻⁴ |
| 8 | 3.65350 × 10⁻⁵ |
| 16 | 9.13421 × 10⁻⁶ |
| 32 | 2.28358 × 10⁻⁶ |

For the prepared pulse at B/B_Q = 0.165, the packet represented
6.70959 × 10⁹ incident photons. The prescribed optical budget of 1
gave one conversion per photon. At eight substeps the positive polarity
produced −4.24155 × 10¹⁰ statC/s and +1.32491 statV. Reversing the field
reversed both signs. The B/B_Q = 0.02 control gave zero conversions,
current and voltage. These are component results only.

## Mapping and time

Fields are measured in the local Eulerian orthonormal frame. For
`Units{L,F}`, multiply code distances by L cm, times by L/c seconds, and
both fields by F to obtain Gaussian units. The charge-density scale is
F/(4πL), the current-density scale cF/(4πL), and the energy scale
F²L³/(4π) erg. Supply the stellar coordinate angular rate in code units.
A positive current transports positive charge away from the star.

An interior index (i,j,k) labels one full finite-difference volume. Select
only known open flux and use i=1 for a surface-adjacent patch. Space along
the tube increases outward even at the south pole. Let s be the outward
unit tangent, with B·s signed. The local radial thickness is a and the
surface-fitted normal covector is proportional to (1,−tilt,0). Set the
proper length ℓ = La/(sᵣ−tilt sθ) and Aℓ = L³abc ΔθΔφ. Freeze this geometry,
lapse α and the background charge for a short experiment. The supplied
curvature radius is a local input in cm. No field-line tracing or automatic
patch placement is implied. The clock uses Δτ = αΔt, with Δt in coordinate
seconds. The tube has no longitudinal shift. Reject |β·s| > 10⁻¹²α,
polarity flips, tangent or null fields and loss of magnetic dominance.
These limits exclude general frame-dragged toroidal flows and current sheets.

Use the discrete divergence of E_cor = −v_cor × B, where
v_cor = (Ωc_φ + β)/α in the azimuthal direction and c_φ is the local
azimuthal scale factor. This follows [Belyaev & Parfrey, Eqs. 14–20](https://arxiv.org/pdf/1604.05670#page=4).
The free integration constant of the tube Gauss solve makes its link-mean
field equal to the resolved parallel field at attachment. For CIC deposits
qₐ at proper distances xₐ the inner field is

```text
E_inner = E_s + 4π [ρ_cor ℓ/2 − Σ qₐ(1−xₐ/ℓ)/A].
```

The tube conserves its own signed charge through the transported currents.
A frozen background and columns without transverse particle transport do
not imply exact global discrete Gauss balance. With tracking enabled,
`chargeMismatch` records initial kinetic density minus the initial exterior
divergence in statC/cm³. Monitor it when changing patch width or duration.

## Coupled update

[Timokhin & Arons, Appendix A](https://arxiv.org/pdf/1206.5819#page=33)
advance a gap with an imposed magnetospheric current. [Soudais et al.,
§3](https://arxiv.org/html/2406.14512v1#S3) combine kinetic and force-free
currents across magnetic flux surfaces in one Maxwell solve. Here the
kinetic region is longitudinal and restricted to the polar cap. I found
no exact precedent for this discrete one-column GRFFE coupling.

Let C_E and C_H be the existing physical curls with lapse and shift
inside the stencil. At fixed geometry, ∂t B = −C_E. Differentiating
E_s = E·s gives the following required transport current in code units.

```text
J_req = s·C_H − (E − E_s s)·C_E/(B·s)
I_req = A cF J_req/(4π L)                       [statC per coordinate second]
ΔE_s  = 4π Δt (I_req − I_kin)/A                 [statV/cm]
```

The basis derivative uses only E perpendicular to s. The terminal current
is the mean of signed transported charges through the interior links,
summed over all substeps and divided by coordinate duration. At fixed
area, α is already present in I = αAj. The drift current uses the returned
charge divided by Aℓ and the existing curled-field convention
`cross(g.electric(f),f.b)/B²`. The parallel term is the kinetic current
alone. The ideal field-aligned term and its zero-voltage projection must
both be skipped at active sites.

The drive is sampled once at the start of the exterior step. Particles
advance once, with optional kinetic substeps. SSPRK outputs use the
terminal, halfway and terminal link-mean fields along each new B. Preserve
the stage perpendicular field. This is a first-order frozen-drive coupling
even though the exterior uses SSPRK3. The kinetic field determines the
next Maxwell curls, including at adjacent ideal cells. A failed push or
invalid stage is fatal to that attempted coupled state. Restart both
solvers together from the last checkpoint before reducing the time step.
The implementation deliberately avoids a full extra particle copy.

## Energy and charge contract

`Drive` carries proper and coordinate duration, signed required current,
stationary corotation density, signed B, proper area and length, initial
parallel E and local curvature radius. `Return` carries end charge in statC,
outward mean current, and α times the voltage integral in statV. Signed
charges obey ΔQ = suppliedCharge − returnedCharge − escapedCharge.

All particle and photon energies are integrated, α-weighted erg in the
static tube model. The model omits angular momentum carried by transverse
particle or photon motion. The return includes rest energy. `heat` is
the returning kinetic energy alone and is already part of `returned`.
`photonsIn` reaches the star, `photonsOut` escapes. `pairs` counts
new pairs once per converted photon. The bare tube emits no photons.

```text
ΔU_resolved = fieldChange = Δ(αAℓ E_s²/(8π))
storage = Δ(U_particles + U_photons + U_tube field) − fieldChange
storage + fieldChange + returned + escaped + photonsIn + photonsOut
    = supplied + driver
ΔU_tube field = driver − work
```

The driver supplies ∫I_req V dt. The kinetic work is the transported
charge times the midpoint potential drop on each link. See
[Ye & Chen, §V.1](https://arxiv.org/html/2507.15804v1#S5.SS1) for the
partition between driving, field storage and particle work. The resolved
field is already included in the exterior. Count only `storage` in the
additional reservoir. Kinetic work and daughter production are internal
transfers. Never book them again as photon losses or thermal sources.

With tracking, `exteriorWork` is in Killing code units. It includes
the RK quadrature of the signed parallel current work and the signed
parallel synchronization energy with the SSPRK convex weights. This
quantity is separate from `Budget::killingLoss`. Report
`exteriorWork * units.energyErg() − (driver − fieldChange)` as an
exchange residual alongside the separate exterior truncation residual.
A nonzero residual is neither heat nor radiation.

## Live discharge

Use `Patches<Cascade>` with the [discharge adapter](../include/gap_feedback_cascade.hpp).
Keep the exterior object at a stable address throughout the experiment.
Construct the site from that object and attach a backend initialized from
the same site, in ascending cell order. The required external inputs are
the open cells, curvature radius, unit scales, spin, particle supply and
the [cascade settings](polar_cap_cascade.md).

```cpp
using namespace ffe::gr::gap;
Site const site(m, {1, 0, 0}, units, omega, curvatureCm);
Patches<Cascade> patches(m);
radiation::cascade::Options options{0, true, parallelLimit};
patches.add(site, Cascade(site, links, dt, ticks, options, {}, driftLimit));
patches[0].backend.supply(kinetic::Sign::electron, count, {u});
auto const budget = m.stepVolume<true>(dt, patches);
auto const &exchange = patches[0].result;
```

Use `m.step<true>(dt, surface, patches)` with an evolving conductor. A
driver should read the returned exchange exactly once per completed step.
The stage hook is interior only. No surface element belongs to a tube.
The cap coverage, geometry, corotation density and source cadence stay
fixed. The driver must hold the code step dt constant and satisfy both
the mesh CFL and the source limit Δτ/ticks ≤ ℓ/(links c). Leave
`options.dt` zero for automatic conversion. Only the first RK stage
advances the discharge. All three stages see its field and current.

The local one-dimensional Ampère equation follows [Chen, Yuan & Yang,
Eq. 1](https://arxiv.org/pdf/1805.11039#page=2). The flat discharge sees
proper time and I_req/α. Its current integral uses the linear weighting
potential x/ℓ of a uniform tube, as in the [Shockley–Ramo theorem](https://cztlab.engin.umich.edu/wp-content/uploads/sites/187/2015/03/ShockleyRamo.pdf).

```text
M = Σ qₐ xₐ/ℓ
I_kin Δt = M_after − M_before + escapedCharge
```

A supplied or returning particle crosses x=0. A pair starts at one
position with zero net charge. This identity therefore includes all
source ticks and kinetic retries, even though only the final transported
link charges remain in memory. Count in-flight photons in storage and
subtract the resolved field exactly once. Particle rest energy, heat,
emitted light and pair creation follow the balance above. For the static
metric, redshift integrated energy by α. Redshifting luminosity takes a
second factor from the clock, as in [Medin et al., Eqs. 36–37](https://arxiv.org/pdf/1611.09937#page=4).

### Validity of the conversion rate

The [magnetic converter](kinetic_magnetic_pairs.md) requires a zero-electric
frame. E·B ≠ 0 admits no such frame. In a screened element with transverse
electric field, a boost must transform ray, path and momenta together.
See [Bogovalov et al., Appendix A](https://arxiv.org/pdf/1902.01191#page=19).
The prepared control above uses E=0 directly. The live experiment uses
a prescribed local curvature, a static planar guide field and magnetic
rates under two explicit small-field approximations.

* The discharge's `electricRatio` defaults to zero. Its longitudinal
  field gates apply to the individual links, including a check after
  each accepted particle push. Retain the cascade's independent absolute
  and dimensionless limits and record its maximum ratios.
* The adapter's `driftLimit` defaults to zero. A positive value permits
  neglecting transverse drift up to |E_perp|/|B| in the Eulerian frame.
  The adapter checks this ratio and relative change in signed |B| at
  input and each stage output. The default field tolerance is 10⁻³.
  This is a short-time approximation. A drift comparable to the magnetic
  conversion angle can change thresholds appreciably, even for small
  |E_perp|/|B|. Neither guard establishes a bound on opacity error.
  Do not extrapolate the example to strong unscreened electric fields,
  rapid rotation, appreciable field-line deformation or near-threshold
  rays without a rate and transport model for those fields.

## Wind measurements

The following direct runs used GCC 15.2 on Sagan. The Release and Debug
UBSan output agreed to the printed precision. The tests used the reviewed volume hook
and the published discharge at `3c366526`.
These tests measure the instantaneous response of a fixed conductor and
its exterior over a short time, before any steady state is established.

### Charge supply and torque

In the Schwarzschild wind (r=4…12, Ω=0.05), the empty patch list
reproduced all six field components at every node and the three global
energy terms exactly. An active first polar ring with matched electrons
gave −5.06658 × 10¹¹ statC/s, equal to demand to the printed precision,
and −1.4 × 10⁻¹⁴ statV. Removing the electrons left zero current and
−6.42810 statV. Outside the active cells |E·B|/B² stayed below 10⁻¹³.

An inward electron packet in each active column, starting at 0.05 ℓ
and carrying one quarter of the corotation charge, produced positive
current against negative demand. By the final step no electrons
remained. The packets delivered 1.72467 × 10⁵ erg of kinetic heat.
Most of that energy came from the initial particle inventory. The
signed field work was −0.3893 erg.

For the following runs the supply was one quarter of the corotation
charge in the first two polar rings. Compare four links, 9 × 12 × 8
exterior nodes and the same final code time 0.24. Current is summed over
active columns, voltage is their mean, and ΔN is the change in the
outward surface torque in code units.

| Exchanges | I (10¹¹ statC/s) | V (statV) | ΔN (10⁻⁸) | Exchange error (erg) |
|---:|---:|---:|---:|---:|
| 16 | −3.500383993 | −4.741891 | −1.034806 | −0.002045 |
| 32 | −3.500384003 | −4.741564 | −1.041592 | −0.001884 |
| 64 | −3.500384009 | −4.741399 | −1.041802 | −0.000956 |

The exchange error at 64 steps was about 0.017% of the 5.54 erg of
particle work. The separate exterior energy residual was −3.66 erg.
Doubling the polar resolution at fixed angular coverage reduced it to
−1.59 erg and changed ΔN to −1.11469 × 10⁻⁸. Eight kinetic links at
the original angular resolution gave −4.08378 × 10¹¹ statC/s, a sizeable
sensitivity to the discrete beam exits. Refining the radial grid also
changes the proper gap length in this one-zone model. These comparisons
do not establish spatial convergence. The partially supplied density
mismatch reached 0.813 times |ρ_cor|.

### Pair-active wind

The reference cascade uses one open cell at i=1, j=k=0 of a 9 × 12 × 8
wind with inner radius 100 and outer radius 108. Set α=0.8, zero shift,
L=4000 cm, Bᵣ=0.5 × 4.414 × 10¹³ G at that cell and a prescribed local
bend radius of 10⁶ cm. This bend models unresolved geometry. It is not
estimated from the monopole. Use 72 proper ticks of ℓ/(64c), four bands
per octave and seed 42. Supply a single electron packet at t=0 with
u=1.6 × 10⁶ and charge −0.2 Q, where Q=|ρ_cor|Aℓ. The scales are
E₀=5 × 10⁶ mₑc²/(eL), I₀=−αcQ/ℓ, V₀=αE₀ℓ and U₀=QV₀. The current
is averaged over time and the voltage sampled at the end.

| Conversion | Links | Ticks per exchange | I/I₀ | V/V₀ | Pairs per primary | Exchange error / U₀ |
|---|---:|---:|---:|---:|---:|---:|
| Off | 32 | 2 | 0.177778 | −0.923833 | 0 | −0.0000304 |
| On | 32 | 4 | 0.446926 | −0.621148 | 5.831617 | −0.000445 |
| On | 32 | 2 | 0.446912 | −0.621121 | 5.831594 | −0.000162 |
| On | 32 | 1 | 0.446682 | −0.621359 | 5.831584 | −0.0000141 |
| On | 16 | 2 | 0.465219 | −0.600528 | 5.786945 | −0.0000659 |

At 32 links with two ticks per exchange, conversion reduced |V| by
32.8%. Integrated work, returning kinetic heat and boundary photons
were 0.187096, 0.0155983 and 0.00115077 in units of U₀. The empty
control had V/V₀=−1.12354 and no current or conversions. Each step
checked charge, energy, the proper clock, Ampère balance and the
returned voltage. For this active run the maximum sampled transverse
drift was 6.42 × 10⁻⁷. The link maxima were |E_parallel|/|B|=1.32 × 10⁻⁷
and (E_parallel/B)² B_Q/|B|=3.49 × 10⁻¹⁴, with both electric-field
ratios limited to 10⁻⁵. The field-strength tolerance remained at its default.

The exchange residual shrank with cadence refinement, but the current
and voltage differences were nonmonotone. Surface torque changes were
unresolved in this very slow, single-column experiment. Doubling
the active longitude fraction from one eighth to one quarter at fixed
eight azimuthal cells left the per-column means unchanged to the
printed precision.

### Angular refinement at fixed coverage

As a separate placement check, move the active columns to i=2 and
reset the field scale to 0.5 × 4.414 × 10¹³ × 102² G. This keeps Bᵣ
fixed at the selected radius. Hold the gap at one eighth of the
first ring while refining longitude. These cells are separated from
the conductor by an ideal cell. For this control the returned energy
measures inward flow through the tube entrance. Transport through
the remaining ideal region to the star is outside the column model.

| Azimuthal cells | Active columns | I/I₀ | V/V₀ | Pairs per primary | ΔN/N (10⁻⁸) |
|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 0.447209 | −0.620826 | 5.831600 | −3.81228 |
| 16 | 2 | 0.448583 | −0.617012 | 5.831215 | −3.81019 |
| 32 | 4 | 0.449395 | −0.613142 | 5.829172 | −3.80753 |

The coarse-to-fine changes in current, yield and torque response were
0.49%, 0.042% and 0.125% relative to the finest values. The torque and
yield increments grew between the last two levels. This is a sensitivity
measurement with a common seed. Only current and yield are required
to agree within 5% of the finest angular control. The difference between
i=1 and i=2 cautions against interpreting this small torque as an
astrophysical prediction.

A total rotational energy budget requires the separate evolving
surface and global driver. No equatorial current sheet, cross-field
particle exchange or statistical uncertainty estimate is included here.
