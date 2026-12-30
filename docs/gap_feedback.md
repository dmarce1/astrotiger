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
* Keep the reserved `GAP_FEEDBACK_WIND` switch off in this component
  revision. The global wind pilot and GRFFE volume hook require separate
  integration. The local components alone cannot determine the change in
  stellar torque or the global response to changing cap coverage.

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

The [magnetic converter](kinetic_magnetic_pairs.md) requires a zero-electric
frame. In general E·B ≠ 0 admits no such frame. Even in a screened zone
with nonzero perpendicular electric field, a boost requires transforming
the ray, path and returned momenta together. The prepared control uses
E=0 directly. No conversion in the live unscreened tube is assumed.
