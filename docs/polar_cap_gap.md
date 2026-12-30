# Open polar-cap accelerator

[The local CPU solver](../include/polar_cap_gap.hpp) follows independent
electron and positron macroparticles on one prescribed open field line.
A voltage builds when the current falls short of the imposed current.
Counterstreaming charges then draw energy from the field and can screen it.
The ideal exterior, radiation solvers and thermal pair model are unchanged.

## Reproduce the example and checks

Run the standalone project from the repository root with a C++23 compiler.
The example prints a CSV row for each accepted step. It initializes eight
1 cm links of area 1 cm² with cold neutral pairs, supplies an electron
packet at the star and adds an outward pair near the open end. The small
imposed current keeps driving the field. Both end losses and the first
voltage reversal are required. All particles are supplied explicitly.

```bash
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_gap.XXXXXX)
for mode in Release Debug; do
    cmake -S tests/polar_cap_gap -B "$b/$mode" -DCMAKE_BUILD_TYPE="$mode" \
        -DCMAKE_CXX_FLAGS="-fno-fast-math -ffp-contract=off" \
        -DCMAKE_CXX_FLAGS_DEBUG="-O0 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer"
    cmake --build "$b/$mode" --parallel 1
    ctest --test-dir "$b/$mode" --output-on-failure -j1
    "$b/$mode/polar_cap_check"
    "$b/$mode/polar_cap_example" > "$b/$mode/gap.csv"
done
```

## Model and interfaces

Use Gaussian cgs throughout. Proper distance s in cm increases away from
the star. The local orthonormal frame measures E in statV/cm, B in gauss,
and charge density in statC/cm³. A particle has a positive number weight,
charge per lepton ±e, signed parallel momentum u and nonnegative transverse
magnitude w, both in mₑc. Its total Lorentz factor is √(1 + u² + w²).
The static metric along the tube is −α²c²dt² + ds² with positive lapse α.
Coordinate time is in seconds. Energy outputs are α times local erg,
including particle rest energy. In flat space α = 1.

[Timokhin & Arons, Eq. A10](https://arxiv.org/pdf/1206.5819#page=33)
obtain the one-dimensional Ampère law with an externally required current.
The constant-area flat equations are

```text
∂t E = 4π (j_required − j)                 ∂s E = 4π (ρ − ρ_corotation)
du/dt = q E / (mₑ c)                      ds/dt = c u / γ
```

Pass the **total signed current** I in statC per coordinate second to
`advance(dt, I)`. It is spatially constant during a step and may change
between steps. For prescribed static area A and lapse, I = α A j_required.
Holding local j_required fixed along an expanding tube would create charge.
[Levinson & Cerutti, §2](https://www.aanda.org/articles/aa/pdf/2018/08/aa32915-18.pdf#page=3)
also prescribe the current on a magnetic surface in a GR gap. Here the
spatial geometry and corotation density are inputs. There is no radial
shift, frame-dragging calculation or evolving metric.

* `Geometry::uniform(n, ds, area, rho)` gives n links and n+1 nodes.
  For a static curved tube set `area` at the link centers and `lapse`
  and `corotation` at the nodes. Use proper areas. The outermost link
  areas extend to their adjacent end surfaces.
* Initialize `Tube` with surface E and optional interior particles.
  For vacuum pass no particles. `supply` launches a packet with u > 0 at
  s = 0, updates the inner flux immediately and returns the supplied energy.
  Supply is prescribed. No automatic space-charge-limited emitter is assumed.
  At either end first contact removes the outgoing packet. The step returns
  counts by sign and total energy for each end.
* `inject(s, weight, electron, positron)` inserts a colocated neutral pair
  at an interior point. The overload `inject(s, pair, outwardB)` accepts
  `pair.weight` and each of `pair.electron`, `pair.positron` with fields
  `parallel` and `perpendicular`. Use the same orthonormal frame and +B
  axis as the conversion calculation. Set `outwardB=false` for inward B.
  Weight is the count **per sign**. Only the daughter energies enter this
  budget. The converter owns parent loss, secondary emission and field
  recoil. Do not deposit the same event into thermal matter.
* For an operator-split radiation loss, `cool(index, deltaGamma)` removes
  a prescribed positive local energy per lepton in units of mₑc² while
  keeping its direction. It returns the energy to book as photons.
  For example, integrate the [curvature spectrum loss](curvature_synchrotron.md)
  over local time α Δt within its validity range. Limit the source substep
  to the available kinetic energy. This API makes no spectral or opacity
  approximation. Do not reuse particle indices across compaction.

## Discrete charge and energy

The n+1 charge volumes are centered on nodes. Each adjacent link
contributes half its proper volume. Face indices 0 and n+1 denote the
physical ends. Faces 1 through n are at link centers. Linear particle
weights split charge between the two adjacent nodes. `electricFlux()`
stores D = AE/(4π), in statC. The initialization integrates Gauss once.
The volume-integrated corotation charge Qc is stationary.

```text
D[i+1] − D[i] = Q[i] − Qc[i]
ΔQ[i]         = Φ[i] − Φ[i+1]
ΔD[f]         = I Δt − Φ[f]
```

`transported()` gives Φ in statC for the last successful step, including
surface supply since the previous step. Read it before the next attempt.
Each orbit piece deposits q times number weight times signed displacement
divided by link length. At the two physical ends use the actual signed
count crossing the boundary. Thus Gauss follows from the **same** face
flux used by Ampère, without an extra solve. [Ye & Chen, Eqs. 9–12](https://arxiv.org/pdf/2507.15804#page=4)
use this consistency principle with an Eulerian distribution.

Following [Chen, Chacón & Barnes, §3](https://arxiv.org/pdf/1101.3701#page=4)
and the [relativistic energy-conserving mover](https://arxiv.org/abs/1903.01565),
iterate the midpoint field with orbit-integrated currents. For one piece
take α linear in s, g = ∂s α, and F = α_face E_mid constant. Bars denote
the arithmetic mean of a piece's endpoints. The discrete-gradient update
specializes the energy principle of [Bacchini et al.](https://arxiv.org/abs/1801.02378)
to this static metric.

```text
Δu = Δt [q F / (mₑ c) − c g γ̄]           Δs = c Δt ᾱ (u₀ + u₁)/(γ₀ + γ₁)
mₑc² Δ(αγ) = q F Δs
```

The particle momentum equation is quadratic after isolating γ₁. Split
at both turns and node crossings. At a node recover the momentum from
the work up to that node and use the remaining time on the next link.
A particle at rest at a cusp stays there if both one-sided forces point
inward or the symmetric force vanishes. The code uses a fixed-point
iteration on link fields and replays accepted paths in place, with one
particle array and O(n) mesh storage. No inter-locality traffic occurs.

Require c Δt max(α) ≤ ds and resolve the plasma period. If a step needs
more than 48 field trials or 64 pieces per trajectory, retry with smaller
Δt. Applied sources persist on failure. Repeating them would double count.
Use boundary and injection energies returned by the API to audit

```text
V = Σ α_face E ds                          U_E = Σ α_face A E² ds/(8π)
W_driver = I Δt V_mid                      W = Σ Φ α_face E_mid ds
ΔU_E = W_driver − W
ΔU_particles = W + supply + pairs − returned − escaped − radiation.
```

The sums run over links. The zero-length boundary surfaces carry charge
flux and no additional stored field energy. The [tests](../tests/polar_cap_gap/check.cpp)
also re-deposit charge from the particle positions and independently sum
particle energies.

## Applicability

This guiding-center description needs a gyroradius small relative to
the field and tube scales, slow field variation over a gyroperiod and
negligible transverse transport. Fixed w is supported for a uniform guide
field. On a tapered tube inject field-aligned daughters after cooling,
since magnetic mirroring is absent. No self-consistent transverse fields,
photon flight, conversion loop or discharge-period prediction is included.

For a resolved local orbit, `Orbit::advance` uses the
[Higuera–Cary update, Eqs. 14–20](https://arxiv.org/pdf/1701.05605#page=3)
for both signs with prescribed fields and local time. Resolve the gyroperiod
and supply fields at the midpoint for a varying environment. This separate
three-momentum test particle contributes no charge or current to the tube.

## Verification on Sagan

On 2026-12-30, with OctoII base `d611374a`, GCC 15.2, one CPU worker,
strict floating point and the two builds above, both CTests passed in
each build. The convergence output and 40-row example agreed byte for
byte between Release and sanitizer Debug. The example's voltage changed
sign between steps 32 and 33 (53.37–55.04 ps). The largest absolute
total-energy residual was 1.10 × 10⁻⁹ erg or less, about 5.9 × 10⁻¹⁶
of the supplied and injected energy. This is a controlled local problem.

| N | Cold screening | Free fall | Gyromotion | Linear field, position (cm) |
|---:|---:|---:|---:|---:|
| 8 | 1.973e-3 | 4.705e-5 | 4.862e-4 | 8.691e-4 |
| 16 | 4.965e-4 | 1.239e-5 | 1.214e-4 | 2.199e-4 |
| 32 | 1.243e-4 | 3.384e-6 | 3.034e-5 | 5.493e-5 |
| 64 | 3.110e-5 | 8.469e-7 | 7.585e-6 | 1.370e-5 |

N counts time steps in the first three columns. The last column uses N
links across 1 cm and 2N steps. Set E₀ = mₑc²/(e cm) and use cm/c as
the time unit. The reference integrations use 8192 classical RK4 steps.

* Cold screening uses one initially stationary pair packet at each link
  center with equal density n per sign, 8πne²/mₑ = (c/cm)². Both beams
  stay within their original links. Compare (u₊, E/E₀) at time 2 with
  u₊′ = E/E₀, (E/E₀)′ = −u₊/γ, starting at (0, 0.2). This source-free
  two-stream limit tests relativistic screening, as in the homogeneous
  model of [Tolman et al.](https://arxiv.org/abs/2202.01303).
* For neutral free fall through a linear lapse, E stays zero and
  asinh(u) = asinh(u_initial) − c g t. The test also uses conserved αγ
  to obtain position. Both this and the cold case report Euclidean
  error in the two components, with position in cm divided by 1 cm.
* In a prescribed uniform magnetic field the gyromotion column sums the
  absolute errors in transverse momentum for both signs after one radian.
  The crossed-field check separately preserves the drift −0.6c along y.
* A dilute positron crosses a linear field E/E₀ = 0.2 + 0.5 s/cm. Compare
  with RK4 for the smooth characteristic, checking momentum as well.
  This refinement includes the piecewise constant field approximation.

Separate tests cover vacuum with imposed current, both signs reversing
in one step, prompt surface return, first-contact escape before a turn,
pair orientation, cooling, and retry after a deliberately unresolved
plasma step. The driven, tapered case checks every face and node, then
balances field and particle energies separately with both boundary flows.
