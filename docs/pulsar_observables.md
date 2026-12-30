# Pulsar photon sky maps

The [observer](../tools/pulsar_observables/observe.cpp) folds energy packets
from a steadily rotating pattern onto a distant sky. The runnable example
passes real [magnetic conversion](kinetic_magnetic_pairs.md) survivors
through this pipeline. The angular emissivity, slab, period and magnetic
obliquity are prescribed. This is a component test with an analytic solution.
It does not establish a pulsar luminosity, a global cascade, or a radio detection.

## Reproduce the pilot

Use C++23, CMake and Python 3.9 or later. From the repository root run

```sh
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_observer.XXXXXXXX)
for cfg in Debug Release
do
    cmake -S tests/pulsar_observables -B "$b/$cfg" -DCMAKE_BUILD_TYPE="$cfg" \
        -DCMAKE_CXX_FLAGS="-Wall -Wextra -Wpedantic -Werror -ffp-contract=off" \
        -DCMAKE_CXX_FLAGS_DEBUG="-O0 -g1 -fsanitize=undefined -fno-sanitize-recover=all"
    cmake --build "$b/$cfg" --parallel 1
    ctest --test-dir "$b/$cfg" -j1 -V
done
"$b/Release/pencil" 60 16 32 > "$b/packets.csv" 2> "$b/source.csv"
"$b/Release/observe" "$b/packets.csv" "$b/products" .01 .01 1e20 1e6 60 16 32 8 1e21 3e21
cat "$b/source.csv" "$b/products/budget.csv"
head "$b/products/light_curve.csv"
```

The [pencil driver](../tools/pulsar_observables/pencil.cpp) takes magnetic
obliquity α in degrees and sample counts in μ and azimuth. The observer takes
a CSV, a **new** output directory, period P and represented exposure T in
seconds, distance d and stellar radius R in cm, observer colatitude ζ in
degrees, counts in μ, phase and frequency, and lower and upper frequencies
in Hz. Here α and ζ both happen to be 60°. Change α at the source and ζ at
the detector. The observer never tilts the recorded rays again. Repeat the
observer with another ζ to obtain that slice's spectrum.

## Packet contract

Use one homogeneous source, frame, escape classification and provenance ID
per file. Use full precision decimal numbers and a literal, unquoted header

```text
schema,frame,t_s,phase_cycles,x_cm,y_cm,z_cm,nx,ny,nz,e1x,e1y,e1z,nu_hz,dnu_hz,I_erg,Q_erg,U_erg,V_erg,normalization,escape,provenance
```

* An event has inertial coordinate time t and position r from the center of
  the star. Spin is along +z, Ω = 2π/P > 0, and the magnetic moment is in
  the xz plane toward +x at zero phase. Supply phase = frac(t/P) in [0,1).
  Give emission data or crossing data at the **same** event. Use ordinary
  time, before subtracting the observer delay.
* For `gamma_v1` use `packet_energy`, `escaped` for survivors of the modeled
  region or `prescribed` for analytic data, and a nonempty provenance token.
  No comma or quoting syntax is supported. For a photon count w the packet
  I = w hν in erg. Enter a line with width zero or a top hat in frequency
  with full width Δν. The energy includes the sampling weight, exposure,
  angular quadrature, and bandwidth. An arbitrary normalization only
  supports an equivalently scaled flux.
* `local_static` gives n, ν, width and Stokes energy in the global inertial
  frame. `corotating` gives these quantities in the instantaneously comoving
  frame with axes related by a pure boost. Express all components using
  the spin-aligned Cartesian orientation at the event. The observer applies
  a single boost at the **recorded** r. Never relabel inertial packets as
  comoving or propagate their position while keeping an earlier time.
* `radio_v1` follows the coherent-radio owner's format. Use global
  `local_static` axes, finite bandwidth, `patch_energy` integrated for the
  modeled depth, and an outward crossing after plasma propagation.
  `control` and `local_transmission` are ineligible. To admit `verified`
  data, first review the provenance against the mode, coherence,
  scrambled-phase, uniform, noise, refinement and overlying-plasma tests.
  Pass the exact reviewed provenance token as the final extra argument.
  Local patch IDs beginning with `local_patch` remain ineligible.
  This is an explicit producer and reviewer assertion. The CSV reader
  cannot establish coherence. Never substitute an incoherent emissivity
  or multiply one patch's energy into an assumed stellar luminosity.
  The test suite uses a transient schema fixture only.
* n is the unit propagation direction. With a unit transverse e₁ and
  e₂ = n × e₁, use E = Re[A exp(−iωt)], Q = |A₁|² − |A₂|²,
  U = 2 Re(A₁ A₂*), V = 2 Im(A₁ A₂*) in the same integrated units as I.
  Thus A ∝ (1,−i) has positive V. Conjugate amplitudes when switching
  Fourier sign and verify the sign convention against
  [van Straten et al., §§2–3](https://arxiv.org/pdf/0912.1662#page=2).
  For photons without polarization data, leave all three basis and all
  three Q,U,V entries empty. Every affected bin then omits polarization.
  Explicit zeros instead describe known unpolarized radiation.

[Gap feedback](gap_feedback.md) and [pulsar evolution](pulsar_evolution.md)
account for integrated, already lapse-weighted photon energies. These totals
lack directions and frequencies. Their field and heating budgets and the
out-of-grid energy tails of [single-particle emission](curvature_synchrotron.md)
cannot serve as spatial escape records. The pencil example instead advances
each `radiation::magnetic::Ray` through a finite slab and uses its surviving
weight, distance and elapsed time. For another transport source, export the
actual boundary crossings once with the correct global frame and units.

## Geometry and measurement

The [projection](../tools/pulsar_observables/observer.hpp) assumes flat
spacetime and free propagation after the event. No gravitational redshift,
bending, frame dragging, dispersion, Faraday rotation or scattering is
applied. GR transport must deliver an equivalent far-zone event with its
transported direction, time, frequency, energy and basis already in this
frame. There is no universal lapse correction for a strong-field packet.

For a comoving record set β = Ω ẑ × r/c, γ = (1−β²)^(−1/2),
D = γ(1+β·n′). Reject corotation at or beyond the light cylinder. Boost
(1,n′) to (D,Dn), and (0,e₁′) to (f⁰,f). Remove the time component by
taking e₁ = f − f⁰ n as in the gauge construction of
[Zhang, Dovčiak & Bursa, Eq. 15 and §2.7](https://arxiv.org/pdf/1903.09241#page=6).
Multiply ν, Δν and the four integrated Stokes energies by D. This keeps
the photon count fixed. There is no extra specific-intensity beaming factor.
Block a future intersection with the opaque sphere, including grazing
incidence, when r·n < 0 and |r × n| ≤ R.

Following [Bai & Spitkovsky, §3, Eq. 6](https://arxiv.org/pdf/0910.5741#page=8)
and the screen timing of [Cerutti et al., §2](https://academic.oup.com/mnras/article/457/3/2401/2588914),
pool azimuths using helical symmetry and reference the observer to azimuth zero.

```text
μ = n_z
φ = frac(t/P − atan2(n_y,n_x)/(2π) − r·n/(cP))
```

The common propagation time d/c is removed. Translating (r,t) by
(c Δt n, Δt) leaves φ fixed. Also, a rotation by Ω Δt with the same clock
advance leaves φ fixed away from the spin axis. This pooling assumes a
repeatable pattern or its rotation-averaged statistics. It cannot reconstruct
a particular transient from a single viewing direction. At the spin poles
use azimuth zero and +x as the reference axis. The polar convention is
arbitrary and the exact pole does not determine a rotation meridian.

Take sky north N along the projected spin and east E = n × N. Rotate each
Q+iU by (e₁·N + i e₁·E)². V is unchanged. Add Stokes energies incoherently
before computing the linear fraction and half-angle atan2(U,Q)/2. The
position angle in degrees is undefined for zero linear signal. The sum
assumes independent packets. Any phase-dependent interference within a
coherent mode must already be included by its producer.

## Reading the products

* `sky.csv` covers uniform μ from −1 to 1 and phase from 0 to 1.
  `light_curve.csv` is its row for μ = cos ζ. Bin edges are left inclusive,
  with μ = 1 assigned to the last row. Phase values are bin centers.
  Both report bolometric energy in erg and Stokes energy fluxes in
  erg cm⁻² s⁻¹. Each bin has ΔΩ = 4π/Nμ and phase width 1/Nφ.
  Multiply packet energy sums by Nφ/(T d² ΔΩ) for flux. Sum I ΔΩ d²/Nφ
  over the sky to recover the unobscured luminosity.
* `spectrum.csv` uses the same phase centers at the selected inclination.
  Logarithmic bins [νₗ,νᵤ) report energy in erg and flux densities per Hz.
  Finite packet bands split by overlap in **linear** frequency. Flux density
  uses the same factor divided by νᵤ−νₗ. Integrate in Hz before comparing
  with the bolometric slice.
* `budget.csv` reports the source identity, normalization parameters and
  selected μ bounds. Compare input and lab energy for the boost. Check
  lab = blocked + sky and selected = below + band + above, with residuals
  in erg. Only the selected inclination contributes to this spectral ledger.
  A missing polarization or empty bin has blank Q, U, V, fraction and PA.
  The output directory must be new. Discard partial output after I/O errors.

Memory scales as Nφ (Nμ + Nν) Stokes accumulators plus spectral edges and
one input row. The observer reads packets once. It does not store a photon
list or a three-dimensional spectral cube. No locality, action or network
transfer is involved.

## Independent controls and measured refinement

The pencil samples one 10 ms rotation at an emission radius of 12 km
outside a 10 km sphere. The radial rays start at t = 0. For unit moment
m = (sin α, 0, cos α) use equal-area midpoint weights proportional to
0.6 + 1.2 (m·n)², with unit spherical average. Each of three lines has that
same nominal count per rotation. Energies are 10, 18 and 21 mₑc².
The projected magnetic axis defines the parallel mode. Only the middle
line uses the perpendicular mode. The arbitrary small normalization keeps
this example easy to audit.

In the static E = 0 slab choose B = 0.165 B_Q in the (m,n) plane with
sin θ = 0.1 and positive longitudinal component along n. The first two
lines lie below threshold. Choose the length to give optical depth ln 2
at the third line using the existing polarized rate. Two equal-weight
strata with survival variates 0.25 and 0.75 give exactly one conversion
at that line. Daughter momenta come from the solver with seed 435.
The driver sums their actual relativistic energies, including rest mass.
The slab is only 0.0998773 cm thick. There is one step per ray. This checks
the use of the transport result, not the absolute rate or a global magnetic
field model. No secondary emission or attenuation beyond the slab is assumed.

The escaping energy for exact angular integration is 38.5 mₑc², the
daughter energy is 10.5 mₑc² and the bolometric linear fraction on an
unmixed ray is (10 + 10.5 − 18)/38.5. For the continuous map use

```text
ψ = 2π (φ + 12 km/(cP))
cos θ_m = cos α μ + sin α √(1−μ²) cos ψ
F / mean(F) = 0.6 + 1.2 cos² θ_m
```

The [checks](../tests/pulsar_observables/check.py) sample this expression
at the four subcell centers in each bin and compare it to the binned map
with the exact normalization. They also verify a flat aligned profile,
half-period symmetry at α = 90°, negative and wrapped phases, free flight,
occultation including the limb, pole conventions, missing Stokes data,
orthogonal cancellation, signed V, bandwidth spill and rejection of
unverified radio. The transverse-boost case uses β = 0.6 x̂, n′ = ẑ and
e₁′ = (x̂+ŷ)/√2. It must reproduce an independently supplied inertial ray
with n = (0.6,0,0.8), D = 1.25 and pure +U on the sky.

At α = 60° with matching source and observer grids, the following values
were measured with GCC 15.2 in both Debug with fatal UBSan and Release.
The energy error compares the whole sky with the continuous integral.
The residual is injected minus daughters minus escaped energy, in erg.

| μ × phase | Map RMS | Relative energy error | Injected (erg) | Daughters (erg) | Sky (erg) | Residual (erg) |
|---|---:|---:|---:|---:|---:|---:|
| 4 × 8 | 0.13321 | 0.003125 | 4.024218e−5 | 8.623325e−6 | 3.161886e−5 | 6.78e−21 |
| 8 × 16 | 0.07247 | 0.00078125 | 4.014816e−5 | 8.603177e−6 | 3.154498e−5 | −2.71e−20 |
| 16 × 32 | 0.04038 | 0.00019531 | 4.012465e−5 | 8.598140e−6 | 3.152651e−5 | 7.45e−20 |
| 32 × 64 | 0.02429 | 0.00004883 | 4.011878e−5 | 8.596881e−6 | 3.152190e−5 | 2.10e−19 |

At 16 × 32 the driver launches 3,072 packets and exports 2,560 survivors.
All have unobstructed outward directions. The selected μ interval [0.5,0.625)
contains 1.97502434 × 10⁻⁶ erg across 8 bands. Both observer residuals were
zero at printed precision. The two input files and four products matched
byte for byte across configurations. These are spatial and phase bin tests
of a prescribed pattern. They do not demonstrate physical convergence of
a discharge or the existence of an escaping radio mode.
