# Kinetic magnetic conversion

[Ray](../include/kinetic_magnetic_pairs.hpp) follows a pencil of real photons
through a prescribed field in a local orthonormal frame. It deposits one
electron and one positron per absorbed photon. The independent populations
can be particle lists or the existing [separate lepton
shells](separate_lepton_transport.md). This CPU component adds no state or
work to an existing solver, no messages and no new action.

## Run a curved-field pencil

With a C++23 compiler and CMake, from the repository root

```bash
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoII_kinetic_pairs.XXXXXX)
cmake -S tests/kinetic_magnetic_pairs -B "$build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --parallel 1
ctest --test-dir "$build" -V
"$build/kinetic_pairs_example"
```

The [example](../tests/kinetic_magnetic_pairs/example.cpp) emits a
perpendicular-mode photon at a tangent. Its energy is 200 electron rest
energies. The field direction rotates by one radian per 10⁷ cm of ray path
at fixed B = 0.165 B_Q. Each segment is 1000 cm long. The output gives the
conversion distance and time, count, both **post-decay** parallel momenta,
secondary photon energy, net field impulse per photon and total energy error.
It stops after this event. Acceleration, screening, photon splitting, later
generations and large-scale ray tracing belong to the caller.

## Source contract

* Use `radiation::magnetic`. Construct one `Ray(epsilon, mode, weight, tau)`
  per packet. Draw the positive optical budget once as −log(U), U uniform on
  (0,1). Use independent packets in the two eigenmodes for mixed radiation.
  Parallel means the wave electric vector lies in the (k,B) plane. Mode
  transport assumes no mixing.
* Advance with `Segment{seconds, gauss, electricStatvoltPerCm, sineBegin,
  sineEnd, along}`. The electric input is the magnitude in this frame.
  Distance is **c** times proper frame time, with c = 29979245800 cm/s.
  Sample sin θ as |n × B̂| at either end, where n is the unit ray direction.
  Supply the sign of n·B̂ as +1 or −1. Split at reversals and extrema of
  sin θ. Keep B constant within a segment, resample at the next segment
  and refine for spatial or temporal variation. The local basis has +x
  along B, +y along the transverse photon projection and +z = x × y.
* `ray.advance(segment, uniform, sink)` needs independent uniform draws
  in [0,1). It returns false while the packet survives. At conversion it
  calls `sink(Pair)` once, consumes the packet on acceptance and returns
  true. Read `pair.distanceCm` along the straight path to locate the
  event, at elapsed time distance/c. A second advance of the dead packet
  is an error. A throwing sink leaves the ray intact. Validate all outputs
  before committing any. Restore the random stream as well when retrying.
* `pair.weight` is a **count per species**. Inject `pair.electron` with
  charge −e and `pair.positron` with +e at the same position and time.
  `parallel` is signed along B and `perpendicular` is a nonnegative
  gyromotion magnitude, both in mₑc. Reverse the parallel signs if the
  tube's positive coordinate opposes B. `gamma()` gives energy in mₑc²,
  including rest mass. Keep transverse excitation on a uniform tube or
  emit it first where parallel-only transport is required.
* Hand `weight * (0, recoil1, recoil2)` in mₑc to the external field **once**,
  after all local decays. The static field takes transverse impulse with
  zero work. Gyrophase-averaged populations have zero mean transverse
  momentum. Keep a secondary photon with the same packet weight for each
  decay and account for its three-vector separately.
* The [thermal step](../MAGNETIC_PAIR_PRODUCTION.md) operates on disjoint
  radiation and material. Never pass these photons through it or count
  their daughters again in comoving abundances. If launching packets from
  a moment calculation, transfer their initial energy and momentum out of
  the parent radiation once. No thermal or GRRAD source is called here.

### Shell deposition

Construct one [Slab](../include/kinetic_magnetic_pairs_slab.hpp) with the
solver's `PairModel`, disjoint writable electron and positron spans, and
the number of background ions in the cell. The model and buffers must
outlive it and their layout must stay fixed. The adapter accepts a `Pair`
directly as a sink. It stores lab numbers per ion and the gyrophase averages
of the independent Cartesian angular moments through the configured rank.
The axis must be +x. For already initialized material containing kinetic
stress, increment its total energy and x momentum by the two **new** lepton
energies and parallel momenta times weight per volume in matching code units.
For background-only initialization use `leptons::addKineticStress` once on
the accumulated distributions. The adapter only writes the two distributions.

A linear split between neighboring γ nodes preserves number and energy.
For weights aᵢ summing to one, the deposited pitch cosine is
p∥ / Σ aᵢ√(γᵢ²−1). This preserves parallel momentum, with no angular fields
on the rest node. It may change the pitch of an off-grid particle. Because
√(γ²−1) is concave, even the best positive split can fail for a collimated
particle between nodes. Out-of-grid energies and infeasible pitch reject
**both** species before any writes. Retain the particle or put an energy node
at its γ. The shell grid carries no discrete Landau label. Perform any
level-dependent emission before projection.

## Physics and validity

The [kernel](../include/kinetic_magnetic_pairs_rates.hpp) evaluates the
spin-summed polarized channel coefficients of [Baier & Katkov (2007),
Eqs. 2.9–2.13 and 4.1–4.2](https://arxiv.org/pdf/hep-ph/0701119#page=5).
Write b = B/(4.414 × 10¹³ G), w = ε sin θ, mⱼ = √(1+2jb), t = mⱼ+mₖ and
d = mⱼ−mₖ. In the frame with zero photon longitudinal momentum,

```text
E'ⱼ = w/2 + (j−k)b/w                  E'ₖ = w − E'ⱼ
p'ⱼ = ±√[(w−t)(w+t)(w²−d²)]/(2w)     p'ₖ = −p'ⱼ
p∥ = (p' + E' cos θ)/sin θ           p⊥ = √(2jb)  for level j
```

Each unordered pair j ≥ k contributes once with both assignments for j ≠ k.
The two longitudinal roots and charge assignments are equiprobable
[as in Medin & Lai, §3.2 and Appendix B1](https://arxiv.org/pdf/1001.2365#page=25).
For the combined 01 and 10 parallel channel the factor multiplying
sin θ exp(−w²/(2b))/(a₀|p′|) is 2 + b − 2b²/w². This follows independently
from E′₀E′₁ + 1 − p′² in [Daugherty & Harding (1983), Eqs. 6–8](https://ntrs.nasa.gov/api/citations/19830012607/downloads/19830012607.pdf#page=11).
It differs from the last term printed in Medin & Lai B7.

The first threshold is 2 for parallel polarization and 1+√(1+2b) for
perpendicular. In each channel the substitution y = √(w−t) removes the
integrable 1/|p′| singularity for a crossing. Eight-point Gauss–Legendre
panels integrate the smooth factor. `opticalDepth` gives ∫κ dℓ and the
survival probability is exp(−τ). For conversion, invert the accumulated
depth and choose the channel using its **local** opacity fraction. A
stationary ray exactly on a zero-width resonance needs a finite line
width or a resolved energy distribution. The code rejects this case.
Very weak fields with b ≤ 0.002 have numerically zero rates throughout
the resolved band in double precision.

* This implementation resolves **all** open channels through level 12
  per lepton for 0 < b ≤ 10 and w < 1+√(1+26b). These are implementation
  limits. A crossing may end at the first excluded threshold. A longer
  segment succeeds if the photon converts before that threshold, otherwise
  it fails without a partial update. Zero field is transparent. At weak
  B, ordinary pulsar photons can require many more levels. No extrapolation
  of a near-threshold spectrum into the continuum is made.
* Use a locally uniform, purely magnetic field over the formation scale.
  Any nonzero E is rejected. When E·B = 0 and B² > E² in Gaussian units,
  a boost with velocity c E×B/B² removes E. Transform the ray, path,
  field and returned four-momenta consistently outside this component.
  At E·B ≠ 0 or E² ≥ B² for nonzero fields there is no such frame.
  [Parallel-field rates](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.14.340)
  require separate physics. The code gives no magnetic-only error estimate
  in an unscreened gap. It assumes vacuum photon dispersion and neglects
  finite widths, bound pair formation and competing photon interactions.
* `decayFundamental(pair, electron, uniform)` performs one prompt 1→0
  transition on the selected charge. In the lepton's zero-parallel-momentum
  frame it samples the spin-averaged angular law of [Baring, Gonthier &
  Harding (2005), Eqs. 2–7 and 13–15](https://arxiv.org/pdf/astro-ph/0505327#page=3)
  by rejection, with uniform azimuth. For emission cosine μ, M = √(1+2b)
  and ξ = √(1+2bμ²)/M, the photon energy is 2b/[M(1+ξ)]. Boost the photon
  back along B, subtract its longitudinal momentum from the lepton and
  its transverse momentum from the field impulse. Use only for decay
  lengths short compared with the resolved path and timescale. A ground
  lepton cannot cool this way. Higher levels remain explicitly excited
  for a separate transition model. The [classical emission
  kernel](curvature_synchrotron.md) has its own continuum limits.

## Validation

The [checks](../tests/kinetic_magnetic_pairs/check.cpp) use a rational
channel-rate benchmark, a transformed independent quadrature of Medin &
Lai Eq. B14, a curved-field refinement test, stratified exponential
survival, both energy roots, charge exchange symmetry, post-decay
four-momentum balances, angular moments and rejected-source rollback.

### Measured on Sagan, 30 December 2026

The standalone C++23 tests and example passed 2/2 in GCC 13.4 Debug
(`-O0 -g -fsanitize=address,undefined`) and 2/2 in Release (`-O3 -DNDEBUG`)
with `-ffp-contract=off -fno-fast-math`. Printed numerical results agreed
in both builds. The base was `e6b738e5`. Debug had already compiled on
`d611374a`, with all seven translation-unit and header inputs verified
byte-identical on the newer tree.

| Check | Result |
|---|---|
| Ground-channel optical depth, b = 0.085, ε = 200 | 0.806977590530 versus independent 0.806977590576 |
| Curved-field relative error for 4, 8, 16, 32, 64 segments | 1.008e−4, 2.521e−5, 6.305e−6, 1.576e−6, 3.941e−7 |
| Mean μ², 32768 fundamental photons | 0.388314 versus angular quadrature 0.387176 |
| Example flight | 107664.893 cm in 3.591314 μs, secondary energy 18.923618 mₑc², zero printed energy residual |

A separate optimized interface check passed an actual conversion with
ε = 2.75, b = 0.165, sin θ = 0.8, perpendicular polarization and weight 3
through [Tube::inject](../include/polar_cap_gap.hpp) at 1.5 cm in a uniform
four-link tube with zero initial field and corotation density. Both values
of `outwardB` gave zero charge and 8.25 mₑc², with summed per-pair
longitudinal momentum ±1.65 mₑc. This checks the injection boundary only.
No acceleration or subsequent feedback was evolved.
