# A local polar-cap discharge

[Discharge](../include/polar_cap_cascade.hpp) evolves a single open tube in a
flat local frame. The imposed current drives the [gap](polar_cap_gap.md).
Curvature recoil pays for the photons. After finite flight, magnetic
absorption creates colocated opposite charges. The current carried by their
subsequent motion feeds back on the electric field. A returning particle
can radiate again. The only external particles in the active example are
primary electrons.

## Reproduction

From the OctoII root with CMake and a C++23 compiler, in a free CPU slot

```bash
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_cascade.XXXXXX)
export CXX=g++-15
for mode in Release Debug; do
    cmake -S tests/polar_cap_cascade -B "$b/$mode" -DCMAKE_BUILD_TYPE="$mode" \
        -DCMAKE_CXX_FLAGS="-Wall -Wextra -Wpedantic -Werror -fno-fast-math -ffp-contract=off" \
        -DCMAKE_CXX_FLAGS_DEBUG="-O0 -g -fsanitize=undefined -fno-sanitize-recover=all -fno-omit-frame-pointer"
    cmake --build "$b/$mode" --parallel 1
    ctest --test-dir "$b/$mode" --output-on-failure -j1
    "$b/$mode/cascade_example" > "$b/$mode/controls.csv"
    "$b/$mode/cascade_example" history > "$b/$mode/history.csv"
done
"$b/Release/cascade_example" refine > "$b/Release/refine.csv"
"$b/Release/cascade_example" samples > "$b/Release/samples.csv"
cmp "$b"/{Debug,Release}/controls.csv
cmp "$b"/{Debug,Release}/history.csv
```

## Input from an exterior solution

Use one snapshot in a common orthonormal frame, in Gaussian cgs. Supply
`FieldLine` with a `gap::Geometry` of N equal proper lengths ds (cm), N
proper areas (cm²) at link centers, N+1 stationary corotation charge
densities (statC/cm³) and unit lapse at every node. Also supply N positive
field magnitudes (gauss), N signed changes of tangent angle in a fixed
plane (radians) and whether +B points away from the star. Choose an open
line without a field reversal. Total absolute turn must be ≤0.1 rad.
The curvature radius within a link is ds/|turn|. Zero turn is straight.
In an isolated flux bundle keep A|B| constant. Only the ground state is
transported, so a taper needs no pitch mirroring here.

Set the surface field in statV/cm along increasing s. Pass the **total**
signed outward current I = A j_required in statC/s to each `advance`.
A varying current in time is allowed. A varying I along the line violates
the discrete continuity assumption. Input particles carry parallel
momentum in mₑc and number per packet. `supply` crosses the surface at s=0.
Escaped and returned quantities accumulate separately. Use proper seconds
for dt. The injected charge and driver current are independent inputs.

Transform exterior data to this frame before sampling. Restore Gaussian
normalization and dimensional scales, including any √(4π) absorbed into
code fields. Subtract the corotation background exactly once in Gauss.
Do not copy the ideal projection of E∥ into the evolving gap. No GR shift,
evolving metric, transverse drift transport, global current feedback or
coherent radio source is supplied. These examples use prescribed lines.
A repeat on a verified exported FFE line remains a separate test.

## Time update

1. At the start of a step, cool every eligible lepton by its own curvature
   loss. The [classical spectrum](curvature_synchrotron.md) is self-similar.
   Tabulate its energy fraction and mean energy per bin in x=ε/εc, where
   ε is in mₑc², once per discharge. Use both open tails. For a fixed
   radius R, χ=γ²λ̄/R, εc=3γχ/2 and L=−dγ/dt ∝γ⁴. Integrate to
   γ₁=γ₀(1+3L₀dt/γ₀)^(−1/3) down to 10. Evaluate the shape at the mean
   γ. Combine sources sharing one link, direction and logarithmic εc
   interval. Use the energy centroid in s and εc,eff=ΣU/Σ(U/εc) for
   emitted energies U. This preserves photon number and energy but
   approximates the shape and launch point. Refine both resolutions.
2. As in [Timokhin (2010), §§2 and 3.3](https://arxiv.org/pdf/1006.2384#page=3),
   precompute flight in the prescribed static magnetic field. Curvature
   packets are tangent to the path with parallel and perpendicular mode
   weights 7/8 and 1/8 following [Medin & Lai (2010), §3.1](https://arxiv.org/pdf/1001.2365#page=8).
   Treat spin-averaged decay light as unpolarized. Use one exponential
   optical budget per eligible mode and [Ray](kinetic_magnetic_pairs.md)
   at full c with the exact resolved Landau channels. Rotate the basis
   along the ray with piecewise constant curvature. Split at links and
   extrema of sin θ. Interpolate sin θ linearly within each subsegment.
   The narrow-tube approximation projects s=s₀+μ₀cΔt with initial signed
   tangent cosine μ₀. Flight distance is cΔt. Transverse leakage is
   neglected. A potentially converting ray whose projection can reverse
   is rejected. Tangent escapes share a ring of time and spectrum bins.
   Individual conversion and decay-photon events are ordered by time.
3. Move the cooled particles with the gap's charge-conserving midpoint
   mover and Ampère update. Bisect failed field steps up to 12 levels
   without repeating cooling or supply. The source cadence stays fixed.
   On the first enclosing tick admit conversions at their physical sites.
   The resulting charge contribution vanishes identically at birth. The
   field begins to feel the current on the next step, a lag smaller than
   dt. Prompt photons start at the actual conversion epoch and can
   convert again, including within the same time interval.
4. A level-one daughter undergoes exactly one sampled 1→0 transition.
   [Baring, Gonthier & Harding (2005), Eqs. 16–18](https://arxiv.org/pdf/astro-ph/0505327#page=4)
   imply a mean decay path ≤2λ̄γ/[α_f b(1−1/√(1+2b))]. In their integral
   for n=1 the rational factor is ≥1, so I₁≥1−exp(−a)≥a/(1+a) for
   a=(√(1+2b)−1)/(√(1+2b)+1). Require this bound below 0.1c dt.
   Keep the photon and inject the **post-decay** pair, including rest mass.
   No classical pitch cooling is applied to a discrete excitation.
   No GRRAD, thermal or separate shell population receives the same event.

Only one CPU process is needed. There are no actions or messages. Retained
storage includes live particles, source bins, pending events and two
eight-band escape histograms per light-crossing step. The capacity
stops excessive growth without randomly deleting charge. The example
reports the failed step, time, voltage, particle count and yield before
propagating an exception. On failure discard the run. Reduce dt for
cooling, convergence or orbit limits. Increasing capacity helps only a
capacity failure. Higher levels require a different decay model.

## Parallel field and validity

The [converter](kinetic_magnetic_pairs.md) assumes E=0. A parallel field
cannot be transformed away. The default rejects any nonzero link E∥
when conversion is enabled. Explicit `electricRatio` up to 10⁻³ requests
an approximation. Keep E∥ in the mover and Maxwell equations and use
only B in the rate. Check every accepted field endpoint including
substeps. With b=B/B_Q, ν=|E∥|/B_Q (B_Q=4.414×10¹³ G) require

```text
ξ = ν/b ≤ electricRatio        Δ = ξ²/b ≤ 10⁻³        ν ≤ 10⁻⁴.
```

These are numerical restrictions. Even tiny ξ changes the singular
differential rate at threshold. [Katkov (2015), Eqs. 31–40](https://arxiv.org/pdf/1512.03203#page=6)
gives a smoothing scale δr∼ν^(2/3) for r=(ε sin θ/2)² near the first
threshold in the weak-field asymptotics. Below it the exponential includes
−4(1−r)^(3/2)/(3ν). For tangent photons the corresponding distance scale
near r=1 is Rδr/(ε|cos θ|). Report the maximum ν^(2/3) and vary the turning
angle in photon transport alone with `angleScale`. This tests sensitivity
to a shift of onset. It does not bound the rate error, particularly at
moderately strong b or excited thresholds. No exact parallel-field rates
are claimed.

The curvature law additionally needs a smooth guiding orbit over a
formation length, γ≥10 and χ≤0.01. Require γλ̄/R≤0.1b and Ldt/γ≤0.1.
Below γ=10 curvature losses are omitted. Recoil is continuous, not
individual stochastic kicks. Both the strong-field pilot and its
sensitivity runs exclude photon splitting, resonant Compton scattering,
finite widths and pair annihilation. At b=0.5 and ε=1000,
[Timokhin & Harding (2019), Eq. 13](https://arxiv.org/pdf/1803.08924#page=8)
estimates a perpendicular splitting length around 3260 cm versus about
2414 cm to the first perpendicular threshold for R=10⁶ cm. Splitting may
therefore compete. The weak-field control must stay within the resolved
band. A ray that survives to the first omitted level is an error.

## Accounting and pilot design

Let U be stored energy and include rest mass in particle flows. In erg,
the three independently auditable changes are

```text
ΔU_field   = W_driver − W_particles
ΔU_leptons = W_particles + supplied + injected − returned − escaped − curvature
ΔU_light   = curvature + cyclotron − absorbed − upward − downward
absorbed   = injected + cyclotron
```

Here W_driver=Σ I V_mid Δt and W_particles uses the actual transported
charge. `inFlight()` sums the pending records independently. The example
checks the total, field work and conversion residual separately. The
numbers of both signs and photons include their boundary fluxes. Each
conversion removes one photon and adds exactly one of each charge. The
Gauss residual uses independent particle deposition at every node
including both half volumes. Charge errors use e times the primary count
as the denominator. The driver supplies energy but no particles.

After decay, rotate the converter's remaining recoil from its incidence
basis into the local normal and binormal and count it once. For beamed
curvature photons the support takes the difference between charged
momentum loss and photon momentum. For one lepton with u=|p∥| this is

```text
sign(p∥) Δγ [1/(γ₀+u₀) + 1/(γ₁+u₁)] / (u₀+u₁)
```

in mₑc, using positive Δγ. These signed components are expressed in
successive local bases. They do not give global Cartesian momentum
conservation. The prescribed guide takes transverse impulse at zero
work. Neither impulse is a second charge source or an Ampère correction.

[Timokhin & Arons (2013), §§5–6](https://arxiv.org/pdf/1206.5819#page=6)
motivate the three current regimes. The [focused checks](../tests/polar_cap_cascade/check.cpp)
use a β=1/2 cold electron lattice at I/(Aρ_GJ c)=1/2 with one new packet
per step. Translating by one particle spacing supplies the imposed
current without acceleration. This tests a prescribed beam, without a
self-consistent surface extraction law. Other checks include a vacuum
driver, invalid frames and rates, known curvature cooling, finite delay
and the first conversion front.

The [pilot](../tests/polar_cap_cascade/example.cpp) uses L=4000 cm,
A=1 cm² as a normalization, R=10⁶ cm, B=0.5 B_Q. Set E₀L=5×10⁶mₑc²/e,
ρ_GJ=−E₀/(4πL) and j_GJ=cρ_GJ.
[Timokhin & Arons, Eqs. 3–4](https://arxiv.org/pdf/1206.5819#page=3)
give ρ_GJ≈−B cos ι/(cP), with ι the local angle to the rotation axis.
The pulse fixes ρ_GJ≈−42.4 statC/cm³, or P/cos ι≈17.37 s. For example,
a local projection cos ι≈0.0144 at P=0.25 s gives this scale. Constant
ρ_GJ assumes nearly constant projection over the patch. The curvature
radius corresponds to the strongly multipolar case in
[Timokhin & Harding, Fig. 2 discussion](https://arxiv.org/pdf/1803.08924#page=6).

A prescribed current can do more work than a particular star could supply.
In particular, interpreting the local density as an **aligned** 17.37 s
dipole at the same polar field and 10 km stellar radius would give a
[polar-cap voltage scale](https://articles.adsabs.harvard.edu/pdf/1975ApJ...196...51R#page=4)
Ω²B R★³/(2c²)≈1.61×10⁹ statV. The driven conversion-off tube reaches
1.57×10¹⁰ statV. Do not assign this pulse to that star. A global model
must provide the available voltage, charge projection and current
consistently. The nominal γ=5×10⁶ gives χ≈0.000965
and εc≈7240, enough to reach ε sin θ=2 after about 276 cm. The unit area
only normalizes counts. The model assumes neighboring lines are similar
over the lateral ray offset.

* For j/j_GJ=1.5 start in vacuum at surface field −0.85E₀ and supply a
  single outward electron pulse of weight 0.2|ρ_GJ|AL/e and u=2.
* For return current j/j_GJ=−0.5 start with that pulse at 0.99L moving
  inward with u=−2 and set the surface field to −0.15E₀. This models
  returning seed electrons already in the tube.
* Disable conversion for each pulse while keeping emission and recoil.
  Reverse B separately to check the sign convention. The weak control
  uses 8×10¹⁰ G with the same geometry, spin and dimensionless drive,
  scaling E₀, ρ_GJ, I and supply with B. It probes a weaker accelerator
  as well as weaker opacity. The conversion-off controls isolate opacity.

Report pairs, cyclotron photons and reconversions of that light per
primary. The first arrival is sensitive to the exponentially small
hard tail. The voltage is signed and scaled by E₀L. Times in the summary
are ct/L, with −1 indicating no event. Spectrum column suffixes denote
lower photon-energy edges in mₑc², and entries give escaping erg at the
outer boundary by the end of the measurement. The final bin is open.
This finite-duration pulse measures screening during ignition. Longer
driving with a specified replenishment law is needed to establish
recurrence or a period.

## Coupled pilot on Sagan

The validated six-file change used base `8cf0163d`, GCC 15.2, C++23,
strict floating point, Release (−O3, NDEBUG) and Debug (−O0, UBSan).
Both modes passed the focused checks and gave byte-identical control
and history output. An independent run checked all eight invocations
against saved output and verified all exit statuses and input hashes.
With 32 links, 64 steps per crossing, four energy bands per octave,
one angular segment per traversed link and seed 42, the controls gave
the following at ct/L=1.125. V₀=E₀L. A negative voltage accelerates an
electron toward the open end.

| j/j_GJ | Case | V/V₀ | Pairs per primary | 1→0 photons per primary | Pairs from 1→0 photons per primary |
|---:|---|---:|---:|---:|---:|
| 1.5 | Conversion off | −1.83750 | 0 | 0 | 0 |
| 1.5 | Active | −1.50781 | 5.73897 | 0.560585 | 0.002878 |
| 1.5 | Reversed B | −1.50793 | 5.73891 | 0.560868 | 0.002815 |
| 1.5 | Weak field | −1.83750 | 0 | 0 | 0 |
| −0.5 | Active | 0.71027 | 0.050101 | 0.002663 | 5.58×10⁻¹¹ |
| −0.5 | Conversion off | 0.71250 | 0 | 0 | 0 |

The first supercritical conversion arrived at ct/L=0.43030 after
408.7 cm of flight. The imposed current continued to drive the tube.
Pairs reduced |V| by 17.94% relative to the conversion-off control.
Partial screening occurred without voltage reversal. The outward photon
energy dropped from 4.666×10¹² to 2.883×10¹² erg per unit-area tube.
The return pulse reduced |V| by 0.31%. The active supercritical case
reached max ξ=2.24×10⁻⁷, max Δ=1.00×10⁻¹³ and max ν^(2/3)=2.32×10⁻⁵.
The latter corresponds to about 0.023 cm for ε=1000 and R=10⁶ cm,
subject to the limitations above.

The branch accounting follows [Timokhin & Harding, §§5–6](https://arxiv.org/pdf/1803.08924#page=14)
by separating curvature and de-excitation light. Here 5.7361 pairs per
primary came from curvature photons including those of reaccelerated
daughters. Only 0.00288 came directly from fundamental photons.
Of 1.636×10¹² erg absorbed, 2.93×10¹⁰ erg (1.79%) went to prompt decay
light. Their Eq. 33 uses a continuum transverse-energy partition, which
would give 1−1/√2 at χₐ/b=1. An actual 00 pair gives zero. Their
continuum yields and hot-surface RICS totals do not supply a matched
numerical reference for this low-level, short tube. These numbers label
the parent radiation process. Ancestry of reaccelerated charges is
not tracked.

Across the six Release controls the largest relative total-energy
residual was below 7×10⁻¹⁵, the field-work residual below 3×10⁻¹⁵,
and the charge and independent nodal Gauss errors below 7×10⁻¹⁴ and
2×10⁻¹⁴ respectively. The first component run failed its first-light
assertion. It looked only in the ε<1 bin. The curvature quadrature uses
one representative energy per interval, so that bin can be empty.
The revised check requires at least the independently predicted first packet
energy summed across all bands and still prohibits any earlier escape.


## Resolution and sampling

The `refine` mode varies one setting at a time at fixed seed 42. The
reference uses 32 links, 64 source steps per crossing, four energy bands
per octave and one angular segment per link. The final two runs rescale
the turn for photon transport alone. Each measurement ends at ct/L=1.125.

| Setting | First ct/L | V/V₀ | Pairs per primary | Outgoing 10¹² erg | Spectrum change |
|---|---:|---:|---:|---:|---:|
| 16 links | 0.43014 | −1.50744 | 5.73463 | 2.86882 | — |
| 32 links | 0.43030 | −1.50781 | 5.73897 | 2.88298 | 0.519% |
| 64 links | 0.43105 | −1.50842 | 5.73643 | 2.89840 | 0.540% |
| 32 steps | 0.43202 | −1.51881 | 5.63813 | 3.09159 | — |
| 64 steps | 0.43030 | −1.50781 | 5.73897 | 2.88298 | 7.236% |
| 128 steps | 0.43030 | −1.50566 | 5.69139 | 2.76515 | 4.306% |
| 2 bands | 0.43030 | −1.50304 | 5.98258 | 2.86173 | — |
| 4 bands | 0.43030 | −1.50781 | 5.73897 | 2.88298 | 1.896% |
| 8 bands | 0.43030 | −1.50725 | 5.77099 | 2.87130 | 0.918% |
| 1 segment | 0.43030 | −1.50781 | 5.73897 | 2.88298 | — |
| 2 segments | 0.43030 | −1.50792 | 5.73874 | 2.88261 | 0.112% |
| 4 segments | 0.43030 | −1.50792 | 5.73874 | 2.88276 | 0.014% |

Spectrum change is Σᵢ|Uᵢ,fine−Uᵢ,coarse|/ΣᵢUᵢ,fine for the eight
outgoing energy bins, relative to the preceding row within each group.
Changing the time step has the largest remaining effect. In the last
time refinement voltage and yield change by 0.143% and 0.836%. The
spatial spectrum difference flattens around 0.5% at fixed cadence.
Voltage and multiplicity do not approach their limits monotonically.
Different grids regroup sources and change the sequence of random draws.
These data quantify residual differences without establishing an order
of convergence or a continuum spectrum. No zero crossing occurs in the
window. A ±0.02% perturbation of the ray turn changes first arrival by
at most 0.005%, voltage by 0.008%, multiplicity by 0.018% and total
outgoing photon energy by 0.047%. This probes geometry sensitivity
only, subject to the parallel-field caveat above.

Finite packet sampling introduces noise in radiative transfer
([Baes 2008, §1](https://users.ugent.be/~mbaes/MyPapers/Baes%202008.pdf)).
Because particle currents change later emission, use complete runs as
samples. For the first 4, 8 and 16 seeds in `samples` (42 through 57)
the mean yield was 5.738974, 5.738956 and 5.738952. The corresponding
estimated standard errors of the mean were 0.000224, 0.000174 and
0.000117. These nested samples share runs. Across 16 seeds the
**single-run sample standard deviations** are 0.000467 pairs per
primary, 0.0000663 in V/V₀ and 1.25×10⁹ erg in outgoing energy.
The mean fundamental reconversion yield is 0.002859 with a single-run
standard deviation of 0.000467. Rare reconversions have substantial
fractional scatter even when the total yield is stable. None of these
sampling errors includes discretization or omitted physics.

Over all reported controls, refinements and seed runs, the maximum
absolute relative total energy residual was below 1.68×10⁻¹⁴, the
field-work residual below 2.52×10⁻¹⁵, the charge residual below
1.36×10⁻¹³ and the nodal Gauss residual below 2.37×10⁻¹⁴. Both species
balances were within 2.14×10⁻¹³ per primary and the photon count
residual within 2.32×10⁻¹² relative to emission. The example computes
each residual from the final inventories, cumulative exchanges and
boundary counts. All sample runs use the same imposed current and
primary supply.
