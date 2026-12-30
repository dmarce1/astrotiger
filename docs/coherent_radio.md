# Coherent radio control experiment

[The patch](../src/coherent_radio.cpp) tests whether a prescribed nonuniform
release of neutral pairs in a prepared gap generates traveling electromagnetic
fields. A second kinetic layer tests local passage through plasma. The ordered
case radiates more energy into the imposed transverse harmonic than any of
the four shuffled controls at the same width. **Astrophysical coherence and
escape remain inconclusive.** No packets from this experiment qualify for
an observer profile.

## What the experiment represents

[Philippov, Timokhin & Spitkovsky (2020), Fig. 2 and supplement](https://arxiv.org/pdf/2001.02236)
distinguish tilted screening from uniform longitudinal oscillation.
[Cruz et al. (2021), Figs. 3–4](https://arxiv.org/pdf/2108.11702) obtained
inclination through curvature-dependent pair production. Here the release
schedule is input. [Chernoglazov et al. (2024)](https://arxiv.org/abs/2409.15409)
found discharge correlations over roughly a gap height. This motivates
varying the transverse period and including a localized front.
[Bransgrove et al., Appendix B](https://arxiv.org/pdf/2209.11362) discuss
magnetized pair modes. The outgoing projection below is applied only in
vacuum. It does not identify a plasma eigenbranch during screening.

One local Cartesian frame has a strong fixed guide along z. The gap occupies
0 < z < 1. Set h = 100 cm, time unit h/c and F = mₑc²/(e h) in Gaussian
units. The scales for number density, energy and power are F²/(4π mₑc²),
Eᵤ = F²h³/(4π) and Eᵤ c/h respectively. Integrate one h in the ignorable
y direction. Those choices illustrate units and give no absolute luminosity.
Energy excludes the static guide. In code units

```text
∂t By = ∂x Ez − ∂z Ex
∂t Ex = −∂z By                    ∂t Ez = ∂x By − Jz
du/dt = ±Ez                        dz/dt = u/√(1+u²)
∂x Ex + ∂z Ez = ρfixed + ρ+ − ρ−
```

Initially Ez = 0.5 sin²(πz) inside the gap and zero elsewhere. The fixed
charge is its discrete divergence. Ex and By vanish. The only energy supply
after initialization is rest energy from creating co-located pairs at rest.
The total pair frequency is 9 c/h in the gap, giving density 81/2 per sign.
Every column releases its pairs together at the nearest time level to
0.25 + 0.20 cos(πx). Subsequent screening, motion, and fields evolve together.
The initially cold layer at 2 < z < 3 has density `layer²/2` per sign.
Setting `layer=0` gives the matched vacuum run. Reflections can alter the
source, so a layer/vacuum ratio compares complete experiments.

Yee updates use equal cell spacings 1/r and Δt = 1/(r × subcycles). A
half kick starts each cold population. The next drifts use staggered
relativistic momenta. Each marker stays on one field line. Along z, integrate
the linear link shape on each side of a crossing to obtain the signed
transported charge for Ampère's equation. Its divergence is the change of
quadratic nodal charge. This uses the adjacent spline orders of
[the mapped PIC scheme](https://www.sciencedirect.com/science/article/abs/pii/S0021999112004275) and
[split trajectory deposition](https://zpic-plasma.github.io/about/deposit).
The explicit time integrator has a finite energy error. Compare independently
deposited final charge with field divergence. Recenter By and momentum for
the final budget. The `rest` inventory includes both the initial layer
(W × layer²) and injected gap (81 W unless empty). Subtract both from
both sides. The residual is (fields + kinetic − initial electric energy)/E₀.
The probes are interior. Their flux never enters that global balance.

The [published gap solver](polar_cap_gap.md) supplies an independent kinetic
reference with the same charge deficit, physical dimensions, zero current
drive, unit lapse and neutral initial pairs via `Tube::inject`. Its midpoint
advance uses transported charge on each link. Compare gap voltage over the
first h/c from uniform release. The 2D code uses a different particle shape
and has its own transverse Maxwell update. No edits to the tube, force-free
or radiation solvers are needed. There is no live cascade snapshot, stellar
matching, QED source, photon emissivity, streaming wind, gyro-motion,
curvature, GR or rotation in this experiment. Incoherent photons are excluded
by construction. Shuffling and sampling tests probe different alternatives
to an imposed coherent pattern.

## Wave measurement

The mesh is periodic in x and z with default W = 4, −6 ≤ z < 14. Stop at
10 h/c before an image of the source can arrive by a physical light path.
Repeat with four extra h at each longitudinal end to bound numerical
contamination. Reject any trajectory whose stencil can reach the two
vacuum probes. Measure signed Ex By across z = 4 and 5 for the whole run.
These fluences have different arrival cutoffs. A gap oscillation by itself
has no transverse Poynting flux.

The [spectral calculation](../src/coherent_radio_spectrum.cpp) follows
[forward and backward mode decomposition](https://meep.readthedocs.io/en/latest/Mode_Decomposition/).
At each plane use a six h/c window beginning at t = z − 1 with one h/c
cosine ramps. Use a local real FFT in x and t. For positive angular frequencies
ω = 2πl/6 ≤ 16 and signed kx = 2πm/W, define

```text
Ω = 2 sin(ω Δt/2)/Δt                sx = 2 r sin(kx/(2r))/Ω
μ = √(1 − sx²)                       kz = 2 r asin(Ω μ/(2r))
C = cos(ω Δt/2) cos(kz/(2r))
B± = (By/C ± Ex/μ)/2
E± = 2 W × 6 × μ |B±|² / (Nx Nt)²
```

Discard DC, Nyquist, out-of-band, |kx| ≥ ω and |sx| ≥ 0.95. The `rejected`
column is a field norm for the last two cuts within the band. It is not flux.
C accounts for averaging By onto the electric probe location and time.
E± estimates the energy in a propagating vacuum mode using its impedance,
including the negative-frequency partner. The time taper reduces endpoint
leakage and weights the energy. Do not equate the resulting sum to the full
untapered signed fluence. The mean power column divides the outward fraction
by six. For the phase check propagate the near B+ by exp[i(kz − ω)].
Report the μ-weighted RMS complex difference relative to the predicted
wave. A taper gives sidebands even for one sinusoid. The regression compares
the aggregate with direct integration of those sidebands and checks the
carrier gain and direction separately.

Correlations use the raw normalized periodic Ex autocorrelation at the far
plane over its six h/c interval at lags h/4, h/2 and h. A nonzero correlation
can arise from propagation filtering alone. The `fundamental` column sums
outgoing energy over the two imposed orders m = ±W/2. No fitted correlation
length or spontaneous phase locking is inferred.

## Reproduce

Requires local double-precision FFTW3 and C++23. From the repository root,
use a coordinated CPU slot. No HPX runtime, actions or exchanges between
localities are involved. The standalone study sends zero network messages
and bytes. Keep FFTW plan creation serial.

```bash
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_radio.XXXXXX)
for mode in Release Debug; do
    cmake -S tests/coherent_radio -B "$b/$mode" -G Ninja \
        -DCMAKE_BUILD_TYPE="$mode" \
        -DCMAKE_CXX_FLAGS="-Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off" \
        -DCMAKE_CXX_FLAGS_DEBUG="-O0 -g1 -fsanitize=undefined -fno-sanitize-recover=all"
    cmake --build "$b/$mode" --parallel 1
    ctest --test-dir "$b/$mode" -j1 -V
done
"$b/Release/radio_example" "$b/packets.csv" --sweep > "$b/sweep.csv"
```

The [example](../tests/coherent_radio/example.cpp) prints five controls
with no arguments. The optional first argument writes outgoing bins for
the ordered control. The extra `--sweep` prints the refinement series.
E₀ and rest are in Eᵤ. Electric, kinetic and probe columns are fractions
of E₀. The reported Gauss error is the maximum final density residual,
and charge is the signed integral of the mobile density in code units.

## Measurements

The default is r = 16, two steps per cell light crossing, four pairs per
cell, W = 4 and layer = 6. The signed far fluence is 0.049768 E₀. For
the selected band outward energy is 0.046234 E₀ and inward energy is
0.00001221 E₀. The mean outward power is 0.007706 E₀ c/h. Complex
propagation error is 0.112. Adding four h of end padding leaves outward
energy unchanged at the printed precision. The first two controls below
give exactly zero transverse radiation even though the uniform discharge
reverses the parallel field.

| Release at W = 4 | Outward / E₀ | Fundamental / E₀ | C(h/4) | C(h/2) | C(h) |
|---|---:|---:|---:|---:|---:|
| Empty gap | 0 | 0 | — | — | — |
| Uniform at 0.25 | 0 | 0 | — | — | — |
| Uniform with sampling jitter | 0.000201 | 0.000061 | 0.815 | 0.442 | −0.244 |
| Permuted times, seed 42 | 0.008808 | 0.003347 | 0.460 | 0.102 | −0.378 |
| Ordered | 0.046234 | 0.026037 | 0.349 | −0.361 | −0.225 |

The jitter case stratifies each pair location independently while retaining
pair co-location and the same number per cell. It probes sampling fluctuations
in screening. The shuffled case permutes columns and preserves the actual
quantized release-time histogram. For seeds 42, 56, 138 and 397 the
shuffled fundamental ranges from 0.000944 to 0.003452 E₀. This excess in
a chosen harmonic tests sensitivity to a known phase pattern. Correlation
at a single lag would rank the jitter case highest.

| r | Outward / E₀ in vacuum | Outward / E₀ after layer | Energy residual with layer | Gauss residual with layer |
|---:|---:|---:|---:|---:|
| 8 | 0.05604 | 0.02157 | −0.02183 | 8.55e−15 |
| 16 | 0.07534 | 0.04623 | −0.00888 | 2.18e−14 |
| 24 | 0.08211 | 0.05455 | −0.00329 | 3.55e−14 |
| 32 | 0.08297 | 0.05658 | −0.00228 | 5.34e−14 |

* At 2, 4 and 8 steps per cell the layer results are 0.04623, 0.04934,
  0.04753. Energy errors are −0.00888, −0.00204, −0.000491. Rounding
  the onset times changes the driver with Δt. Outward energy has no
  demonstrated asymptotic order.
* At 1, 2, 4, 8 and 16 pairs per cell the ordered fractions are 0.05721,
  0.04609, 0.04623, 0.04637, 0.04641. The jitter fractions fall from
  0.00585 to 0.00000206. One pair per cell also shifts the peak from
  bin 11 to 4. With the default sampling, the dominant individual
  (order, frequency) bin shifts from 5 in vacuum to 11 after the layer.
* The ordered pattern tiles exactly every 2h. A separate localized run
  delays release by 0.1[1 + cos(πd)] only within distance |d| < 1 of
  the transverse midpoint. At widths 2, 4, 6, 8 its **absolute** outgoing
  energies are 0.001134, 0.003317, 0.003482, 0.003524 Eᵤ. Normalizing by
  E₀ would dilute a fixed disturbance as the domain grows.
* At layer frequencies 0, 3, 6, 8, 9 and 12 the fractions are 0.07534,
  0.06489, 0.04623, 0.05056, 0.04232 and 0.04363. This frequency
  dependence does not establish a sharp plasma cutoff or free escape.

### Reference and validation

On Sagan, GNU 15.2.0 Release and fatal UBSan Debug each passed both
standalone tests on combined main 2e3abcb1 with the tube unchanged since fdf9a562.
The 55-row sweep and 60-row packet CSV reproduced byte for byte. The
published observer rejected the first control packet and wrote no output.
Peak sampled resident memory across the combined build, runs and guard
was 261,165,056 bytes. This includes the compiler. Two failures
during development are relevant to interpreting the checks.

1. A single outgoing carrier failed an initial 0.05 upper bound on the
   **whole-window** phase residual. Its measured RMS of 0.0746354 agrees
   to within 1e−12 with the independently integrated finite-window
   prediction. The test now checks this prediction for both signed
   transverse orders, plus the actual energy and incoming/outgoing split
   at the injected carrier. A high transverse order outside the propagation
   cone is rejected.
2. The tube's midpoint iteration did not converge on a coarse step.
   The reference now follows the [documented retry procedure](polar_cap_gap.md)
   by bisecting only failed intervals to depth at most 12. It never repeats
   an injection. The original gap code and tolerances are unchanged.
   The net voltage drop computed from signed link transport agrees with the
   endpoint voltage difference to within 1e−12 Fh in each run.

| r | Reference bisections | Maximum voltage difference / Fh | Uniform patch energy residual at 10 h/c |
|---:|---:|---:|---:|
| 8 | 6 | 0.058949 | −0.06656 |
| 16 | 6 | 0.019716 | −0.00680 |
| 32 | 10 | 0.005824 | −0.00283 |

The coarse energy error rules out accurate efficiency estimates at r = 8.
Voltage comparisons cover only the first h/c after injection. The independent
1D comparison validates the uniform limit of this prepared discharge.
It cannot validate the transverse timing law.

## Packet contract

The exporter uses the [observer CSV header](pulsar_observables.md#packet-contract).
All records are `radio_v1,local_static` with `patch_energy`, `control`
and a `local_patch` provenance string. They are deliberately ineligible.
Positions are local patch centers at z = 5h. Time is the common window
midpoint 7h/c with illustrative period 1 s. These are integrated Fourier
bins, without arrival-time resolution or an embedding in a star. Frequency
is l c/(6h) with width c/(6h). The projected direction (sx,0,μ) uses
the Yee impedance ratio. It approaches the phase direction under
refinement. Set e₁ = (μ,0,−sx), e₂ = n × e₁, and use exp(−iωt) with
V = 2 Im(A₁ A₂*). For this 2D polarization Q = I and U = V = 0 by
construction. I is E+ times Eᵤ in erg. No factor for another sign of kx
or another polarization should be applied.

Physical use would require self-consistent discharge timing and geometry,
resolved propagation and possible absorption in a moving, stratified
magnetosphere, both polarizations, and a global frame and time at crossing.
No product here satisfies those requirements.
