# Acoustic damping during startup of the Mach 20 sphere

**All four 49³ early mirror peaks fell below their selective
targets on MrCharlie.** The reductions ranged from 30% to
81%. At $t=32$ the new runs retained more than 99% of the
oblique improvement in pressure agreement over selective on
each grid pair. The 61³ axial excess stayed at 0.016677%.
The 37³ standoff range fell another 32% over $28\leq t\leq32$.

The [standalone P1 driver](bow_shock_dg.cpp) adds
`--acoustic-viscosity`. It damps pressure and normal velocity
together on angular faces while the bow shock forms. Once
the density update slows, the code returns smoothly to the
oblique flux. This is an opt-in experiment for a steady flow.
The application and default driver settings are unchanged.

![Per-seed mirror peaks, pressure differences, axial density excess and standoff range relative to their targets](results/bow_shock_acoustic_startup.png)

The [settled pressure study](bow_shock_settled.md) follows up on the
61³ standoff range and pressure differences while retaining all four
early mirror peaks on 49³.

## What we measured

The [selective](bow_shock_selective.md) runs at `a3420fc`
set the per-seed early symmetry targets. The
[oblique](bow_shock_oblique.md) runs at `0d5380d` set the
pressure, axial density and standoff targets. We used the
archived MrCharlie runs for both controls. We made seven
new runs on the same host with the acoustic option.

* On the 49³ mesh we measure peak relative density mirror RMS
  over $7<t\leq16$, at **all 1,764 steps** including the first
  after $t=7$. The measure includes both angular reflections
  within 15° of the axis out to $1.35R$. Each run must beat
  its own target. The initial mirror errors match across
  methods for each seed.
* For pressure and density we compute the volume-weighted
  L¹ difference between successive grids at $t=16$ and $32$.
  We use the common partition, recover pressure from conserved
  means and normalize by the finer grid's integral. The
  differences measure agreement between grids. The shock,
  varying grid ratios and mesh-dependent initial perturbations
  limit what one can infer about order.
* At $t=32$ on 61³ we compare the axial density nearest
  $1.12R$ to the mean of its four angular neighbors. Physical
  curvature contributes to this excess. On 37³ we take the
  range of the interpolated axial half-pressure crossing at
  every step over $28\leq t\leq32$, including both endpoints.

The [primary runs](results/bow_shock_acoustic_startup.csv) used seed
12345 through $t=32$ on 25³, 37³ and 61³ and through $t=40$
on 49³. The [three repeats](results/bow_shock_acoustic_startup_seeds.csv)
ran through $t=16$ on 49³. All use the body-fitted Mach 20 sphere,
P1, $\gamma=5/3$, SSPRK2, $\Delta t=1/(4N)$ and initial density
noise of amplitude $10^{-6}$. Seed 12347 was also used during
[screening](#how-we-selected-the-transition).

Triples below give **selective / oblique / acoustic**.

## Early symmetry on 49³

| Seed | Selective | Oblique | Acoustic | vs. oblique | vs. selective |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 12345 | 3.456e−12 | 1.206e−11 | 1.426e−12 | -88.18% | -58.74% |
| 12346 | 1.339e−11 | 3.404e−11 | 3.185e−12 | -90.64% | -76.20% |
| 12347 | 2.844e−12 | 2.252e−11 | 1.988e−12 | -91.17% | -30.09% |
| 12348 | 3.244e−12 | 8.223e−12 | 6.154e−13 | -92.52% | -81.03% |

The ramp began at $t=5.38776$ on all four seeds and lasted
one flow time. Only seed 12346 peaked at the first step
after $t=7$. The latest peak, on seed 12345, was at $t=8.189$.
Restricting the comparison to $8<t\leq16$ also gives four wins
against selective. In seed order the new maxima in that shorter
window were 1.426, 1.338, 1.787 and 0.589 in units of
$10^{-12}$, against 1.717, 2.481, 2.753 and 1.189.

## Pressure and density agreement

The last column gives the change in [pressure L¹](results/bow_shock_acoustic_startup_l1.csv)
from oblique to acoustic in percentage points. Positive means worse.

| t | Grids | Density L¹ (%) | Pressure L¹ (%) | Change (points) |
| :--- | ---: | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.3713 / 2.3668 / 2.3668 | 10.0452 / 9.9897 / 9.9897 | -5.84e−6 |
| 16 | 37³ → 49³ | 1.5821 / 1.5902 / 1.5902 | 6.7597 / 6.7432 / 6.7433 | +8.52e−5 |
| 16 | 49³ → 61³ | 1.2238 / 1.2253 / 1.2254 | 5.1884 / 5.1798 / 5.1799 | +5.08e−5 |
| 32 | 25³ → 37³ | 2.3714 / 2.3665 / 2.3665 | 10.0457 / 9.9893 / 9.9893 | +2.31e−10 |
| 32 | 37³ → 49³ | 1.5820 / 1.5900 / 1.5900 | 6.7592 / 6.7426 / 6.7427 | +1.60e−4 |
| 32 | 49³ → 61³ | 1.2239 / 1.2254 / 1.2254 | 5.1891 / 5.1801 / 5.1801 | +2.93e−5 |

The pressure differences decreased with refinement and beat
selective on all pairs at both times. At $t=32$ all three
increased slightly relative to oblique. The largest increase
was 0.000160 percentage points on 37³–49³. The remaining
improvements over selective were 0.05640, 0.01641 and 0.00897
points from coarsest to finest. Density differences still
beat selective only on the coarsest pair.

The [entropy waves](results/bow_shock_acoustic_startup_waves.csv)
reproduced the oblique L¹ and maximum errors at the recorded
precision. The limited density orders were 1.61, 1.74 and 1.84.
The unlimited orders were 2.05, 2.04 and 2.03. The 11³ uniform
flow maximum error was $4.55\times10^{-15}$. No wave needed a
corner rescaling.

## Shock shape and settling at t = 32

| Mesh | Axial excess (%) | Standoff range / R | Acoustic standoff / R |
| :--- | ---: | ---: | ---: |
| 25³ | 0.061095 / 0.008783 / 0.008783 | 1.779e−9 / 9.97e−10 / 1.001e−9 | 0.206031 |
| 37³ | 0.056024 / 0.016766 / 0.016766 | 3.097e−11 / 5.56e−13 / 3.79e−13 | 0.203565 |
| 49³ | 0.057929 / 0.019966 / 0.019966 | 4.529e−9 / 5.838e−9 / 5.262e−9 | 0.202425 |
| 61³ | 0.054326 / 0.016677 / 0.016677 | 1.373e−10 / 7.176e−12 / 9.734e−12 | 0.201999 |

The 61³ excess increased by $5.77\times10^{-13}$ percentage
points relative to oblique. The 37³ [standoff range](results/bow_shock_acoustic_startup_standoff.csv)
fell from $5.56\times10^{-13}R$ to $3.79\times10^{-13}R$ over
$t=28$–32. Signed drift was $+3.35\times10^{-13}R$.
The improvement depends on the window. Over $t=24$–28 the
range increased from $5.85\times10^{-11}R$ to
$6.43\times10^{-11}R$. In the last window through $t=32$
the 25³ and 61³ ranges increased relative to oblique,
most on 61³ at 36%. Both stayed below selective.

| Mesh | Width (cells) | Roughness × 1000 | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: |
| 25³ | 1.4653 / 1.4612 / 1.4612 | 0.9383 / 1.0257 / 1.0257 | 9.119 / 9.634 / 9.634 |
| 37³ | 1.4257 / 1.4769 / 1.4769 | 0.5928 / 0.5811 / 0.5811 | 6.310 / 6.831 / 6.831 |
| 49³ | 1.3549 / 1.3655 / 1.3655 | 0.3945 / 0.3801 / 0.3801 | 4.793 / 5.256 / 5.256 |
| 61³ | 1.4197 / 1.4384 / 1.4384 | 0.2797 / 0.2464 / 0.2464 | 3.754 / 4.260 / 4.260 |

The [10–90% width, roughness and nose pressure deficit](bow_shock_dg.md#results-at-16-flow-times)
match oblique to the precision shown. The largest change
in the deficit was an increase of 0.000101 percentage points
on 49³. The larger nose deficits relative to selective remain
on all four grids.

## Other reflection peaks

The [sampled histories](results/bow_shock_acoustic_startup_history.csv)
include the exact oblique and acoustic peak steps for seed
12345 as well as quarter times. Rows ending at 16, 32 and 40
cover $7<t\leq16$, $16<t\leq32$ and $32<t\leq40$ respectively.

| Mesh | Through t | Selective | Oblique | Acoustic |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 2.909e−12 | 5.042e−12 | 3.81e−12 |
| 25³ | 32 | 7.774e−16 | 6.764e−15 | 5.366e−15 |
| 37³ | 16 | 1.619e−12 | 5.466e−12 | 1.861e−12 |
| 37³ | 32 | 1.381e−15 | 5.09e−15 | 4.939e−15 |
| 49³ | 16 | 3.456e−12 | 1.206e−11 | 1.426e−12 |
| 49³ | 32 | 3.017e−15 | 8.741e−15 | 8.561e−15 |
| 49³ | 40 | 1.137e−15 | 8.347e−15 | 8.611e−15 |
| 61³ | 16 | 1.286e−11 | 2.95e−11 | 6.012e−12 |
| 61³ | 32 | 3.923e−15 | 7.957e−15 | 7.247e−15 |

All four early peaks fell relative to oblique, though 25³ and
37³ remained above selective. All late peaks were below
$10^{-14}$. Only the 49³ extension past $t=32$ had a larger
peak than oblique. On 61³ the mirror RMS fell from 2.779e−12
to 1.123e−12 at $t=8.65164$. At $t=26.25$ it rose from
5.024e−15 to 5.234e−15.

## Where the extra damping goes

[Simon and Mandal](https://arxiv.org/abs/1803.04954) control HLLC
antidiffusion in the mass and normal momentum fluxes.
[Gogoi, Mandal and Saraf](https://arxiv.org/abs/2403.17504)
identify pressure perturbations feeding density and transverse
momentum perturbations in their stability analysis. The
[oblique experiment](bow_shock_oblique.md#alternatives) added a
normal velocity penalty on angular faces. It was insufficient
on its own. We now damp the two acoustic components together.

We retain the [oblique pressure bounds](bow_shock_oblique.md),
the P1 slope filter and the positivity check. On interior angular
faces use the [projected notation](bow_shock_projected.md#what-changes-on-angular-faces)
with the [focused taper](bow_shock_focused.md#how-the-angular-flux-changes).
Write $\Delta$ for the left trace minus the right trace. Let $S$
be the larger of $\sqrt{c^2+|v|^2}$ from the two cell means, $D$ the
full-state viscosity coefficient, $C$ the extra mass coefficient,
and $\lambda$ the product of $D/(3/4)$ and the smaller nose taper.
Set

$$
K = \frac{S}{2}\lambda [C-(\gamma-1)D],\qquad
\bar c^2=\frac{\gamma(p_L+p_R)}{\rho_L+\rho_R}.
$$

Use the same continuation weight $b$ on every face in both
stages of a full SSPRK2 step. The extra mass flux becomes

$$
J=\tfrac{S}{2} C\Delta\rho - bK\Delta p/\bar c^2.
$$

Keep the original [momentum and kinetic energy contributions of
$J$](bow_shock_selective.md#selective-correction-in-the-full-comparison)
and the enthalpy correction. Add

$$
\begin{aligned}
\delta F_m &=(1-b)K
 \frac{2\rho_L\rho_R}{\rho_L+\rho_R}
 (\Delta\mathbf v\cdot\mathbf n)\mathbf n,\\
\delta F_E &=(1-b)K\frac{\Delta p}{\gamma-1}
 + \tfrac12(\mathbf v_{L,\mathrm{mean}}+\mathbf v_{R,\mathrm{mean}})
 \cdot\delta F_m .
\end{aligned}
$$

Here $\mathbf n$ is the normal of the angular face. Use trace
densities and velocities for the momentum term and cell-mean
velocities for its work. Each face has a single shared flux.
The new terms add no entropy tracer flux.

Linearize around equal states and hold the viscosity coefficients
fixed. Relative to $b=1$, the increment to mass diffusion is
$(1-b)K\Delta p/c^2$. The increment to pressure diffusion is
$(1-b)K\Delta p$, because the velocity work cancels the linearized
kinetic rate. The two increments cancel in the flux for
$\Delta\rho-\Delta p/c^2$. The normal velocity gets the same
extra diffusion coefficient as the pressure. This motivates the
choice of coefficients. Nonlinear stability remains an open question.

## Turning off the extra flux

[Nguyen et al.](https://arxiv.org/abs/2310.01196) use continuation
to reduce artificial viscosity in a steady shock calculation
that also adapts the grid. We found no published prescription
for the following transition on this fixed grid.

Start with $s=0$ and set $b=s^2(3-2s)$. After each complete step,
while $s=0$, compute

$$
r = \max_i |\rho_i^{n+1}-\rho_i^n|/\Delta t .
$$

All cell means participate. Incident density, sphere radius and
incident speed are one in these units. At the first $r\le0.4$,
begin increasing $s$ by $\Delta t$ per completed step up to one.
Continue even if the residual rises again. Evaluate $b$ from this
updated value for the next step. The residual adds one maximum
to the existing OpenMP reduction while waiting. No per-cell
history array or reference solution is needed.

At $s=1$ the extra pressure and velocity terms vanish and the
oblique flux is restored. Two trajectories can retain slightly
different states with the same limiter. The one-way switch
is intended for this steady sphere problem. It would need
reconsideration for a second shock or time-accurate evolution.

For 25³, 37³, 49³ and 61³, the transition started at
$t=4.1900$, $4.6284$, $5.3878$ and $5.8975$, respectively.
The extra damping had ended on every grid before the first
sample in the early window.

## How we selected the transition

We used [the reduced sector](bow_shock_projected.md#screening)
only for estimates of the steady diagnostics. It imposes symmetry
and cannot measure the effect of the initial random perturbation.
The 49³ screens use the full perturbed grid and seed 12347, the
largest relative miss in the oblique study. This seed is part of
the search. The other three seeds test the resulting choice.

| Preliminary change to oblique | 37³ range / R in sector | 49³ mirror peak, 7 < t ≤ 8 |
| :--- | ---: | ---: |
| Weaken mass projection during a pressure transient | 5.6824e−13 | 9.1915e−12 |
| Same, four times the pressure-rate argument | 2.4804e−12 | 1.1747e−11 |
| Reduce the angular density slope by D / 8 | 1.3649e−12 | 2.0827e−11 |
| Normal velocity penalty alone, 1/8 | 1.8838e−13 | 2.0376e−11 |
| Normal velocity penalty alone, 1/4 | 3.9385e−13 | 2.0654e−11 |
| Keep 1/32 of the added acoustic diffusion | 2.9751e−13 | 1.9222e−11 |
| Keep 1/16 | 5.3624e−13 | 1.9909e−11 |
| Keep all of it | 1.8262e−11 | 1.1010e−12 |

For the first two tests we took the largest
[pressure-rate weight](bow_shock_focused.md#the-pressure-transient)
along either adjacent column from the preceding RK stage. We
multiplied the projected pressure term in the mass flux by one
minus this weight. Increasing the pressure-rate argument by
16 left a 37³ range of 7.50e−5 R. The first five rows miss the
selective target of 2.8436e−12 even in the shorter window.
The last row clears it in the screen but gives a range about
33 times the control. This motivated using the full acoustic
penalty only at startup.

We also tried starting directly from selective and transitioning
all three changes together, including the pressure bounds and
slope filter. With threshold 0.3 the full 49³ peak through t = 9
was 2.6678e−12, but the 37³ range was 5.9452e−13 R in the sector.
Delaying the same transition to a threshold of 0.1 increased
the range to 9.1079e−12 R.

We tested 14 thresholds for the acoustic startup with the
one-flow-time ramp. We chose 0.4 for the smallest 37³ sector
range. A selection of nearby trials shows the sensitivity.

| Threshold | Ramp begins on 37³ | Range / R, 28 ≤ t ≤ 32 |
| ---: | ---: | ---: |
| 0.60 | 4.128 | 6.7874e−13 |
| 0.50 | 4.466 | 4.8606e−13 |
| **0.40** | **4.628** | **3.7870e−13** |
| 0.35 | 4.939 | 1.0134e−12 |
| 0.30 | 5.243 | 1.0553e−12 |
| 0.25 | 5.459 | 4.7959e−13 |
| 0.225 | 6.149 | 1.0135e−12 |

The optimal threshold for this screen may differ on another
mesh or for a different Mach number. We froze the same coefficient
for all four full meshes and all four seeds.

## Verification on MrCharlie

The sphere comparison and wave runs used headers at `1b83836`
with GCC 13.3, native optimization, OpenMP and disabled
floating-point contraction. The acoustic runs used two
threads on a single physical core. We did not time the runs.

We built the standalone driver against the headers at `8cddf9a`.
`--check-corners` also checks startup, continuation after
a residual rebound, sign reversal on swapping traces, normal
momentum, energy work and the linearized entropy response
at three blends. AddressSanitizer and UndefinedBehaviorSanitizer
passed those checks and 27 short 11³ runs covering the sphere,
limited wave and uniform flow with all nine options. Leak
checking was disabled. All eight older options reproduced
their short 25³ control diagnostics.

An independent 25³ replay through $t=32$ checked all eight
corners after each of 2,089,748 rescalings. All were admissible.
The minimum corner thermal fraction was 0.00100000000033,
just above 0.001. The final conserved means matched the
measurement build byte for byte.

The replay and the measurement matched at all 129 quarter times
in standoff, nose pressure, mirror RMS, minimum thermal fraction,
slope RMS and rescaling count. The same comparisons passed at
$t=0$ and $0.25$ on 37³, 49³ and 61³. The analysis regenerated
the six CSVs and the plot byte for byte.

The measurement build selects a seed, samples every step,
prints the start of the ramp, saves intermediate snapshots and
prints wave errors to higher precision. We changed only the report
filename in a comment after measurement to avoid the earlier
[acoustic compression study](bow_shock_acoustic.md). The
preprocessed sources were identical before and after that
change. These SHA-256 digests identify both versions.

~~~text
acbe4e38481dcad04b58238eac7c3e1ed55b8e89270bf32c728b7e3d19170c0b  original driver
beb7b7cd2ff23949afa1242931bf31338ee49eaaed2f30a273b650992dcba6fd  original measurement
e3cc42b2f391e5b984bb1d3127c2274b51685239ff2c10a441fbedf0f06b0f20  bow_shock_dg.cpp
1e6544955ac0cecb6d32641e76d77feb93034d3c5c97ec044b7468883bb665bb  measure.cpp
~~~

Across the seven histories the maximum absolute relative mass
and energy errors including boundary fluxes were
$1.22\times10^{-13}$ and $8.48\times10^{-14}$ or less.
The smallest recorded cell-mean thermal fraction was 0.004478.
The minimum snapshot density and pressure on the primary
grids were 0.97684 and 0.001500.

## Reproduction

Run this from the repository root in Bash with GCC 13, GNU sed
and Python 3.10 or later. This generates the oblique and acoustic
runs for the six CSVs. To plot the comparison with the archived
selective results from the checked-in tables, install Matplotlib
and run
`python3 benchmark/bow_shock_primitive.py benchmark/results --acoustic`.

~~~sh
set -euo pipefail
repo=$PWD
export TMPDIR=/var/tmp
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 0d5380d:benchmark/bow_shock_dg.cpp > "$work/oblique.cpp"
cp benchmark/bow_shock_dg.cpp "$work/acoustic.cpp"
cd "$work"
export OMP_NUM_THREADS=2 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
unset BOW_SEED
for method in oblique acoustic; do
    sed -e '/^#include <cmath>/a#include <cstdlib>' \
        -e 's/std::mt19937 rng(12345)/std::mt19937 rng(std::getenv("BOW_SEED") ? std::atoi(std::getenv("BOW_SEED")) : 12345)/' \
        -e '/startup.finishStep(change, dt);/c\        {\n            if (startup.fraction == 0. \&\& change <= 0.4 * dt)\n                std::cerr << std::setprecision(16) << "start " << t << " rate " << change / dt << std::endl;\n            startup.finishStep(change, dt);\n        }' \
        -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/c\            report((step + 1) * dt, trace);\n            if (!test \&\& step + 1 == 64*n \&\& steps>step+1) dump(prefix+"_16");\n            if (!test \&\& step + 1 == 128*n \&\& steps>step+1) dump(prefix+"_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const \&prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option=--oblique-viscosity
    if test "$method" = acoustic; then option=--acoustic-viscosity; fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = acoustic; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/acoustic_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" "$option" > "$p.log"
    done
done
./bow 11 .25 0 smooth/acoustic_uniform 4 wave "$option" > smooth/acoustic_uniform.log
for seed in 12346 12347 12348; do
    BOW_SEED="$seed" ./bow 49 16 1e-6 "data/acoustic_49_$seed" 4 "$option"
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --acoustic --work . --no-plot
~~~
