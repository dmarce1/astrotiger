# Focusing angular dissipation on the Mach 20 sphere

**Partial recovery on MrCharlie.** Combining a taper on the
pressure projection with damping of angular slopes lowered the
early 49³ mirror peak on all four seeds by 4.9–14.5% relative to
the [projected method](bow_shock_projected.md). None reached
the [selective](bow_shock_selective.md) target. The pressure
differences improved on all three grid pairs, but recovered only
1–7% of the gap at t = 32.

The 37³ standoff range fell 44% over t = 28–32. The 61³ axial
density excess rose from 0.023290% to 0.023296%, just above
the target. This preserves almost all of the previous reduction
from 0.054326%.

Use `--focused-viscosity` in the [standalone driver](bow_shock_dg.cpp)
to reproduce the experiment. Selective still gives the lowest early
49³ peaks and pressure differences of these three treatments.
The driver default and the application are unchanged.

![Focused, projected and selective methods relative to the four sets of targets](results/bow_shock_focused.png)

## Comparisons

The [selective study](bow_shock_selective.md) sets seven targets.
We compare the **peak** relative density mirror RMS on 49³ for
each of four seeds and the relative pressure L¹ difference for
each of three adjacent grid pairs at t = 32. We also check the
pressure differences at t = 16. The mirror norm uses both angular
reflections within 15° of the axis out to 1.35 R. We sample every
step in the original interval 7 < t ≤ 16, including the first
step after t = 7. The starts are paired across all treatments.

The [projected study](bow_shock_projected.md) sets the other
two targets on seed 12345. At t = 32 the axial density at the
cell nearest 1.12 R on 61³ exceeded its four angular neighbors'
mean by 0.023290%. On 37³ the range of the axial half-pressure
crossing from t = 28 through 32, including both endpoints, was
3.641e−12 R. Physical curvature contributes to the first measure.
The second measures settling and can be sensitive to the choice
of time interval. Neither quantity by itself measures error
against an exact solution.

We use **selective / projected / focused** for triples below.
Smaller values are favorable for these nine comparisons.

## Early symmetry on 49³

The [primary run](results/bow_shock_focused.csv) used seed 12345.
The [three repeats](results/bow_shock_focused_seeds.csv) used seeds
12346 through 12348. Positive changes mean larger errors.

| Seed | Selective | Projected | Focused | vs. projected | vs. selective |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 12345 | 3.456e−12 | 1.274e−11 | 1.089e−11 | -14.51% | +215.07% |
| 12346 | 1.339e−11 | 4.015e−11 | 3.684e−11 | -8.24% | +175.23% |
| 12347 | 2.844e−12 | 2.377e−11 | 2.124e−11 | -10.64% | +647.07% |
| 12348 | 3.244e−12 | 8.966e−12 | 8.523e−12 | -4.94% | +162.69% |

The largest relative improvement was on seed 12345. The largest
remaining gap was on seed 12347 at 7.47 times the target. All
four maxima occurred between t = 7.005 and 7.148. Even if the
first flow time is excluded, every focused peak over 8 < t ≤ 16
exceeds its selective counterpart. For example, seed 12347
reached 9.78e−12 in that shorter window versus 2.75e−12 for
selective.

## Agreement between grids

The [relative L¹ differences](results/bow_shock_focused_l1.csv)
use the common partition of the two grids weighted by volume and
normalized by the finer grid's integral. We recover pressure from
the conserved cell means. There is no exact sphere flow for these
comparisons. Grid ratios vary, and the time step and spatial
perturbation pattern also change with resolution.

| t | Grids | Density L¹ (%) | Pressure L¹ (%) | Pressure vs. projected |
| :--- | ---: | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.3713 / 2.4030 / 2.4027 | 10.0452 / 10.1238 / 10.1186 | -0.05% |
| 16 | 37³ → 49³ | 1.5821 / 1.5918 / 1.5924 | 6.7597 / 6.7841 / 6.7830 | -0.02% |
| 16 | 49³ → 61³ | 1.2238 / 1.2423 / 1.2425 | 5.1884 / 5.2490 / 5.2484 | -0.01% |
| 32 | 25³ → 37³ | 2.3714 / 2.4027 / 2.4024 | 10.0457 / 10.1235 / 10.1183 | -0.05% |
| 32 | 37³ → 49³ | 1.5820 / 1.5918 / 1.5924 | 6.7592 / 6.7837 / 6.7825 | -0.02% |
| 32 | 49³ → 61³ | 1.2239 / 1.2423 / 1.2426 | 5.1891 / 5.2495 / 5.2489 | -0.01% |

Density and pressure differences decreased with refinement at
both times. At t = 32, the pressure improvement measured as
(projected − focused) / (projected − selective) was 6.70%,
4.57% and 1.04%, from coarsest to finest. On the finest pair
the improvement was just 0.00063 percentage points. The density
difference fell on the coarsest pair and rose on the other two.
These differences do not establish a formal order for the shock.

In the [polar breakdown](bow_shock_projected.md#where-pressure-agreement-changed)
of the 49³ to 61³ pressure difference, the 45°–60° band contributed
1.98110 percentage points with projection and 1.98049 with the
focused treatment at t = 32. The 30°–45° contribution barely
changed, from 1.97846 to 1.97850. The taper leaves most of that
band untouched. Its excess over selective (1.94091) remains a
major part of the pressure gap.

The [smooth entropy wave](results/bow_shock_focused_waves.csv)
gave the same density L¹ and maximum errors as projected at
the reported precision. Limited L¹ orders were 1.61, 1.74 and
1.84. Unlimited orders were 2.05, 2.04 and 2.03. No wave needed
corner rescaling. The 11³ uniform-flow maximum error was 4.55e−15.

## Shape and settling

The [standoff history](results/bow_shock_focused_standoff.csv)
includes signed drifts and ranges in successive four-time-unit
windows. We report the final window through t = 32 on every mesh.

| Mesh | Axial excess (%) | Standoff range / R | Focused standoff / R |
| :--- | ---: | ---: | ---: |
| 25³ | 0.061095 / 0.004963 / 0.006572 | 1.779e−9 / 6.314e−10 / 9.4e−10 | 0.205789 |
| 37³ | 0.056024 / 0.024887 / 0.024527 | 3.097e−11 / 3.641e−12 / 2.043e−12 | 0.203349 |
| 49³ | 0.057929 / 0.033429 / 0.033452 | 4.529e−9 / 5.686e−9 / 5.743e−9 | 0.202267 |
| 61³ | 0.054326 / 0.023290 / 0.023296 | 1.373e−10 / 3.331e−11 / 4.154e−11 | 0.201841 |

The 37³ range fell to 2.043e−12 R, with a signed drift of
+1.993e−12 R. In the preceding interval, t = 24–28, it rose
from 1.849e−10 to 2.281e−10 R. The improvement therefore depends
on the window. On the three other meshes the final range increased.

The 61³ axial excess increased by 0.00000594 percentage points
(0.0255% relative to projected). This misses a literal
no-increase criterion. The excess remains 57% below selective.
On 25³ both the axial excess and standoff range regressed
relative to projected.

The width uses the 10–90% pressure rise. The roughness includes
smooth curvature as well as any unresolved angular oscillation.
See the [sphere diagnostics](bow_shock_dg.md#results-at-16-flow-times).

| Mesh | Width (cells) | Roughness × 1000 | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: |
| 25³ | 1.4653 / 1.4741 / 1.4745 | 0.9383 / 1.0177 / 1.0210 | 9.119 / 9.440 / 9.450 |
| 37³ | 1.4257 / 1.4560 / 1.4559 | 0.5928 / 0.5930 / 0.5922 | 6.310 / 6.729 / 6.727 |
| 49³ | 1.3549 / 1.3592 / 1.3591 | 0.3945 / 0.3931 / 0.3929 | 4.793 / 5.189 / 5.189 |
| 61³ | 1.4197 / 1.4365 / 1.4365 | 0.2797 / 0.2597 / 0.2595 | 3.754 / 4.192 / 4.192 |

Widths changed by less than 0.001 cells from projected.
All four remain wider than selective. On 25³ roughness and
the pressure deficit both rose slightly.

## Other reflection peaks

The seed 12345 windows are 7 < t ≤ 16, 16 < t ≤ 32 and 32 < t ≤ 40.
The [sampled histories](results/bow_shock_focused_history.csv) include
quarter times and both the projected and focused peak steps.

| Mesh | Through t | Selective | Projected | Focused |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 2.909e−12 | 4.335e−12 | 4.796e−12 |
| 25³ | 32 | 7.774e−16 | 4.045e−15 | 5.807e−15 |
| 37³ | 16 | 1.619e−12 | 5.654e−12 | 5.402e−12 |
| 37³ | 32 | 1.381e−15 | 4.129e−15 | 5.122e−15 |
| 49³ | 16 | 3.456e−12 | 1.274e−11 | 1.089e−11 |
| 49³ | 32 | 3.017e−15 | 1.105e−14 | 1.036e−14 |
| 49³ | 40 | 1.137e−15 | 8.858e−15 | 8.964e−15 |
| 61³ | 16 | 1.286e−11 | 3.122e−11 | 3.082e−11 |
| 61³ | 32 | 3.923e−15 | 1.15e−14 | 1.169e−14 |

The early peak on 25³ rose by 11% from projected. The larger
meshes improved in that interval. All later peaks were below
1.2e−14, with small changes in both directions. On 61³ the
mirror RMS was 3.242e−12 at t = 8.65164 and 5.344e−15 at
t = 26.25. The earlier late spike did not return.

## How the angular flux changes

The [pressure breakdown by angle](bow_shock_projected.md#where-pressure-agreement-changed)
put 83% of the finest pair's added pressure difference between
30° and 60° from the axis. The settling measurements are both
on the axis. This suggested retaining the acoustic projection at
the nose and gradually returning to the selective flux on the flanks.

[Simon and Mandal](https://arxiv.org/abs/1803.04954) control HLLC
antidiffusion using a multidimensional pressure sensor.
[Nishikawa and Kitamura](https://www.sciencedirect.com/science/article/pii/S0021999107004822)
use flow directions to orient dissipation. Here the alignment comes
from the body-fitted geometry. We found no published equivalent of
this particular taper on the projected mass flux.

For an interior angular face, let $n$ be the smaller of the two
neighboring column normals' axial components. On the forebody this
chooses the column farther from the axis. Set $s=1-n^2$ and use

$$
g(s)=\operatorname{clamp}(3-4 s,0,1),
\qquad
\lambda=\frac{D}{3/4}g(s).
$$

The extra mass flux with jumps taken left minus right is

$$
J=\frac S2\left(C\Delta\rho-
 \lambda [C-(\gamma-1)D]\frac{\Delta p}{\bar c^2}\right).
$$

All other terms follow the
[projected correction](bow_shock_projected.md#what-changes-on-angular-faces).
Here $D$ and $C$ are the face strengths for diffusion of the full
state and additional mass diffusion. We use the same signal speed
$S$ and $\bar c^2=\gamma(p_L+p_R)/(\rho_L+\rho_R)$.
The scalar $g$ is invariant under exchange of the columns. It
changes only the pressure response in $J$. At equal pressure the
three methods give identical extra fluxes for the same inputs.

Coupling $J$ to the two cell-mean velocities as before retains the
[thermal energy identity](bow_shock_selective.md#angular-mass-diffusion).
The taper reuses the existing nose weight. It needs no new field or
communication. HLLC, radial diffusion, the minmod bounds and
the positivity guard are unchanged. There is no positivity or
entropy stability proof for this experiment.

## Selecting the taper

We ranked 28 variants by the 37³ standoff range in the
[unperturbed reduced sector](bow_shock_projected.md#screening).
This approximation enforces symmetry and moves the outer boundary
inward. It can screen settling cheaply but cannot measure reflection
error. Only the full perturbed simulations enter the comparisons
above. The taper selection used no perturbed seeds.

For the angular screens we used $g(s)=\max(0,\min(1,a-bs))$.
Only the first taper below met the earlier projected range of
3.6403e−12 R in the reduced sector. It reuses the existing
velocity limiter's nose weight.

| $a$ | $b$ | Fade interval | Range over t = 28–32 / R |
| ---: | ---: | ---: | ---: |
| 3 | 4 | 45°–60° | 3.6170e−12 |
| 2 | 4 | 30°–45° | 1.3476e−11 |
| 3 | 8 | 30°–37.76° | 1.5654e−11 |
| 3 | 12 | 24.09°–30° | 1.1121e−11 |
| 2 | 8 | 20.70°–30° | 3.5182e−11 |

The best range in the other 23 trials was 9.098e−12 R. These
trials included powers of the angular viscosity, alignment
weights, caps on the pressure correction and smoothing the
pressure jump. For example, following the use of
[higher differences in artificial dissipation](https://ntrs.nasa.gov/api/citations/19950015033/downloads/19950015033.pdf#page=100),
we added a fraction of the second difference of neighboring
cell-mean pressure jumps to the reconstructed jump in the
projection. Using a coefficient of 1/32 gave 9.098e−12 R.
With 1/4 the range rose to 2.430e−10 R. We omitted that
difference where a neighboring interior face was unavailable.

## The pressure transient

We also tested a second change to the [P1 limiter](bow_shock_adaptive.md).
[Peng, Sun and Wu](https://arxiv.org/abs/2310.04807) damp higher modes
between Runge–Kutta stages. [Guermond, Pasquetti and Popov](https://math.umd.edu/~tadmor/references/files/Guermond%20et%20al%20entropy%20viscosity%20JCP2011.pdf#page=5)
use a normalized entropy residual to set the viscosity. We used
the existing pressure change estimate in the corner guard. We found
no direct precedent for combining it with the angular coefficient
of this sphere benchmark.

Write $U$ for the updated cell mean, $v$ for its velocity, $e$ for
its internal energy per volume and $R$ for the mean rate entering
the stage. Define

$$
z=32\Delta t \frac{R_E-v\cdot R_m+\tfrac12 |v|^2 R_\rho}{e},
\qquad
A=1-D_i\frac{z^2}{1+z^2}.
$$

The numerator is the internal energy derivative evaluated at $U$
in the direction $R$. This is a local pressure change estimate.
It need not vanish at each intermediate stage of a stationary
full step. For the angular diffusion coefficient $0\le D_i\le 3/4$
of the cell's own column, $1/4\le A\le 1$. The existing guard sets
the factor 32. The filter leaves angular slopes unchanged when the pressure rate
is zero or the column is uncompressed.

After primitive minmod we multiply both angular P1 slopes in
conserved variables by $A$. We leave the mean and the radial
slope alone. The usual eight-corner guard acts last. We apply
this filter only in the limited runs.

On the reduced 37³ grid, using $A$ on all three slopes raised
the final standoff range to 8.15e−6 R. Using it on the two
angular slopes alone gave 2.043e−12 R. Keeping the radial
reconstruction unchanged mattered for settling.

On the full 49³ grid, the angular taper alone gave a peak of
2.3785e−11 on seed 12347 in 7 < t ≤ 16. The projected control
gave 2.3773e−11. We used that seed for the next screen because
it had the largest relative regression in the projected study.
The extra angular slope damping reduced the peak through t = 8
to 2.1244e−11. We therefore took both changes into the full
study, including a rerun of this initial condition
through t = 16. The first 1,569 mirror values matched exactly.
Only that full rerun enters the tables.

## Full runs on MrCharlie

We used the standalone body-fitted P1 Mach 20 sphere, $\gamma=5/3$,
SSPRK2 and $\Delta t=1/(4N)$. The primary seed 12345 ran to
t = 32 on 25³, 37³ and 61³, and t = 40 on 49³. For the additional
49³ seeds 12346–12348 we stopped at t = 16. The perturbation
amplitude was $10^{-6}$ throughout. All columns evolved independently.
None of the four seeds is a holdout.

We compared with the archived selective (`a3420fc`) and projected
(`8925089`) results. All three studies used headers at `1b83836`,
GCC 13.3, OpenMP, native optimization and disabled floating-point
contraction. We instrumented the focused driver to take a seed,
sample every step, save intermediate fields and increase the output
precision for the smooth tests. These are numerical comparisons
on a shared system. We did not measure speed.

We also built the standalone driver on MrCharlie against the
headers at `e71b3ae`. The corner tests include
the pressure subtraction at half focus and angular slope scaling
at zero and half sensor response in both orientations. All eight
corners passed after every one of the 1,328,748 rescalings in a
25³ replay through t = 32. The lowest thermal fraction among those
corners was just above 0.001. Final cell means matched byte for
byte. Standoff, mirror RMS, nose pressure, slope RMS, minimum
thermal fraction and the rescaling counts agreed at all 129
quarter times. For the larger meshes we compared these diagnostics
at t = 0 and 0.25.

Each of the six earlier options reproduced its short 25³ control.
AddressSanitizer and UndefinedBehaviorSanitizer with leak checks
disabled passed the corner checks and 21 short 11³ runs covering
all seven options on the sphere, limited entropy wave and
uniform flow.

The focused driver SHA-256 is
`e79cdc16af77e308f788a7e29d86135bf41e5ff5456864d11cb0fb68330d1099`.

A final build against `3f2a305` passed the corner checks and
matched the same short diagnostics on all four grids. Across
the seven histories the maximum absolute relative residuals
including boundary fluxes were 9.87e−14 for mass and 7.71e−14
for energy. The smallest cell-mean thermal fraction was 0.004479.
All primary snapshots had positive density and pressure. The
analysis reproduced all six CSV tables and the plot byte for byte.

## Reproduction

Run the following in Bash at the repository root with GCC 13,
GNU sed and Python 3.10 or later. The script creates an isolated
temporary directory and generates the raw projected and focused
runs needed for the new tables. The selective targets come from
the [archived selective runs](bow_shock_selective.md). To plot all
three treatments directly from the checked-in tables, install
Matplotlib and run
`python3 benchmark/bow_shock_primitive.py benchmark/results --focused`.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 8925089:benchmark/bow_shock_dg.cpp > "$work/projected.cpp"
git show 15beed3:benchmark/bow_shock_dg.cpp > "$work/focused.cpp"
cd "$work"
export OMP_NUM_THREADS=6 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in projected focused; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option=--projected-viscosity
    if test "$method" = focused; then option=--focused-viscosity; fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = focused; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/focused_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" "$option" > "$p.log"
    done
done
./bow 11 .25 0 smooth/focused_uniform 4 wave "$option" > smooth/focused_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    ./repeat 49 16 1e-6 "data/focused_49_$seed" 4 "$option"
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --focused --work . --no-plot
~~~
