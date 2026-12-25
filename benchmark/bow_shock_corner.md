# Removing the late 61³ bow-shock spikes

At t = 26.25 the relative density mirror RMS fell **2,860×** on MrCharlie.
The change removed the entire burst in the [step history](results/bow_shock_corner_61.csv)
around that time. Over the second half of the run the worst step improved
19.4×. The broader early transient near t = 8.65 grew by 51%.

| Mirror RMS in runs started at t = 0 | Original | Guarded |
|---|---:|---:|
| Peak over 7 < t ≤ 16 | 7.241e−9 | 1.096e−8 |
| Peak over 16 < t ≤ 32 | 2.581e−9 | 1.331e−10 |
| Peak over 26 ≤ t ≤ 26.5 | 1.826e−9 | 3.925e−13 |
| At t = 26.25 | 9.659e−10 | 3.378e−13 |
| At t = 32 | 2.983e−12 | 3.81e−13 |

The metric uses both transverse reflections of cell-mean density inside
a 15° cone through r = 1.35 R. These peaks include every completed step.
The plot and table cover one mesh, seed and timestep.

![Density mirror RMS throughout the calculation and near the reported spike](results/bow_shock_corner_61.png)

The [follow-up study](bow_shock_damping.md) addresses the earlier rise
near t = 8.65 with a further slope contraction. The guarded results here
use the driver at `a0f73ac`.

## How the spike starts

The [original report](moving_quirk.md#61³-mach-20-bow-shock) sampled the
flow every quarter time unit. Sampling all 7,808 steps shows several
shorter bursts. In the reported interval, the first jump occurred at
step 6367 (t = 26.09426). The peak came 11 steps later at t = 26.13934.
An even larger spike at t = 17.96721 fell between the old samples.

We saved all four DG modes at t = 26 and replayed 122 steps. The last
stage of step 6366 assigned slope scales 0.9258575439453125 and
0.92584228515625 to two pairs of reflected cells. Their angular index
offsets from the axis were (±1, ±6) in one-based radial layer 11.
The difference was exactly one increment of the 16-step bisection grid.
The mirror RMS of the means was still 1.170e−12 at the end of that step.

Changing **only those four cells, only in that stage** reduced the
largest reflected mass-flux difference in the next stage from 1.178e−6
to 5.35e−11. The following density spike disappeared. All other calls
still used the old 16-step search.

| Replay from t = 26 | Step 6367 | At t = 26.25 | Peak through t = 26.5, including restart |
|---|---:|---:|---:|
| Original | 1.103e−9 | 9.659e−10 | 1.826e−9 |
| Four cells in one stage | 1.161e−12 | 9.855e−13 | 1.435e−12 |
| Guarded search throughout replay | 1.151e−12 | 9.712e−13 | 1.435e−12 |

The [face diagnostic](bow_shock_acoustic_transient.md#what-the-trace-covers)
compares both reflections on interior faces near the nose. Neither the
transverse flags nor the normal compression tests where the pressure blend
could engage disagreed across reflections in any of the 244 monitored
stages of the original replay. This is a local check. The four-cell
intervention isolates the role of slope quantization in this episode.

A second restart at t = 17 covered 305 steps through t = 18.25.
The peak fell from 2.581e−9 to 7.868e−11 with the guarded search.
Both unchanged restarts reproduced the uninterrupted mirror histories
at every step to within 1e−14 relative error.

## What changed

The P1 [sphere driver](bow_shock_dg.cpp) bounds the slopes by minmod and then
checks the eight corners. For a failing corner it searches the line
$U(θ) = \bar U + θ (U_c - \bar U)$ for the largest admissible fraction.
Density and tracer must be positive and the thermal fraction must exceed
0.001. The minimum over the independent corner bounds scales all three
slopes once. The mean stays fixed.

The old search returned multiples of 2⁻¹⁶. Nearly identical inputs on
opposite sides of one grid boundary could therefore differ by 1.526e−5
in slope scale. The new interval width is 2⁻³⁶, about 1.455e−11. For limited
cells only, we subtract one such increment from the admissible lower bound
and clamp at zero. This leaves room for rounding when the code evaluates the
scaled polynomial in a different order. The search still starts at [0, 1]
for each failing corner. The extra 20 iterations apply only to these corners
and require no extra mesh storage.

[Zhang and Shu](https://www.sciencedirect.com/science/article/pii/S0021999110004535)
describe mean-preserving scaling for Euler positivity.
[Liu et al.](https://ccam.xmu.edu.cn/teacher/jxqiu/paper/Pos_ADG_CNSNS_2014.pdf#page=11)
keep an interior margin on physical variables.
[Fleischmann et al.](https://doi.org/10.1016/j.compfluid.2019.04.004)
study symmetry loss from numerical operations. The one-increment margin
here is on the slope multiplier. It is an empirical safeguard for this
benchmark, with no general guarantee for arbitrarily ill-conditioned states.

## Checking the margin

From the same unguarded 40-bisection snapshot at t = 6, we repeated 61
steps on MrCharlie. For each rescaled polynomial we evaluated its eight
corners again. We counted a corner once if it failed the vectorized test or
if the recomputed thermal fraction was at or below the dual-energy switch.
Without a guard, 40 bisections gave 470 failures and 32 gave three. The
lowest thermal fraction with 40 was 0.00099999999999904, just below the
switch. These were rounding errors at a positive threshold.

Over all 15,616 RK stages the guarded run passed all eight reconstructed
corners on each of 34,710,922 rescaled cell updates. The lowest recorded
thermal fraction at those corners was 0.0010000000001478184. The minimum
cell-mean thermal fraction was 0.0044757. Maximum sampled relative
mass and energy budget errors were 3.83e−14 and 2.94e−14.

At t = 32 an independent check of all 226,981 means found positive density,
pressure and tracer. The shock standoff changed from 0.202556297 R to
0.202556302 R. Both pressure widths rounded to 1.46826 cells, the
axial density excess near 1.12 R to +0.0615%, and the nose pressure deficit
to 4.64%. A symmetric density spike could escape a mirror test, so the axial
comparison uses the four adjacent angular cells.

The reflected tracer regression still checks independence of corner order.
A second case perturbs the mean momentum by ±2⁻³² in two nearly reflected
polynomials, straddling an old bisection boundary. It checks that the means
are intact and that the momentum at the critical corner lies strictly
inside the thermal bound and within 2⁻³³ of it. Reducing the search back to
16 iterations failed this test. The 11³ constant-flow error and the smooth-wave errors
at 9³, 17³ and 33³ reproduced the old output to printed precision.

## Moving Quirk and rotating stars

These are regression checks on the same source revision. The modified
corner search belongs only to the body-fitted P1 driver. The shared
transverse pressure threshold remains √2, the normal pressure blend remains
1.98–2.02 and the paired stellar pressure ratio remains 2.

All ten [moving Quirk results](results/moving_quirk.csv) for the transverse
detector reproduced exactly at the archived precision on MrCharlie. Both
directions and all five CFL fractions from 0.30 to 0.50 were tested. At
0.40 the larger entropy probe was 4.723e−8 versus 8.186e−7 before the
transverse change. The adjacent-row entropy RMS remained 1.709e−4.

The [stellar checks](results/bow_shock_corner_stars.csv) use the FFTW driver
at `85827f0` with automatic equilibrium recovery and a free surface. Each
flux ran spin and tilt at 8³, 12³ and 16³ for one dynamical time, 12³ for
three times and 8³ for a full rotation. Across 25,240 Euler stages there
were no retries, fallbacks, heat shortfalls or changes to the wet-node count.
The largest absolute changes in density occurred in the full rotations.

| Internal flux | Axial 8³, full turn | Tilted 8³, full turn | Peak relative energy error, all equilibria | Peak relative angular momentum error |
|---|---:|---:|---:|---:|
| HLLC | 3.80e−14 | 2.89e−14 | 4.73e−15 | 8.43e−15 |
| LLF | 2.16e−14 | 2.55e−14 | 3.75e−15 | 9.54e−15 |

The minimum recorded thermal energy density in gas was 3.51e−12. Both
12³ radial velocity perturbations of amplitude 1e−9 produced a peak density
response of 1.68e−9. The separate recovery test also passed.

After integrating the options and boundary changes through `3ffca51`,
the corner test, the first half flow time of the 61³ case, all ten Quirk
controls, the recovery check and one dynamical time of tilted 8³ rotation
with each flux were checked again on MrCharlie. The long runs used the
earlier headers as described above.

## Reproduction

The runs used MrCharlie with GCC 13.3, OpenMP, P1 DG, SSPRK2, Mach 20,
Δt = 1/244 and MT19937 seed 12345. The initial fractional density noise
was uniform within ±10⁻⁶. The unmodified history matched all 129 archived
mirror samples and the final binary field byte for byte. The [independent
mesh comparison](bow_shock_transverse.md) matched through t = 16. Boundary
reduction order can affect the last digits of the balances.

The following commands reproduce the full histories from the repository
root. The small reporting edit asks for every step. The measured runs used
a separate, equivalent density-only trace between quarter-time reports.
Use the archived headers and sensor adapter for the original detector.

~~~sh
work=$(mktemp -d)
git archive 85827f0 include benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp |
    tar -xf - -C "$work"
git archive a0f73ac benchmark/bow_shock_sensor.hpp | tar -xf - -C "$work"
git show a0f73ac:benchmark/bow_shock_dg.cpp > "$work/guarded_driver.cpp"
export OMP_NUM_THREADS=12 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -fopenmp"
for v in original guarded; do
    file="$work/benchmark/bow_shock_dg.cpp"
    if test "$v" = guarded; then file="$work/guarded_driver.cpp"; fi
    sed '/if ((step + 1) % int(std::lround(0.25/d' "$file" > "$work/$v.cpp"
    g++-13 $flags -I"$work/include" -I"$work/benchmark" "$work/$v.cpp" -o "$work/$v"
    "$work/$v" --check-corners
    "$work/$v" 61 32 1e-6 "$work/$v" 4
done
~~~

For the [selective replay](results/bow_shock_corner_replay.csv), reuse
the earlier diagnostic patch in a scratch tree. The following changes
select the late checkpoint, four indicated cells and second RK stage.
They affect the replay binary alone.

~~~sh
git archive 85827f0 include benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp |
    tar -xf - -C "$work"
patch -d "$work" -p1 < benchmark/bow_shock_acoustic_transient.patch
(
    cd "$work"
    sed -i -e 's/step >= 4 \* 244 && step <= 9 \* 244/(step == 4148 || step == 6344)/' \
        -e 's/!last && t == 2024/last \&\& t == 6366/' \
        -e 's/abs(i - 31) == 3/abs(i - 31) == 1/' \
        -e 's/abs(j - 31) == 7/abs(j - 31) == 6/' \
        -e 's/fine ? 32 : digits/fine ? 36 : digits/' \
        -e '/^    if (theta < 1)$/i\    if (bits == 36 \&\& theta < 1) theta = std::max(0., theta - 0x1p-36);' \
        benchmark/bow_shock_dg.cpp
    g++-13 $flags -Iinclude benchmark/bow_shock_dg.cpp -o trace
    SAVE=1 ./trace 61 26.25 1e-6 base 4
    export TRACE=1 SNAP=base6344.snap
    ./trace 61 26.5 1e-6 old 4
    PINPOINT=1 ./trace 61 26.5 1e-6 once 4
    BITS=36 ./trace 61 26.5 1e-6 refined 4
)
~~~

Use `SNAP=base4148.snap` with stop time 18.25 for the earlier interval.
The Quirk and star controls follow the [moving shock instructions](moving_quirk.md#reproduction-on-mrcharlie)
and [stellar run matrix](nodal_hllc_blend.md#reproduction) at `85827f0`,
without applying a stellar patch. HPX used the local MPI-only build.
