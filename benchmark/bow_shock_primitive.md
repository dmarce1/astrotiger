# Limiting P1 slopes in primitive variables on the Mach 20 sphere

With one rule on all four MrCharlie meshes, the late density
reflection error fell to a few parts in 10¹⁴ or less. Changing the
slope variables resolved the late 25³ regression and the early
49³ regression for seed 12346. It also beat fixed damping on 61³.
**One early peak got worse.** On 49³ seed 12345, the peak at the
start of the comparison window doubled relative to the previous
adaptive run.

The [follow-up study](bow_shock_bounds.md) tests separate slope bounds
for density, velocity and pressure. It uses this method as the default.

![Time histories of relative mirror RMS on a log scale for the four meshes](results/bow_shock_primitive.png)

## Symmetry

Each entry is the maximum relative density mirror RMS for seed 12345.
The metric compares both transverse reflections in the nose cone
within 15° and r ≤ 1.35 R. The [old](results/bow_shock_adaptive.csv)
and [new](results/bow_shock_primitive.csv) values both use
pressure-residual damping. The only solver change is the slope basis.
Peaks use every step. The [plot data](results/bow_shock_primitive_history.csv)
retain both peaks, quarter-time samples and the step nearest t = 8.65
on 61³.

| Mesh | Conserved, 7 < t ≤ 16 | Primitive, 7 < t ≤ 16 | Conserved, 16 < t ≤ 32 | Primitive, 16 < t ≤ 32 |
|---|---:|---:|---:|---:|
| 25³ | 8.031e−10 | 1.422e−11 | 1.817e−10 | 6.144e−15 |
| 37³ | 5.683e−10 | 1.116e−11 | 2.101e−10 | 1.084e−14 |
| 49³ | 1.026e−11 | 2.121e−11 | 8.565e−11 | 3.143e−14 |
| 61³ | 1.772e−9 | 5.919e−11 | 1.222e−10 | 3.295e−14 |

- On 25³ the previous late peak exceeded the guard by 8.4%.
  The new value is below both the guard (1.677e−10) and fixed
  damping (1.549e−10).
- On 49³ the secondary growth also disappeared over 32 < t ≤ 40.
  The peak fell from 2.270e−10 to 3.111e−14. This is the longest run.
- On 61³ the old fixed-damping late peak was 9.086e−11.
  The new peak came at t = 17.820 and was about 2,760 times smaller.
  At t = 8.65164 the RMS fell from 1.493e−9 to 5.868e−12. At t = 26.25
  it fell from 4.890e−13 to 1.541e−14.

### Seed sensitivity

For seed 12346 the peaks on 25³, 37³ and 61³ fell from
3.568e−10, 9.060e−10 and 1.376e−9 to 7.122e−12, 1.257e−11
and 6.382e−11. The comparison for 49³ includes two more seeds.
All entries below use 7 < t ≤ 16.

| Seed | Guard peak | Conserved peak | Primitive peak | Conserved median | Primitive median |
|---|---:|---:|---:|---:|---:|
| 12345 | 2.097e−11 | 1.026e−11 | 2.121e−11 | 2.109e−12 | 5.053e−13 |
| 12346 | 7.284e−11 | 7.645e−11 | 5.874e−11 | 8.558e−12 | 1.059e−12 |
| 12347 | 2.599e−11 | 2.060e−11 | 1.005e−11 | 3.089e−12 | 1.331e−13 |
| 12348 | 2.578e−11 | 2.353e−11 | 1.106e−11 | 3.034e−12 | 3.797e−13 |

The worst peak over these four seeds fell by 23% relative to
conserved minmod with adaptive damping. The new primary peak came
at t = 7.107, 1.1% above the guard and 107% above the previous
adaptive result. The median for that seed fell by 76%.
See the [new repeats](results/bow_shock_primitive_seeds.csv),
[old repeat](results/bow_shock_adaptive_seed.csv) and
[additional controls](results/bow_shock_adaptive_49.csv).

## Accuracy and convergence

At t = 32 the first-cell pressure was closer to the normal-shock
stagnation estimate on every mesh. The log–log slope of the deficit
against N changed slightly from −0.894 to −0.886. This is a proxy
measured at a moving sample point. It does not establish an order
of accuracy at the wall.

| Mesh | Old deficit | New deficit | New standoff / R | Old width, cells | New width, cells | New angular roughness |
|---|---:|---:|---:|---:|---:|---:|
| 25³ | 10.364% | 9.846% | 0.207280 | 1.554 | 1.565 | 1.353e−3 |
| 37³ | 7.568% | 7.101% | 0.204026 | 1.473 | 1.585 | 7.141e−4 |
| 49³ | 5.868% | 5.513% | 0.202843 | 1.492 | 1.471 | 4.381e−4 |
| 61³ | 4.639% | 4.455% | 0.202334 | 1.468 | 1.442 | 2.785e−4 |

The largest shock broadening was 0.112 cell on 37³. Physical widths
decreased from 0.07825 R to 0.02955 R. The largest standoff shift
was 0.000574 R on 37³. The range of standoff over t = 28–32 on 25³
fell from 5.38e−5 R to 5.73e−12 R. On 49³ it fell from 7.26e−6 R
to 1.29e−8 R.

Symmetric structure can remain even at tiny reflection error. The
[angular second-difference metric](bow_shock_dg.md#results-at-16-flow-times)
rose by 9.5%, 3.6% and 0.15% on 25³, 37³ and 49³ and fell 4.2% on
61³. It includes smooth curvature. The 25³ axial density excess at
the sample nearest 1.12 R rose from 0.209% to 0.232%.

[Relative volume-weighted 3D L¹ differences](results/bow_shock_primitive_l1.csv)
fell at every refinement and were below the
[corresponding control differences](results/bow_shock_adaptive_l1.csv)
at both t = 16 and t = 32. These comparisons use the [common spherical
partition](bow_shock_meshes.md#reading-the-convergence-measures) and
normalize by the finer field. There is no exact 3D solution here.
The table shows t = 32.

| Mesh pair | Old density | New density | Old pressure | New pressure |
|---|---:|---:|---:|---:|
| 25³ → 37³ | 2.5844% | 2.4526% | 10.6762% | 10.1758% |
| 37³ → 49³ | 1.6408% | 1.5974% | 6.8647% | 6.7344% |
| 49³ → 61³ | 1.2812% | 1.2530% | 5.4067% | 5.2883% |

The [smooth entropy wave](results/bow_shock_primitive_waves.csv) gave
density L¹ orders of 1.56, 1.65 and 1.74 with minmod, and 2.05, 2.04
and 2.03 without it. Limited L¹ errors changed by less than 1.1e−14
in relative terms. The uniform L∞ error was 4.55e−15. None of these
wave tests needed corner rescaling.

Across the ten seeded runs, the minimum stage-mean thermal fraction
exceeded 0.0044798. Absolute relative budget residuals including
boundary fluxes stayed below 7.04e−14 for mass and 9.20e−14 for
energy. All nine primary snapshots had positive density, thermal
pressure and tracer. We independently reconstructed the reported nose
pressure, standoff and mirror RMS from those means.

## How the limiter works

The change is confined to the [P1 sphere driver](bow_shock_dg.cpp).
It uses [EulerState::PrimitiveJumps](../include/euler_state.hpp) on
the three modal slopes and the two one-sided differences of conserved
means in each direction. Freeze the velocity $\mathbf v$ at the cell
mean. For each increment, compute

$$
\mathbf j = \delta\mathbf m - \mathbf v\,\delta\rho,\qquad
q = \delta E - \mathbf v\cdot\mathbf j
    - \tfrac12 |\mathbf v|^2\delta\rho .
$$

Here $\mathbf j = \rho\,\delta\mathbf v$ and $q$ is the linearized
thermal energy increment. Limit the three components of $\mathbf j$,
$q$, density and the entropy tracer independently. For each component
use minmod of the half-cell slope and half of each one-sided jump.
Transform the result back to a conserved slope. The mean stays fixed.
For an advected contact, a density slope can then carry momentum and
kinetic energy with no pressure slope. The corner check remains
necessary because the transformation is linearized.

[Kuzmin, Eqs. 71–72](https://www.mathematik.tu-dortmund.de/lsiii/cms/papers/Kuzmin2013.pdf#page=21)
derives compatible velocity and energy gradients for Euler limiting.
[Schaal et al., §3](https://arxiv.org/abs/1506.06140) describe DG minmod
bounds and a separate positivity limiter. We found no published result
for this exact combination with [pressure-residual damping](bow_shock_adaptive.md#what-changes-in-the-limiter).
The 36-step bisection at each failing corner, reconstruction margin,
damping formula, HLLC detector, timestep and boundary conditions are
unchanged. The limiter uses the existing stencil and adds no per-grid
storage. It does more arithmetic per limited direction. These concurrent
runs do not measure throughput.

## Run conditions and checks

- Mach 20, γ = 5/3, SSPRK2, Δt = 1/(4N), MT19937 density perturbations
  bounded by 10⁻⁶. The two solvers start from the same state on each
  mesh and seed. As before, refinement changes both Δt and the spatial
  pattern of the noise. The primary run uses seed 12345 and the repeat
  uses 12346. Two more seeds test 49³. Only 12345 continues past t = 16.
- The runs used 12 OpenMP threads each on MrCharlie. The primary and
  repeat runs used a scratch driver with the primitive fraction set
  to one and the quadratic pressure response unchanged. The clean
  driver and the old driver each reproduced their respective 25³ means
  byte for byte through t = 32. On 37³, 49³ and 61³ we checked both
  against the original traces through t = 0.25. Standoff, nose pressure,
  mirror RMS, minimum thermal fraction and rescaling counts matched.
- The adaptive controls reuse the [archived runs](bow_shock_adaptive.md)
  with headers from `87f6fe9`. The added primitive jump helper is the
  only change to `euler_state.hpp` through `1b83836`. No production
  hydrodynamics or stellar-gravity operators were changed.
- On Sagan a single-thread 25³ run checked all eight corners after
  each of 1,113,180 rescalings. There were no failures. The final file
  matched MrCharlie byte for byte. The [historical flux comparisons](bow_shock.py)
  now pin the original 16-bisection driver at `85827f0`. All five
  header versions passed corner, small sphere and limited-wave checks.
  The new driver passed the checks under ASan and UBSan at `f64d636`
  with leak detection off, including a moving contact with minmod enabled.
  A 25³ replay against those headers also matched the original Sagan
  field and quarter-time trace exactly.

## What the other trials ruled out

- Keeping conserved minmod and tapering the extra damping with
  θ(1−θ)³ instead of θ(1−θ) reduced the 25³ late peak to
  1.675e−10. The 61³ early peak returned to 1.098e−8 near t = 8.66.
  Replacing the pressure weight $w$ by
  $w + 1.5(1-w)/(1+64z^2)$ gave 7.814e−11 late on 25³ but 6.857e−10 early on 37³, above the guard.
  These were screening runs, excluded from the comparison tables.
- On 49³ we ran seed 12345 through t = 9 with primitive minmod.
  The early peaks were 2.1216e−11 with the guard alone, 2.1208e−11
  with fixed damping and 2.1211e−11 with the adaptive rule. All three
  peaked at the same step. This limits the scope for correcting this
  particular transient by changing the corner weight alone.
- Relaxing the minmod bound on the one-sided jumps from 1/2 to 9/16
  narrowed the 37³ shock to 1.484 cells at t = 16 in a Sagan screen.
  The 25³ and 37³ early peaks rose to 2.288e−11 and 2.199e−11.
  On 49³ it already reached 2.351e−11 by t = 9. Computing exact
  differences of neighboring velocity and thermal energy in place of
  the linearized jumps also increased the 25³ pressure deficit to
  10.525% at t = 16. We retained the linearized jumps and 1/2 bound.

## Reproducing the comparison

Run from the repository root in Bash with GCC 13, GNU sed, OpenMP and
Python 3. The scratch copies log each step, keep intermediate means,
print the wave errors at higher precision and set the requested seed.
The control driver comes from `5c18aa0`. Both use the headers at
`1b83836`. The original [adaptive study](bow_shock_adaptive.md)
provides the remaining controls. To redraw the plot from the archived
tables, run `python3 benchmark/bow_shock_primitive.py benchmark/results`
with Matplotlib installed.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 5c18aa0:benchmark/bow_shock_dg.cpp > "$work/adaptive.cpp"
git show 70473cb:benchmark/bow_shock_dg.cpp > "$work/primitive.cpp"
cd "$work"
export OMP_NUM_THREADS=12 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in adaptive primitive; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = primitive; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/primitive_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" > "$p.log"
    done
done
./bow 11 .25 0 smooth/primitive_uniform 4 wave > smooth/primitive_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    for n in 25 37 49 61; do
        if test "$seed" = 12346 || test "$n" = 49; then
            ./repeat "$n" 16 1e-6 "data/primitive_${n}_$seed" 4
        fi
    done
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --work . --no-plot
~~~
