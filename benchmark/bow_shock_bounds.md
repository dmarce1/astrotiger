# Field-specific slope bounds for the Mach 20 sphere

**Two of three targets were met on MrCharlie.** The 25³ roughness
and the 37³ shock width fell below their pre-regression values.
The primary 49³ early peak fell by 47% but remained 10.5% above
its target. Two of the four 49³ seeds improved.

The [follow-up study](bow_shock_directional.md) tests pressure-controlled
directional viscosity against these results on the same meshes and seeds.

The [standalone P1 benchmark](bow_shock_dg.cpp) keeps the uniform
primitive limiter as the default. Try the new bounds with
`./bow 49 40 1e-6 output 4 --field-bounds`. They reduce nose pressure
error on every grid, but some differences between adjacent meshes
increase. No application solver, flux, detector or gravity code changes.

## Targets

The targets come from [conserved minmod with adaptive damping](bow_shock_adaptive.md).
The default is [uniform primitive minmod](bow_shock_primitive.md).
All three metrics favor smaller values.

| Metric for seed 12345 | Older target | Default | Field bounds |
|---|---:|---:|---:|
| 25³ angular roughness at t = 32 | 0.001235 | 0.001353 | 0.001031 |
| 37³ shock width in cells at t = 32 | 1.473 | 1.585 | 1.461 |
| 49³ peak mirror RMS over 7 < t ≤ 16 | 1.026e−11 | 2.121e−11 | 1.134e−11 |

The [shape diagnostics](bow_shock_dg.md#results-at-16-flow-times)
measure two distinct effects. Angular roughness includes symmetric
curvature and striping behind the shock. Mirror RMS measures broken
reflection symmetry. On 25³ the axial density excess at the sample
nearest r = 1.12 R changed from +0.232% to −0.134%. The shock width
uses the outermost 10% and 90% crossings of the pressure jump.

![Every mesh shows the initial decay of density mirror RMS and its late values for the default and new bounds](results/bow_shock_bounds.png)

## Symmetry

Each pair below gives the default and then the field-specific
[peak relative density mirror RMS](results/bow_shock_bounds.csv).
Peaks include every completed step in the interval, with both
reflections in the 15° nose cone through 1.35 R. The [plot data](results/bow_shock_bounds_history.csv)
retain the quarter-time histories, both methods’ peaks and the step
nearest t = 8.65 on 61³.

| Mesh | Default, 7 < t ≤ 16 | Field, 7 < t ≤ 16 | Default, 16 < t ≤ 32 | Field, 16 < t ≤ 32 |
|---|---:|---:|---:|---:|
| 25³ | 1.422e−11 | 1.849e−11 | 6.144e−15 | 6.469e−14 |
| 37³ | 1.116e−11 | 1.437e−11 | 1.084e−14 | 1.478e−14 |
| 49³ | 2.121e−11 | 1.134e−11 | 3.143e−14 | 2.078e−14 |
| 61³ | 5.919e−11 | 6.329e−11 | 3.295e−14 | 5.902e−14 |

- On 25³ the late peak rose by a factor of 10.5 at t = 16.74.
  The median fell from 4.35e−15 to 2.08e−15.
- The early peaks rose by 30%, 29% and 7% on 25³, 37³ and 61³,
  respectively, relative to the default.
- On 49³ the peak over 32 < t ≤ 40 fell from 3.111e−14 to 2.721e−14.
  Only this mesh was followed beyond t = 32.
- On 61³ the values at t = 8.65164 and 26.25 were 1.025e−11 and 4.459e−14.
  Both exceed the default at those times. The late peak was
  still over 1,500 times smaller than with fixed damping.
  All four late peaks remained far below the older conserved
  results of 8.565e−11 to 2.101e−10.

### Initial perturbations

Each row compares 49³ maxima over 7 < t ≤ 16 from matched starts.

| Seed | Conserved | Default | Field bounds |
|---|---:|---:|---:|
| 12345 | 1.026e−11 | 2.121e−11 | 1.134e−11 |
| 12346 | 7.645e−11 | 5.874e−11 | 4.917e−11 |
| 12347 | 2.060e−11 | 1.005e−11 | 2.679e−11 |
| 12348 | 2.353e−11 | 1.106e−11 | 1.593e−11 |

The largest 49³ peak across the four seeds fell by 16% relative
to the default. On seed
12345 the new peak came on the first step after t = 7 and the
median fell from 5.053e−13 to 1.136e−13. On seed 12346 the peaks for
25³, 37³ and 61³ changed from 7.122e−12, 1.257e−11 and 6.382e−11
to 8.170e−12, 1.044e−11 and 4.653e−11, respectively.
See the [new repeats](results/bow_shock_bounds_seeds.csv),
[default repeats](results/bow_shock_primitive_seeds.csv),
[older repeat](results/bow_shock_adaptive_seed.csv) and
[older additional controls](results/bow_shock_adaptive_49.csv).

## Accuracy and convergence

The triples below give **conserved / default / field bounds** at
t = 32 for seed 12345. Standoff is for the field bounds alone.

| Mesh | Nose pressure deficit (%) | Shock width (cells) | Roughness × 1000 | Standoff / R |
|---|---:|---:|---:|---:|
| 25³ | 10.364 / 9.846 / 9.586 | 1.554 / 1.565 / 1.500 | 1.2350 / 1.3527 / 1.0312 | 0.207156 |
| 37³ | 7.568 / 7.101 / 6.801 | 1.473 / 1.585 / 1.461 | 0.6896 / 0.7141 / 0.7065 | 0.204150 |
| 49³ | 5.868 / 5.513 / 5.288 | 1.492 / 1.471 / 1.392 | 0.4374 / 0.4381 / 0.4435 | 0.202943 |
| 61³ | 4.639 / 4.455 / 4.229 | 1.468 / 1.442 / 1.423 | 0.2908 / 0.2785 / 0.2754 | 0.202413 |

The new bounds narrowed the shock on every mesh relative to
both controls. The physical width dropped from 0.07498 R to
0.02917 R under refinement. Roughness fell relative to the default
on every mesh except 49³, where it rose 1.23%. The first-cell
pressure deficit relative to the normal-shock stagnation estimate
fell on every mesh. Its log–log slope against N was −0.894, −0.886
and −0.912, respectively. The sample point moves toward the wall
as N increases, so these slopes only describe a trend in that proxy.

### Differences between meshes

[Relative volume-weighted 3D L¹ differences](results/bow_shock_bounds_l1.csv)
use a [common partition](bow_shock_meshes.md#reading-the-convergence-measures)
of the spherical sector and the finer field for normalization.
Both density and pressure differences decreased with refinement
at t = 16 and 32. There is no exact 3D solution for this comparison.
The table gives t = 32 in the same order as above.

| Mesh pair | Density (%) | Pressure (%) |
|---|---:|---:|
| 25³ → 37³ | 2.5844 / 2.4526 / 2.5301 | 10.6762 / 10.1758 / 10.1610 |
| 37³ → 49³ | 1.6408 / 1.5974 / 1.6780 | 6.8647 / 6.7344 / 6.8350 |
| 49³ → 61³ | 1.2812 / 1.2530 / 1.2951 | 5.4067 / 5.2883 / 5.3095 |

The field bounds lost part of the previous improvement. Density
differences grew by 3.2–5.0% relative to the default and exceeded
the conserved values on the two finer pairs. Pressure differences
remained below the conserved values but rose on the two finer
pairs relative to the default. These comparisons had the same
signs at t = 16. At fixed N the differences between default and
field bounds decreased from 0.791% to 0.504% for density and
from 1.796% to 0.932% for pressure as N increased.

### Smooth entropy wave

The [limited wave](results/bow_shock_bounds_waves.csv) had
6.7–12.5% smaller density L¹ errors than the
[default](results/bow_shock_primitive_waves.csv). Successive
orders increased from 1.56, 1.65 and 1.74 to 1.61, 1.74 and 1.84.
The maximum errors were 2.8–4.6% larger. Without minmod the
errors were identical, with L¹ orders 2.05, 2.04 and 2.03.
The uniform-state maximum error was 4.55e−15. No smooth test
required corner rescaling.

On the sphere, the fraction of cell stages needing rescaling
more than doubled. At t = 32 the cumulative fraction rose from
1.11% to 2.55% on 25³ and from 0.59% to 1.35% on 61³.

## What changed

The [P1 sphere driver](bow_shock_dg.cpp) accepts `--field-bounds`
after the usual arguments. The default remains uniform primitive
minmod. This option changes only the bounds on the modal slopes.
It uses no additional grid storage and adds no stencil points.

For each direction, decompose the slope and the two one-sided jumps
with the same [primitive Jacobian](bow_shock_primitive.md#how-the-limiter-works).
For a half-cell slope $s$ and one-sided mean jumps $l$ and $r$,
use $\operatorname{minmod}(s,\beta l,\beta r)$. Larger $\beta$
allows a steeper slope when all three signs agree. The uniform run
uses 1/2 everywhere. The new option uses the following coefficients.

| Primitive increment | Angular directions | Radial direction |
|---|---:|---:|
| Density | 9/16 | 9/16 |
| Each velocity component times the central density | 2/3 | 2/3 |
| Thermal energy, proportional to pressure | 1/2 | 1 |
| Entropy tracer | 1/2 | 1/2 |

These empirical bounds apply on every mesh and for every seed. The
strongest relaxation is in the radial pressure slope because that
direction resolves the detached shock near the nose. The tangent
directions keep the tighter pressure bound. Recompose in conserved
variables, then apply the existing corner test with its 36 bisections,
margin and pressure-residual damping. The means, HLLC detector,
numerical flux and time integrator are unchanged.

[Schaal et al., §3.1, Eq. 33](https://arxiv.org/abs/1506.06140)
use DG minmod bounds between half and all of a one-sided jump.
[Kuzmin, Eqs. 71–72](https://www.mathematik.tu-dortmund.de/lsiii/cms/papers/Kuzmin2013.pdf#page=21)
relates velocity and energy gradients to conserved increments.
We found no published prescription for this exact combination.
We selected these bounds on seed 12345. The repeated seeds test
sensitivity to that choice.

### Other trials

These screens used shorter windows than the main comparison.

- Relaxing pressure alone to 3/4 reduced 25³ roughness to 0.001046
  at t = 12 but gave a 1.644-cell shock on 37³ at t = 10.
  Increasing the velocity coefficient to 3/4 with the full pressure
  bound narrowed the 37³ shock to 1.399 cells. That raised 25³
  roughness to 0.001289, above the target. Density and tracer used
  1/2 in both screens.
- On 49³, allowing full radial and angular pressure jumps with a
  2/3 velocity bound and half density bound gave 1.467e−11 over
  7 < t ≤ 9. Using the stage pressure residual to flatten all slopes
  during transients instead raised it above 10⁻³. We rejected this
  variant. [Cholla, Appendix A](https://arxiv.org/pdf/1410.4194#page=28)
  uses compressive shock flattening with a different sensor.
- We also limited the two angular acoustic wave amplitudes separately,
  following the characteristic approach in
  [Schaal et al., §3.2](https://arxiv.org/abs/1506.06140). With density
  and velocity bounds of 2/3, the best of the three trials peaked at
  1.361e−11 over 7 < t ≤ 8. That was higher than the selected rule.
- We adapted the pressure ratio that
  [Simon and Mandal, Eqs. 49–50](https://arxiv.org/pdf/1803.04954#page=21)
  use to control flux antidiffusion. We tested it as a
  slope sensor. In each direction we used the center and its two
  neighbors to compute $w = 1-(p_{\min}/p_{\max})^3$ and interpolated
  each bound from 1/2 to its table value with weight $w$.
  At t = 12 the Sagan trials gave 0.001048 roughness on 25³
  and a 1.460-cell shock on 37³. The 49³ MrCharlie peaks over
  7 < t ≤ 8 were 1.236e−11 and 1.491e−11 for seeds 12345 and
  12347. Both exceeded the respective targets of 1.026e−11
  and 1.005e−11, the smaller prior peak for each seed.

## Run conditions and checks

- We ran the body-fitted Mach 20 sphere on MrCharlie with GCC 13
  and 12 OpenMP threads per run. The concurrent runs measure
  numerical behavior only. The gas has γ = 5/3. SSPRK2 uses
  Δt = 1/(4N). MT19937 supplies density noise bounded by 10⁻⁶.
  The initial mirror RMS matched between methods for each mesh
  and seed. The perturbation pattern changes under refinement.
- The four primary runs used seed 12345. We repeated all four
  meshes to t = 16 with seed 12346 and added seeds 12347 and
  12348 on 49³. The minimum recorded stage-mean thermal fraction
  was above 0.0044798. Relative mass and energy budget residuals,
  including boundary fluxes, stayed below 5.94e−14 and 8.98e−14.
  All nine primary snapshots had positive density, tracer and
  thermal pressure. Reconstructing the nose pressure, standoff
  and mirror RMS from the saved means reproduced the traces.
- The full runs used a scratch driver with runtime coefficients.
  The default results reuse the [previous runs](bow_shock_primitive.md)
  with the same headers. On MrCharlie we compared the fixed
  coefficients against the scratch driver through t = 0.25 on
  37³, 49³ and 61³ and through t = 32 on 25³. Standoff, nose
  pressure, mirror RMS, minimum thermal fraction and rescaling
  counts matched. The 25³ final fields matched byte for byte.
- An instrumented 25³ field-bounds run on Sagan checked all
  eight corners after each of 2,547,020 rescalings. None failed.
  The minimum corner thermal fraction was 0.001000000000136.
  Single-thread replays with the integrated headers at
  `0bd77d4` reproduced the respective 25³ fields and quarter-time
  traces byte for byte in both modes. ASan and UBSan checks
  with leak detection off passed for signed translating contacts,
  directional slope caps, corner rescaling, an 11³ sphere, a
  limited entropy wave and a uniform state.

## Reproducing the comparison

Run from the repository root in Bash with GCC 13, GNU sed, OpenMP and
Python 3. The scratch copies log each step, keep intermediate means,
print the wave errors at higher precision and set the requested seed.
The control driver comes from `70473cb`. Both use the headers at
`1b83836`. The [conserved-slope study](bow_shock_adaptive.md)
provides the older targets. To redraw the plot from the archived
tables, run `python3 benchmark/bow_shock_primitive.py benchmark/results --bounds`
with Matplotlib installed.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 70473cb:benchmark/bow_shock_dg.cpp > "$work/primitive.cpp"
git show 54209dd:benchmark/bow_shock_dg.cpp > "$work/bounds.cpp"
cd "$work"
export OMP_NUM_THREADS=12 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in primitive bounds; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    opts=()
    if test "$method" = bounds; then opts=(--field-bounds); fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = bounds; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "${opts[@]}"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/bounds_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" --field-bounds > "$p.log"
    done
done
./bow 11 .25 0 smooth/bounds_uniform 4 wave --field-bounds > smooth/bounds_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    for n in 25 37 49 61; do
        if test "$seed" = 12346 || test "$n" = 49; then
            ./repeat "$n" 16 1e-6 "data/bounds_${n}_$seed" 4 --field-bounds
        fi
    done
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --bounds --work . --no-plot
~~~
