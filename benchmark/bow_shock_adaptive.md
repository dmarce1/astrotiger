# Adaptive damping for the Mach 20 sphere

**Use the pressure residual to weight the corner contraction.** On
MrCharlie this lowered the early 61³ peak below fixed damping for
both seeds. It removed the large regressions on 37³ and 49³. The
49³ comparison depends on the seed, and there is a small late cost
on 25³. A [follow-up study](bow_shock_primitive.md) keeps this damping
rule and changes the variables used in minmod.

![Peak relative density mirror RMS for fixed and adaptive damping divided by the same guarded peak on each grid](results/bow_shock_adaptive.png)

## Symmetry

These are peaks of relative density mirror RMS. Smaller values indicate
better reflection symmetry. All three rules use the same 36-step
corner search and reconstruction margin. “Fixed” adds the original
contraction regardless of the local residual.

| Grid | Guard, 7–16 | Fixed, 7–16 | Adaptive, 7–16 | Guard, 16–32 | Fixed, 16–32 | Adaptive, 16–32 |
|---|---:|---:|---:|---:|---:|---:|
| 25³ | 8.109e−10 | 8.049e−10 | 8.031e−10 | 1.677e−10 | 1.549e−10 | 1.817e−10 |
| 37³ | 6.069e−10 | 2.020e−9 | 5.683e−10 | 2.230e−10 | 3.348e−10 | 2.101e−10 |
| 49³ | 2.097e−11 | 6.074e−11 | 1.026e−11 | 1.762e−10 | 1.662e−9 | 8.565e−11 |
| 61³ | 1.096e−8 | 2.170e−9 | 1.772e−9 | 1.331e−10 | 9.086e−11 | 1.222e−10 |

For the [primary seed 12345](results/bow_shock_adaptive.csv) the windows
are open on the left and closed on the right. The
[history](results/bow_shock_adaptive_history.csv) retains quarter-time
samples, all window peaks and the 61³ step nearest t = 8.65.

- On 61³, the early peak fell 6.18-fold relative to the guard and
  18% relative to fixed damping. At t = 8.65164 the adaptive RMS was
  1.493e−9. The highest early value came later, at t = 9.516.
  The late peak near t = 17 was 8.2% below the guard and 34.5% above
  fixed damping. At t = 26.25 the RMS stayed at 4.89e−13. The largest
  single-step rise after t = 16 was 8.19e−13.
- On 49³ the difference grew after t = 32. In 32 < t ≤ 40 the peak
  was 3.552e−9 with the guard, 3.428e−8 with fixed damping and
  2.270e−10 with adaptive damping. Adaptive RMS ended at 7.28e−11.
  These runs give no stability guarantee beyond t = 40.
- On 25³ the late adaptive peak was 8.4% above the guard. The
  absolute increase was 1.41e−11.

### Changing the perturbation

| Grid | Guard, 7–16 | Fixed, 7–16 | Adaptive, 7–16 |
|---|---:|---:|---:|
| 25³ | 3.636e−10 | 3.586e−10 | 3.568e−10 |
| 37³ | 9.127e−10 | 1.565e−9 | 9.060e−10 |
| 49³ | 7.284e−11 | 8.989e−11 | 7.645e−11 |
| 61³ | 1.018e−8 | 1.630e−9 | 1.376e−9 |

For [seed 12346](results/bow_shock_adaptive_seed.csv), adaptive damping
lowered all four peaks relative to fixed damping. On 37³ the peak
was only 0.7% below the guard. On 49³ it was **4.95% above** the
guard. Both 49³ peaks came on the first step after t = 7.
The median rose from 4.39e−12 with the guard to 8.56e−12 with
adaptive damping, still below 4.43e−11 with fixed damping.

We ran [two further 49³ comparisons](results/bow_shock_adaptive_49.csv)
from t = 0 through 16 without changing the sensor. For seed 12347 the
peak fell from 2.599e−11 to 2.060e−11. For 12348 it fell from
2.578e−11 to 2.353e−11. The median also fell in both runs. Adaptive
damping improved the early peak on three of four seeds against the
guard. Only the primary seed was tested for late growth.

### Why pressure

We also tested a density sensor using the same response function with
$z = 32\Delta t\,\dot\rho/\rho$. On 61³ it performed better still,
with primary peaks of 6.67e−10 and 3.28e−11. But on 49³ the 7–16 and
16–32 peaks were 2.404e−11 and 1.850e−10, respectively 15% and 5%
above the guard. Both were higher than the pressure variant. Its
32–40 peak was 2.378e−9. We chose one rule across meshes and retained
the coefficients for the other seeds.

We first screened both indicators on 37³ with the same response at
two sensitivities. Replacing 32 by 1024 gave early peaks of
7.91e−10 for density and 7.52e−10 for pressure, both higher than the
guard. The smaller factor gave 5.89e−10 and 5.68e−10, respectively.
The screens evaluated the response directly. The final implementation
uses an equivalent reciprocal form for large arguments and accumulates
the thermal residual by component. We reran the selected method from
t = 0 on all meshes.

## Accuracy and convergence

At t = 32 the first-cell pressure deficit against the normal-shock
stagnation estimate decreased from 10.364% on 25³ to 4.639% on 61³.
The log–log slope against N was −0.89424 for the guard, −0.89451
for fixed and −0.89424 for adaptive damping. This measures a proxy
for wall pressure at a sampling point that moves with refinement.

| Adaptive at t = 32 | Standoff / R | Width, cells | Width / R | Pressure deficit | Angular roughness |
|---|---:|---:|---:|---:|---:|
| 25³ | 0.207806 | 1.5540 | 0.07770 | 10.364% | 1.235e−3 |
| 37³ | 0.204600 | 1.4729 | 0.04976 | 7.568% | 6.896e−4 |
| 49³ | 0.203327 | 1.4917 | 0.03805 | 5.868% | 4.374e−4 |
| 61³ | 0.202556 | 1.4683 | 0.03009 | 4.639% | 2.908e−4 |

Against the guard at this time, the maximum standoff shift was
2.35e−8 R and the maximum change in width was 6.93e−7 cell. The
largest same-grid relative L¹ differences from the guard were
0.00477% in density and 0.0251% in pressure.

The [3D field comparisons](results/bow_shock_adaptive_l1.csv) use
[the same volume weights and definitions](bow_shock_meshes.md#reading-the-convergence-measures)
as the [two controls](results/bow_shock_meshes_l1.csv). Each entry below
gives the relative L¹ difference between adjacent meshes at t = 32.
The denominator uses the finer field.

| Grid pair | Guard ρ | Adaptive ρ | Guard p | Adaptive p |
|---|---:|---:|---:|---:|
| 25³ → 37³ | 2.5844% | 2.5844% | 10.6762% | 10.6762% |
| 37³ → 49³ | 1.6405% | 1.6408% | 6.8649% | 6.8647% |
| 49³ → 61³ | 1.2813% | 1.2812% | 5.4067% | 5.4067% |

Both differences decreased at every refinement at t = 16 and 32.
This supports self-convergence of the means. No exact 3D bow shock
solution is available to assign an absolute error or a formal order.
The [smooth tests](results/bow_shock_adaptive_waves.csv) reproduced the
control errors exactly. Density L¹ orders were 2.05, 2.04 and 2.03
without minmod and 1.56, 1.65 and 1.74 with minmod. These tests
exercise the inactive path, since no corners required rescaling.

### Checks

- Across the primary and second-seed adaptive runs, the minimum
  stage-mean thermal fraction exceeded 0.004475. Absolute relative
  mass and energy budget residuals including boundary fluxes were
  below 7.03e−14 and 7.86e−14. All nine primary snapshots had positive
  density, pressure and tracer. We reconstructed the nose pressure,
  standoff and mirror RMS from each snapshot.
- The reflected corner tests cover zero, half and saturated damping,
  an advected contact and activation near a strict bound. An independent
  single-thread Sagan replay of 25³ rechecked all eight corners after
  each of 1,762,463 rescalings. None failed. The final field matched
  the MrCharlie file byte for byte.
- On Sagan, small limited-wave and sphere runs with the updated driver
  passed against headers from `0927edc`, `b0ca724`, `49ff4bd` and
  `87f6fe9`. The last set also passed an undefined-behavior sanitizer
  check. With headers from `5b45cc3` the 25³ run matched all the
  quarter-time diagnostics through t = 1 on the same thread.

## What changes in the limiter

The standalone P1 sphere driver at `5c18aa0` uses conserved-variable
minmod and 36 bisection steps independently for each failing corner. Let θ
be the most restrictive of the eight corner bounds. If all corners
pass, return immediately. Otherwise form a local pressure sensor from
the mass-inverted stage derivative of the conserved mean
$(\dot{\rho}, \dot{\mathbf m}, \dot E)$. Write
$\mathbf v=\mathbf m/\rho$ and $e=E-|\mathbf m|^2/(2\rho)$ at the new mean.

$$
z=\frac{32\,\Delta t}{e}
   \left(\dot E-\mathbf v\cdot\dot{\mathbf m}
                 +\tfrac12|\mathbf v|^2\dot\rho\right),\quad
w=\frac{z^2}{1+z^2},\qquad
s=\max\left(0,\theta-\frac{w}{64}\theta(1-\theta)-2^{-36}\right).
$$

The term in parentheses is the derivative of thermal energy density
in the direction of the stage RHS. The pressure switch requires the
mean to be on the total-energy branch, so the factor γ − 1 cancels
in this ratio. We evaluate the derivative at the new mean because it
is available at both limiting calls. The RHS comes from the stage input.
The sensor uses a full forward Euler step on both calls, including
the averaged second stage of SSPRK2. It estimates relative pressure
activity and depends on the time step.

The additional damping vanishes for a zero residual or a moving
constant-pressure contact at uniform velocity. A fractional residual
of ±1/32 gives half the [fixed contraction](bow_shock_damping.md).
For large residuals it approaches the fixed rule. For |z| > 1 we
compute the equivalent reciprocal form to avoid squaring a large number.
The 1/32 scale is empirical. The detector never reads mesh size,
time, location, noise seed or reflected states.

For any fixed w in [0, 1], the multiplier before the clamp increases
monotonically in θ and stays below the admissible bound. The additional
contraction is at most 1/256. All fields and directions share one
multiplier. This preserves the mean, requires no new arrays or
communication, and keeps the reconstruction margin of one bisection
increment. HLLC, gravity and production evolution are unchanged.

[Klöckner et al.](https://arxiv.org/abs/1102.3190) use an element's
smoothness to control DG viscosity. [Cullen and Dehnen](https://arxiv.org/abs/1006.1524)
detect evolving compression with the time derivative of velocity
divergence in SPH. [Simon and Mandal](https://arxiv.org/abs/1803.04954)
use pressure to regulate HLLC antidiffusion. I found no published
equivalent of this particular stage residual applied to the corner
scale.

## Measurement protocol

All four meshes use Mach 20 inflow, γ = 5/3, Δt = 1/(4N), the same
HLLC detector and random initial density perturbations bounded by 10⁻⁶.
We compare density means across both transverse reflections in the 15°
cone out to 1.35 R. Every completed step enters the peak calculation.
Seed 12345 runs through t = 32 on all four grids, with 49³ continued
to t = 40. Seed 12346 tests sensitivity through t = 16. Each method
has the same starting field on a given grid for each seed. The
perturbations and step sizes change across grids.

We reused the two [MrCharlie controls](bow_shock_meshes.md) with the
original raw fields and step histories. The guarded and fixed drivers
are from `a0f73ac` and `09669ab`, respectively, with headers from
`09669ab`. For 49³ the controls combine their t = 32 snapshots and
their verified overlapping extensions. Fresh adaptive runs use headers
at `87f6fe9`. The only differences in their Euler dependencies concern
the MHD solver option and enum. Each run used 12 OpenMP threads,
sometimes with concurrent jobs. There is no timing comparison.

## Reproducing the runs

Run with Bash, GCC 13, OpenMP, GNU sed and Python 3. The only changes
to the scratch drivers increase trace precision or frequency, dump
intermediate means and set the other seeds. The analysis uses the
[previous diagnostics](bow_shock_meshes.py). Matplotlib is needed only
for the figure. To redraw it from the archived tables, use
`python3 benchmark/bow_shock_adaptive.py benchmark/results`.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth,second,src,holdout}
git archive 09669ab include benchmark/bow_shock_sensor.hpp |
    tar xf - -C "$work/src"
git show a0f73ac:benchmark/bow_shock_dg.cpp > "$work/guarded.cpp"
git show 09669ab:benchmark/bow_shock_dg.cpp > "$work/damped.cpp"
git show 5c18aa0:benchmark/bow_shock_dg.cpp > "$work/adaptive.cpp"
mkdir -p "$work/current"
git archive 87f6fe9 include benchmark/bow_shock_sensor.hpp |
    tar xf - -C "$work/current"
cd "$work"
export OMP_NUM_THREADS=12 OMP_PROC_BIND=true OMP_PLACES=threads
for v in guarded damped adaptive; do
    src=src
    if test "$v" = adaptive; then src=current; fi
    flags="-std=gnu++23 -O3 -fopenmp -march=native -ffp-contract=off -DNDEBUG -I$src/include -I$src/benchmark"
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$v.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    sed 's/mt19937 rng(12345)/mt19937 rng(12346)/; /step + 1 == 64 \* n) dump/d' measure.cpp > second.cpp
    g++-13 $flags second.cpp -o repeat
    if test "$v" != damped; then
        for seed in 12347 12348; do
            sed "s/mt19937 rng(12346)/mt19937 rng($seed)/" second.cpp > extra.cpp
            g++-13 $flags extra.cpp -o extra
            ./extra 49 16 1e-6 "holdout/${v}_$seed" 4
        done
    fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        ./bow "$n" "$end" 1e-6 "data/${v}_$n" 4
        ./repeat "$n" 16 1e-6 "second/${v}_$n" 4
        if test "$v" = adaptive; then
            for mode in wave limited; do
                p="smooth/${v}_${mode}_$n"
                ./bow "$n" .25 .05 "$p" 4 "$mode" >"$p.log"
            done
        fi
    done
    if test "$v" = adaptive; then
        ./bow 11 .25 0 smooth/adaptive_uniform 4 wave >smooth/adaptive_uniform.log
    fi
done
python3 "$repo/benchmark/bow_shock_adaptive.py" results --work . --no-plot
PYTHONPATH="$repo/benchmark" python3 - <<'PY'
from pathlib import Path
import bow_shock_meshes as mesh
rows = []
for seed in (12347, 12348):
    for solver in ("guarded", "adaptive"):
        h = mesh.history(Path(f"holdout/{solver}_{seed}.csv"), 49, 16)
        rows.append(dict(seed=seed, solver=solver, initial=h["mirror_rms"][0],
                         **mesh.windows(49, 16, h)))
    assert rows[-1]["initial"] == rows[-2]["initial"]
mesh.write(Path("results/bow_shock_adaptive_49.csv"), rows)
PY
~~~
