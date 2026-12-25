# Does extra P1 slope damping help on all four bow shock meshes?

**No.** On MrCharlie the extra damping helped most on 61³. It barely
changed the early peak on 25³ and **increased** it on 37³ and 49³.
The differences in shock shape and grid convergence were small. The
results support using the contraction for the 61³ transient, but give
no general reason to prefer the coefficient 1/64 on every mesh.
The [adaptive follow-up](bow_shock_adaptive.md) tests a local pressure
residual in place of the fixed coefficient.

![Peak asymmetry ratios and volume-weighted pressure and density differences between adjacent grids](results/bow_shock_meshes.png)

## Symmetry

The [paired runs](results/bow_shock_meshes.csv) use seed 12345. Each
entry gives the peak **relative density mirror RMS** in the specified
time window. Ratios are damped divided by guarded. Below one is better.

| Grid | Guarded, 7–16 | Damped, 7–16 | Ratio | Guarded, 16–32 | Damped, 16–32 | Ratio |
|---|---:|---:|---:|---:|---:|---:|
| 25³ | 8.109e−10 | 8.049e−10 | 0.993 | 1.677e−10 | 1.549e−10 | 0.924 |
| 37³ | 6.069e−10 | 2.020e−9 | 3.33 | 2.230e−10 | 3.348e−10 | 1.50 |
| 49³ | 2.097e−11 | 6.074e−11 | 2.90 | 1.762e−10 | 1.662e−9 | 9.43 |
| 61³ | 1.096e−8 | 2.170e−9 | 0.198 | 1.331e−10 | 9.086e−11 | 0.683 |

On 37³ the damped error exceeded 10⁻⁹ for 342 early steps and peaked
at t = 13.014. The late maximum came immediately after t = 16 for both
methods. By t = 32 the damped error had fallen to 1.53e−14, below the
control's 3.37e−13. An endpoint comparison would miss the transient.

On 49³ the damped RMS reached 7.12e−10 near t = 29.12, fell to
1.01e−10 at 31.5, then rose to 1.66e−9 at the final step. This was
106 times the simultaneous control and 9.43 times the **maximum** of
the late control. Its largest single-step rise was 6.51e−11, about
41 times the guard alone and still below the 2.13e−9 rise with the
[old 16-bisection limiter](bow_shock_49_guarded.md). The largest
multiplicative increase in one late step was 6.94%.

On 61³ the [reported early improvement](bow_shock_damping.md) repeated.
Both peaks were smaller. The damped value at t = 26.25 was 8.25e−13,
above the guarded 3.38e−13, with no reappearance of the sharp jumps.

### The 49³ rise continued beyond t = 32

The largest late error on 49³ occurred at the final step, so we reran that
pair to t = 40. Through t = 32, all 6,273 overlapping samples reproduced
the primary runs exactly except for parallel budget sums. The t = 16
fields were byte-identical.

![Relative density mirror RMS through the extended 49³ calculation](results/bow_shock_meshes_49.png)

Over [32 < t ≤ 40](results/bow_shock_meshes_49.csv), the median RMS
was 4.64e−10 with the guard and 2.37e−9 with damping. The damped
trajectory briefly dipped below the control near t = 34, then rose to
2.54e−8 by t = 38. It exceeded 10⁻⁹ on 1,280 of the 1,568 extra steps,
compared with 249 for the guard. Both trajectories reached their extension
maxima **at t = 40**, 3.55e−9 and 3.43e−8 respectively. The rise remained
unresolved at the end of the test.

The shock shapes were still close at t = 40. Standoff differed by
7.66e−7 R and width by 0.000503 cell. The 3D density and pressure
differences were 0.00296% and 0.01585%. The small shape differences
do not establish long-time stability.

### Second density perturbation

The [second seed](results/bow_shock_meshes_seed.csv) confirmed all four
early peak comparisons. The factors changed substantially, especially on
37³ and 49³. This check stops at t = 16 and gives no information about
the later rise on 49³.

| Grid | Guarded peak, 7–16 | Damped peak, 7–16 | Ratio |
|---|---:|---:|---:|
| 25³ | 3.636e−10 | 3.586e−10 | 0.986 |
| 37³ | 9.127e−10 | 1.565e−9 | 1.71 |
| 49³ | 7.284e−11 | 8.989e−11 | 1.23 |
| 61³ | 1.018e−8 | 1.630e−9 | 0.16 |

Peak and typical asymmetry can differ. With the second seed on 49³,
the guarded peak came on the first step after t = 7. The 23% increase
in the peak accompanied a tenfold increase in the median, from 4.39e−12
to 4.43e−11. On 61³ the peak fell 6.24-fold while the median increased
by 6%.

## Accuracy and convergence

At t = 32 the damped **first-cell pressure deficit** fell from 10.36%
to 4.64%. Over the four resolutions a least-squares fit of log deficit
against log N gives an exponent of −0.89 for both methods. Standoff
changes between successive grids also decreased. Shock width fell in
physical units while staying around 1½ cells. Angular roughness, which
also responds to reflection-symmetric striping, decreased on each
refinement.

| Grid | Damped standoff / R | Width in cells | Width / R | Nose error (%) | Angular roughness | Axial density excess (%) |
|---|---:|---:|---:|---:|---:|---:|
| 25³ | 0.207807 | 1.5540 | 0.07770 | −10.3650 | 1.234e−3 | +0.2090 |
| 37³ | 0.204599 | 1.4729 | 0.04976 | −7.5685 | 6.896e−4 | +0.1097 |
| 49³ | 0.203326 | 1.4922 | 0.03807 | −5.8676 | 4.375e−4 | +0.0730 |
| 61³ | 0.202554 | 1.4686 | 0.03009 | −4.6378 | 2.909e−4 | +0.0615 |

Across both t = 16 and 32 on all four grids, adding damping moved the
axial standoff by at most 2.08e−6 R, changed width by at most 0.00051
cell and changed the nose pressure error by less than 0.00085 percentage
points. The largest broadening was on 49³. Neither method was uniformly
closer to the stagnation pressure.

### How much does the whole flow change?

The table gives [volume-weighted relative L¹ differences](results/bow_shock_meshes_l1.csv)
of 3D fields on successive grids in percent. Each pair is guarded / damped.

| Mesh pair | Density, t = 16 | Pressure, t = 16 | Density, t = 32 | Pressure, t = 32 |
|---|---:|---:|---:|---:|
| 25³ → 37³ | 2.5861 / 2.5857 | 10.6746 / 10.6731 | 2.5844 / 2.5839 | 10.6762 / 10.6749 |
| 37³ → 49³ | 1.6429 / 1.6430 | 6.8768 / 6.8769 | 1.6405 / 1.6404 | 6.8649 / 6.8649 |
| 49³ → 61³ | 1.2812 / 1.2813 | 5.4052 / 5.4062 | 1.2813 / 1.2815 | 5.4067 / 5.4066 |

At both times, every successive difference decreased with refinement
for both limiters. Damping changed those differences by at most 0.019%
**relative to the guarded difference**. On a fixed grid the maximum
damped versus guarded field change at either time was 0.00323% for
density and 0.01597% for pressure, both on 49³ at t = 32. These are much
smaller than the changes due to refinement.

At 25³ the damped standoff spanned 5.38e−5 R over the final four flow
times, larger than the 4.05e−7 R shift between methods at t = 32.
Instantaneous small differences can include temporal variation.

The [smooth-advection controls](results/bow_shock_meshes_waves.csv)
at t = 0.25 reproduced the same errors to all 16 printed digits in both
builds. Density L¹ orders were 2.05, 2.04 and 2.03 without minmod and
1.56, 1.65 and 1.74 with minmod. The uniform 11³ check had maximum
error 4.55e−15. No smooth test required corner scaling, so these
verify the inactive path. The full sphere runs exercise the damping.

### Checks

- For the eight seed 12345 runs, the minimum cell-mean thermal fraction
  across stages exceeded 0.00447. Density, pressure and tracer were
  positive in all 16 saved fields. The absolute relative mass and energy
  budget residuals, including boundary fluxes, stayed below 5.81e−14 and
  7.91e−14 across all completed steps.
- The guarded 49³ RMS matched all 6,273 entries of the
  [archived trace](results/bow_shock_49_guarded.csv) exactly. Both 61³
  runs reproduced their earlier every-step histories within 5.1e−14
  relative, including the points in the
  [published subset](results/bow_shock_damping_history.csv) to its
  stored precision. Both reflected-corner tests passed.
- The 3D overlap code reproduced constant fields and the known volumes
  of a radial step and a single angular column on different grids to
  within 1e−11 in normalized L¹. On Sagan, short paired runs at 25³ and
  61³ to t = 0.25 also matched byte for byte with the updated headers
  from `c83af01`. The tables and plot use only MrCharlie measurements.

## What was held fixed

These are fresh pairs of body-fitted P1 sphere calculations on MrCharlie.
The only change to the evolution is the extra contraction
θ(1 − θ)/64 in the [damped limiter](bow_shock_damping.md). Both limiters
do 36 bisections of each failing corner and retain the 2⁻³⁶ guard. They
scale the slopes together, preserving the mean. All runs use the same
HLLC signal speeds, normal pressure blend from 1.98 to 2.02, √2 transverse
threshold, acoustic compression criterion, γ = 5/3 and Mach 20 inflow.
The benchmark has no imposed symmetry planes.

The control driver comes from `a0f73ac`, the damped driver from
`09669ab` (identical to `96d47d7`). Both use headers and the sensor
adapter at `09669ab`. The earlier [four-grid study](bow_shock_transverse.md)
used a different 16-bisection limiter.

Each run starts at zero time with zero slopes and an MT19937 density
perturbation bounded by 10⁻⁶. On a given mesh each pair starts from the
same perturbation. The random field changes with mesh size. Seed 12345
runs through t = 32 and seed 12346 through t = 16. SSPRK2 uses a step of
1/(4N), so both space and time are refined. We check the density mirror
RMS at **every completed step**, comparing both transverse reflections of
cell means inside the 15° nose cone to r = 1.35 R. The reported early
and late windows are 7 < t ≤ 16 and 16 < t ≤ 32. The initial disturbance
and startup are outside both. The [history](results/bow_shock_meshes_history.csv)
keeps quarter-time samples, both window maxima and both sides of each
largest positive step.

## Reading the convergence measures

We use the [existing sphere diagnostics](bow_shock_dg.md#pressure-and-shock-structure).
The first axial cell is a proxy for wall pressure, compared with
p₀ ≈ 0.88198028 from a [normal shock](https://www.grc.nasa.gov/www/k-12/airplane/normal.html)
followed by isentropic deceleration. The sampling point moves closer
to the wall with refinement. Standoff is the midpoint of the axial
pressure jump between 0.0015 and 0.749625. Width is the distance between
the 10% and 90% crossings. A radial cell is 1.25 R/N wide. No exact
standoff is assumed.

For the 3D comparison, pressure is computed from the conserved means.
Each density or pressure value represents its entire angular and radial
cell on a common ideal spherical sector. We partition each coordinate at
the union of both meshes' faces and integrate the absolute difference
on all overlaps, divided by the integral of the absolute second field.
The second field is the finer solution on successive meshes, or the
damped solution for a fixed mesh. The weights use overlap
volumes on the ideal sector. We map values from the faceted DG
elements using cell means. The comparison omits the
three P1 slopes.

For angular coordinates α and β set u = tan α and v = tan β. Following
the [solid-angle integral for a projected rectangle](https://www.rorydriscoll.com/2012/01/15/cubemap-texel-solid-angle/),
take the mixed corner difference of atan2(uv, √(1+u²+v²)) and multiply
by (r₂³ − r₁³)/3. The analysis checks the total solid angle and
independently reconstructs the mirror RMS, nose pressure and standoff
from each of the 16 primary fields.

[NASA's grid convergence guidance](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html)
explains why pointwise Richardson extrapolation breaks down at a shock.
The mesh ratios vary, and no exact 3D flow solution is available. Decreasing
successive differences provide evidence of self-convergence. Only the
smooth-wave order and the change in the stagnation-pressure proxy use a
known reference.

## Reproduction on MrCharlie

Use Bash, GCC 13.3 with OpenMP, GNU sed and Python 3.10 or later.
The [analysis](bow_shock_meshes.py) uses the standard library. Only the
plot requires Matplotlib. Run from the repository root in a fresh
directory as below. The commands run the same cases sequentially.
The measured jobs used 12 OpenMP threads each with several concurrent
jobs, so timings are not compared.

The edits to scratch copies increase reporting frequency, save the
t = 16 means, and print additional digits for the smooth test. The 49³
extension starts from t = 0. The script compares every overlapping step
except the budget sums, which vary at roundoff with parallel reduction
order. To redraw both figures from the archived data alone, run
`python3 benchmark/bow_shock_meshes.py --plot-only --output benchmark/results`.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work/extension" "$work/src" "$work/data" "$work/smooth" "$work/second"
git archive 09669ab include benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp |
    tar xf - -C "$work/src"
git show a0f73ac:benchmark/bow_shock_dg.cpp > "$work/src/benchmark/guarded.cpp"
cd "$work"
export OMP_NUM_THREADS=12 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -march=native -O3 -fopenmp -DNDEBUG -ffp-contract=off -Isrc/include -Isrc/benchmark"
for v in guarded damped; do
    file=src/benchmark/bow_shock_dg.cpp
    if test "$v" = guarded; then file=src/benchmark/guarded.cpp; fi
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$file" >"$v.cpp"
    g++-13 $flags "$v.cpp" -o "$v"
    "./$v" --check-corners
    sed 's/mt19937 rng(12345)/mt19937 rng(12346)/; /step + 1 == 64 \* n) dump/d' "$v.cpp" >"second/$v.cpp"
    g++-13 $flags "second/$v.cpp" -o "second/$v"
    for n in 25 37 49 61; do
        "./$v" "$n" 32 1e-6 "data/${v}_$n" 4
        "second/$v" "$n" 16 1e-6 "second/${v}_$n" 4
        for mode in wave limited; do
            p="smooth/${v}_${mode}_$n"
            "./$v" "$n" 0.25 0.05 "$p" 4 "$mode" >"$p.log"
        done
    done
    "./$v" 49 40 1e-6 "extension/${v}_49" 4
    "./$v" 11 0.25 0 "smooth/${v}_uniform" 4 wave >"smooth/${v}_uniform.log"
done
python3 "$repo/benchmark/bow_shock_meshes.py" . --extension --output results
python3 "$repo/benchmark/bow_shock_meshes.py" --plot-only --output results
~~~
