# Adjusting the radial pressure slope as the Mach 20 bow shock settles

**All five targets passed on MrCharlie.** Over $28\leq t\leq32$
the 61³ standoff range fell 61% from acoustic startup and 47%
below the oblique target. The pressure differences between consecutive
grids beat oblique at both measurement times. All four 49³ seeds
kept their early mirror peaks. The 61³ axial density excess and
37³ late standoff range decreased.

These gains depend on the time window. The 37³ and 61³ standoff
ranges increased over $24\leq t\leq28$, and the 25³ range
increased in the final window.

See the [two-stage pressure adjustment](bow_shock_shaped.md) for
a follow-up comparing both windows on all four meshes.

The [standalone P1 solver](bow_shock_dg.cpp) adds
`--settled-viscosity`. It keeps the acoustic startup and changes
only the radial pressure slope limit once the density residual
has fallen further. The rule uses the same parameters for all
grids and seeds. The option is specific to this
steady sphere calculation. The application and default solver
are unchanged.

![Per-seed early symmetry, pressure agreement, density excess and standoff ranges relative to their respective targets](results/bow_shock_settled.png)

## Comparisons on MrCharlie

The [oblique study](bow_shock_oblique.md) at `0d5380d` sets
the pressure and 61³ standoff targets. The [acoustic startup
study](bow_shock_acoustic_startup.md) at `9ef0a56` sets the 49³
early symmetry, 61³ axial density and 37³ standoff targets.
Both controls use archived runs on the same machine.

We ran all four full body-fitted grids with independent angular
columns. The Mach number is 20, $\gamma=5/3$ and the SSPRK2
step is $1/(4N)$. The initial density noise has amplitude
$10^{-6}$. The [primary runs](results/bow_shock_settled.csv)
used seed 12345 through $t=32$ on 25³, 37³ and 61³ and through
$t=40$ on 49³. The [three repeats](results/bow_shock_settled_seeds.csv)
continued through $t=16$ on 49³. The new pressure adjustment
began at $t=13.5100$, $10.3919$, $13.1173$ and $13.0123$
in order of increasing resolution. All four 49³ seeds began
on the same step.

### Early symmetry on 49³

We measure the maximum relative density mirror RMS over both
angular reflections within 15° of the axis out to $1.35R$.
The interval $7<t\leq16$ contains 1,764 steps per seed.

| Seed | Oblique | Acoustic | Settled | vs. acoustic | vs. oblique |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 12345 | 1.206e−11 | 1.426e−12 | 1.426e−12 | 0.00% | -88.18% |
| 12346 | 3.404e−11 | 3.185e−12 | 3.185e−12 | 0.00% | -90.64% |
| 12347 | 2.252e−11 | 1.988e−12 | 1.988e−12 | 0.00% | -91.17% |
| 12348 | 8.223e−12 | 6.154e−13 | 6.154e−13 | 0.00% | -92.52% |

The acoustic and settled peaks match at the recorded precision,
including their steps. In seed order they occurred at $t=8.189$,
$7.005$, $7.459$ and $7.852$. For each seed the first difference
in mirror RMS came after the pressure transition, at step
2,572 ($t=13.1224$). No subsequent peak through $t=16$
exceeded the earlier maximum.

### Pressure and density agreement

Triples give **oblique / acoustic startup / settled**. We use the
volume-weighted [relative L¹ differences](results/bow_shock_settled_l1.csv)
over the common partition, normalized by the finer grid's integral.
We recover pressure from the conserved means. The last column is
the change in pressure difference from oblique in percentage points.

| t | Grids | Density L¹ (%) | Pressure L¹ (%) | Pressure vs. oblique |
| :--- | ---: | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.366768 / 2.366769 / 2.366807 | 9.989748 / 9.989742 / 9.989553 | -0.0001944 |
| 16 | 37³ → 49³ | 1.590177 / 1.590153 / 1.590160 | 6.743224 / 6.743309 / 6.743063 | -0.0001612 |
| 16 | 49³ → 61³ | 1.225344 / 1.225351 / 1.225208 | 5.179814 / 5.179865 / 5.179202 | -0.0006119 |
| 32 | 25³ → 37³ | 2.366483 / 2.366483 / 2.366484 | 9.989309 / 9.989309 / 9.989047 | -0.0002618 |
| 32 | 37³ → 49³ | 1.590042 / 1.590036 / 1.590080 | 6.742583 / 6.742743 / 6.742494 | -8.944e-05 |
| 32 | 49³ → 61³ | 1.225374 / 1.225387 / 1.225199 | 5.180111 / 5.180140 / 5.179355 | -0.0007557 |

The pressure differences decrease under refinement. The gains
over oblique are small, from 0.000089 to 0.000756 percentage
points. At both times the density difference improves on the
finest pair and increases on the other two relative to acoustic
startup. The largest increase is 0.000044 percentage points.
These comparisons measure agreement between grids. There is no
exact reference here, and the grid ratios, time steps and
perturbation patterns vary with resolution.

The [smooth wave tests](results/bow_shock_settled_waves.csv)
gave the same density L¹ and maximum errors as acoustic startup.
The limited density orders were 1.61, 1.74 and 1.84. The unlimited
orders were 2.05, 2.04 and 2.03. The uniform flow maximum error
was $4.55\times10^{-15}$. These tests run to $t=0.25$, before
the new pressure ramp can begin. They check the unchanged early
path only.

### Standoff and shock shape at t = 32

We use the range of the axial half-pressure crossing, interpolated
at each step over $28\leq t\leq32$ including both endpoints.
We compare the axial density closest to $1.12R$ with the mean
of its four angular neighbors. Physical curvature contributes to
this measure of excess.

| Mesh | Axial excess (%) | Standoff range / R | Settled standoff / R |
| :--- | ---: | ---: | ---: |
| 25³ | 0.008783 / 0.008783 / 0.008813 | 9.97e−10 / 1.001e−9 / 1.378e−9 | 0.206033 |
| 37³ | 0.016766 / 0.016766 / 0.016770 | 5.56e−13 / 3.79e−13 / 2.3e−13 | 0.203566 |
| 49³ | 0.019966 / 0.019966 / 0.019962 | 5.838e−9 / 5.262e−9 / 5.114e−9 | 0.202426 |
| 61³ | 0.016677 / 0.016677 / 0.016665 | 7.176e−12 / 9.734e−12 / 3.777e−12 | 0.202000 |

The 61³ excess fell from 0.016677% to 0.016665%. The 37³ and
61³ [standoff ranges](results/bow_shock_settled_standoff.csv)
fell 39% and 61% relative to acoustic startup. Signed drifts
were $-7.60\times10^{-14}R$ and $+3.09\times10^{-12}R$.
The 49³ range decreased by 2.8%, while the 25³ range rose 38%.

The preceding window tells a different story. From $t=24$ to
28 the 37³ range increased from $6.43\times10^{-11}R$ to
$7.71\times10^{-11}R$, and the 61³ range from
$3.72\times10^{-10}R$ to $9.11\times10^{-10}R$.
The smaller final range does not establish uniformly faster
relaxation.

| Mesh | Width (cells) | Roughness × 1000 | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: |
| 25³ | 1.4612 / 1.4612 / 1.4612 | 1.0257 / 1.0257 / 1.0257 | 9.634 / 9.634 / 9.634 |
| 37³ | 1.4769 / 1.4769 / 1.4767 | 0.5811 / 0.5811 / 0.5811 | 6.831 / 6.831 / 6.831 |
| 49³ | 1.3655 / 1.3655 / 1.3655 | 0.3801 / 0.3801 / 0.3801 | 5.256 / 5.256 / 5.256 |
| 61³ | 1.4384 / 1.4384 / 1.4384 | 0.2464 / 0.2464 / 0.2464 | 4.260 / 4.260 / 4.260 |

The 37³ shock narrowed by 0.00015 cells. All other
[10–90% widths](bow_shock_dg.md#results-at-16-flow-times)
changed by less than 0.00004 cells from acoustic startup.
Roughness rose by 0.002% on 25³ and fell slightly on the
other grids. The nose pressure deficits agree to the precision shown.

### Other mirror peaks

The [histories](results/bow_shock_settled_history.csv) include
quarter times and the exact peak steps for acoustic startup and
settled on seed 12345. Rows ending at 16, 32 and 40 cover
$7<t\leq16$, $16<t\leq32$ and $32<t\leq40$, respectively.

| Mesh | Through t | Oblique | Acoustic | Settled |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 5.042e−12 | 3.81e−12 | 3.81e−12 |
| 25³ | 32 | 6.764e−15 | 5.366e−15 | 6.028e−15 |
| 37³ | 16 | 5.466e−12 | 1.861e−12 | 1.861e−12 |
| 37³ | 32 | 5.09e−15 | 4.939e−15 | 4.333e−15 |
| 49³ | 16 | 1.206e−11 | 1.426e−12 | 1.426e−12 |
| 49³ | 32 | 8.741e−15 | 8.561e−15 | 8.887e−15 |
| 49³ | 40 | 8.347e−15 | 8.611e−15 | 7.619e−15 |
| 61³ | 16 | 2.95e−11 | 6.012e−12 | 6.012e−12 |
| 61³ | 32 | 7.957e−15 | 7.247e−15 | 6.914e−15 |

Late peaks rose slightly on 25³ and 49³ through $t=32$ but
remained below $9\times10^{-15}$ on all four grids. On 61³,
the sample nearest $t=8.65$ stayed at $1.123\times10^{-12}$.
At $t=26.25$ the RMS fell from $5.234\times10^{-15}$ to
$4.951\times10^{-15}$.

## Change to the radial pressure limiter

[Nguyen et al.](https://arxiv.org/abs/2310.01196) reduce artificial
viscosity by continuation while adapting a mesh.
[Schaal et al.](https://arxiv.org/pdf/1506.06140#page=5) control the
limiting of a DG slope relative to neighboring means with a generalized
minmod parameter. We found no published prescription for this angular
profile or its activation in the fixed-grid sphere problem.

Use [acoustic startup](bow_shock_acoustic_startup.md#turning-off-the-extra-flux)
unchanged. Once its extra flux has completely vanished, monitor the
same maximum over **all** cell means at the end of each full step,

$$
r = \max_i |\rho_i^{n+1}-\rho_i^n| / \Delta t.
$$

Incident density, incident speed and sphere radius are one
in these units. At the first $r\leq 0.0035$, start advancing a second
fraction $y$ from zero by $\Delta t$ per step up to one. Continue
even if $r$ rises. Use $L=y^2(3-2y)$ for both stages of the next
step. The threshold test reuses the existing maximum reduction.
This needs one extra scalar for the run and no cell history.

For a column with axial direction cosine $n_x$, inner pressure $p_i$
and outer pressure $p_o$, use the existing oblique weights

$$
q=\mathrm{clip}(2-2p_o/p_i),\quad s=1-n_x^2,\quad
a=\frac{1}{1+(16s)^2},\quad f=\mathrm{clip}(4s-1),
$$

where clipping is to $[0,1]$. For the radial pressure slope only,
change the minmod bound from $B_0$ to $B$,

$$
\begin{aligned}
B_0 &= 1 - \tfrac12 q(1-a) + \tfrac14 q f - \tfrac18 q a,\\
B &= B_0 + \frac{qL}{8192} \left[ 48 f(1-f) - 6 f - a \right].
\end{aligned}
$$

The positive term acts only between 30° and 45°, where the
[angular breakdown](bow_shock_projected.md#where-pressure-agreement-changed)
found a large contribution to the pressure difference. The two
subtractions tighten the limit on the flanks and near the nose.
The limiter still preserves each conserved mean. It uses the same
corner check and the same shared numerical flux on each face.

## How we screened the change

We first evolved an [unperturbed sector](bow_shock_projected.md#screening)
with reflection and diagonal symmetry and the inner $(N+5)/2$
radial layers. Where the first eight flow times were unchanged,
we reused the acoustic state at $t=8$. For approximate pressure
comparisons we extended the reflected sector with the incoming
state out to the original outer boundary. The reduced model cannot
measure mirror error. All values in the main comparison come from
full runs with independent angular columns, from $t=0$.

The 37³ and 61³ acoustic sector ranges were 3.787e−13 and
9.733e−12 in units of $R$. We tried changing the nose, outer flanks
and transition band individually. Tightening the outer flanks by
$qLf/256$ at $r\leq0.05$ reduced the 61³ range to 8.216e−12 but
raised the 37³ range to 1.201e−12 and worsened pressure agreement
on the coarsest pair. Relaxing just the band by $qLf(1-f)/64$
improved that pair but increased the 61³ range to 1.024e−11.

The table shows selected combinations. Scale the adjustment
as $qL[4b f(1-f) - g f - c a]/8192$. Each row uses the same
coefficients and threshold on both grids. Ranges cover
$28\leq t\leq32$ and include both endpoints.

| $(b,g,c)$ | Threshold | 37³ range / R | 61³ range / R |
| :--- | ---: | ---: | ---: |
| 16, 8, 2 | 0.05 | 1.693e−13 | 1.043e−11 |
| 16, 8, 2 | 0.025 | 1.786e−13 | 9.905e−12 |
| 16, 8, 2 | 0.010 | 2.433e−13 | 1.755e−11 |
| 16, 8, 2 | 0.003125 | 7.751e−13 | 6.878e−12 |
| 16, 8, 2 | 0.002 | 1.441e−12 | 2.116e−11 |
| 8, 4, 1 | 0.003125 | 1.787e−13 | 6.232e−12 |
| 8, 4, 2 | 0.003125 | 1.671e−13 | 6.990e−12 |
| 12, 6, 1 | 0.003125 | 2.204e−13 | 5.626e−12 |
| 12, 6, 2 | 0.003125 | 2.064e−13 | 6.047e−12 |
| 8, 4, 1 | 0.0035 | 1.987e−13 | 5.141e−12 |
| **12, 6, 1** | **0.0035** | **2.304e−13** | **3.777e−12** |

Delaying the stronger adjustment recovered the 61³ range at
0.003125 but lost the improvement on 37³. Six smaller adjustments
then cleared both targets. The $b=12$ cases kept the pressure
improvement on the two coarser pairs in the 0.003125 screen.
We chose the last row for the smallest 61³ range and froze it
before starting the seven full runs. The parameter search used
these grids. We have not tested other problems or resolution sequences.

## Verification on MrCharlie

The seven sphere runs and nine wave checks use the same headers
as the controls at `1b83836`, GCC 13, native optimization,
OpenMP with two threads on one physical core and floating-point
contraction disabled. We measured no performance timings.

We rebuilt with the 18 project headers used at `97aefb0`.
`--check-corners` exercises the second residual threshold, a
partial and a full ramp, pressure limits at the nose, in the band
and on the flanks, and zero compression. All nine prior options
reproduced their short 25³ control diagnostics. AddressSanitizer
and UndefinedBehaviorSanitizer passed the corner checks and
30 short 11³ runs, covering the sphere, limited wave and uniform
flow for all ten options. Leak detection was disabled.

An independent 25³ replay through $t=32$ inspected all eight
corners after each of 2,089,748 rescalings. No corner failed.
The smallest corner thermal fraction was 0.00100000000033,
just above the required 0.001. The final conserved means
matched the measurement build byte for byte.
The independent checks and the measurement run also agreed on
the diagnostic columns other than mass and energy reductions
at 129 quarter times on 25³ and at $t=0$ and $0.25$ on the
three larger grids.

Across all seven runs the maximum absolute relative mass and
energy errors including boundary fluxes were below
$1.06\times10^{-13}$ and $8.39\times10^{-14}$ respectively.
The minimum cell-mean thermal fraction was 0.004478. Minimum
snapshot density and pressure on the primary grids were 0.97684
and 0.001500. A second export reproduced all six CSV files
and the figure byte for byte. Regenerating the five previous
comparison plots also matched their archived images.

The measurement build records every step, selects a seed,
saves intermediate fields, reports the transition and prints
wave errors at higher precision. We clarified a comment about
the shared ramp level after the runs began. The original and
published drivers preprocessed identically with both header
sets. SHA-256 digests identify the sources.

~~~text
8187e69df1225767aa6be143185fcccc95a6712f54b4d5fede44257a7614cb28  original driver
7f0d054268a67a87be8a4479061443bbcf19eabdf0ded7992e86b98812d15229  original measurement
f1493eebb139b7138aff06f60a40820d656252c156a57ae08a3f7506c0dc82e2  bow_shock_dg.cpp
5ace41090c13f7225eec33995d14f9a50137893fc9cae37001dc217dbed6db0e  measure.cpp
~~~

## Reproduction

From the repository root use Bash, GCC 13, GNU sed, Python 3.10+
and Matplotlib. The analysis reads the archived oblique and acoustic tables
for the figure. The script regenerates the acoustic primary runs
for comparison and the seven new sphere runs. For a plot from
the checked-in tables alone use
`python3 benchmark/bow_shock_primitive.py benchmark/results --settled`.

~~~sh
set -euo pipefail
repo=$PWD
export TMPDIR=/var/tmp
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 9ef0a56:benchmark/bow_shock_dg.cpp > "$work/acoustic.cpp"
cp benchmark/bow_shock_dg.cpp "$work/settled.cpp"
cd "$work"
export OMP_NUM_THREADS=2 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
unset BOW_SEED
for method in acoustic settled; do
    sed -e '/^#include <cmath>/a#include <cstdlib>' \
        -e 's/std::mt19937 rng(12345)/std::mt19937 rng(std::getenv("BOW_SEED") ? std::atoi(std::getenv("BOW_SEED")) : 12345)/' \
        -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/c\            report((step + 1) * dt, trace);\n            if (!test \&\& step + 1 == 64*n \&\& steps>step+1) dump(prefix+"_16");\n            if (!test \&\& step + 1 == 128*n \&\& steps>step+1) dump(prefix+"_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const \&prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        -e '/^        else if (last \&\& second)/i\        if (last \&\& second \&\& settling.fraction == 0. \&\& change <= Startup::settlingRate * dt)\n            std::cerr << std::setprecision(16) << "transition " << t << " rate " << change / dt << std::endl;' \
        -e 's/^        else if (last \&\& second)/        if (last \&\& second)/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option="--${method}-viscosity"
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = settled; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/settled_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" "$option" > "$p.log"
    done
done
./bow 11 .25 0 smooth/settled_uniform 4 wave "$option" > smooth/settled_uniform.log
for seed in 12346 12347 12348; do
    BOW_SEED="$seed" ./bow 49 16 1e-6 "data/settled_49_$seed" 4 "$option"
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --settled --work .
~~~
