# Two-stage pressure limiting for the Mach 20 bow shock

**Seven full runs on MrCharlie cleared the three standoff regressions
and kept all five earlier gains.** Against acoustic startup, the
25³ standoff range fell 29% over $28\leq t\leq32$. Over
$24\leq t\leq28$ the 37³ and 61³ ranges fell 29% and 47%.
All four 49³ seeds kept their early mirror peaks. Relative to the
settled treatment, pressure differences decreased on every mesh pair,
61³ axial density excess decreased and the final 37³ and 61³ ranges
fell another 32% and 4.3%.

The main cost was on 49³. Both late ranges remained below acoustic
startup but increased by about 2% from the settled treatment.

The [P1 sphere solver](bow_shock_dg.cpp) now has an optional
`--shaped-viscosity` treatment. It changes the radial pressure slope
bound in two stages after acoustic startup. The parameters are fixed
across meshes and seeds. The solver reads no target values, clock
windows or mesh labels to choose them. This experiment is specific to
the steady Mach 20 sphere. It leaves the default, the other benchmark
options and the application solver alone.

![Standoff range relative to acoustic startup in each of two four-time-unit windows](results/bow_shock_shaped.png)

## Standoff variation

The [acoustic startup study](bow_shock_acoustic_startup.md) at
`9ef0a56` sets the targets for the three regressions in the
[settled study](bow_shock_settled.md) at `9b544f2`. The latter also
gives stricter targets for 37³ and 61³ over the final four flow times.
We measure the range of the interpolated half-pressure crossing on the
axis in units of the sphere radius $R$. Both endpoints and every step
in between count. Smaller is better. The tables include the remaining
grids to show changes outside the requested comparisons.

### From t = 24 to 28

| Mesh | Acoustic | Settled | Shaped | vs. acoustic | vs. settled |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 25³ | 8.235e−9 | 1.067e−8 | 6.167e−9 | -25.11% | -42.20% |
| 37³ | 6.432e−11 | 7.712e−11 | 4.566e−11 | -29.01% | -40.79% |
| 49³ | 4.296e−8 | 4.185e−8 | 4.264e−8 | -0.75% | +1.87% |
| 61³ | 3.719e−10 | 9.114e−10 | 1.985e−10 | -46.63% | -78.22% |

### From t = 28 to 32

| Mesh | Acoustic | Settled | Shaped | vs. acoustic | vs. settled |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 25³ | 1.001e−9 | 1.378e−9 | 7.142e−10 | -28.68% | -48.19% |
| 37³ | 3.79e−13 | 2.3e−13 | 1.56e−13 | -58.84% | -32.18% |
| 49³ | 5.262e−9 | 5.114e−9 | 5.221e−9 | -0.77% | +2.11% |
| 61³ | 9.734e−12 | 3.777e−12 | 3.616e−12 | -62.85% | -4.26% |

The [standoff table](results/bow_shock_shaped_standoff.csv)
also reports signed drifts. On 61³ the final range was
$3.6160\times10^{-12}R$ with drift $+2.6220\times10^{-12}R$.
On 37³ the drift changed sign to $+1.2301\times10^{-13}R$
even though the range decreased. On 25³ the net motion was inward
in both windows.

On 49³ the range equals the positive drift to the recorded precision
in both windows. The increase relative to settled continued through
$t=40$. The last interval, $36\leq t\leq40$, gave
$7.840\times10^{-11}R$ versus $7.661\times10^{-11}R$.
Standoff range measures motion during a window. It cannot determine
the error in the final shock position.

## Checks on the previous five gains

We ran all four full body-fitted grids with independent angular
columns on MrCharlie, at Mach 20 with $\gamma=5/3$, SSPRK2
time steps of $1/(4N)$ and initial relative density noise of
amplitude $10^{-6}$. The [primary runs](results/bow_shock_shaped.csv)
used seed 12345 through $t=32$ on 25³, 37³ and 61³ and through
$t=40$ on 49³. The [three additional seeds](results/bow_shock_shaped_seeds.csv)
ran through $t=16$ on 49³. The controls are archived MrCharlie runs.

### Early symmetry on 49³

We measure the maximum relative density mirror RMS over both angular
reflections within 15° of the axis out to $1.35R$. The interval
$7<t\leq16$ contains 1,764 steps per seed.

| Seed | Oblique | Settled | Shaped | vs. settled | vs. oblique |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 12345 | 1.206e−11 | 1.426e−12 | 1.426e−12 | 0.00% | -88.18% |
| 12346 | 3.404e−11 | 3.185e−12 | 3.185e−12 | 0.00% | -90.64% |
| 12347 | 2.252e−11 | 1.988e−12 | 1.988e−12 | 0.00% | -91.17% |
| 12348 | 8.223e−12 | 6.154e−13 | 6.154e−13 | 0.00% | -92.52% |

Each seed reproduced its settled and acoustic peak and the step
where it occurred. In seed order the peak steps were 1,605,
1,373, 1,462 and 1,539. The new adjustment started at
$t=11.1500$, $8.9595$, $10.8724$ and $11.5410$ on 25³ through
61³ respectively. All four 49³ runs started it on the same step,
after those early maxima. None exceeded its own peak during the
remaining steps through $t=16$. Only seed 12345 continued beyond
that time.

### Pressure and density agreement

Triples give **oblique / settled / shaped**. The
[intergrid differences](results/bow_shock_shaped_l1.csv) are
volume-weighted relative L¹ norms on the common partition.
Pressure is recovered from the conserved means. Each difference
is normalized by the finer grid's integral. The last column gives
the change in pressure difference from the [oblique
target](bow_shock_oblique.md) at `0d5380d`, in percentage points.

| t | Grids | Density L¹ (%) | Pressure L¹ (%) | Pressure vs. oblique |
| :--- | ---: | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.366768 / 2.366807 / 2.366734 | 9.989748 / 9.989553 / 9.989447 | -0.0003012 |
| 16 | 37³ → 49³ | 1.590177 / 1.590160 / 1.590220 | 6.743224 / 6.743063 / 6.742970 | -0.0002537 |
| 16 | 49³ → 61³ | 1.225344 / 1.225208 / 1.225092 | 5.179814 / 5.179202 / 5.178901 | -0.0009134 |
| 32 | 25³ → 37³ | 2.366483 / 2.366484 / 2.366466 | 9.989309 / 9.989047 / 9.989023 | -0.0002856 |
| 32 | 37³ → 49³ | 1.590042 / 1.590080 / 1.590091 | 6.742583 / 6.742494 / 6.742427 | -0.0001564 |
| 32 | 49³ → 61³ | 1.225374 / 1.225199 / 1.225165 | 5.180111 / 5.179355 / 5.179227 | -0.0008843 |

The pressure differences decrease with refinement and are smaller
than both controls in all six comparisons. The changes from settled
are small, between 0.000024 and 0.000301 percentage points.
The density differences also decreased on the coarsest and finest
pairs. On 37³ → 49³ they increased by 0.000059 and 0.000012
percentage points at $t=16$ and 32. There is no exact reference here.
Mesh ratios, time steps and noise patterns vary under refinement,
so these comparisons measure intergrid agreement.

In the [smooth wave checks](results/bow_shock_shaped_waves.csv)
the density L¹ errors and maximum errors matched settled exactly.
The limited orders were 1.61, 1.74 and 1.84 and the unlimited orders
were 2.05, 2.04 and 2.03. The uniform-flow maximum error was
$4.55\times10^{-15}$. These tests end at $t=0.25$, before the
new pressure treatment activates.

### Shock shape

At $t=32$ we compare the axial density closest to $1.12R$ with
the average of its four angular neighbors. Physical curvature
contributes to this measure of excess. The triples in both tables
give **oblique / settled / shaped**. We include the
[10–90% widths](bow_shock_dg.md#results-at-16-flow-times),
roughness and nose pressure deficits as additional checks.

| Mesh | Axial excess (%) | Standoff range / R | Shaped standoff / R |
| :--- | ---: | ---: | ---: |
| 25³ | 0.008783 / 0.008813 / 0.008853 | 9.97e−10 / 1.378e−9 / 7.142e−10 | 0.206033 |
| 37³ | 0.016766 / 0.016770 / 0.016770 | 5.56e−13 / 2.3e−13 / 1.56e−13 | 0.203567 |
| 49³ | 0.019966 / 0.019962 / 0.019958 | 5.838e−9 / 5.114e−9 / 5.221e−9 | 0.202426 |
| 61³ | 0.016677 / 0.016665 / 0.016651 | 7.176e−12 / 3.777e−12 / 3.616e−12 | 0.202000 |

| Mesh | Width (cells) | Roughness × 1000 | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: |
| 25³ | 1.4612 / 1.4612 / 1.4612 | 1.0257 / 1.0257 / 1.0258 | 9.634 / 9.634 / 9.634 |
| 37³ | 1.4769 / 1.4767 / 1.4766 | 0.5811 / 0.5811 / 0.5812 | 6.831 / 6.831 / 6.831 |
| 49³ | 1.3655 / 1.3655 / 1.3655 | 0.3801 / 0.3801 / 0.3801 | 5.256 / 5.256 / 5.256 |
| 61³ | 1.4384 / 1.4384 / 1.4384 | 0.2464 / 0.2464 / 0.2464 | 4.260 / 4.260 / 4.260 |

Relative to settled, 61³ axial excess fell from 0.01666483% to
0.01665052%. On 25³ it rose from 0.00881324% to 0.00885302%.
Roughness increased by 0.0059% on 25³ and 0.0024% on 37³.
The 37³ shock narrowed by 0.00015 cells. All other width changes
were below 0.00003 cells. The pressure deficits agree to the
precision shown.

### Other mirror peaks

The [histories](results/bow_shock_shaped_history.csv) include
quarter times and the exact peak steps for settled and shaped on
seed 12345. Rows ending at 16, 32 and 40 cover $7<t\leq16$,
$16<t\leq32$ and $32<t\leq40$, respectively.

| Mesh | Through t | Oblique | Settled | Shaped |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 5.042e−12 | 3.81e−12 | 3.81e−12 |
| 25³ | 32 | 6.764e−15 | 6.028e−15 | 5.273e−15 |
| 37³ | 16 | 5.466e−12 | 1.861e−12 | 1.861e−12 |
| 37³ | 32 | 5.09e−15 | 4.333e−15 | 4.728e−15 |
| 49³ | 16 | 1.206e−11 | 1.426e−12 | 1.426e−12 |
| 49³ | 32 | 8.741e−15 | 8.887e−15 | 8.864e−15 |
| 49³ | 40 | 8.347e−15 | 7.619e−15 | 8.619e−15 |
| 61³ | 16 | 2.95e−11 | 6.012e−12 | 6.012e−12 |
| 61³ | 32 | 7.957e−15 | 6.914e−15 | 7.74e−15 |

Each early peak matched the settled value. Later peaks increased
on 37³ and 61³ through $t=32$ and on 49³ over $32<t\leq40$ but
remained below $9\times10^{-15}$. The 61³ RMS at the sample
nearest $t=8.65$ stayed at $1.123\times10^{-12}$. At $t=26.25$
it rose from $4.951\times10^{-15}$ to $5.962\times10^{-15}$.

## Pressure adjustment

[Nguyen et al.](https://arxiv.org/abs/2310.01196) use continuation to
reduce artificial viscosity while adapting the mesh. [Schaal et
al.](https://arxiv.org/pdf/1506.06140#page=5) use a generalized minmod
parameter to limit DG slopes against differences of neighboring means.
In a different setting, [work on structural vibration](https://ntrs.nasa.gov/citations/19950024365)
distributes a change over time to reduce the residual oscillation
afterwards. We borrowed that idea for the transient response of the
shock. We found no direct precedent for the prescription below.

Keep the [acoustic startup](bow_shock_acoustic_startup.md#turning-off-the-extra-flux)
unchanged. Once it ends, monitor the same maximum over the completed
RK density updates. The incident density, speed and radius are all one.
Start advancing $x$ from zero on the first step satisfying

$$
\max_i |\rho_i^{n+1}-\rho_i^n| \leq \Delta t / 64.
$$

Increment $x$ by $\Delta t/2$ on that step and every following step,
capped at 2. Use the new value in both stages of the next step.
Define $y=x$ in the first part ($0\leq x\leq1$) and $y=x-1$ in the
second. Let $L=y^2(3-2y)$. Use $\boldsymbol{d}_0=(14,7,2)$,
$\boldsymbol{k}=(159,97,-113)$ and $\boldsymbol{v}=(10,0,26)$.
The three angular coefficients are

$$
\boldsymbol{d}=\begin{cases}
L\left[\boldsymbol{d}_0+(1-L)\boldsymbol{k}\right],
   & x\leq1,\\
\boldsymbol{d}_0+L(1-L)\boldsymbol{v},
   & x>1.
\end{cases}
$$

Both pieces have zero derivative at their endpoints and meet at
$\boldsymbol{d}_0=(14,7,2)$. The second piece returns to the same
limit at $x=2$. With $\boldsymbol{d}=(b,g,c)$, apply the adjustment
only to the radial pressure bound of the [oblique treatment](bow_shock_oblique.md),

$$
B = B_{\rm oblique} + \frac{q}{8192}\left[4 b f(1-f)-g f-c a\right].
$$

For the inner and outer column pressures $p_i,p_o$ and axial
direction cosine $n_x$, $q=\mathrm{clip}(2-2p_o/p_i)$,
$s=1-n_x^2$, $f=\mathrm{clip}(4s-1)$ and $a=1/[1+(16s)^2]$.
Clipping is to $[0,1]$. The three terms act in the 30°–45°
band, on the flanks and near the axis, respectively. The solver
computes the coefficients once per stage and reuses the existing
density reduction and ramp storage. There is no new cell history.
The mean, corner checks and shared face fluxes use the same rules.

The adjustment is bounded by $q(23+369/4)/8192<0.0141q$ for $q>0$
since $L(1-L)\leq1/4$. Here $B_{\rm oblique}=1+q(-1/2+3a/8+f/4)$.
The coefficient of $q$ lies between $-1/2$ and $-1/8$ because
$f>0$ implies $a<1/17$. Thus $0.485<B\leq1$ throughout the ramp,
including the temporary sign change of the nose term. This bounds
the slope multiplier alone. The explicit corner check still matters.

### Choosing the transient

We screened [unperturbed sectors](bow_shock_projected.md#screening)
with reflection and diagonal symmetry and $(N+5)/2$ radial layers.
We reused acoustic startup through $t=8$. We extended
the sector with the incoming state for approximate pressure comparisons.
It cannot measure mirror asymmetry. The full-grid tests started at
$t=0$ with the selected coefficients frozen.

We initially changed the residual threshold and duration alone.
With the settled coefficients $(12,6,1)$, a threshold of 0.05 and a
one-unit ramp gave 61³ ranges of $3.82\times10^{-10}$ and
$1.03\times10^{-11}$ in the two windows. At $1/64$ with a two-unit
ramp they rose to $4.81\times10^{-10}$ and $1.14\times10^{-11}$.
Using $(14,7,2)$ improved pressure agreement on every pair at both
times in the sector comparison. Shortening this ramp to one unit
brought the first 61³ range down to $3.12\times10^{-10}$ but left
the second at $1.24\times10^{-11}$.

We then estimated how the standoff **trace** responds to each
component of the transient. For each mesh and window, subtract
the first crossing position from every fourth step. Use finite
differences around the zero-transient case to estimate the change in
these traces and compute ranges *after* superposition. We normalized
the 25³, 37³ and 61³ predictions by the acoustic ranges except for
the two finer grids' final ranges, where we used the stricter settled
values. We minimized a smoothed maximum with a quadratic penalty on
coefficient size, varying penalty weights and allowing subsets of
coefficients to be zero. We tested rounded candidates with the
nonlinear sector solver and measured ranges using **every** step.

We also tried terms proportional to $2L-1$ in each pulse, allowing
different strengths early and late in each half. Using only the
first half with those extra terms and equal weights gave a
worst normalized range near 1.24. A second pulse made it possible
to change the late response separately from the initial adjustment.
Here are the six nonlinear sector checks. The columns are ranges
in units of $R$ at the indicated end times. Each window lasts four
flow times. The final column is the 61³ range that ruled out two fits.

| Nonzero transient coefficients | 25³, 32 | 37³, 28 | 37³, 32 | 61³, 28 | 61³, 32 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **5, chosen** | 7.142e−10 | 4.566e−11 | 1.564e−13 | 1.985e−10 | 3.617e−12 |
| 12 | 8.863e−10 | 5.750e−11 | 1.998e−13 | 1.272e−10 | 2.798e−12 |
| 12 | 6.288e−10 | 3.982e−11 | 1.059e−13 | 2.116e−10 | 4.585e−12 |
| 8 | 6.721e−10 | 4.291e−11 | 1.174e−13 | 2.454e−10 | 3.432e−12 |
| 9 | 6.636e−10 | 4.523e−11 | 1.835e−13 | 1.302e−10 | 3.167e−12 |
| 12 | 5.967e−10 | 3.611e−11 | 1.576e−13 | 1.687e−10 | 3.921e−12 |

All six lowered the approximate pressure differences at $t=16$
on all three mesh pairs. Four passed both windows on the three
standoff calibration grids. We chose the one with the fewest
nonzero coefficients, which needs no $2L-1$ terms.

The sector search is calibration on these meshes and windows. The
final tests check transfer to noisy, unsymmetrized runs on those
same meshes. They do not establish a general improvement at other
resolutions, in other windows or for physical unsteady flows.

## Numerical checks on MrCharlie

We used GCC 13, native optimization, OpenMP with two threads on
one physical core and floating-point contraction disabled. The
seven full runs used the same nine project headers as the older
comparisons, pinned at `1b83836`. The measurement build records every
step, exposes the noise seed, saves intermediate fields, reports
the transition time and prints wave errors at higher precision.

We also rebuilt the new standalone driver with the 18 project
headers from `b5379a2`. The corner tests include the
activation threshold, continuation after a residual rebound, both
halves of the ramp, the transition and final bound, vanishing
compression and the changes at the axis, band and flanks.

An independent 25³ replay through $t=32$ checked all eight corners
after each of 2,089,748 rescalings. There were no failures. The
minimum corner thermal fraction was 0.00100000000033, just above
the required 0.001. The final conserved means matched the
measurement build byte for byte. The same rebuild with
`--settled-viscosity` reproduced the archived 25³ final field
byte for byte as well.

The measurement and verification runs matched at 129 quarter times
on 25³ and at $t=0$ and $0.25$ on the other grids, excluding the
parallel mass and energy sums. All ten older options matched
their short reference diagnostics. AddressSanitizer and
UndefinedBehaviorSanitizer passed the corner checks and 33 short
11³ runs covering sphere, limited wave and uniform flow for all
eleven options. Leak detection was disabled.

Across the seven full runs, maximum absolute relative mass and
energy errors including boundary fluxes were $1.21\times10^{-13}$
and $8.62\times10^{-14}$. The minimum cell-mean thermal fraction
was 0.004478. Minimum snapshot density and pressure on the primary
grids were 0.97683 and 0.001500. We independently checked the range
and drift of all 34 windows in the primary histories and the peak
values and steps for all four seeds. A second export reproduced
all six tables and the figure byte for byte. Regenerating the six
previous comparison plots matched the archived images.

SHA-256 digests for the published and instrumented drivers follow.

~~~text
bfc0308cbbc8018e4778f6058685ee75f729316d596759d8795b53505f357fd1  bow_shock_dg.cpp
2336881ebbbe08770e7a0c168b0286cb028d155690279a2f07c8bd97b599f3e3  measure.cpp
~~~

## Reproduction

From the repository root use Bash, GCC 13, GNU sed, Python 3.10+
and Matplotlib. The analysis reads the archived acoustic startup tables
for the figure. The script regenerates the settled primary runs
for comparison and the seven new sphere runs. For a plot from
the checked-in tables alone use
`python3 benchmark/bow_shock_primitive.py benchmark/results --shaped`.

~~~sh
set -euo pipefail
repo=$PWD
export TMPDIR=/var/tmp
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 9b544f2:benchmark/bow_shock_dg.cpp > "$work/settled.cpp"
cp benchmark/bow_shock_dg.cpp "$work/shaped.cpp"
cd "$work"
export OMP_NUM_THREADS=2 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
unset BOW_SEED
for method in settled shaped; do
    cp "$method.cpp" source.cpp
    if test "$method" = settled; then
        sed -i "/^        bool const second = viscosity == Viscosity::settled/i\\        double const rate = Startup::settlingRate;" source.cpp
    fi
    sed -e '/^#include <cmath>/a#include <cstdlib>' \
        -e 's/std::mt19937 rng(12345)/std::mt19937 rng(std::getenv("BOW_SEED") ? std::atoi(std::getenv("BOW_SEED")) : 12345)/' \
        -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/c\            report((step + 1) * dt, trace);\n            if (!test \&\& step + 1 == 64*n \&\& steps>step+1) dump(prefix+"_16");\n            if (!test \&\& step + 1 == 128*n \&\& steps>step+1) dump(prefix+"_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const \&prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        -e '/^        else if (last \&\& second)/i\        if (last \&\& second \&\& settling.fraction == 0. \&\& change <= rate * dt)\n            std::cerr << std::setprecision(16) << "transition " << t << " rate " << change / dt << std::endl;' \
        -e 's/^        else if (last \&\& second)/        if (last \&\& second)/' \
        source.cpp > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option="--${method}-viscosity"
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = shaped; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/shaped_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" "$option" > "$p.log"
    done
done
./bow 11 .25 0 smooth/shaped_uniform 4 wave "$option" > smooth/shaped_uniform.log
for seed in 12346 12347 12348; do
    BOW_SEED="$seed" ./bow 49 16 1e-6 "data/shaped_49_$seed" 4 "$option"
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --shaped --work .
~~~
