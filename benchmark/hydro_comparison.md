# Hydro ADER versus Runge–Kutta on MrCharlie

## Total-degree groups

This follow-up changes the hydro [hierarchy and mixed-mode rule](../README.md#hierarchical-limiter).
The earlier timing and filter runs below used independent directional
chains. All comparisons in this section used MrCharlie, the original
five-field Euler system on `ader`, and one worker. The smooth runs use the
original MMS, CFL factor 0.8 and the same interval $0\leq t\leq0.05$.
Rates use the relative $L_2$ error of all five fields on 16³ and 32³.

| Method | Earlier 32³ error | Grouped 32³ error | Earlier rate | Grouped rate |
|:---|---:|---:|---:|---:|
| RK3 | 2.533e-06 | 7.689e-06 | 2.811 | 2.458 |
| ADER3 | 2.005e-06 | 3.732e-06 | 2.788 | 2.798 |
| RK4 | 5.313e-08 | 5.952e-06 | 3.886 | 2.524 |
| ADER4 | 4.564e-08 | 3.669e-06 | 3.836 | 2.816 |

### Why the smooth error grew

We changed two decisions in stages on 16³. The first determines which
lower degrees to test. The second determines whether ordinary differences
and face differences must each agree across all axes before applying the
BSB relaxation. The counts below are cells out of 4,096 where the initial
limiter changed any density coefficient of the indicated degree by more
than $10^{-14}$. The last column is the final RK4 error after five steps.

| Hierarchy | Face comparison | Cubic | Quadratic | Linear | Relative $L_2$ |
|:---|:---|---:|---:|---:|---:|
| Directional chains | Within each axis | 3,273 | 0 | 0 | 7.854e-7 |
| Total degree | Within each axis | 3,273 | 2,532 | 771 | 3.264e-5 |
| Total degree | After both joint minmods | 3,273 | 2,536 | 771 | 3.424e-5 |
| Total degree | Pure modes only | 4,007 | 3,498 | 1,136 | 4.662e-5 |

Grouping alone exposed many smooth slopes to clipping. Combining both
sets of bounds jointly changed the error much less. With ordinary minmod
alone on mixed modes, the largest change to a quadratic density coefficient
rose from $2.01\times10^{-6}$ to $5.81\times10^{-5}$.

The time integrations above predate removal of the all-zero group
exception. Retesting the initial limiter on MrCharlie after that change
gave the same counts. The original profile has no all-zero cubic density
groups. A single axial cosine at 16³ triggered 512 cells, with no
quadratic or linear changes above the reporting threshold.

Of the 40,960 cubic density coefficients on the original 16³ grid,
6,016 changed by more than $10^{-14}$ across 3,273 cells. Only 22 of
those coefficients were set to zero. The fraction of cells affected
fell to 18,311/32³ and 85,526/64³ on finer grids. Each of the nine
nontrivial cubic modes has a smooth sinusoidal variation along each
axis used for limiting it. The face bound clips near a zero crossing
of that coefficient. The affected sets overlap only partially.

The limiter compares coefficients exactly for descent. The analytically
absent $xyz$ density mode contained projection roundoff. Setting just that
mode to zero in the 16³ initial data reduced the cells reaching degree
two from 4,016 to 3,273. Quadratic changes above the reporting threshold
fell from 2,536 to 2,018, while the 771 linear changes persisted.

### Offset periodic Sod and fast advection

Order three, 64² cells, 45° interface shifted by 0.27 cells in $x+y$,
CFL factor 0.8 and $t=0.06$. The density errors are final Lobatto-weighted
$L_1$ errors against the exact Riemann solution. Minimum pressures include
all Lobatto nodes after each completed step.

| Method | Earlier density error | Grouped density error | Grouped minimum pressure |
|:---|---:|---:|---:|
| RK3 | 0.012944 | 0.013653 | 9.94e-9 |
| ADER3 | 0.013129 | 0.013376 | 7.44e-9 |

The grouped limiter kept the cell means and left the existing positivity
pass in place. The maximum absolute drift of any globally averaged
conserved field stayed below $7\times10^{-14}$ in the grouped 0° and 45°
runs. The bilinear pressure test still reached $5.22\times10^{-9}$ after
one limiter call without a time step.

Of 240 grouped runs using the perturbations in the timestep study,
239 stayed at or below the starting density perturbation norm through
128 steps. In the 4³ ADER3 case at velocity 100 and CFL factor 1, the
ratio reached 881 at step 128. Extending that case to 512 steps gave
the following first steps above 1,000 times the starting norm.

| CFL factor | Earlier | Grouped |
|:---|---:|---:|
| 0.8 | No crossing | No crossing |
| 0.9 | No crossing | No crossing |
| 0.95 | No crossing | 378 |
| 1.0 | 227 | 129 |

The grouped ratio was 0.234 after 512 steps at 0.8. The threshold is
a diagnostic for this specific perturbation. It provides no general
stability guarantee.

## Earlier comparison with directional chains

**RK ran faster at all four orders. ADER used less memory.** At order
four ADER used about 44% of the peak memory and took 3.22 times as long.
The main difference at that order is the timestep. Each ADER4 step took
about 2.75 s, compared with 5.03 s for RK4, but the run needed 53 ADER
steps and only nine RK steps.

These runs use the hydro solver on `ader` based on `980dccf`.
Both methods use total-degree Legendre modes, Gauss–Legendre initial
projection, Gauss–Lobatto evolution, HLLC fluxes and periodic boundaries.
The original comparison used directional chains on primitive jumps
and the separate positivity checks in both methods.
The solver on this branch advances five conserved fields. Other work
on main added a sixth entropy field, different face storage and additional
safeguards. These timings do not include those changes.

## Equal physical time

Both methods advance the same 32³ initial state from 0 to 0.05 with the
last step clipped to the endpoint. The input is the original manufactured
profile at time zero. The source-free runs evolve the Euler equations
without the manufactured forcing. They measure wall time for the entire
evolution including signal speeds and stage combinations, excluding
setup, initialization and diagnostics. Peak RSS covers the **whole
process**, including initialization and HPX.

| Order | RK steps | ADER steps | RK s | ADER s | ADER / RK time | RK MiB | ADER MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 8 | 8 | 0.173 | 0.257 | 1.49 | 39.6 | 36.4 |
| 2 | 23 | 23 | 4.352 | 5.869 | 1.35 | 63.0 | 54.0 |
| 3 | 38 | 38 | 32.379 | 46.331 | 1.43 | 130.1 | 98.6 |
| 4 | 9 | 53 | 45.269 | 145.572 | 3.22 | 417.4 | 182.6 |

The table uses a CFL factor of 0.8 and the median of three independent
processes alternating the order of the methods. The largest integral drift
was 1.38e-14. [Individual measurements](results/hydro_transport_mrcharlie.csv)
include process peak RSS from GNU time in KiB. We used one HPX worker pinned
to CPU 20 on MrCharlie, an Intel Xeon Gold 5118 host, with GCC 13.3,
Release, native SIMD, double precision and APEX disabled. Other jobs
ran on separate cores. The measured ranges for RK4 and ADER4 were
43.02–51.41 s and 140.95–183.08 s. These results measure a shared host and a single worker.

### Storage and work

At order four each conserved field has 20 spatial modes. The implemented
ten-stage RK method stores the starting state, current state and all ten
increments. ADER retains one spatial state and 35 space-time modes per field.
On 32³ cells, including three coordinate arrays, persistent storage is
300.75 MiB for RK and 69.5 MiB for ADER. Both temporarily allocate another
80 MiB at initialization. RK also uses padded and face arrays during
stepping. ADER evaluates quadrature on a SIMD pack of cells at a time.

ADER4 performs three local Picard sweeps and one volume correction.
Each pass uses 625 space-time points per cell, then the corrector solves
one set of interface problems. RK4 uses 125 spatial points per cell per
stage. The larger step bound for RK4 reduces the total work on this case.
The MMS runs additionally evaluate analytic forcing, which costs more
for the wider spectrum. Their single-run times are in the CSV for context.

## Timestep selection

For order $N$ (polynomial degree $N-1$) and CFL factor $f$, the Cartesian
step on the uniform mesh is

$$
\Delta t = \frac{f C}{(2N-1)\sum_d \max_{i,q}(|u_d|+c_s)_{i,q}/\Delta x_d}.
$$

The sum is over directions. Each maximum is over all cells and spatial
quadrature nodes of this periodic block. The maxima need not occur in the
same cell. The directional sum follows
[Dumbser et al., Eq. 19](https://arxiv.org/pdf/1808.03788#page=9).
A Euclidean norm would give a step $\sqrt{3}$ times as large for three
equal speeds on a cubic grid.

`beginStep()` gives the reference value at $f=1$. The MMS and hydro benchmark
default to $f=0.8$. The limited order-three Sod driver uses the full
reference step. $C=1$ for ADER and for RK orders one to three. For
[SSPRK(10,4)](https://ketch.github.io/numipedia/methods/SSPRK%2810%2C4%29.html),
$C=6$ is the SSP coefficient. Absolute stability also depends on the DG
spectrum. The reference step alone does not ensure stability.

| Order | RK linear limit on f | ADER linear limit on f | RK suggested f | ADER suggested f |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.000 | 1.000 | 0.8 | 0.8 |
| 2 | 1.000 | 1.000 | 0.8 | 0.8 |
| 3 | 1.049 | 0.854 | 0.8 | 0.8 |
| 4 | 0.527 | 0.728 | 0.45 | 0.65 |

The suggested values are starting points for tests with the limiter off.
The [linear estimates](results/hydro_cfl_linear.csv) use the 1D constant-speed
upwind DG symbol. For orders two through four, the ADER limits on
$\nu = a\Delta t/\Delta x$ agree with 0.3333, 0.1708 and 0.1039 in
[Bonafini, Torlo and Gaburro, Table 2](https://arxiv.org/pdf/2602.09198#page=9).
The fourth-order RK limit is about 0.4519, giving $f=7\nu/6$.

For reproducibility, in the Legendre basis take
$A_{ij}=(2i+1)(2\mathbf{1}_{j<i,\,i-j\text{ odd}}-1+(-1)^i e^{-\mathrm{i}\theta})$.
The RK amplification matrix is $R(\nu A)$ with the RK stability polynomial.
For the ten-stage method, $R(z)=(1+18w+6w^2)/25$, $w=(1+z/6)^5$.
For ADER the local polynomial translates exactly under linear advection,
so its step matrix is
$I+\nu A\sum_{j=0}^{N-1}(-2\nu D)^j/(j+1)!$ with $D$ the modal derivative on
$[-1,1]$. The scan used 2,049 phases from 0 to $\pi$ and bisected on the
largest spectral radius being at most $1+10^{-10}$. These numbers describe
linear modes, with no general guarantee for nonlinear shock problems.

An [earlier control](results/hydro_integrators_gll_mrcharlie.csv)
with no limiting measured 62.68 s for RK4 and 178.92 s for ADER4 at the smaller factors. Its 0.8
timings also used different cores and host loads. Differences between
series therefore include more than the cost of the limiter.

The [Euler stress checks without limiting](results/hydro_cfl_mrcharlie.csv) start from independent
density perturbations of amplitude $10^{-6}$ at projection nodes, with seed
519, mean density 1 and pressure 0.6. The zero-velocity cases perturb
pressure and x momentum by the same amount to excite an acoustic wave.
The fast case keeps pressure fixed and advects the perturbation along x
at speed 100. The grid has 64 cells in 1D or 4³ cells in 3D. The recorded
ratio is the Euclidean norm of all perturbed density coefficients relative
to the initial value. Each case ran for 128 steps or stopped above 1,000.

At $f=0.8$, RK4 and ADER4 crossed that threshold after 4 and 42 steps in
1D and after 5 and 66 steps in fast 3D flow. At rest in 3D both decayed,
even for $f=1$. Here the three sound speeds contribute to the denominator.
In fast axial flow one direction dominates and the restriction approaches
the 1D case. ADER3 also failed at $f=1$ in 1D and in fast 3D flow.
With [limiting enabled](results/hydro_cfl_limited_mrcharlie.csv),
all 720 runs (240 per limiter) completed 128 steps without exceeding
the initial density perturbation norm. Initial norms are taken after the initial limiter. A limiter
can damp precisely the modes that made the linear test unstable.
These checks do not establish a maximum nonlinear timestep.

For the original manufactured solution at order four, raising $f$ from
0.8 to 1 changed the 16³ → 32³ rates from 3.886 / 3.836 to 3.862 / 3.820 (RK / ADER). The corresponding 32³ error ratios at 1 relative to 0.8 were 1.015 / 0.963. I would keep 0.8 for this smooth 3D study. Recheck
accuracy and admissibility before raising it for other problems.

## How the limiter combines axes

For $xy$ the $x$ stencil takes differences of $y$ coefficients. The $y$
stencil takes differences of $x$ coefficients. Each uses the two
[Burbeau, Sagaut and Bruneau candidates](https://congress2.cimne.com/eccomas/proceedings/eccomas2000/pdf/93.pdf#page=8)
described in the [limiter notes](../README.md#hierarchical-limiter).
The two stencils always read the original data. We tested three ways of
combining their results.

* **Directional** uses the Euler characteristics of each coordinate
  direction and averages the corrections in conserved variables.
* **Primitive** in this earlier comparison uses directional chains. It holds the
  primitive Jacobian fixed at the central mean. Every axis sees the
  same components. Minmod retains the most restrictive result for
  each component before the inverse transform.
* **Rotated** uses one characteristic frame per cell with the same
  minmod rule across axes. The direction comes from the strongest
  spatial variation of the normalized Euler fields.

[Shen and Parsani](https://arxiv.org/abs/2105.10106) use a single
density-gradient direction in multidimensional WENO reconstruction.
The experiment here combines that single-frame idea with
[Di Zenzo's multichannel gradient](https://doi.org/10.1016/0734-189X%2886%2990223-9).
I found no exact precedent for the choice of Euler channels below.

For each spatial axis form the jump between neighboring cell means and
linearize at the central mean. Put the following dimensionless components
in one column of $G$, omitting the common $1/(2h)$ factor on a uniform grid.

$$
\left(\frac{\delta u}{c},\;
\frac{\delta\rho}{\rho}-\frac{\delta p}{\rho c^2},\;
\frac{\delta p}{\rho c^2}\right).
$$

In 3D the velocity part has three entries, so $G$ has five rows and three
columns. Each row $g_j^\mathsf{T}$ measures how one field changes in
space. Moving one unit in direction $n$ gives a linearized change
$g_j\cdot n$. Stacking those changes gives $Gn$.

### Why the leading eigenvector gives the direction

Write $Gn=(v,H,P)$ in the order above. Split the velocity change into
the normal component $v_n=v\cdot n$ and tangential vector $v_t=v-v_n n$.
The prototype uses acoustic amplitudes $a_\pm=(P\pm v_n)/2$. To give
normal and tangential velocity the same weight, count each acoustic
square twice. Then

$$
2a_-^2+2a_+^2+H^2+\lVert v_t\rVert^2
= P^2+H^2+\lVert v\rVert^2
= \lVert Gn\rVert^2
= n^\mathsf{T}(G^\mathsf{T}G)n.
$$

This is a choice of dimensionless weights. If the jump were fixed,
rotating the wave decomposition would leave this sum unchanged. The
spatial jump $Gn$ varies with $n$. With the raw half-scaled acoustic
amplitudes and unit weights on every wave, the objective would also
depend on $v_n^2$ and the eigenvector argument would no longer hold in
general.

Expand $n=\sum_i b_i e_i$ in orthonormal eigenvectors of the symmetric
matrix $G^\mathsf{T}G$. The score becomes $\sum_i\lambda_i b_i^2$.
Since $n$ has unit length, the weights $b_i^2$ sum to one. This weighted
average cannot exceed the largest eigenvalue. Choosing its eigenvector
attains the bound. Either sign works, and a tie leaves a whole subspace
of maximizing directions.

For example, let the only nonzero rows be a pressure gradient $(1,1)$
and an entropy gradient $(1/2,-1/2)$. Along $x$ the score is
$1^2+(1/2)^2=1.25$. The direction $(1,1)/\sqrt{2}$ scores 2, while the
perpendicular direction scores 0.5. Those are the two eigenvalues of
$G^\mathsf{T}G$.

The prototype estimates this direction by scaling the Gram matrix by
its largest diagonal, squaring three times and normalizing the row with
largest diagonal in the eighth power. This cheap approximation is exact
for a nonzero rank-one gradient. For nearly tied leading eigenvalues it
can select a different eigenvector. Flat cells use the first coordinate
axis. The normal is cached in unused mean slots of the stage workspace.
The tangent basis follows [Duff et al.](https://jcgt.org/published/0006/01/01/).

### Mixed-mode diagnostic

For the original third-order profile on $32^3$ cells, reprojecting the
directionally averaged $xy$ mode into both frames violated at least one
signed characteristic bound in 15,206 cells at absolute tolerance
$10^{-13}$. The largest excess was $2.46\times 10^{-8}$.
Forcing one common reduction factor on every wave satisfied all bounds
but erased the entire mode in 136 cells and changed the array of
mixed coefficients by 8.78% in relative L2.

A separate projection test intersected the feasible pressure intervals
first, then clipped each velocity to its allowed interval at that pressure,
with independent contact and transverse bounds. With
$P=\delta p/(\rho c^2)$ and $v_d=\delta u_d/c$, let $[a,b]$ and $[c_1,d_1]$
bound $(P-v_d)/2$ and $(P+v_d)/2$ and let $[l,r]$ bound $v_d$ as a shear
in the other frame. Each signed bound spans zero and the limited candidate.
Intersect $[a+c_1,b+d_1]$, $[2a+l,2b+r]$ and $[2c_1-r,2d_1-l]$ across
axes. At the nearest feasible pressure, intersect $[l,r]$ with
$[P-2b,P-2a]$ and $[2c_1-P,2d_1-P]$. This reduced the change to 0.0234%
with zero violations and no erased modes in that test. This
[diagnostic](results/hydro_mixed_mrcharlie.csv) only evaluates the
initial projection, with no time evolution.

### Shock and smooth-flow checks

[Offset Sod results](results/hydro_shock_mrcharlie.csv) use $64^2$
cells, order three, $f=0.8$, $\gamma=5/3$ and $t=0.06$.
The initial discontinuities are shifted by 0.27 cells in the periodic
coordinate $x$ or $x+y$. L1 errors integrate the absolute error against
the exact Riemann solution at the final Lobatto nodes with quadrature
weights. Extremes cover all completed steps. In the tilted test every
variant approached zero pressure during the initial transient.
The spatial limiter now leaves a margin of $\sqrt{\epsilon}$ in its
rescaling factor when it hits the pressure boundary. Earlier tests
without the margin reconstructed pressures as low as $-1.52\times10^{-15}$.

| Limiter | 45° density L1 RK / ADER | 45° max pressure RK / ADER | Original 3D order-three MMS L2 at 32³ RK / ADER |
| --- | ---: | ---: | ---: |
| Primitive | 0.012944 / 0.013129 | 1.2006 / 1.2324 | 2.533e-06 / 2.005e-06 |
| Directional | 0.012561 / 0.012204 | 1.1774 / 1.2106 | 1.955e-06 / 1.635e-06 |
| Rotated | 0.012586 / 0.012192 | 1.1314 / 1.1753 | 1.812e-06 / 1.606e-06 |

The rotated frame reduced the original 32³ smooth error relative to the
primitive frame at orders two through four for both integrators. At order
four, ADER went from $4.56\times10^{-8}$ to $3.89\times10^{-8}$. The
directional average was slightly better in that case at $3.88\times10^{-8}$.
Only the single-frame methods enforce all their selected component bounds
after combining axes. Neither enforces every coordinate characteristic bound.

On the 45° shock, the rotated frame reduced ADER's density error by 7.1%
relative to primitive jumps. The tilted minimum pressures were between
$6.2\times10^{-9}$ and $1.4\times10^{-8}$ across the six runs, well below
the low initial pressure of 0.1. On the shifted axis-aligned shock, primitive
jumps kept that minimum at 0.1 while rotated characteristics dipped to
0.0843 with RK and 0.0894 with ADER. Positive pressure alone is a weak
criterion for shock quality.

The [trial measurements](results/hydro_integrators_limited_mrcharlie.csv)
include both alternate limiters and the first primitive-jump run, before
the pressure margin adjustment. Single MMS runs include the cost of
analytic forcing. In a few long accuracy runs, CPU entries with an arrow
record a move to another logical CPU to free cores for concurrent work.
All source-free trials stayed pinned. The [per-field errors](results/mms_hydro_filters_limited_mrcharlie.csv)
compare all three versions over the same physical interval.

### Validation of the earlier runs

The Release build passed 573 CTest cases on MrCharlie. The seven targeted
ADER and subgrid tests passed with AddressSanitizer and UndefinedBehaviorSanitizer
on the test sources, with release dependencies and leak detection disabled.
The limiter tests cover supported off-center quadratic maxima and minima.
They do not imply preservation of all smooth extrema. For the unshifted
64² periodic Sod case at $t=0.125$, both methods kept positive density and
pressure at the Lobatto nodes of all saved states. The largest absolute
integral drift was below $5\times10^{-14}$.

## Comparison of the two filters

Both profiles start with seeded random noise and apply a raised cosine
$w(r)=(1+\cos(\pi r))/2$ for $r<1$ and zero otherwise. The mean is prescribed
separately. Let $K^2=k_x^2+k_y^2+k_z^2$.

| Filter | Squared radius | Real sine/cosine pairs | Shortest spatial wavelength |
| --- | --- | ---: | ---: |
| `original` | $(k_t^2+K^2)/3$ | 16 | $1/\sqrt{2}$ |
| `wide` | $k_t^2/3+K^2/9$ | 103 | $1/\sqrt{8}$ |

The original spectrum uses a 3⁴ FFT. The wider one retains the random
phases of the shared waves, gets the additional waves from a 3 × 5³ FFT
and normalizes each primitive field to the original RMS fluctuation
over the full space-time period. Density RMS is 0.024111 for both.
In the wide case 10.81% of the density variance lies in waves with a
second harmonic on at least one spatial axis. Both profiles retain at
most one temporal cycle. Products in the conserved variables and forcing
can generate higher harmonics. The same continuous field is sampled on
each mesh. Wavelengths do not scale with mesh width.

[Errors and rates by field](results/mms_hydro_filters_limited_mrcharlie.csv)
use an independent five-point Gauss rule per axis. The rates below compare
aggregate relative L2 errors from 16³ to 32³ at $t=0.05$, $f=0.8$.

| Order | Original RK | Wide RK | Original ADER | Wide ADER | Wide / original error at 32³ RK / ADER |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.985 | 0.962 | 0.991 | 0.988 | 1.50 / 1.47 |
| 2 | 1.775 | 1.822 | 1.767 | 1.836 | 1.76 / 1.88 |
| 3 | 2.811 | 2.875 | 2.788 | 2.927 | 3.81 / 3.75 |
| 4 | 3.886 | 3.938 | 3.836 | 4.076 | 7.40 / 7.15 |

At order four the primitive-limited original profile gave relative L2 errors of 5.313e-08 / 4.564e-08 (RK / ADER). The wider profile gave 3.933e-07 / 3.265e-07. Shorter wavelengths increase the error at a fixed width. The direction of the rate change depends on order and resolution.

### Why a measured rate can fall short

For $E_h=C_h h^N$ the two-level rate is
$N-\log_2(C_{h/2}/C_h)$. A rise of just 8% in the scaled error
reduces the rate by 0.11. [NASA's grid convergence guide](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html)
uses the leveling off of that scaled error as an asymptotic check.
The short-time errors differ by field. At order two on the original 16³ → 32³ pair the density rates were 1.577 / 1.590 and the energy rates were 2.125 / 2.150 (RK / ADER).

| Order | With primitive limiting, 16³ → 32³ RK / ADER | 32³ → 64³ RK / ADER |
| ---: | ---: | ---: |
| 1 | 0.985 / 0.991 | 0.993 / 0.997 |
| 2 | 1.775 / 1.767 | 1.909 / 1.894 |
| 3 | 2.811 / 2.788 | 3.001 / 2.967 |
| 4 | 3.886 / 3.836 | unmeasured |

The earlier directional averaging test gave 1.396 for ADER2 on 8³ → 16³,
below the 1.5 check. Primitive jumps gave 1.685 on that pair. The check
uses the same threshold throughout. The wide order-four rates above five
on the coarsest pair reflect a large error on the 8³ mesh.

### Earlier controls without limiting

[Results for Lobatto evolution](results/mms_hydro_filters_gll_mrcharlie.csv)
provide a separate comparison before enabling the limiter.

For the original Gauss–Lobatto order-two case, going to 32³ → 64³ raised the
rates to 1.911 and 1.910 at $t=0.05$. Keeping the 16³ → 32³ pair and integrating
to $t=0.20$ gave 1.977 and 1.981. This is consistent with a transient
in the spatial error. [Chalmers and Krivodonova](https://arxiv.org/pdf/1501.02851#page=13)
analyze decaying projection transients for linear DG advection. That mechanism
is plausible here, though the experiment does not uniquely identify the
source of the transient in forced Euler flow.

### Gauss–Legendre control without limiting

The original comparison was already running when the solver switched to
Gauss–Lobatto. The [control timings](results/hydro_integrators_gl_mrcharlie.csv)
and [refinement data](results/mms_hydro_refinement_gl_mrcharlie.csv) use
Gauss–Legendre throughout. The rates below are specific to that calculation.

| Order | 16³ → 32³ RK / ADER | 32³ → 64³ RK / ADER | 16³ → 32³ with half the timestep RK / ADER |
| ---: | ---: | ---: | ---: |
| 1 | 0.987 / 0.991 | 0.994 / 0.997 | 0.986 / 0.989 |
| 2 | 1.887 / 1.878 | 1.911 / 1.910 | 1.888 / 1.882 |
| 3 | 2.887 / 2.879 | 2.939 / 2.946 | 2.887 / 2.882 |
| 4 | 3.883 / 3.888 | 3.959 / 3.954 | 3.883 / 3.883 |

The finer pair is useful for validation. Halving the CFL factor on the
original pair changed every aggregate rate by less than 0.005. Time
discretization is unlikely to explain a shortfall near 0.1 in those runs.

## Reproduction

Build both targets in Release mode. Set `cpu` to an available logical CPU.
Change `method`, `order`, `--filter` and `--cfl` for each case. Set both
widths equal when measuring the peak RSS of a single MMS grid.
`--timing` sends mode, method, order, width, endpoint, factor, steps and
evolution seconds to stderr. Standard output contains errors and rates.

```sh
cmake --build build --target hydro_benchmark mms_convergence
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cpu=20
method=ader
order=4
/usr/bin/time -f '%M KiB' taskset -c "$cpu" ./build/hydro_benchmark \
    --integrator="$method" --order="$order" --cfl=0.8 --final-time=0.05 \
    --hpx:threads=1 --hpx:use-process-mask
taskset -c "$cpu" ./build/mms_convergence --mode=hydro --integrator="$method" \
    --order="$order" --min-width=16 --max-width=32 --filter=wide \
    --cfl=0.8 --final-time=0.05 --fields --check --timing \
    --hpx:threads=1 --hpx:use-process-mask
```
