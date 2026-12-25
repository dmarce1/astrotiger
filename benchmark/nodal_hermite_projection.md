# Reciprocal Hermite projection on both quadrature phases

The [first- and third-derivative update](nodal_hermite_odd.md) uses this
two-phase projection as its baseline. The results below describe the original
two-phase coefficients.

The independent James modes `jet1`, `jet2` and `jet3` now use the two
gravity centers of each cubic LGL element together. On the smooth sphere,
this reduced peak force error in all nine comparisons. Degree two gave
the lowest peak and RMS force errors at $32^3$. Higher degree alone
still does not ensure a better force.

The comparison uses the [previous projection](nodal_hermite_independent.md)
at `87f6fe9`. The measured builds differ in the gravity transfer header.
The release tests and all three stellar recovery checks were repeated
with the shared headers from `b0fdc84`. Both versions use fourth-order
Poisson, 24 symmetric cycles per grounded solve, and 8, 27 or 64 scalar
James applications per field.
The trilinear default, the single-solve `james1`–`james3` interpolation,
ordinary multipoles and the evolution equations are unchanged.

## Why the two phases matter

Each DG element is $2h$ wide. The LGL nodes near its first gravity center
have offsets $t=-1/2,\,1/2-1/\sqrt5,\,1/2+1/\sqrt5$ in units of $h$.
The first offset carries two separate endpoint traces of weight $1/6$.
Each interior point has weight $5/6$. The second center sees the reflected
pattern. Their alternating contribution can survive a filter that matches
only the average Taylor series. In particular, a single zero at the
alternating frequency does not cancel powers of the grid index multiplying
that mode.

Write $H_j(t)$ for the two-sided cardinal Hermite function for the $j$th
derivative, with $H_j(-t)=(-1)^j H_j(t)$. The two raw Taylor coefficients
are

$$
q^A_{jk}=\sum_t w_t H_j(t)t^k/k!,\qquad
q^B_{jk}=(-1)^{j+k}q^A_{jk}.
$$

Use the mean $q_{jk}=(q^A_{jk}+q^B_{jk})/2$ for the smooth response
$Q_j(z)=\sum_k q_{jk}z^k$, with $z=h\partial_x$. Suppress the difference
using the actual rows on adjacent centers. With unit shift $P$ and
$T=(2I-P-P^T)/4$, each factor $I-T$ averages neighboring phases with
weights $[1,2,1]/4$. Three factors give a sixth-order zero at the
alternating frequency. This makes the deposited moments agree through
power five separately at both interior centers, including the odd
derivative channels. The two phase responses can differ at power six.

[Sefusatti et al.](https://arxiv.org/abs/1512.07295) combine shifted
samples to remove odd Fourier images. [Almquist, Wang and Werpers](https://arxiv.org/abs/1806.01931)
study accuracy and adjoint interpolation at nonconforming interfaces.
We found no direct precedent for these LGL rows with independent James
solves. Here both phases are already available on the gravity grid.

## Matching the complete transfer

For each parity, use $\ell=0$ or $1$ and include $u=\ell+2$ when available.
Define $L=q_{\ell\ell}$, $m_k=q_{\ell,\ell+k}/L$,
$c=q_{u\ell}/L$, $\beta=c/4$, $p_k=q_{uk}-c q_{\ell k}$ and $A=\beta L$.
If $u$ is absent, take $c=\beta=0$ and omit the upper row. The
[one-dimensional interpolation rows](../include/nodal_reciprocal.hpp)
are

$$
B_\ell=H_\ell F_\ell/\sqrt L,\qquad
B_u=\frac{(H_u-cH_\ell)F_u+\beta H_\ell E}{\sqrt{p_u+A}}.
$$

For a uniform interior row, $E=z^2+O(z^8)$ and
$F_j=1+f_jz^2+b_jz^4+O(z^6)$. With the identity in place of the inverse,
the smooth coefficients returned at a knot are

$$
R_u=\frac{F_u^2(Q_u-cQ_\ell)+\beta F_u E Q_\ell}{p_u+A},\qquad
R_\ell=\frac{F_\ell^2 Q_\ell}{L}
       +(-c+\beta E/F_u)R_u.
$$

The term in $\beta$ in $R_u$ passes through $F_u$ once. Applying the
same two-pass correction to both terms biases the upper moments.
Requiring $R_j=z^j+O(z^{j+6})$ fixes two even terms per channel,

$$
\begin{aligned}
f_\ell &= (c-m_2)/2, &
b_\ell &= -(m_4+2f_\ell m_2+f_\ell^2+\beta)/2,\\
f_u &= -\frac{p_{u+2}+A m_2}{2p_u+A}, &
b_u &= -\frac{p_{u+4}+2f_u p_{u+2}+f_u^2 p_u+A(m_4+f_u m_2)}{2p_u+A}.
\end{aligned}
$$

The implementation builds the filters as $(1-T)^3$ times a cubic in $T$.
It expands the target series divided by $(1-T)^3$, using
$z^2=-4(T+T^2/3+8T^3/45)+O(T^4)$. For $F_j$ the free cubic term from
$(1-T)^{-3}$ is 10. We used 12 in the first-derivative channel to broaden
its response after comparing peak errors on this sphere. This choice was
tuned on the test problem. It leaves the matched moments unchanged. The
older empirical choice $\beta=c/4$ is retained.

Full rows have radius six. The radius is capped at one quarter of the
gravity width and decreases near the edges. Compact rows use fewer
averaging factors and shorter Taylor expansions. The last two centers
use local polynomial rows. The exterior half-cell uses only the value
channel in its outward direction, with up to seven interior points.
The full uniform moment proof applies where both passes fit. In particular
the $8^3$ DG run uses a $16^3$ gravity box with a maximum radius of four.
The [moment tests](../tests/test_nodal_gravity.cpp) use 64 centers per
axis. They check each phase, the upper smooth response through powers
six and seven, and the returned value and slope through power five.
Degree one still interpolates with cubics, so the last two powers include
the analytic cubic Hermite remainder.

## Reciprocity and storage

For every tensor component $\alpha$, use the same rows, including the
edge closures, in $s_\alpha=V^{-1}B_\alpha^TW\rho$ and
$\Phi=\sum_\alpha B_\alpha S s_\alpha$. Here $V=h^3 I$, $W$ holds
physical LGL volumes, and the symmetric James solver satisfies
$VS=S^TV$. Thus $W\Phi$ is a symmetric linear function of $\rho$, and
[the midpoint work identity](nodal_hermite_independent.md#discrete-work)
continues to hold without a global heat adjustment. Acceleration uses the
derivative of each return row. The knot moment identities describe the
transfer alone. They do not change the Poisson stencil's truncation error.

The two passes share the same one-dimensional tables. Their maximum
row length grows from 12 to 16 doubles, adding 256 bytes per element
position per stored channel. The implementation still reuses one scalar
hierarchy, one RHS and one screening workspace. Reverse lexicographic
component order accumulates the dominant potential last, reducing loss
of small contributions. In the degree-three oblique recovery test the
maximum density mismatch fell from $3.38\,10^{-14}$ in forward order to
$9.55\,10^{-15}$. The original $3\,10^{-14}$ tolerance was retained.

The [compact-source exchange test](nodal_hermite.md#reciprocity-and-smooth-field-accuracy)
measured relative defects of $2.41\times10^{-16}$, $3.40\times10^{-16}$
and $1.06\times10^{-16}$ in degree order. These are at roundoff, like
the [previous results](nodal_hermite_independent.md#accuracy-and-conservation).

## Smooth sphere

Use $M^3$ DG elements in a cube of width 3, $(2M)^3$ gravity centers,
$4\pi G=1$ and $\rho=\max(0,1-r^2)^4$. The [raw fields](results/nodal_hermite_projection_fields.csv)
include center derivatives after undoing the source scaling. The table gives
absolute errors on **all** DG nodes, including coincident traces and box
corners. The peak is the maximum over nodes and components. RMS is over
all three force components and all nodes with equal weight.

| $M$ | Degree | Old peak force | New peak force | Old RMS force | New RMS force | Old peak potential | New peak potential |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 9.716e-04 | 7.878e-04 | 1.517e-04 | 1.187e-04 | 3.434e-04 | 8.805e-05 |
| 8 | 2 | 2.622e-03 | 9.130e-04 | 3.604e-04 | 1.249e-04 | 1.017e-03 | 1.908e-04 |
| 8 | 3 | 2.645e-03 | 9.917e-04 | 3.624e-04 | 1.442e-04 | 9.683e-04 | 3.057e-04 |
| 16 | 1 | 5.763e-05 | 4.093e-05 | 3.608e-06 | 5.370e-06 | 3.019e-06 | 3.896e-06 |
| 16 | 2 | 7.581e-05 | 4.782e-05 | 9.016e-06 | 5.826e-06 | 1.513e-05 | 4.913e-06 |
| 16 | 3 | 7.428e-05 | 5.288e-05 | 8.668e-06 | 6.267e-06 | 1.413e-05 | 5.097e-06 |
| 32 | 1 | 2.345e-06 | 2.178e-06 | 1.921e-07 | 2.359e-07 | 3.026e-07 | 5.181e-07 |
| 32 | 2 | 3.318e-06 | 2.001e-06 | 2.134e-07 | 2.081e-07 | 3.442e-07 | 5.334e-07 |
| 32 | 3 | 3.325e-06 | 2.335e-06 | 2.157e-07 | 2.182e-07 | 4.755e-07 | 5.343e-07 |

At $32^3$ the peak force fell by 7.1%, 39.7% and 29.8% for degrees
one through three. RMS force changed by +22.8%, −2.5% and +1.1%.
The maximum potential error increased at this resolution for all three
degrees, and the individual center derivatives do not all improve.
This comparison isolates the effect of changing the transfers and
summation order with the Poisson stencil fixed. It cannot determine
how much of the remaining error a higher-order inverse would remove.

## Stellar checks

The [stellar samples](results/nodal_hermite_projection.csv) pair each
projection on the same hardware thread with the same hydro driver.
Both LLF and HLLC evolved five $8^3$ cases to $t=0.1$. These comprise
hydrostatic, expanding and translating stars plus two rotating stars
(explicit and recovered equilibrium).
The nonrotating stars took four SSPRK(10,4) steps each and the rotating
stars took five. On $16^3$, one HLLC step with automatic rotating balance
advanced the solution to $t=0.01$. All cases used CFL 0.24.

The additional [recovery checks](check_recovery.cpp) for each degree
covered an expanding star with zero binding correction, a scaled oblique
rotator, perturbations and outflow. The largest absolute profile mismatch
across the three degrees was $1.58\times10^{-14}$. Both fluxes preserved
the recovered discrete equilibrium bit for bit.

All 132 runs completed without retries, fallbacks, thermal shortfalls
or global binding corrections. Both reciprocal paths skip the binding
adjustment. Only the independent recovery check reads the zero correction
counter directly. The 66 scalar/SIMD pairs agreed to printed
precision on step, stage, interior and limiter counts, peak density
change and both balance errors. The two projections produce different
discrete equilibria, so limiter counts can change between projections.

| Maximum over the stellar runs | Old | New |
|---|---:|---:|
| Absolute equilibrium density drift | 4.108e-15 | 3.664e-15 |
| Relative mass balance error | 4.067e-16 | 5.723e-16 |
| Relative total energy balance error | 1.747e-15 | 1.467e-15 |

## Cost on Sagan

Each process used one pinned thread on a Ryzen 9 3900X with GCC 15.2,
FFTW 3.3.10, the SIMD smoother and the same scalar gravity library.
Both front ends used `-O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off`.
The SIMD driver used four lanes. Ratios divide new by old using unrounded
times. A ratio greater than one means the revised projection took longer.

### Repeated field solve

[Measurements](results/nodal_hermite_projection_solve.csv) give milliseconds
per evaluation of both potential and acceleration, including deposition,
Poisson, James screening and return. Both hardware threads of core 6 were
reserved, with only CPU 6 active. Other cores were shared. We ran the two
builds in old, new, new, old order. Each pass discarded one warmup and
measured six solves of the same smooth sphere at each degree and mesh,
alternating the independent and single-solve modes. The table reports
the median of twelve samples per entry. The single solve provides a
control for timing variation. Times in the CSV are in seconds.

| $M$ | Degree | Old jet | New jet | Ratio | Old single | New single | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 64.81 | 73.08 | 1.128 | 8.08 | 7.99 | 0.988 |
| 8 | 2 | 254.16 | 250.78 | 0.987 | 9.32 | 9.09 | 0.976 |
| 8 | 3 | 607.31 | 585.12 | 0.963 | 9.34 | 9.07 | 0.971 |
| 16 | 1 | 423.75 | 764.45 | 1.804 | 52.90 | 52.30 | 0.989 |
| 16 | 2 | 1691.90 | 2578.94 | 1.524 | 63.39 | 61.48 | 0.970 |
| 16 | 3 | 4022.32 | 6074.13 | 1.510 | 62.75 | 61.65 | 0.982 |

On $8^3$, the 1–4% decreases for degrees two and three are comparable
to the shifts in the single-solve control. The 13% increase at degree
one and all three increases of 51–80% on $16^3$ exceed those shifts.

The $8^3$ DG box uses up to 12 samples per row. The previous projection
used 10 samples at degree one and 12 at degrees two and three. On $16^3$
the new projection uses 16 samples for all degrees. Each extra sample
affects both the scatter and the return, and the innermost contractions
visit a cube of the row length. The number of Poisson solves is unchanged.

### Stellar evolution

Times below are seconds. Each $8^3$ row sums the ten cases (440 field
evaluations per projection). Each $16^3$ row covers one step (10 field
evaluations). Gravity includes the full field evaluation within each
stage. Hydro includes the rest of the advance. Setup and equilibrium
construction contribute only to `wall_s` in the raw CSV. The
`james_calls` column counts the scalar applications implied by the number
of stage evaluations and the selected degree.

| $M$ | Degree | Driver | Old hydro | New hydro | Old gravity | New gravity | Old advance | New advance | Gravity ratio | Advance ratio |
|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | scalar | 3.749 | 3.876 | 38.705 | 43.246 | 42.454 | 47.123 | 1.117 | 1.110 |
| 8 | 1 | simd | 2.409 | 2.385 | 41.274 | 44.031 | 43.682 | 46.416 | 1.067 | 1.063 |
| 8 | 2 | scalar | 3.535 | 3.529 | 144.544 | 139.306 | 148.080 | 142.836 | 0.964 | 0.965 |
| 8 | 2 | simd | 2.034 | 2.173 | 130.347 | 137.819 | 132.381 | 139.992 | 1.057 | 1.057 |
| 8 | 3 | scalar | 4.084 | 4.047 | 416.440 | 394.233 | 420.524 | 398.280 | 0.947 | 0.947 |
| 8 | 3 | simd | 2.456 | 2.376 | 410.489 | 376.253 | 412.944 | 378.630 | 0.917 | 0.917 |
| 16 | 1 | scalar | 1.156 | 1.122 | 6.056 | 9.632 | 7.212 | 10.754 | 1.591 | 1.491 |
| 16 | 1 | simd | 0.624 | 0.624 | 5.762 | 9.273 | 6.386 | 9.897 | 1.609 | 1.550 |
| 16 | 2 | scalar | 1.161 | 1.134 | 24.300 | 32.547 | 25.461 | 33.682 | 1.339 | 1.323 |
| 16 | 2 | simd | 0.629 | 0.617 | 22.812 | 33.737 | 23.441 | 34.354 | 1.479 | 1.466 |
| 16 | 3 | scalar | 0.930 | 1.123 | 44.122 | 78.962 | 45.052 | 80.085 | 1.790 | 1.778 |
| 16 | 3 | simd | 0.596 | 0.626 | 50.259 | 92.830 | 50.855 | 93.456 | 1.847 | 1.838 |

The $8^3$ runs alternated the first projection across cases and drivers.
On $16^3$ we ran the old batch first and then the new batch. Each sample
used the same CPU as its counterpart. Sibling threads and other cores
had concurrent jobs, so the single-sample ratios include load effects.
Use the repeated field results for comparisons of the operator itself.

## Reproduction

Build the [same release targets](nodal_hermite_independent.md#reproduction)
at `87f6fe9` and on the revised tree with `ASTROTIGER_JAMES=ON`. Use
`old` and `new` for the build directories below. Set `cpu` to an available
hardware thread. The [driver](nodal_hermite_timing.py) calls the old and
new builds `reference` and `jet` in its CSV. The archived runs call them
`old` and `new` and include additional thermal diagnostics. Use `--cases`
and `--control` to split the workload and `--repeats` for more trials.

```sh
taskset -c "$cpu" python3 benchmark/nodal_hermite_timing.py \
  new/nodal_star_multigrid new/nodal_star_multigrid_simd stellar.csv \
  --reference old/nodal_star_multigrid old/nodal_star_multigrid_simd \
  --cases 0 1 2 3 4 5 6 7 8 9 10
ctest --test-dir new -R '^(Gravity|NodalGravity|NodalHydro)\.' --output-on-failure
for d in 1 2 3
do
  ASTROTIGER_GRAVITY_HERMITE=jet$d taskset -c "$cpu" new/nodal_star_simd_checks
done
```

For the sphere and repeated solve, compile the field driver in each source
tree, substituting the matching build directory for `build`.

```sh
g++ -O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -DASTROTIGER_JAMES \
  -Iinclude benchmark/nodal_hermite_fields.cpp build/libgravity.a -lfftw3 -o build/fields
taskset -c "$cpu" build/fields timing > build/solves.csv
for d in 1 2 3
do
  taskset -c "$cpu" build/fields jet$d --rms
done
```

Omit `--rms` in the old tree. To collect its extra RMS column, apply the
same sum of squared component errors in `measure` as in the new driver,
leaving the old gain and component order intact.
