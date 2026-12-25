# Independently solved reciprocal Hermite gravity

Set `ASTROTIGER_GRAVITY_HERMITE` to `jet1`, `jet2` or `jet3` in either nodal
stellar driver. Each tensor derivative gets its own symmetric James solve.
For degree one the eight components are the potential and its $x,y,z,xy,xz,yz,xyz$
derivatives. Degrees two and three include all multi-indices through two or
three **per coordinate**, giving 27 or 64 components. Use `james1`, `james2`
or `james3` to derive all derivatives from a single field. The trilinear default
and [ordinary multipole options](nodal_hermite.md) are unchanged.

```cpp
nodal::HermiteOptions const options{.degree = 2, .james = true, .independent = true};
nodal::IsolatedGravity gravity(side, length, G, 24, true, options);
gravity.solve(density, phi, acceleration);
```

The independent solves use **projected density derivatives**. Directly
sampling derivatives of the DG polynomial would break the adjoint relation
with a shared Hermite interpolant. The projected data approach scaled
derivatives for smooth densities in the interior. At a discontinuity the
projection includes neighboring elements. Use the assembled potential
and its differentiated interpolant for the physical DG field.

## Discrete work

For each multi-index $\alpha$, form a tensor product $B_\alpha$ of the
[one-dimensional transfers](../include/nodal_reciprocal.hpp). Each maps one
grid component to its contribution to the DG potential. Let $W$ be the
physical LGL volume matrix, $V=h^3 I$ the gravity volumes and $S$ the fixed
symmetric [James inverse](nodal_gravity.md), including screening. Compute

$$
s_\alpha=V^{-1}B_\alpha^T W\rho,\qquad
u_\alpha=S s_\alpha,\qquad
\Phi=K\rho=\sum_\alpha B_\alpha u_\alpha,\qquad
\mathbf g=-\sum_\alpha (\nabla B_\alpha) u_\alpha .
$$

Each summand in $WK$ is symmetric because $VS=S^T V$. This holds for
the actual boundary rows and a finite number of symmetric cycles.
Consequently the existing midpoint mass work satisfies

$$
\Delta\left(\tfrac12\rho^T W\Phi\right)
= \tfrac12(\Delta\rho)^T W(\Phi^0+\Phi^1).
$$

The equilibrium construction and every live stage use the same field map.
The [stellar update](../include/nodal_stellar.hpp) skips `balanceBinding`.
No global thermal correction is needed. The stage and Runge–Kutta energy
updates are unchanged.

The solver deposits one component into the multigrid right-hand side,
solves it, and adds its contribution immediately. All components reuse
one scalar hierarchy and one James screening workspace. Only the
one-dimensional tables grow with degree, as $O((n+1)M)$ for $M$ elements
per side. Potential-only requests skip the gradient contractions.

## Constructing the derivative projections

The following coefficients, measurements and benchmark tables describe
the original implementation. For the current `jet1`–`jet3` filters and a
direct comparison see [the two-phase projection](nodal_hermite_projection.md).

Let $H_j$ be the piecewise Hermite basis on unit grid spacing for the
$j$th derivative at a knot, with physical data scaled by $h^j$.
The polynomial degree on each interval is $2n+1$. The two gravity
centers of each cubic DG element see different quadrature phases.
Average their Taylor moments for the deposited source. Reflection makes
$q_{jk}=0$ when $j+k$ is odd. Otherwise, using the left basis on $[0,1]$,

$$
q_{jk}=\frac{1}{k!}\left[
\frac{H_j(1/2)(1/2)^k}{3}
+\frac56\sum_{t=1/2\pm1/\sqrt5} H_j(t)t^k\right].
$$

For each parity take $\ell=0$ or $1$. If $u=\ell+2\le n$, define
$c=q_{u\ell}/q_{\ell\ell}$, $p_k=q_{uk}-c q_{\ell k}$ and $\beta=c/4$.
Otherwise use $c=0$ and omit the upper row. The gain $g$ normalizes
the leading moment. The coefficient $a$ controls the next even term
in the deposit and return.

$$
g_\ell=1/q_{\ell\ell},\qquad
a_\ell=(q_{\ell,\ell+2}/q_{\ell\ell}-c)/2,\qquad
g_u=1/(p_u+\beta q_{\ell\ell}),\qquad
a_u=g_u(p_{u+2}+\beta q_{\ell,\ell+2})/2 .
$$

For degree one this gives gains $1,40$ and coefficients $1/80,17/720$.
For higher degrees the code tabulates the moments at $\beta=0$ and
applies the adjustment when building the rows.

With unit shift $P$, set $T=(2I-P-P^T)/4$. The even filters suppress
the alternating grid mode. The second difference $E$ has the leading
term $(h\partial_x)^2$ with zero fourth-order term.

$$
F_a=\begin{cases}
I+4aT-(1+4a)T^3 & n=1,\\
I+4aT-(4+12a)T^3+(3+8a)T^4 & n=2,3,
\end{cases}
\qquad E=-4T(I-T)^2(I+7T/3).
$$

$$
B_\ell=\sqrt{g_\ell} H_\ell F_{a_\ell},\qquad
B_u=\sqrt{g_u}\left[(H_u-cH_\ell)F_{a_u}+\beta H_\ell E\right].
$$

Subtracting the lower moment isolates a derivative. The $E$ term
increases its response without restoring that lower moment. The initial
choice $\beta=0$ passed exchange tests but failed the $8^3$ rotating
equilibrium iteration at degrees two and three. The tested $\beta=c/4$
is an empirical choice. Reciprocity alone does not guarantee a useful
field or convergence of the equilibrium iteration.

In the interior the leading source for $(i,j,k)$ is
$h^{i+j+k}D^{(i,j,k)}\rho/\sqrt{g_i g_j g_k}$. Near the boundary,
local polynomials on up to five centers supply $I-a(h\partial_x)^2$
and $(h\partial_x)^2$ in place of $F_a$ and $E$. The outer half-cell
uses only the value component along its outward axis. Deposition uses the
literal transpose of all these rows, including coincident DG traces.

[Hardy et al., §2.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4325600/)
use paired transfers for multilevel Hermite electrostatics.
[Stable and Accurate Filtering Procedures](https://doi.org/10.1007/s10915-019-01116-9)
discusses cancellation of the alternating mode, and
[work on spline quasi-interpolants](https://www.sciencedirect.com/science/article/pii/S037704271300054X)
uses finite differences to correct interpolation data. We found no direct
precedent for this combination of projected LGL derivatives and independent
symmetric James solves.

## Accuracy and conservation

The [exchange experiment](nodal_hermite.md#reciprocity-and-smooth-field-accuracy)
on Sagan measured the following relative defects. The force columns give
the maximum absolute error of any acceleration component on all DG nodes
of the smooth sphere. The single and independent fields use the same
fourth-order stencil and 24 symmetric cycles per grounded solve.

| Degree | Independent exchange defect | Single, 8³ | Independent, 8³ | Single, 16³ | Independent, 16³ | Single, 32³ | Independent, 32³ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7.15e-16 | 7.71e-4 | 9.72e-4 | 5.98e-5 | 5.76e-5 | 2.44e-6 | 2.34e-6 |
| 2 | 2.62e-16 | 8.41e-4 | 2.62e-3 | 6.02e-5 | 7.58e-5 | 2.43e-6 | 3.32e-6 |
| 3 | 1.25e-16 | 8.45e-4 | 2.64e-3 | 6.04e-5 | 7.43e-5 | 2.43e-6 | 3.32e-6 |

The [sphere results](results/nodal_hermite_fields.csv) use a cube of
width 3, $4\pi G=1$, and $\rho=\max(0,1-r^2)^4$. They include potential
errors and a separate comparison of the rescaled center solutions with
analytic derivatives before gathering. Blank entries denote components
that were never solved separately. With `jet3` the maximum $zzz$ error
decreased from 0.322 to 0.0518 to 0.0102 and the $xyz$ error from
0.0162 to 0.00204 to 0.000344. The assembled force converged in every
case. Only `jet1` improved on the corresponding single-solve force at
$32^3$, by about 4%. Use the single solve when only nodal potential and
acceleration are needed on comparable meshes.

The [stellar runs](results/nodal_hermite_independent.csv) cover all 66
scalar/SIMD pairs. The step and stage counts, DG interior and limiter
counts, peak density change, mass balance and energy balance agreed
within each pair to printed precision. All 132 runs finished without
retries or fallbacks. The two gravity models produce different discrete
fields, so limiter counts can change between models.

| Maximum over all runs for each method | Single | Independent |
|---|---:|---:|
| Equilibrium density drift (absolute) | 3.44e-15 | 3.44e-15 |
| Relative mass balance error | 2.75e-16 | 4.31e-16 |
| Relative total energy balance error | 2.03e-15 | 3.18e-15 |

The [recovery checks](check_recovery.cpp) additionally require exactly
zero binding correction for a live expanding star and exercise an
obliquely rotating equilibrium, perturbations and boundary outflow.
They passed for all three independent degrees with LLF and HLLC. The
[gravity tests](../tests/test_nodal_gravity.cpp) include full and padded
boxes, coincident traces, high-frequency source data, polynomial moments
and sphere refinement.

## Timings

The measured solver sources are from `a642e4a`. Both builds used GCC with
`-O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off` and FFTW 3.3.10.
All ratios divide independent time by single-solve time at the same degree.
Each driver used one pinned thread and the same SIMD multigrid smoother.
Here $M$ is the number of DG elements per axis. The gravity mesh is $(2M)^3$.

### Repeated field solve

The following medians are **milliseconds per potential and acceleration
evaluation** on the same smooth density on Sagan CPU 18. They include
deposition, screening, Poisson and interpolation. We reused both solvers,
discarded one warmup per method and alternated run order over six
[measured pairs](results/nodal_hermite_solve_sagan.csv) per entry.
Ratios use unrounded medians.

| Degree | Single, 8³ | Independent, 8³ | Ratio | Single, 16³ | Independent, 16³ | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 8.08 | 64.64 | 8.00× | 52.83 | 424.52 | 8.04× |
| 2 | 9.36 | 256.73 | 27.43× | 63.30 | 1690.68 | 26.71× |
| 3 | 9.48 | 614.54 | 64.85× | 63.11 | 4045.02 | 64.10× |

### Stellar evolution

The following tables report **seconds**. Gravity includes the entire
field evaluation during evolution. Hydro is the rest of the advance,
including RK work. The sum excludes equilibrium setup, construction and
output. The CSV also records process elapsed time (`wall_s`) including
setup. `field_solves` counts stage evaluations and `james_calls` counts
the corresponding scalar applications implied by the selected mode.

There is one matched sample per case, hydro driver, method and degree,
with the order alternated across cases and drivers. These runs shared
both hosts with other work. Changes in load affect individual ratios,
especially degree three. Use the repeated field measurements above for
the cost of the gravity operator itself.

**MrCharlie, Xeon Gold 5118, GCC 13.3, eight SIMD lanes.** Each row sums
ten $8^3$ cases, with one worker per case on CPUs 36–45. LLF and HLLC
each evolved hydrostatic, expanding, translating and two rotating stars
(explicit and automatic balance) to $t=0.1$ with CFL 0.24. The six
nonrotating cases took four steps each and the four rotating cases five
steps each, for 440 SSPRK(10,4) stage evaluations per method and row.

| Degree | Hydro | Single hydro | Independent hydro | Single gravity | Independent gravity | Gravity ratio | Single advance | Independent advance | Advance ratio |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | scalar | 4.505 | 4.535 | 7.578 | 59.685 | 7.88× | 12.082 | 64.221 | 5.32× |
| 1 | simd | 3.201 | 3.273 | 7.525 | 59.239 | 7.87× | 10.726 | 62.512 | 5.83× |
| 2 | scalar | 4.779 | 4.937 | 9.088 | 253.497 | 27.89× | 13.867 | 258.434 | 18.64× |
| 2 | simd | 3.502 | 3.654 | 9.060 | 251.896 | 27.80× | 12.562 | 255.550 | 20.34× |
| 3 | scalar | 6.729 | 5.402 | 12.336 | 656.657 | 53.23× | 19.064 | 662.059 | 34.73× |
| 3 | simd | 5.493 | 4.253 | 12.169 | 635.422 | 52.22× | 17.662 | 639.675 | 36.22× |

**Sagan, Ryzen 9 3900X, GCC 15.2, four SIMD lanes.** Each row is one
$16^3$ HLLC step with automatic rotating balance to $t=0.01$ and the
same CFL, ten stages. Each method pair ran on the same CPU.

| Degree | Hydro | Single hydro | Independent hydro | Single gravity | Independent gravity | Gravity ratio | Single advance | Independent advance | Advance ratio |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | scalar | 1.190 | 1.219 | 0.840 | 6.686 | 7.96× | 2.029 | 7.906 | 3.90× |
| 1 | simd | 0.633 | 0.632 | 0.782 | 6.137 | 7.84× | 1.416 | 6.769 | 4.78× |
| 2 | scalar | 1.186 | 1.203 | 0.980 | 26.352 | 26.88× | 2.166 | 27.555 | 12.72× |
| 2 | simd | 0.659 | 0.647 | 0.982 | 26.332 | 26.81× | 1.641 | 26.979 | 16.44× |
| 3 | scalar | 1.218 | 0.857 | 0.978 | 37.361 | 38.22× | 2.196 | 38.218 | 17.41× |
| 3 | simd | 0.627 | 0.629 | 0.877 | 55.342 | 63.09× | 1.504 | 55.971 | 37.22× |

## Reproduction

Use a release build with `ASTROTIGER_JAMES=ON`. Select an available CPU
and unused CSV paths. The [timing script](nodal_hermite_timing.py)
accepts `--degrees`, `--cases` and `--repeats` to split or repeat the runs.
Cases 0–9 form the ten-case suite, and case 10 selects the larger mesh.

```sh
cmake --build build --target gravity_tests nodal_tests nodal_star_checks nodal_star_simd_checks nodal_star_multigrid nodal_star_multigrid_simd
ctest --test-dir build -R '^(Gravity|NodalGravity|NodalHydro)\.' --output-on-failure
for degree in 1 2 3
do
  ASTROTIGER_GRAVITY_HERMITE=jet$degree build/nodal_star_simd_checks
done
cpu=18
taskset -c "$cpu" python3 benchmark/nodal_hermite_timing.py \
  build/nodal_star_multigrid build/nodal_star_multigrid_simd stellar.csv
taskset -c "$cpu" python3 benchmark/nodal_hermite_timing.py \
  build/nodal_star_multigrid build/nodal_star_multigrid_simd spin16.csv --cases 10

g++ -O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -DASTROTIGER_JAMES \
  -Iinclude benchmark/nodal_hermite_fields.cpp build/libgravity.a -lfftw3 -o build/nodal_hermite_fields
taskset -c "$cpu" build/nodal_hermite_fields timing > solves.csv
echo method,M,max_phi,max_force,max_z,max_zz,max_zzz,max_yz,max_xyz > fields.csv
for method in james1 jet1 james2 jet2 james3 jet3
do
  taskset -c "$cpu" build/nodal_hermite_fields "$method" >> fields.csv
done
```
