# Mapped finite-volume reconstruction

[Operator](../include/coord/weno.hpp) is a CPU reference for physical means
on a [forest](coord_forest.md) held fixed during each step. A field contains
one Cartesian state per leaf. Order 1 is constant. Order 3 uses one
total-degree physical quadratic per state component, with a mean-preserving
projection into the
[modal transport operator](coord_modal_hydro.md). A test driver applies
[synchronized regrids](coord_amr.md) between steps. The mapped reference has
no production dispatch, tensor or higher-order selection, ADER, subcycling,
distributed backend, GPU path or timing qualification. The
[Cartesian WENO implementation](../WENO.md) is unchanged.

## Polynomial and stencil

For each cell store its physical volume $V$, centroid $c$ and covariance
$C=\langle(x-c)(x-c)^T\rangle$, integrating with the order-3 modal
Gauss rule and the **leaf** Jacobian. Accumulate moments relative to the
image of the reference center. For target $i$, take $H=V_i^{1/D}$ and use
$z=(x-c_i)/H$. The polynomial is

$$
p_i(x)=\bar u_i+\sum_a b_a z_a+
\sum_{b\le a} d_{ab}(z_a z_b-C_{i,ab}/H^2).
$$

The physical mean is $\bar u_i$ for **all** choices of coefficients.
For donor $j$, put $s=(c_j-c_i)/H$. The row multiplying the unknown
coefficients contains $s_a$ and
$s_as_b+(C_{j,ab}-C_{i,ab})/H^2$. Multiply the row and
$\bar u_j-\bar u_i$ by $1/\|s\|^2$. A hanging donor contributes its own
mean and full physical moments. No assumption of separable coordinates or
equal donor volumes enters this system. The same formula with the child's
moments integrates the polynomial over a subcell.

The [fitter](../include/coord/weno_fit.hpp) uses column-pivoted Householder QR.
It stores $R$ and the reflectors together, shared by fields and stages. Rank
uses a threshold of $n\epsilon_{\rm mach}|R_{00}|$ for $n$ rows. Report
$\|R\|_\infty\|R^{-1}\|_\infty$ on the scaled matrix. A deficient rank, no
redundant row, a condition number above $10^6$, or no usable linear candidate
selects the target mean. The cutoff is a reference choice. It bounds observed
amplification on these tests without claiming a universal stability limit.

Build the stencil once per forest from mortar adjacency. Traverse two rings
in 1D and 2D and three in 3D, adding another if there are too few donors.
Keep unique (leaf, periodic translation) pairs, with 4, 16 and 40 donor slots
as respective upper bounds. Trim the last ring by physical distance. This
includes diagonal neighbors and paths around root corners. Adjacent mortar
tiles are always retained. A signed permutation chooses the correct neighbor
in the forest plan. Only translations change the donor's physical frame.
A physical boundary uses available one-sided data.

For each orthant use one adjacent donor per axis in the target face numbering.
Choose the closest centroid for a split face and discard missing or poorly
conditioned linear systems. Normalize differences by the maximum absolute
stencil mean per component. With $\tau$ the squared norm of the trailing
entries of $Q^T$ applied to the scaled differences, use

$$
Z_k=1+\left(\frac{\tau}{\beta_k+\max(2^{-2L},\epsilon_{\rm mach})}\right)^2,
\qquad
\beta=\|b\|_2^2+\|\nabla_z^2p\|_F^2
$$

at leaf level $L$. The linear candidates have zero Hessian. Give the central
candidate weight $3/4$ and split $1/4$ equally among the directional fits.
If $P$ is the least-squares polynomial and $P_j$ the $m$ linear fits, the
blended polynomial is

$$
\frac{4m Z_0 P+\sum_j (Z_j-Z_0)P_j}{4m Z_0+\sum_j(Z_j-Z_0)}.
$$

Here $Z_0$ uses the optimal fit. For compatible quadratic data the residual
vanishes and the blend reproduces $P$. At a jump the directional weights
can dominate. The residual and coefficient norms are choices for this
physical basis. The Cartesian CWENOZ smoothness formulas and their proofs
apply to different stencils.

[Mignone](https://arxiv.org/abs/1404.0537) derives volume-weighted polynomial
fits for orthogonal radial geometry. The radial check uses $r\,dr$.
[Semplice, Coco and Russo](https://arxiv.org/abs/1407.4296) use compact
third-order reconstruction on quadtrees. [Dumbser et al.](https://arxiv.org/abs/1612.09335)
combine multidimensional central and directional polynomials on unstructured
meshes. [Ollivier-Gooch](https://apsc-anslab-2024.sites.olt.ubc.ca/files/2024/09/CFOG-QuasiENO-JCP1997-preprint.pdf)
uses least-squares residuals to detect nonsmooth stencils.
[Cravero, Semplice and Visconti](https://arxiv.org/abs/1811.08688)
analyze multidimensional CWENOZ weighting. No close precedent was found for
this specific residual-based Z weight with OctoII's oriented forest,
weighted projection and dual-energy limiter.

## Using the operator

Construct with the same connectivity, roots, leaves and law as the modal
operator. Supply physical means at one stage time. Call
`polynomial(i, u)` at order 3 and evaluate with `value(op.moments(i), x)`
or `average(op.moments(i), donor)`. These are the physical fits before gas
limiting. For fluxes and sources use `reconstruct(i, u, modes)`. This projects
only fluctuations, restores the prescribed mean, and calls the existing modal
limiter. A negative returned factor rejects the state. The positive
contraction preserves the physical mean. A physical quadratic composed with a
nonlinear chart generally has modes beyond degree two, so exact polynomial
reproduction refers to the original physical fit. Constants survive the
projection exactly.

`coord::weno::Transfer{oldOp, oldField}` borrows both inputs for one
synchronous remap. Both objects must outlive the call. Temporary owners are
rejected at compile time. Both split and merge check that the supplied source
belongs to the bound operator and field. Discard all previous cell indices,
references to elements and stage storage when publishing the new forest.
The new operator rebuilds all moments, adjacency and factorizations, including
fits on retained leaves whose donors may have changed.

Prolongation evaluates the physical polynomial's child
mean. Restriction sums the child integrals and divides by the parent's
physical volume. An inadmissible mean rejects the transfer. Phase 06 owns
family traversal, time synchronization, volume and budget checks, and
publication. A parent and its children use separate quadratures, so their
volumes can differ at roundoff. No cross-root mesh intersection is used.

[Semplice, Coco and Russo](https://arxiv.org/pdf/1407.4296) constrain a
least-squares quadratic to the target mean on a quadtree (§2.2.2).
[Cravero et al.](https://arxiv.org/pdf/1607.07319#page=31) use the CWENO
polynomial to compute subcell averages for refinement.
[Dumbser et al.](https://arxiv.org/pdf/1212.3585#page=18) integrate the
reconstructed polynomial for prolongation and average children for
restriction (§§3.1.3–4). Here both operations use physical volumes on curved
cells. We found no close precedent for the specific checks on borrowed WENO
data and rollback during OctoII forest replacement.

[McCorquodale et al.](https://portal.nersc.gov/project/edge_mdl/cogent_files/Papers/McCorquodale_JCP_15.pdf)
continue block maps into ghost regions. The comparison here is confined to
a 2:1 affine interface where the extended fine cells exactly subdivide the
coarse donors. Reconstruct the parent polynomial, integrate it on
each virtual child, verify the sum of the four integrals, then fit the
fine-side stencil. General curved ghost-cell intersections remain untested.
Direct physical donors are used for all curved evolutions.

## Verification

Include [the test fragment](../cmake/coord_weno.cmake) inside `BUILD_TESTING`,
build `coord_weno`, `coord_weno_evolution` and `coord_weno_regrid`, then use
`ctest -V -R '^Coord[.]Weno[.]'` in Release. The smaller Debug checks are
`Coord.Weno.operators` and `Coord.Weno.rollback`. For the full transfer
lifetime check run `Coord.Weno.regrid` with AddressSanitizer and
UndefinedBehaviorSanitizer. The [operator tests](../tests/coord_weno.cpp)
include analytic signed affine rotations, both translations at a periodic
corner, an annular sector, a manufactured 3D warp and the integrated ball.
The warp uses $x=u+u^2vw/4$, $y=v$, $z=w$ in the moment callback, with
$J=1+uvw/2$ before leaf scaling. This is a test map only. Separate quadrature
supplies the reference means. Controls include replacing means by point values,
dropping the area factor, reversing a trace incorrectly, unweighted
restriction, insufficient and collinear stencils, a full-rank ill-conditioned
stencil, nonfinite initial data, an invalid gas mean and nonlinear suppression
of a one-sided jump.

### Fixed-layout evolution and isolated remaps

GCC 15.2 on base `13dd6fcc`, C++23 with `-march=native`,
Release `-O3 -DNDEBUG` and Debug `-O0 -g1 -D_GLIBCXX_ASSERTIONS` with
undefined-behavior sanitization. The primary operator checks passed in both.
On the annulus, conforming and hanging disks and hanging 3D ball, the
maximum Release corner error for the mixed quadratic was $4.27\,10^{-14}$ and
the maximum independent mean error was $7.11\,10^{-15}$, rounded up. The largest
reported condition number was 33.56. A rank-2 stencil and a rank-5 stencil
with condition number $7.07\,10^7$ both reduced to constants. In a private
Phase 06 overlay at `5109b2f0` with `amr.hpp` SHA-256 prefix `69fbae71` and
`geometry_charts.hpp` prefix `4e90eb70`, splitting the 16 cells of the
$+y$ wedge and then merging them changed the integrated polynomial by
$5.77\,10^{-15}$ and $2.22\,10^{-16}$ respectively using GCC 15.2
with `-O2 -DNDEBUG -fno-fast-math -ffp-contract=off`. An additional native
Release Euler regrid with $\rho=1+0.2xy$, $v=(0.21,0.12)$ and $p=1$
returned all fields to their initial means within $4.45\,10^{-16}$.

The [evolution checks](../tests/coord_weno_evolution.cpp) use the existing
single-flux modal residual, advancing only its constant test function divided
by physical volume. SSPRK3 rebuilds modes at each stage. The initial stage
sets $\Delta t=0.35/\lambda$ capped by remaining time, with the modal degree
factor removed from $\lambda$. The driver fails if a later sampled CFL
exceeds 0.65 or a mean becomes inadmissible. There are no sources or floors.
For each field, require $|\Delta Q+B|\le(256+24n_{\rm step})\epsilon
(1+|Q_0|+|B|)$ where $B$ is the time-integrated outward flux. This is a
regression tolerance for these fixtures.

Advect $1+0.2\sin(2.7x+0.3)\cos(2.4y-0.17)$ at $(0.8,0.35)$ to 0.6
on the radius-2 disk with core half-width 0.5 and exact exterior states.
Use $n=8,16,32$ cells per root axis, doubling both axes of the $+y$ wedge
in the hanging runs. The seam band comprises cells incident to root mortars.
Errors compare physical averages against an independent 10-point Gauss rule
per axis, weighted by physical volume. Rates use the last two widths.

| Order | Interface | Finest global L1 | Finest seam L1 | Global L1 / RMS rates | Seam L1 / RMS rates |
|---|---|---:|---:|---:|---:|
| 1 | 2:1 | 8.685e-3 | 9.109e-3 | 0.87 / 0.87 | 0.89 / 0.88 |
| 3 | 1:1 | 1.221e-4 | 8.736e-5 | 2.89 / 2.84 | 3.01 / 3.01 |
| 3 | 2:1 | 8.892e-5 | 8.570e-5 | 2.89 / 2.84 | 3.03 / 3.04 |

No fit fallback or limiter activation occurred on the smooth runs at any
width. The largest mass defect was below $2.2\,10^{-16}$. The initial
physical reconstruction on the hanging disk gave seam L1 rates 3.06 and
3.11, using independent pointwise integration. On the separate affine seam,
mean absolute fine-side midpoint errors for direct donors were 1.887e-4,
2.458e-5 and 3.122e-6. For virtual donors they were 3.401e-5, 4.609e-6
and 6.042e-7.

The [Sod test](https://doi.org/10.1016/0021-9991(78)90023-2) uses
$\gamma=1.4$ with the diaphragm at $y=0.375$, $n=16$, and the finer $+y$
wedge. At time 0.14 the measured pressures at $y=0.55$ and 0.76 were 0.294
and 0.098. The minimum sampled final density and pressure were 0.115 and
0.0864. Out of 313344 cell stages, 3290 required limiting, including 214
of the 44676 seam stages. Minimum contraction was 0.566, with zero geometric
fallbacks and a largest all-field budget defect below $8.06\,10^{-16}$.

### Repeated refinement across a circular seam

[Coord.Weno.regrid](../tests/coord_weno_regrid.cpp) evolves an Euler contact
with $\gamma=5/3$, $p=0.3$, $v=(0.95,0.4)$ and
$\rho=1+0.2\exp(-4\|x-(0.8,0.6)-(t-0.09)v\|^2)$.
Two angularly periodic annuli cover radii $[0.5,1]$ and $[1,1.5]$. Each starts
with $n$ cells per axis. At the start of each of six equal intervals through
$t=0.2$, refine base cells with centers within 0.5 of the moving peak on
alternating sides of the unit circle, starting inside. Coarsen the previous
families. This prescribed mask exercises both transfer directions. The
[shared SSPRK3 driver](../tests/coord_weno_step.hpp) uses exact exterior data
and discards its scratch at each synchronization.

For each new layout, probe all fits with the analytic sector averages of
$1+r^2+xy$. A sector centered at $(r,\phi)$ of widths $h,\alpha$ has area
$rh\alpha$, $\langle r^2\rangle=r^2+h^2/4$ and
$\langle xy\rangle=\langle r^2\rangle\sin(2\phi)\sin(\alpha)/(2\alpha)$.
Compare the fitted point value at the sector center and check that the
projected Euler modes retain the transferred means. For the final density
error use independent 12 by 12 Gauss integration with measure $r\,dr\,d\phi$.
The seam band includes only cells touching the radial interface.

GCC 15.2 Release on base `e365ea43` with the changes here gave the following
results. Splits and merges count families over all six events.

| n | Steps | Splits | Merges | Global L1 | Global RMS | Seam L1 | Seam RMS |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 36 | 54 | 46 | 4.555e-3 | 9.604e-3 | 4.098e-3 | 6.967e-3 |
| 16 | 69 | 217 | 184 | 8.477e-4 | 1.907e-3 | 8.694e-4 | 1.883e-3 |
| 32 | 135 | 799 | 674 | 1.803e-4 | 4.247e-4 | 1.824e-4 | 4.035e-4 |

The last two widths give global L1 and RMS rates 2.23 and 2.17 and seam
rates 2.25 and 2.22. The test requires all rates above 1.5. These data do
not establish third-order convergence under regridding. Every fit had rank
five, the largest condition number was 106.68 and the maximum projected
mean discrepancy was $2.23\,10^{-16}$ rounded up. No limiting occurred.
Minimum sampled final density and pressure were 0.9536 and 0.29999.

The peak crosses the unit circle at $(0.8,0.6)$ strictly inside one accepted
step per run. Integrate the three stage fluxes on the hanging tile covering
that point, orient them radially outward and compare with 12 by 12 Gauss
integration of $\rho v\cdot(\cos\phi,\sin\phi)$ over that tile and step.
The numerical peak starts on the inner root and finishes on the outer root.

| n | Crossing step | Tile mass | Reference | Relative error | Net exterior mass out |
|---:|---|---:|---:|---:|---:|
| 8 | [0.08450364, 0.09044306] | 2.710015e-3 | 2.786532e-3 | 2.75% | 8.61634e-3 |
| 16 | [0.08754468, 0.09052512] | 6.874205e-4 | 6.905289e-4 | 0.45% | 8.09644e-3 |
| 32 | [0.08903363, 0.09052374] | 1.754814e-4 | 1.756150e-4 | 0.076% | 8.08478e-3 |

For each of the five fields sum the absolute integral changes over regrids
using analytic areas and compare each change with the reported transfer
budget. The largest such sum was below $1.64\,10^{-16}$. Independently,
the largest $|Q_{\rm final}-Q_{\rm initial}+B|$ was below $3.29\,10^{-16}$.
Only the two exterior circles contribute to $B$.

`Coord.Weno.rollback` gives a later family a positive parent density
0.009765625 and an inadmissible child mean $-0.00732421875$ using
$\rho=r^2-1/4-3/128$. It also supplies a different field with identical
values during a split and a merge. All three failures preserve the field
and the storage for faces and fits. The first polynomial is unchanged.
A valid split and merge recover the original means.

All six Release checks passed. Both new cases also passed in Debug with
`-Og -g1 -D_GLIBCXX_ASSERTIONS -fsanitize=address,undefined`, including
leak and stack-use-after-return detection. The Debug run reproduced the
reported error norms and tile masses. Its largest accumulated transfer
change was below $2.10\,10^{-16}$ and its largest full budget defect was
below $4.37\,10^{-16}$.

These single-locality checks transfer zero inter-locality bytes and messages.
No HPX actions were added. Distributed stencil volume and message counts,
matched-resolution and matched-error costs against Cartesian WENO, and
hardware-specific optimization decisions require separate coordinated runs.
