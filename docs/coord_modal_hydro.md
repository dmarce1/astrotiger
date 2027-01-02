# Static mapped modal Euler on CPU

[Element](../include/coord/modal.hpp) and [Operator](../include/coord/modal_hydro.hpp)
provide an opt-in, single-locality reference on the [static geometry](coord_geometry.md)
and [integer forest](coord_forest.md). One leaf is one element. The
[evolution driver](../tests/coord_modal_evolution.cpp) advances a physical field
with shared interior fluxes, boundary data at RK stage times, and optional sources.
Normal Cartesian dispatch, its diagonal mass kernels and all existing executables
are unchanged. The mapped path has no catalog entry, HPX actions, distributed
execution, accelerator support, evolving refinement, restart, gravity or ADER.
These checks qualify the tested component for integration. Production matrix
entries still require the [release gates](coord_release_checks.md).

## Calling the operator

```cpp
namespace cf = coord::forest;
using Solver = coord::modal::Operator<2, 3>;
std::vector<coord::Root<2>> roots;
for (unsigned r = 0; r < 5; ++r) roots.push_back(coord::Root<2>::disk(r, 0.5, 2.));
Solver const op(cf::coreWedges<2>(), std::move(roots),
    cf::uniform<2>(std::array{2, 3, 2, 2, 2}));
auto u = op.project(initial);
Solver::Scratch work;
auto const step = op.advance(u, work, time, remaining, 0.68, exterior, source);
time += step.dt;
```

Include `coord/modal_hydro.hpp`. Supply `initial(x)`, `exterior(rootFace,
facePoint, time, inner)` and optionally `source(x,time,state)`, all returning
`Solver::State`. The exterior callback supplies the other **state** for the
Riemann solve. Source values are physical rates and carry no geometric weight.
Use admissible states and side-effect-free callbacks because a trial can be
discarded. Reuse `work` across steps. `step.boundary` and `step.source` are
accepted, time-integrated amounts, with outward flux positive. Each component
obeys $\Delta Q+B-S=0$ to integration and floating-point accuracy.
No floors, remaps or tracer synchronization are performed.

A source that needs the actual Riemann fluxes can implement
`residual(op, stage, weak, time, exterior)`. This overload replaces the
ordinary residual call for each trial stage. Call
`op.residual(stage, weak, time, exterior, volumeSource, audit)` once
inside it and return the resulting balance with any source adjustments.
The operator applies the inverse mass after this callback. Its audit
receives each signed, quadrature-weighted mortar flux once. An optional
`audit.boundary(index, point, flux)` receives the weighted outward
flux at each exterior quadrature point. Accumulate trial contributions
locally so a rejected stage cannot alter the accepted budget.

`Operator<D,N,Law>` uses the existing order convention $p=N-1$, total degree
$p=0,1,2$ and `dg_detail::gradedPowers`. The Euler policy uses
`EulerState<double,D,RiemannSolver::llf,Gamma>`, default $\gamma=5/3$.
Fields are Cartesian momentum, density, total energy and the advected
entropy tracer $\tau$. Pressure recovery including its configured dual-energy
switch, Cartesian fluxes, acoustics and LLF are OctoII routines. The pilot
requires a positive resolved thermal residual as well as positive $\rho,\tau$.
An alternative `coord::modal::Advection<D>` policy uses a scalar and an upwind
flux at prescribed constant physical velocity.

## Weighted operations

For $K={D+p\choose D}$ products of Legendre polynomials on $[-1,1]^D$,
the physical moments satisfy

$$
 M_{ij}=\int \phi_i\phi_j J\,dt,\qquad
 (M\dot U)_i=\sum_{d,a}\int (\partial_d\phi_i)G_{da}F^a(U)\,dt
 +\int\phi_i JS\,dt-\sum_m\int_m\phi_i \widehat F_n\,dA .
$$

Here $t$ in the integrals is the leaf coordinate. `residual` forms the right
side. `solve` applies the element mass inverse. `Element::project` solves with
right side $\int\phi_i UJ\,dt$. A packed $LDL^T$ factorization stores
$K(K+1)/2$ doubles. The first pivot is the volume, and the first column below
it is $M_{i0}/M_{00}$. Thus `mean` uses the actual first mass row, and
`integral` multiplies by volume. The affine case uses the analytic diagonal
and skips both triangular sweeps. In 3D at order 3 the factor payload is
440 bytes per cell. Each Euler field needs 480 bytes per cell. Stepping uses
two scratch fields and the caller's field, plus the static mesh and factors.
There is no per-point geometry cache or network traffic.

Phase 06 can form its own intersection moments in `Element<D,N>::Modes<State>`,
then call `solve` in place. `basis(t)` and `value(u,t)` use local leaf
coordinates. `scale(u,mean,theta)` scales the full polynomial about its physical
mean, correcting the constant coefficient too. The caller must use the same
root and leaf as in the element constructor. Shared transfer, balancing and
subcycling belong to 06.

The method uses direct overintegration of the analytic volume and surface
metrics. For affine and line-stretch roots use $N+1$ Gauss points per axis.
For the other charts use 24, 15, 11, 9, 7, 6 and 5 points at levels 0 through
6, retaining 5 thereafter. A mortar takes the larger of the two rules.
The coarse-side tile scaling is already in `forest::ownerPoint`. Evaluate each
trace at its own oriented coordinates, normalize the owner's scaled area, and
use one flux times its magnitude and quadrature weight. A Householder
reflection with a sign correction takes the physical normal to the first
coordinate axis. Transform only the momentum flux back to the physical frame.
The owner subtracts the shared amount and the peer adds it. For a constant
flux the volume-gradient and oriented surface moments have to agree in
**every** mode. These quadrature choices resolve the tested smooth charts
numerically. They do not make a polynomial exactness guarantee for general
nonpolynomial or poorly conditioned maps. Recheck both moments for new charts.

[Kopriva et al., §5 and §6](https://arxiv.org/pdf/1809.05206) separate the
volume and face metric identities and discuss overintegration.
[Chan, Bencomo and Del Rey Fernández](https://arxiv.org/abs/2005.03237)
use common mortar quadrature and weighted return projections. Here the weak
lift integrates the two test traces directly. No entropy-stability claim
is transferred. [Chan, Hewett and Warburton](https://arxiv.org/abs/1608.03836)
reduce storage with a weight-adjusted inverse. This reference keeps the full
weighted mass so any future approximation can be checked against it.

## Time step and positivity

Use the three-stage SSP scheme in `Rk3Stage3`, in low-storage convex form.
At each stage sample the volume quadrature and compute

$$
 \lambda=(2p+1)\max_{e,q}\sum_i
 \frac{|G_i\cdot v|+c\|G_i\|}{2J}.
$$

The factor two uses the reference interval of length two. For advection $c=0$.
Start with $\min(\Delta t_{\max},0.95\,\mathrm{CFL}/\lambda)$ when the rate is
positive. Reject on $\Delta t\,\lambda_\mathrm{stage}>\mathrm{CFL}$ or an
inadmissible stage mean. Halve the trial on retry, with at most 12 retries.
This is a sampled estimate for the tested maps. [Cockburn and Shu](https://www-users.cse.umn.edu/~bcockbur/lecture_notes/DG-3.pdf#page=14)
discuss the order-dependent RKDG CFL estimate. There is no subcell discretization
here. A future subcell fallback needs its own narrowest-cell bound.

Following the mean-preserving scaling principle of
[Zhang and Shu](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf),
bound each component on the whole element by
$|U_0-\bar U|+\sum_{k>0}|U_k|$ about $\bar U$, since $|P_k|\le1$.
If needed, bisect a single contraction factor until the lower density, tracer
and energy bounds and upper momentum magnitudes imply positive internal energy.
This conservative box enclosure can limit earlier than checking a finite node
set. The rectangular-mesh positivity theorem does not establish a mapped CFL
here. No close precedent was found for this exact OctoII combination of
weighted modal moments, dual-energy state, forest tiles and RK retry protocol.

## Local disk stage

[LocalStage<2,2>](../include/coord/modal_stage.hpp) applies the same weighted
operators to one cell or mortar at a time. The caller owns all coefficients,
mass factors and trial storage. Bind a validated disk layout and nonthrowing
callbacks before a stage. A failed operation can leave partial scratch. Discard
it with the trial and keep the accepted state unchanged.

1. Call `volume` once per cell. It resets the weak moments and returns the
   maximum sampled rate times three, rejecting a nonfinite sample before the
   maximum. A source callback returns a physical rate. Its optional observer
   receives `(weightTimesJ, sourceState)` in quadrature order.
2. Select `mortarRule` from both charts and levels. For a remote tile, pass
   `peerTrace`, `solve` and `lift` exactly five doubles per common node in
   `mx, my, rho, E, tau` order. Reversing the peer tangent changes the point
   evaluated, leaving the row in owner node order. The owner applies the
   quadrature weight and `ownerPoint` measure once. The measure includes the
   tile scale. Exchange signs +1 and −1 give weak signs −1 and +1, respectively.
   Replay in incident forest order, using `local` to solve same-site tiles
   directly as they occur.
3. Apply `exterior` after all tiles. Its observer receives
   `(node, point, weightedOutwardFlux)`. Fold individual nodes in serial face
   order in binary64 before multiplying the stage total by `dt * RK::b(s)`.
   Call `cell.solve(weak)`, then `update` with immutable base coefficients.
   The output may reuse the stage input. The limiter returns its scaling
   factor through `theta`.

The [serial parity fixture](../tests/coord_modal_stage.cpp) uses two sets of
slots in one process. It fills remote rows in reverse order and compares every
weighted flux, weak moment, solved derivative, stage, rate, time step, minimum
limiter factor and budget bitwise with `Operator` under strict CPU arithmetic.
The split +Y wedge contributes two 15-node tiles after three 24-node core
interfaces, for 102 nodes and 8,160 bytes across the two directions. For unit
density and velocity `(1/4, -1/8)`, outward core mass flux is −1/16 per half.
The core weak density moments in constant, y, x order are
`(+1/16, +1/16, −1/32)` and `(+1/16, +1/16, +1/32)`. The fixture also checks
the opposite refinement, nonconstant traces, the disk contact, an empty site,
an active limiter and numerical rejection. Transport, collective votes and
endpoint publication require separate integration checks.

## Verification

Include [the CMake fragment](../cmake/coord_modal_hydro.cmake) inside
`BUILD_TESTING`, build `coord_modal_hydro`, `coord_modal_evolution` and
`coord_modal_stage`, then run
`ctest -R '^Coord[.]Modal[.]' -V`. The full evolution matrix is intended for
optimized builds. Use `-R '^Coord[.]Modal[.]operators$'` for the smaller Debug
gate. The following results used the integrated Wave 1 base `5e46e951`, GCC
15.2, native C++23, `-fno-fast-math -ffp-contract=off`, Release `-O3 -DNDEBUG`
and Debug `-O0 -g1`. Debug used identical chart and forest blobs via a private
include overlay. No performance measurements were made.

The [operator checks](../tests/coord_modal_hydro.cpp) compare independent
analytic warped moments with the weighted solve, including a case where the
first coefficient differs from the mean. A warped rectangle has volume
$1/8+0.05/\pi$. At radius $5/4$, density one and velocity $(1/4,-1/8)$,
the first two quarter-circle outward mass fluxes are $5/32$ and $-15/32$.
The tests check these signed amounts in both refinement directions, exact
cancellation of opposite constant lifts and the full semicircle. They also
compare oblique fluxes to a direct Cartesian LLF calculation, exercise a
weighted limiter, integrate a time-dependent polynomial source and verify
rejection, retry and exhaustion without publishing invalid data.

Uniform moving gas is tested before the mass solve, after it, at all three
stages and at acceptance. On mixed disk and ball, annulus and warp fixtures,
the largest absolute solved derivative was $3.094\times10^{-13}$ (rounded up).
For these order-3 tests the weak tolerance is
$(24^D+256)\epsilon V_e\lambda$, where $24^D$ bounds the volume quadrature
length and $\epsilon=2^{-52}$. The test multiplies by the measured row-sum norm
of $M^{-1}$ after solving and by the actual step for state increments.
The budget check sums physical integrals in extended precision. Its absolute
tolerance for each field is
$(256+24n_{\rm step})\epsilon(1+|Q_0|+|B|+|S|)$.
These fixture bounds allow for local quadrature and RK accumulation.
They are regression thresholds, not rigorous forward error bounds.

### Forced Euler convergence

Set $\rho=1+(1+t)f(x-vt)$ with $f$ a product of sines of amplitude 0.15,
$p=1$, $v=(0.27,-0.19,0.11)$ truncated to dimension. Add $f$ to the density
rate, $vf$ to momentum and $|v|^2f/2$ to energy. Advect $\tau$ unchanged.
Translated periodic seams close the affine and warped unit squares. The disk
refines the +y wedge and the ball splits a corner leaf. End times are 0.04
in 2D and 0.012 in 3D. A separate 8-point tensor rule measures physical-volume
density errors globally and in the band of cells incident to a root seam.
The tests print band volumes, maxima, $L^1$ and RMS errors, minima, step range,
retries and all-field budget maxima. Expect order $N$ asymptotically with RK3.
Require each successive global and seam $L^1$ and RMS rate above $N-0.85$,
allowing for the coarse pre-asymptotic levels.

| Domain | Order | Widths | Finest global L1 | Finest seam L1 | Last global / seam L1 rates |
|---|---:|---|---:|---:|---:|
| Affine | 2 | 8, 16, 32 | 2.221e-4 | 2.164e-4 | 2.02 / 2.05 |
| Affine | 3 | 8, 16, 32 | 9.808e-6 | 9.820e-6 | 2.87 / 2.86 |
| Warped | 2 | 8, 16, 32 | 2.339e-4 | 2.355e-4 | 2.03 / 2.04 |
| Warped | 3 | 8, 16, 32 | 1.196e-5 | 1.151e-5 | 2.86 / 2.89 |
| Disk | 2 | 4, 8, 16 | 1.661e-4 | 1.060e-4 | 2.00 / 2.03 |
| Disk | 3 | 4, 8, 16 | 8.938e-6 | 4.628e-6 | 2.83 / 3.08 |
| Ball | 2 | 2, 4, 8 | 1.274e-3 | 8.658e-4 | 1.88 / 2.15 |
| Ball | 3 | 2, 4, 8 | 1.635e-4 | 9.518e-5 | 2.82 / 3.17 |

### Physical probes

The disk uses radius 2, core half-width 0.5 and $8n$ seam faces. Advect
$1+0.2\sin(2.7(x-0.8t)+0.3)\cos(2.4(y-0.35t)-0.17)$ to 0.6 with exact
exterior states. This repeats the prototype data with linear modal DG,
RK3 and mapped CFL 0.68. The original FV reconstruction and fixed RK2
step count differ. The mean columns compare physical cell averages, as
in the probe. The pointwise columns integrate the absolute polynomial error.

| n | Steps | Mean L1 | Seam mean L1 | Pointwise L1 | Seam pointwise L1 | Mass defect |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 45 | 1.469e-3 | 1.103e-3 | 4.040e-3 | 2.452e-3 | 4.31e-16 |
| 16 | 90 | 2.650e-4 | 1.574e-4 | 9.927e-4 | 5.392e-4 | 2.15e-16 |
| 32 | 180 | 3.891e-5 | 2.339e-5 | 2.407e-4 | 1.247e-4 | 2.85e-17 |
| 64 | 361 | 5.237e-6 | 3.095e-6 | 5.872e-5 | 2.971e-5 | 2.17e-16 |

* The [isentropic vortex](https://ntrs.nasa.gov/api/citations/20010069507/downloads/20010069507.pdf#page=17)
  moves from $(0.4,0)$ to $(0.6,0.02)$ across the refined +x interface.
  Order-3 seam density L1 errors at widths 4, 8 and 16 were
  2.798e-4, 4.109e-5 and 6.939e-6. No retry or limiting was needed.
* The [Sod problem](https://doi.org/10.1016/0021-9991(78)90023-2)
  with $\gamma=1.4$ starts at $y=0.375$. At 0.14 the right shock is beyond
  the reversed +y core seam, with measured pressures 0.3216 and 0.09934
  behind and ahead. Order 2 at width 16 with a 32-wide +y wedge took
  84 steps and five retries. Minimum sampled final density and pressure were
  0.09345 and 0.04430. The minimum accepted limiter factor was 0.7547
  and the largest absolute component budget defect was 3.92e-16 or less.
* A unit-height cylinder at $\rho=1$, $\Omega=1/4$ and
  $p=1+(x^2+y^2)/32$ uses the exact Cartesian velocity on all boundaries.
  From width 2 to 4, shell mean absolute initial radial momentum rate fell
  from 0.01379 to 0.004052 and core rate from 0.002949 to 0.0005075.
  By time 0.02, shell angular momentum changes were −6.52e-5 and −2.56e-6,
  core changes +1.89e-6 and +6.03e-7. Mean absolute pressure changes fell
  from 4.41e-4 to 7.63e-5 in the shell and 1.53e-4 to 1.83e-5 in the core.
  This short test measures imbalance. Secular stability over many rotations
  and the self-gravitating balance remain open.
