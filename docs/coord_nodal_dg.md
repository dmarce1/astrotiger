# Mapped nodal Euler reference on CPU

The [element](../include/coord/nodal.hpp), [spatial operator](../include/coord/nodal_hydro.hpp)
and [stepper](../include/coord/nodal_step.hpp) use one static leaf per element,
physical Cartesian momentum components and the [modal Euler](coord_modal_hydro.md)
pressure, normal LLF flux and entropy tracer. One locality advances all leaves
together. The ordinary Cartesian executables and their LGL kernels are unchanged.
No production route, accelerator, HPX action, checkpoint, subcycling, coupled
physics or distributed evolution is qualified here.

## Running a step

Include `coord/nodal_step.hpp`. For a disk with the +y wedge one level finer,
use the existing integer connectivity and chart definitions.

```cpp
namespace cf = coord::forest;
namespace cn = coord::nodal;
std::vector<coord::Root<2>> roots;
for (unsigned i = 0; i < 5; ++i) roots.push_back(coord::Root<2>::disk(i, 0.5, 2.));
cn::Operator<2, 3> const op(cf::coreWedges<2>(), std::move(roots),
    cf::uniform<2>(std::array{2, 2, 2, 3, 2}));
auto u = op.project(initial);
cn::Stepper<2, 3> work;
auto const step = work.advance(op, u, t, remaining, 0.46, cn::Method::ader, boundary);
t += step.dt;
```

`project(initial)` samples the physical state at the Gauss points and applies
the admissibility limiter. Supply exterior states through
`boundary(rootFace, facePoint, time, inner)`. Optional trailing arguments
are `source(x,time,state)` in physical units and a span of per-element byte
flags, nonzero for subcells. An empty span selects DG throughout. Use
side-effect-free callbacks since a step can be rejected. `step.boundary`
counts accepted outward flux and `step.source` counts accepted production,
both integrated over time. The component balance is $\Delta Q+B-S=0$.
Reuse the stepper scratch. `Method::rk` selects the matched RK scheme.

## Metric and mass

Use $N=2,3,4$ points per axis of [DgNodal](../include/dg/dg_nodal.hpp) with
Gauss–Legendre quadrature, $p=N-1$ and tensor cardinal functions $L_k$.
The last coordinate varies fastest. For local leaf coordinates $t$, define

$$
 m_k = w_k J_{h,k} = \int L_k J\,dt,\qquad
 C^d_{ka} = w_k G^d_{h,ka} = \int L_k G^d_a\,dt.
$$

These are the reference $L^2$ projections of the metrics evaluated at Gauss
nodes and multiplied by tensor weights. The Gauss Gram matrix of the
cardinal basis is diagonal. Compute the moments once by successive tensor
contractions with the [modal geometry rule](../include/coord/modal.hpp).
On affine elements use the analytic constant metric directly. A nonpositive
projected mass rejects the element and calls for refinement. The physical
integral of the interpolant is $\sum_k m_k U_k$. Divide by
$V=\sum_k m_k$ for the mean. The diagonal time solve divides each row by $m_k$.
The diagonal approximation preserves this integral even when the exact
weighted Gram matrix has off-diagonal entries.

The pre-mass weak residual at node $j$ is

$$
 R_j = \sum_{k,d,a} D^d_{kj} C^d_{ka} F^a(U_k) + m_j S_j
       -\sum_{m,q} L_j(t_{mq})\,w_{mq}\,|A_{mq}|\,\widehat F_n .
$$

$D^d_{kj}=\partial_d L_j(t_k)$. Since each test derivative belongs to
$Q_p$, the volume sum for a constant unit flux equals
$\int \sum_d \partial_d L_j G^d_a\,dt$. The Piola identity converts it
to the outward face moment of $L_j$. This is the **weak discrete metric
identity**. It uses the shared normal moments as part of the divergence.
A strong derivative of raw sampled cofactors alone need not vanish.
For nonpolynomial charts the equality holds to the accuracy of the chosen
geometry quadrature. Test it again on new maps.

Use the higher of the two incident rules on each canonical mortar. Its
owner area already includes the tile scale. Evaluate both oriented traces,
solve once on the physical unit normal, and return the integrated amount by
the two signed transpose interpolation maps. Each side subsequently applies
its own diagonal mass inverse. Since $\sum_j L_j=1$ and $\sum_j D^d_{kj}=0$,
interior fluxes cancel for arbitrary states. Evaluating nonlinear Euler
fluxes at volume nodes still introduces interpolation aliasing. These tests
establish neither entropy stability nor robustness on underresolved turbulence.

[Kopriva et al., §§5–6](https://arxiv.org/pdf/1809.05206) separate the
volume and surface requirements for free-stream preservation.
[Kozdon et al., §4.3](https://arxiv.org/pdf/1806.06103) use projected
metric derivatives on Galerkin difference elements.
[Chan et al., Eq. 15](https://arxiv.org/pdf/2005.03237) give the weighted
adjoint mortar projection. This implementation evaluates that pairing
directly against the volume cardinal basis.

## Limited states, subcells and time

[Zhang and Shu](https://www.sciencedirect.com/science/article/pii/S0021999110004535)
scale toward an admissible cell mean. Here all tensor Bernstein coefficients
are checked for positive density, tracer and thermal energy. The polynomial
is a convex combination of these controls, including on every face.
Bisection supplies a common contraction about the physical mean. A failed
mean rejects the trial. There are no floors or tracer resets.

[Hennemann et al.](https://arxiv.org/abs/2008.12044) use a compatible
low-order method on LGL control volumes. [Mateo-Gabín et al.](https://arxiv.org/abs/2211.05066)
derive the corresponding Gauss flux-difference representation.
Here [flagged elements](../include/coord/nodal_subcell.hpp) use first-order
piecewise constant states. The control volume carried by node $k$ is $m_k$,
a quadrature volume. On nonlinear maps it can differ from the exact integral
of $J$ over the corresponding subbox. Reference widths equal the Gauss weights.
Integrate actual internal area vectors, sharing each flux between adjacent
nodes. Split each exterior mortar at the union of both participants' active
cuts in the tile frame. A flagged side assigns the flux to one control volume.
A DG side uses the polynomial test trace. The flags are caller-supplied.
The shock check prescribes the affected band and does not qualify a sensor.

The RK path uses the project SSP tables of orders 2, 3 and 4 including
[Ketcheson's SSPRK(10,4)](https://doi.org/10.1137/07070485X).
The ADER path follows [Dumbser et al., Eq. 14](https://arxiv.org/pdf/1406.7416)
and [OctoII's temporal solve](../include/nodal_ader.hpp). Perform $N-1$ local
Picard sweeps on the Gauss time grid. Apply $-\sum_{d,a}(C^d_{ka}/m_k)
D^d F^a$ in the predictor, subtracting each line's constant part. Flagged
states remain frozen in this predictor. All elements use the same conservative
corrector at each time point. Recovery halves the step up to 12 times.
The sampled CFL estimate uses the modal normal-speed formula with projected
metrics, multiplying by $2N-1$ and for flagged leaves at least $2/\min w_i$
using one-dimensional weights. It is an estimate for the tested charts.
The search found no close precedent for this exact combination of projected
metrics, cut mortars, dual-energy Euler and synchronized retries.

[Transfer](../include/coord/nodal_transfer.hpp) provides the phase 06 policy
`coord::nodal::Transfer<D,N>{}`. Prolongation evaluates the parent polynomial
on each child. Restriction applies composite reference Gauss projection,
then adds a spatial constant matching the sum of the physical child integrals.
This reproduces parent $Q_p$ polynomials to quadrature accuracy while preserving
the mean for general piecewise data. Phase 06 owns family validation, limiting
after transfer, balancing and publication. The tests exercise remap when
`coord/amr.hpp` is present. No evolving nodal regrid claim is made.

At $D=3,N=4$ the metric payload is $8[1+(1+D^2)N^D]=5128$ bytes per cell,
plus topology and roots. Each Euler field occupies 3072 bytes per cell.
RK2 and RK3 need two scratch fields, RK4 three and ADER $N+2$. No geometry
cache is allocated per face. Backend performance remains unmeasured.

## Verification

Build `coord_nodal_operators` and `coord_nodal_evolution` from the
[CMake fragment](../cmake/coord_nodal_dg.cmake) inside `BUILD_TESTING`.
Use `ctest -R '^Coord[.]Nodal[.]' -V` for all four tests. Measurements below
used a private CMake build on Sagan, base `13dd6fcc`, GCC 15.2, C++23,
`-march=native -fno-fast-math -ffp-contract=off` and Release `-O3 -DNDEBUG`.
Debug `-O0 -g1` with UBSan repeated operators, shock and steps. The Release
transport study uses the largest grids. The shared transfer test used a
private overlay of phase 06 headers `amr.hpp` and `geometry_charts.hpp`
with SHA-256 prefixes `69fbae71` and `4e90eb70`. The standalone Release
suite also ran with the original geometry header and no AMR overlay.

### Geometry, projection and conservation

The [operator tests](../tests/coord_nodal_operators.cpp) measure the
maximum absolute test moment defect on the unrefined +x ball wedge with
an independent 26-point whole-face rule. The negative control replaces
$C$ by Gauss weights times pointwise analytic cofactors.

| Degree | Raw cofactors | Projected moments |
|---|---:|---:|
| P1 | 0.196092 | 2.10e-15 |
| P2 | 0.595429 | 4.13e-15 |
| P3 | 0.0476923 | 4.20e-15 |

The largest solved moving-gas derivative across all nodes of the warped
square, cylinder, ball and shell checks was below $1.70\times10^{-13}$.
The metric tolerance is $1024\epsilon V^{2/3}$ on that 3D wedge. The
unit-scale Euler RHS tolerance is $1024\epsilon$ times the sampled inverse
time bound. These empirical limits account for quadrature and mass scaling
on these fixtures. They do not bound arbitrary maps.

* An analytic warped Jacobian and separate 18-point rule check a quadratic
  against the modal point values, face traces and physical integral. All
  P1–P3 transfer cases verify each child integral, polynomial reproduction
  and round trips. Perturbing one fine value by 0.7 tests coarsening data
  outside the parent space.
* On a radius-1.25 annulus interface, signed quarter-arc mass fluxes are
  $5/32$ and $-15/32$ up to orientation. Both refinement directions and
  all four combinations of DG and FV lifts are checked.
* Three aligned +x spherical sectors extend from radius 1 to 4. The exact
  mass is $14\pi$ for $\rho=1+0.2y/x-0.125z/x$. At radius 2 with velocity
  $(1/4,0,0)$, the outward mass flux in quadrant $(s_y,s_z)$ is
  $A+(0.2s_y-0.125s_z)B$, where
  $A=\arctan(1/\sqrt{2})/\sqrt{2}$ and $B=(\pi/4-A)/2$.
  Every quadrant and both refinement directions agree with these values.
  Applying the nodal lifts to all total-degree P2 test polynomials reproduces
  the signed modal lifts within $256\epsilon$.

### Evolution

The [evolution tests](../tests/coord_nodal_evolution.cpp) transport an Euler
contact on a disk of radius 2 with core half-width 0.5. The +y wedge has
twice the width of every other root in cells. Set $p=1$, $v=(0.27,-0.19)$
and $\rho=1+0.15\sin(2.7X+0.3)\cos(2.4Y-0.17)$ with $(X,Y)=x-vt$.
Run to 0.04 at CFL 0.46 and integrate absolute and squared errors with
an independent 8-point tensor rule. Normalize by the measured physical
volume globally and in the band of leaves touching a root seam. The table
gives finest-grid errors and final doubling rates for widths 4, 8 and 16.

| Method | Degree | Global L1 | Seam L1 | Global L1 / RMS rates | Seam L1 / RMS rates |
|---|---|---:|---:|---:|---:|
| RK | P1 | 3.294e-4 | 1.726e-4 | 2.04 / 2.01 | 2.20 / 2.27 |
| RK | P2 | 2.490e-5 | 1.484e-5 | 2.69 / 2.66 | 2.89 / 2.86 |
| RK | P3 | 7.085e-7 | 2.666e-7 | 4.21 / 4.16 | 4.23 / 4.22 |
| ADER | P1 | 3.294e-4 | 1.726e-4 | 2.04 / 2.01 | 2.20 / 2.28 |
| ADER | P2 | 2.497e-5 | 1.488e-5 | 2.69 / 2.66 | 2.89 / 2.86 |
| ADER | P3 | 7.087e-7 | 2.668e-7 | 4.21 / 4.17 | 4.23 / 4.23 |

Require every doubling rate above $N-0.85$ to allow pre-asymptotic effects.
The independent zero-velocity reaction $u'=-u$ at 4, 8 and 16 steps to time
one gave final orders 2.07, 3.07 and 4.03 for RK and 2.07, 3.07 and 4.08
for ADER. A separate source sink rejects a negative trial, counts only the
accepted source, then checks that retry exhaustion preserves the input.
The limiter test contracts a negative nodal density and verifies the weighted
integral and positive traces. Infinite density and NaN energy are rejected.

The Mach 2 shock has upstream density and pressure one, $\gamma=5/3$,
speed $s=2\sqrt{5/3}$ and downstream $(\rho,v_y,p)=(16/7,9s/16,4.75)$.
The tracer is proportional to density. Starting at $y=0.375$ the shock
passes the reversed 2:1 seam at $y=0.5$ and reaches about 0.646 at time
0.105. Use P1 with widths 8 and 16 and flag centers in $0.1<y<0.95$.
Mean sampled pressures behind and ahead were 4.464 and 1.110 with RK,
4.488 and 1.085 with ADER. Minimum sampled final pressure exceeded 0.949.
RK took 71 accepted steps with five retries and ADER took 69 with none.
The maximum absolute budget residual for any component across the shock and
transport runs was below $2.54\times10^{-15}$. The regression threshold is
$(256+24n_{\rm steps})\epsilon(1+|Q_0|+|B|)$ for those source-free tests.
