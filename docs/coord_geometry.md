# Static mapped geometry, version 1

`coord::Root<D>` defines a map for one finite root. `coord::Bounds<D>` selects one leaf
inside it. Include [geometry.hpp](../include/coord/geometry.hpp) for point data and
[geometry_quadrature.hpp](../include/coord/geometry_quadrature.hpp) for integrals.
The interface is independent of integer adjacency, ownership, physics and time
stepping. Existing Cartesian operators keep their scalar spacing and dispatch.
The CPU geometry tests exercise these maps independently of any evolution.

```cpp
#include "coord/geometry_quadrature.hpp"
#include "dg/dg_matrices.hpp"

using Rule = dg_detail::Rule<20, Quadrature::gaussLegendre>;
auto const north = coord::Root<2>::disk(3, 0.5, 2.);
coord::Bounds<2> const leaf{{-1., -1.}, {0., 1.}};
auto const volume = coord::cellMeasure<Rule>(north, leaf);
auto const center = coord::evaluate(north, leaf, {0., 0.});
auto const inner = coord::facePoint(north, leaf, 0, {0.25});
auto const local = coord::inverse(north, leaf, center.x);
```

Here the center is the image of the reference midpoint. A physical centroid uses
$\int xJ\,dt/\int J\,dt$. Face 0 is the straight inner edge, and its outward
direction points toward the core.

## Coordinates and metric indices

Root coordinates $q$ and leaf coordinates $t$ each range over $[-1,1]^D$.
The bounds are in root coordinates. `Bounds<D>{}` covers the full root.
For midpoint $c_i$ and half-width $h_i$ of each interval, $q_i=c_i+h_it_i$.
`position` returns $x=X(q)$ and `evaluate` returns `Metric<D>` with the following
quantities. Roman $i,j$ index logical axes and $a,b$ index physical axes.

$$
 A_{ai}=\partial_{t_i}x_a=h_i\partial_{q_i}X_a,\qquad
 J=\det A>0,\qquad G_{ia}=J(A^{-1})_{ia},\qquad
 GA=AG=JI.
$$

Use `A[a][i]` and `G[i][a]`. Both already include leaf scaling. `gradient` applies
$A^{-T}$ to a scalar gradient with respect to $t$. In the Euclidean case,
`inverseNormalScale(i)` is $\lVert G_i\rVert/J$. Multiply a physical speed along
the unit normal by this factor to get a local reference speed. Order, limiter,
time integrator and the directions contributing to the CFL condition remain
decisions for the solver.

State components stay in the common physical Cartesian frame, including across
a reversal or permutation of tangents. A normal Riemann solve may use a temporary
rotated frame. [Schnetter et al.](https://arxiv.org/abs/gr-qc/0602104) compared
global and patch-local tensor bases in numerical relativity and describe the
advantages of a global basis for transfers.

For a supplied positive definite physical spatial metric $\gamma$,
`pullback(gamma)` returns $A^T\gamma A$. Coordinate volume is $J\,dt$.
`properVolumeDensity(physicalSqrtDetGamma)` returns
$J\sqrt{\det\gamma}=\sqrt{\det(A^T\gamma A)}$. A physical state already
densitized by $\sqrt{\det\gamma}$ needs only $J$. For GR, normalize the face
covector with the inverse physical metric before evaluating characteristic speeds.
The analytic chart supplies neither a spacetime solution nor connection sources.

## Finite roots and inversion

`Root<D>::version` is 1. `id()` returns a 32-bit integer and `kind()` identifies
the map family. Keep the version, factory choice, ID and parameters when describing
a grid. The in-memory variant layout has no wire or checkpoint format.

| Factory after the ID | Domain and constraints |
|---|---|
| `affine(lower,upper)` | Axis-aligned box in D = 1, 2 or 3, finite strictly increasing physical intervals. |
| `stretch(lo,hi,bend)` | D = 1. Apply $q+b(1-q^2)$ before affine mapping, with $-1/2<b<1/2$. |
| `warp(amplitude=0.05)` | D = 2. For $\xi=(1+q)/2$, use $X=\xi+\alpha\sin(2\pi\xi_0)\sin(2\pi\xi_1)e_x$. Require $2\pi\lvert\alpha\rvert<1$. |
| `annulus(inner,outer)` | D = 2. Radius increases affinely from a positive inner radius and $\theta=\pi(1+q_1)$. D = 3 adds `zLow,zHigh` and an independent affine axial interval. |
| `disk(a,R)`, `cylinder(a,R,zLow,zHigh)` | Square core and four wedges, with $R>\sqrt{2}a>0$. Cylinder extrudes all five roots. |
| `ball(a,R)` | Cube core and six wedges, with $R>\sqrt{3}a>0$. |
| `shell(inner,outer,wedge)` | Positive separated spherical radii, one of six wedge orientations, independently assigned root ID. |

The core has ID 0 and uses the affine map. Disk and cylinder use the first four
frames below, with $+z$ along the extrusion. Shells can reuse a frame with a
different ID. Each frame has positive orientation.

| Wedge ID or frame | Normal | Tangent 1 | Tangent 2 |
|---|---|---|---|
| 1 | +x | +y | +z |
| 2 | −x | −y | +z |
| 3 | +y | −x | +z |
| 4 | −y | +x | +z |
| 5 | +z | +x | +y |
| 6 | −z | +x | −y |

In a frame $(n,e_1,\ldots)$ of radial dimension $d$, define
$v=n+\sum_{j=1}^{d-1}q_j e_j$ and $s=(1+q_0)/2$. Use

$$
 X=bv,\quad b=(1-s)L+sH,\quad H=R/\lVert v\rVert,\quad
 L=a\ \text{(core transition)}\quad\text{or}\quad
 L=r_{\rm inner}/\lVert v\rVert\ \text{(shell)}.
$$

The tangential derivatives of $b$ multiply the same ray as the radial column.
They cancel from the radial block determinant, leaving
$(H-L)b^{d-1}/2$ in root coordinates. For an extrusion multiply by the axial
half-length. The corner condition above bounds $H-L$ from below on the entire
root. This is the centered, linear, equidistant case of the
[SpECTRE wedge map](https://spectre-code.org/classdomain_1_1CoordinateMaps_1_1Wedge.html)
with the radial axis first. Its [domain conventions](https://spectre-code.org/domain_concepts.html)
also compose affine element coordinates with a root map. [Calhoun, Helzel and
LeVeque](https://www.forestclaw.org/www_personal/papers/ca-he-le-2008.pdf)
describe a related single-block construction for circular and spherical domains.

Use `inverse(root,bounds,x)` for a local point in a *known* leaf. It returns an
empty optional outside the closed leaf, with a $64\epsilon$ allowance in root
coordinates for boundary roundoff. For a wedge, recover $b=n\cdot x$ and divide
the tangential components by $b$ before solving for $s$. The line stretch uses
the rationalized quadratic root. The smooth warp uses at most 56 bisections
along the monotone first coordinate. At the angle seam the lower endpoint wins
if available, otherwise the last angular leaf uses its upper endpoint.
An independent inner-radius check uses a relative physical tolerance so a
small hole cannot admit the axis through the logical tolerance.
A point may belong to multiple closed leaves. Only the integer topology can
select a unique owner.

Root and bounds construction reject invalid parameters. Use regular, resolved
intervals with enough precision to distinguish the physical images of neighboring
points. Leaf widths must be at least $2^{-52}$ in root coordinates. The code
reserves exponent headroom for leaf scaling and products of derivatives and
requires the minimum wedge gap to exceed $64\epsilon R$. Conditioning of the
inverse depends on chart distortion and leaf size. Floating-point errors in root
coordinates can be amplified by $1/h_i$ in leaf coordinates.
`requireRegular` rejects the named axis, pole and infinity degeneracies. Every
supported leaf has two endpoints, four edges or six faces according to dimension.

## Face integration and the solver contract

`facePoint(root,bounds,face,u)` uses `face = 2*axis + upper`. Tangents are
the increasing logical axes with the normal axis omitted. `u` has length
$D-1$. The result gives the physical point and `area`, the signed cofactor
row $-G_i$ on the lower side and $+G_i$ on the upper side. `measure()` gives
its Euclidean magnitude and `unitNormal()` the Euclidean outward normal.
Neither quadrature weights nor subface factors are included. Point endpoints
in D = 1 have unit measure.

A mortar is a shared integration grid. The forest chooses the coarse side,
or the lesser (root, Morton index, face) at equal level. Common coordinates $u$
use this side's tangent order. For a 2:1 tile with canonical child bits $b_j$,
coarse coordinates are $(u_j+2b_j-1)/2$. Scale the coarse area vector by
$2^{-(D-1)}$ **once**. With destination axis $j$ reading source axis $p_j$ and
sign $\sigma_j$, the fine leaf coordinates are $\sigma_j u_{p_j}$. Its child
bit in the destination parent equals $b_{p_j}$ XOR $[\sigma_j<0]$. At equal
level the owner uses $u$ directly. The peer still applies its signed permutation.
Compare the independently evaluated locations after any prescribed periodic
translation and verify opposite areas. Use one canonical area and one flux with
opposite signs in the lifts.

`quadrature<D,Rule>` visits reference points with axis zero fastest and passes
the product of 1D weights. The caller supplies a rule on $[-1,1]$ with static
`nodes` and `weights`. Adapt array ordering explicitly when a solver stores its
last index fastest. `cellMeasure<Rule>` and `faceMeasure<Rule>` integrate $J$
and $\lVert G_i\rVert$ respectively, with a constant affine shortcut. For
nonpolynomial charts a whole-face quadrature and the sum of its child
quadratures can differ.

For static conserved components use
$\partial_t(JU)+\sum_i\partial_i(G_{ia}F^a)=JS$ with the physical index summed.
The analytic samples are inputs for method-specific compatible metrics. Modal DG
needs a weighted mass and matching surface projection. Nodal DG needs compatible
volume derivatives and lifts. Finite volume and WENO use physical averages
$\int JU/\int J$ and consistent integrated normals. Verify a constant state in
every tested mode as well as the two-sided flux budget.
[Kopriva et al., section 5 and equations (44)–(48)](https://arxiv.org/pdf/1809.05206)
derive the separate volume and face requirements for free streams. The literature
search found no direct validation of all three OctoII methods with this shared
interface and HPX forest.

## Storage and verification

Keep one read-only specification per root and retain immutable face orientation
and tile information with the forest plan until regridding. Construct bounds
from integer extents once per leaf traversal. The reference evaluator uses
temporary point values, no per-cell cache and no communication. The tensor
visitor reuses the caller's quadrature tables.

For binary64, a full metric sample stores $8(2D^2+D+1)$ bytes and a face point
$16D$ bytes before any padding. With four points per axis in 3D this is
11,264 bytes per cell and 768 bytes per face if fully cached. Caching only
$J,G$ costs 5,120 bytes per cell and still requires positions for spatially
varying data. In comparison the six bounds values cost 48 bytes per leaf, or
can be regenerated. Recomputing a 3D cofactor matrix requires three cross
products (18 multiplies and 9 subtracts) and the determinant a three-term
dot product, in addition to the chart evaluation and leaf scaling. A face
needs one cofactor row. These are algebraic counts and potential cache payloads.
Actual instruction counts, traffic, and the choice of caching for a solver
require matched hardware runs. [Kronbichler and Kormann, figures 17–18](https://arxiv.org/pdf/1711.03590)
compare related storage choices for matrix-free DG.

[Coord.Geometry](../tests/coord_geometry.cpp) uses binary64 and the existing
20-point Gauss–Legendre rule for high-accuracy reference integrals. Its ordinary
comparisons use $128\epsilon\max(1,|x_{\rm ref}|)$, with up to 512 epsilon
for determinant and curved area checks and 2048 epsilon for tensor sums.
Five-point differentiation uses step $2^{-11}$ and a $2\times10^{-11}$
scaled tolerance. These bounds apply to the well-conditioned fixtures in the
test. They do not set evolution tolerances. Debug also checks invalid kernel
arguments. Configure with `BUILD_TESTING` and include
[the CMake fragment](../cmake/coord_geometry.cmake) after GoogleTest setup.
Run `ctest -R '^Coord\.Geometry$' --output-on-failure` in the build directory.
