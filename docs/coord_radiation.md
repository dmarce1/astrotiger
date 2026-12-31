# Gray M1 on static mapped elements

[GrayM1](../include/coord/radiation_reference.hpp) supplies a single-locality CPU
reference for optically thin transport. The [checks](../tests/coord_radiation.cpp)
use the existing [modal operator](coord_modal_hydro.md), including its physical
mass solve, oriented forest mortars, SSP RK3 and stage rejection. There is no
new production route or dispatch. The material source check samples the existing
point function independently. Coupled gas evolution, remaps, nodal and WENO
evolution, thick transport, higher moments, accelerators and distributed
execution remain outside this validation.

## Interface and units

Construct `coord::radiation::GrayM1<D>(c, ratio)` with the physical speed of
light in code units and $r=c/\hat c\ge 1$ (default 1). The examples below use
dimensionless simulation units. Use `State = std::array<double, 4>` in the
[volume solver](../include/volume_radiation.hpp) order
$U=(E,H_x,H_y,H_z)$, $H=F/c$. Even in 2D the angular space is 3D.
[Native DG](../include/radiation_state.hpp) uses $(H_x,H_y,H_z,E)$.

For a physical unit normal $n$ padded by zeros, `normalFlux(u,n)` returns
$A_n(U)=\hat c(H\cdot n,Pn)$. For $f=H/E$ and
$s=\sqrt{4-3|f|^2}$ the Levermore pressure is

$$
P=E\left[\frac{s-1}{3}I + \frac{3}{2+s} f f^T\right].
$$

The zero state gives zero flux. Test realizability with the
[volume solver's tolerance](../include/m2_closure.hpp),
$E\ge (1-64\epsilon)|H|$ for binary64. Bound the squared reduced flux by
one in the square root at the streaming limit. This leaves the stored moments
unchanged. Supply realizable states, including exterior data.

* `flux(u,a)` uses physical axis $a$. `riemann(l,r,n)` returns
  $(A_n(l)+A_n(r)+\hat c(l-r))/2$. Pass the owner's unit normal once.
  Multiply once by quadrature weight and surface measure, including the
  coarse tile factor. Subtract from the owner and add to the peer using the
  two oriented test traces. Only the coordinates of the traces change frame.
* `rate(u,g)` gives $\hat c\sum_i |G_i|/(2J)$ before the modal degree factor.
  The operator samples this rate and retries if a stage fails.
* `limit(cell,u)` is specific to modal Legendre elements. Apply one factor
  $\theta$ to all components about $\bar U=\int JU/\int J$. The
  [existing Bernstein transform](../include/dg/dg_declarations.hpp) streams
  controls to the native analytic cone intersection. Convexity then covers
  the whole polynomial in exact arithmetic. For a bad control with a vacuum
  or only roundoff-admissible anchor, revert to the mean. A negative return
  rejects a bad mean or nonfinite control without changing the cell.
  Even a zero contraction would propagate a NaN. A nodal or reconstructed
  field needs its own controls and physical mean. The transfer owner must
  check all four integrated components before accepting any family.

[Skinner and Ostriker, §§2.1 and 2.3, Eqs. 1, 14 and 17](https://arxiv.org/pdf/1306.0010)
derive the reduced-speed balances and describe the M1 closure.
[Rosdahl et al., Eq. 24 and Fig. 1](https://arxiv.org/pdf/1304.7126#page=8)
use global Lax–Friedrichs transport and compare beam spreading.
[Chidyagwai et al., Eqs. 4.2–4.4](https://arxiv.org/pdf/1706.10174#page=11)
intersect lines from the mean to DG point values with the realizability
boundary. Here the points are replaced by Bernstein controls. This sufficient
condition can overlimit, as discussed by [Dzanic](https://doi.org/10.1016/j.jcp.2024.113010).
[Kopriva et al.](https://arxiv.org/abs/1809.05206) explain the joint volume
and face requirements for uniform states on curved nonconforming grids.
We found no direct precedent for this combination of OctoII's physical modal
mean, gray point exchange and forest tiles. No general mapped CFL or
realizability theorem is assumed.

## Physical accounting

`Budget` holds integrated $(E,H)$ in extended precision. Populate `initial`
and `final` from physical cell integrals. Call `accept(step.boundary,step.source)`
only after success. The modal operator already integrated both in space
and time. With outward boundary $B$, input $S$ and signed changes from
floors and remaps, `residual()` returns

$$
Q_f-Q_i+B-S-\Delta Q_{\rm floor}-\Delta Q_{\rm remap}.
$$

For any such amount $q$, `physical(q)` gives $(q_E,q_H/c)$ and
`invariant(q)` gives $r(q_E,q_H/c)$. The latter converts the transport flux
to $(F\cdot n,Pn)$ for equal traces and converts the radiation change from
material exchange to the negative gas change. This matches the factors in
[gray exchange](../include/gray_exchange.hpp). For $r>1$ the unweighted sum
of physical gas and radiation energy or momentum need not be conserved.
There are no species or lepton fields in this reference.

## Reproduction and results

Include [the CMake fragment](../cmake/coord_radiation.cmake) under
`BUILD_TESTING`, build `coord_radiation` and run
`ctest -V -R '^Coord[.]Radiation[.]'`. The shorter `reference` case includes
the following controls.

* The direct Eddington factor, native Cartesian flux parity at scales
  $2^{-600},1,2^{600}$, reversed normals, vacuum, streaming, isotropy,
  the warped speed bound and a mixed 2:1 seven-block ball step.
* For $c=6$, $r=3$, direction $d=(2,2,1)/3$, core and +y wedge traces
  $E_L=2+x$, $E_R=1-x/2$ give normal energy flux $3+11x/6$.
  A segment of half-width $h$ has reversed peer linear moment $-11h^2/9$.
  The incorrect orientation gives $+h^2$. A split annular face separately
  tests arc length for dissipation and integrated normals for pressure.
* The warped quadratic limiter preserves all four integrals against a
  distinct 17-point Lobatto rule and analytic Jacobian. Replacing the physical
  mean by the constant mode changes the energy anchor by more than 0.001.
  On an affine linear element, NaN and either infinity in any field or mode
  require byte-preserving rejection, including a NaN slope at zero mean.
* For the [point exchange](../include/radiation_exchange.hpp) with
  $c=1$, $r=4$, stationary gas, $\rho=1$, internal energy 2, emission
  coefficient $1/8$, $\kappa=2$ and $\chi=3$, $E=2,H=0$ gives exactly
  zero exchange. With $E=2+x+y,H=(x,-y,1/4)$ on the warped unit square,
  integrated gas rates are $(2,3/2,-3/2,3/4)$ in energy-first order.
* An oblique affine beam with $c=6$, $r=1,3$ has
  $E=2+x/2+y/4+(1-3/r)t+t^2$ on a $2\times1$ box. Copying the internal
  stage trace to the exterior avoids imposing exact $t^2$ data on approximate
  RK stages. At $t=0.01$ the physical stored energies are 5.2102 and 5.2502,
  respectively. Both integrated outward invariant energies are 0.06.
  A separate sink forces one retry and verifies the accepted amounts alone.

The `pulse` case transports the same oblique direction with $c=6$, $r=3$
on the five-block disk (core half-width 0.5, radius 2). The energy is
$1+0.45\exp(-6.25|x-x_c|^2)$ with
$x_c=(-0.15,0.36)+(4/3,4/3)t$. Its center crosses the reversed +y seam
at $t=0.105$ and reaches $(0.13,0.64)$ at $t=0.21$. Give exact exterior
states. For 2:1, double the width of the +y wedge only. Take the largest
absolute component error at each point, then integrate with a distinct
eight-point Gauss rule per axis and physical volume weights. The band
contains both sides of that seam. Linear DG with RK3 and CFL 0.6 targets
second order. Require each successive rate above 1.2 on these coarse grids.

| Seam | Base width | Steps | Global L1 | Global RMS | Band L1 | Band RMS |
|---|---:|---:|---:|---:|---:|---:|
| 1:1 | 4 | 23 | 2.6703e-3 | 7.7090e-3 | 1.7970e-2 | 2.5096e-2 |
| 1:1 | 8 | 45 | 6.3834e-4 | 2.0316e-3 | 5.0877e-3 | 7.2476e-3 |
| 1:1 | 16 | 89 | 1.4095e-4 | 4.7121e-4 | 1.1349e-3 | 1.6361e-3 |
| 2:1 | 4 | 45 | 1.3005e-3 | 3.7084e-3 | 1.1379e-2 | 1.4749e-2 |
| 2:1 | 8 | 89 | 2.6653e-4 | 7.9282e-4 | 2.8084e-3 | 3.5597e-3 |
| 2:1 | 16 | 177 | 5.7961e-5 | 1.7633e-4 | 6.1161e-4 | 7.8673e-4 |

On base `13dd6fcc` with GCC 15.2, native C++23, Release `-O3 -DNDEBUG`,
`-fno-fast-math -ffp-contract=off`, rates ranged from 1.79 to 2.29.
No pulse needed limiting or a retry. The minimum sampled $E-|H|$ was
$-4.22\times10^{-15}$ (rounded outward). The largest invariant budget
defect was below $8\times10^{-15}$. Each component is checked against
$(256+24N_{\rm steps})\epsilon(|Q_i|+|B|+|S|)$ in invariant units.
These are regression bounds on the listed fixtures.

The same base passed the reference checks with assertions and UBSan at
`-O0 -g1`. With the Phase 06 chart equality change overlaid (SHA-256
`4e90eb70509f79510724be425a0bc3acb104dc507a54a742d94fd1668ec90227`),
both cases passed in Release and in Debug with assertions and UBSan
at `-Og -g1`. These were private CMake builds of this component on one
Sagan CPU, with no timing or production qualification.
