# Finite outer domains and analytic references

[outer.hpp](../include/coord/outer.hpp) supplies three independent binary64
references in `coord::outer`. The header has no mesh, solver or runtime
dependency. Each call returns one sample with no allocated storage or
communication. The finite and outgoing profiles store three doubles each.
The vacuum reference stores one. No reference creates a cell at infinity.

## Finite shells

For $0\le\xi\le1$, `FiniteShell(a,b).sample(xi)` evaluates

$$
  k=\log(b/a),\qquad r=a\exp(k\xi),\qquad dr/d\xi=k r .
$$

[Florinski et al., Eq. 27](https://pmc.ncbi.nlm.nih.gov/articles/PMC7144351/)
use this grading to maintain relative radial spacing. For $N$ equal intervals
the ratio $\Delta r_i/r_i=\exp(k/N)-1$ is constant. Spacing increases outward
and the ratio of maximum to minimum radial derivatives is $b/a$.
Keeping $k/N$ fixed as the domain grows preserves the first cell thickness.
The inner cell can still constrain explicit evolution.

Use the sample radii as successive finite `Root<3>::shell` faces, retaining
the inner wedge orientations. Each v1 shell interpolates linearly between its
two faces. Its own chart supplies the metric inside that shell. The continuous
$dr/d\xi$ above describes the reference profile. The tests compare positions
and opposite area vectors from the six ball wedges through eight layers.
They integrate the continuous profile separately for volume per solid angle
and characteristic travel time.

## Connected finite layers

[outer_shell.hpp](../include/coord/outer_shell.hpp) builds the integer links and
ordered roots together. For example, `shells(FiniteShell(2, 8), 2, 0.5)` gives
a cube of half-width 0.5, six transition wedges reaching radius 2, then six
wedges from 2 to 4 and six from 4 to 8. Omit the optional core half-width
to leave the sphere at 2 as an inner boundary.
The returned `mesh` and `roots` work with the existing forest planner and
modal operator. Choose the leaf layout separately.

[SpECTRE's Sphere](https://spectre-code.org/classdomain_1_1creators_1_1Sphere.html)
uses successive six-wedge shells. Here every ring reuses the signed angular
links of `forest::coreWedges<3>()`. Successive rings pair face 1 with face 0
in the same frame. Only the innermost and outermost spherical surfaces can
be physical boundaries, and only the latter remains with a filled ball.
The [shell tests](../tests/coord_outer_shell.cpp) refine the three positive
wedges of the first layer, check common positions and opposing area vectors
on every mortar, then advance a constant Cartesian scalar using the existing
3D linear modal operator. That velocity crosses angular seams. Radial transport
alone cannot exercise transverse flux.

## Finite radial pulse

[outer_transport.hpp](../include/coord/outer_transport.hpp) evolves an initially
empty shell with a prescribed inner signal. Construct
`RadialTransport(FiniteShell(a,b), layers, level, c)` for one uniform forest
level, positive speed and no interior ball. Each 3D leaf has its own two
coefficients. The forest plan supplies its downstream neighbor. Angular faces
are characteristic surfaces with zero flux. This specialization requires
conforming radial interfaces. The mesh builder itself supports 2:1 mortars.

For outward advection $E_t+\nabla\cdot(cE\hat r)=0$, $q=r^2 E$ obeys
$q_t+c q_r=0$. A leaf of thickness $h$ and solid angle $\omega$ stores
$q(z)=a+bz$ on $-1\le z\le1$. Its physical energy is exactly
$\int E\,dV=\omega h a$. The inner face area divided by the squared radius
gives $\omega$, shared along the column. The radial edges come from the
positive x wedge. For these spherical shells $\lVert G_0\rVert/J=2/h$ in
leaf coordinates. A step with $c\Delta t\le \min h$ crosses at most one
face. This is the bound returned as a time by `maxDt()`.

[Van Leer, scheme III](https://doi.org/10.1016/0021-9991(77)90095-X) and
[Huynh, §2](https://ntrs.nasa.gov/api/citations/20140002885/downloads/20140002885.pdf#page=8)
describe exact advection of piecewise linear data followed by projection.
For unequal radial widths, carry the outgoing strip in its own reference
coordinate. Write $f=c\Delta t/h$, $g=1-f$, and $A=a-fb$. The strip passed
to the next leaf has coefficients $(a+gb,fb)$. Given incoming strip $(u,v)$
the projected coefficients are

$$
 a'=gA+fu,\qquad b'=3fg(A-u)+g^3 b+f^2 v.
$$

The same strip mean transfers $c\Delta t\,\omega(a+gb)$ out of one leaf
and into its neighbor. Limit only the slope to $[-a',a']$, the linear
nonnegative case of [scaling about the mean](https://www.math.purdue.edu/~zhan1966/research/paper/review.pdf).
The two-point Gauss rule projects the prescribed inflow over a step with
the earlier emission farther out. Supply a finite, nonnegative
`inflow(firstLeafIndex, time)` for $q$ to `advance(t, dt, inflow, crossed)`.
The return value reports injected and escaped energies. The optional output
span, if supplied, has one entry per radial face, including both boundaries.
Divide these step integrals by $\Delta t$ for mean luminosities.

Setup discards the forest after extracting one 32-bit successor and two
binary64 state coefficients per leaf, one solid angle and first index per
column, and one shared array of radial edges. There is no stage array,
per-step allocation or communication. The literature search found no direct
validation of this combination of the OctoII forest and projected radial
strips. It applies to this one-way scalar only.

### Finite-shell measurements

In dimensionless units the short mesh covers $[2,4]$ and the extended mesh
$[2,8]$. The extended mesh doubles the number of layers, preserving all
common faces to roundoff. Level 2 gives 96 angular columns and four
radial leaves per layer. The input is $q_R(t)=[4t(1-t)]^4$ on $[0,1]$,
zero elsewhere, with $c=2$. The analytic luminosity at $r$ is
$4\pi c\,q_R(t-(r-2)/c)$. Its integrated energy is $4\pi c\,128/315$,
approximately 10.21266945. Source, floor and regrid contributions are zero.

The following GCC 15.2 Release measurements use physical-volume means of
$|E-E_{\rm exact}|$ and RMS errors at $t=1$. The seam band contains the
radial leaf on each side of each interior layer boundary. $N$ counts
radial leaves on the short domain. Time steps are rounded down from
$0.85\min h/c$ so an even number of steps spans one time unit.

| $N$ | $\Delta t$ | Global L1 | Global RMS | Seam L1 | Seam RMS |
|---:|---:|---:|---:|---:|---:|
| 32 | 1/52 | 6.049e−5 | 8.135e−5 | 6.803e−5 | 8.907e−5 |
| 64 | 1/108 | 1.477e−5 | 1.993e−5 | 1.582e−5 | 2.073e−5 |
| 128 | 1/216 | 3.643e−6 | 4.963e−6 | 3.772e−6 | 5.064e−6 |

All four observed orders are between 2.00 and 2.11. This is a radial
refinement study at fixed angular resolution. A separate test lights one
angular column only and checks its breakthrough, the absence of transverse
leakage, and its independently known solid angle
$\arctan(0.25/\sqrt{1.5})$ from the
[rectangular detector formula, UCRL-1753](https://escholarship.org/content/qt58m1f8rr/qt58m1f8rr.pdf#page=5).

At $N=128$ the fixed observers give the following results. Peak time and
amplitude use a quadratic fit to the three interval averages around the
largest local maximum. The delay error is the fitted time minus
$0.5+(r-2)/c$. Peak luminosity is normalized by $4\pi c$. Width is the
luminosity-weighted time standard deviation, with exact value
$0.5/\sqrt{11}\simeq0.150756$.

| Radius | Peak time | Delay error | Normalized peak | Width |
|---:|---:|---:|---:|---:|
| 2.828427 | 0.91421381 | +2.45e−7 | 0.999971 | 0.150762 |
| 3.363586 | 1.18179323 | +3.99e−7 | 0.999969 | 0.150762 |
| 4 | 1.50000036 | +3.60e−7 | 0.999965 | 0.150762 |

At $t=1.5$ the exact pulse has delivered half its energy across $r=4$.
By $t=2.5$ it has left the short domain and remains inside the large
one. Across the three resolutions, the maximum energy still in the short
domain was $2.1\times10^{-17}$ at the final time. At most
$8.3\times10^{-13}$ escaped the larger domain early. The worst absolute
residual of stored plus escaped minus injected energy across both meshes
and both audit times was $1.64\times10^{-13}$.

Moving the exit from 4 to 8 changed normalized luminosity at the three
common spheres by at most $2.15\times10^{-15}$ over all steps. This tests
whether the finite boundary changes the upstream numerical solution.
The scalar has no incoming characteristic, so these data cannot measure
a physical reflection coefficient for a two-way system.

## Vacuum gravity and matching

Let $R$ be the matching radius. Supply a conservative bound on the distance
from the sphere center to **all** source support, including source extent.
`Vacuum(R, sourceBound)` requires $0\le\text{sourceBound}<R$. A solver must
establish that bound before using these data. There is no surface sheet.
Use the Newtonian sign $\nabla^2\Phi=4\pi G\rho$, $\mathbf g=-\nabla\Phi$,
with $\Phi(\infty)=0$. On **both** sides use the normal pointing from the
interior toward increasing $r$. The exterior's own inner face has the opposite
outward normal.

For one real harmonic coefficient $A=\Phi_{\ell m}(R)$ in any fixed
normalization, set $s=R/r$. The vacuum equation and isolated solution are

$$
 s^2\Phi_{\ell m}''-\ell(\ell+1)\Phi_{\ell m}=0,\qquad
 \Phi_{\ell m}=A s^{\ell+1}.
$$

Primes here denote $s$ derivatives. The second branch $s^{-\ell}$ diverges
or, for $\ell=0$, violates the gauge. [Grandclément et al., §2 and
Table 1](https://arxiv.org/pdf/gr-qc/0003072#page=10) use an inverse-radius
exterior and match both field and derivative across domains.
[Chaljub and Valette, Eqs. 23–24](https://arxiv.org/pdf/physics/0308102#page=9)
give the spherical Dirichlet-to-Neumann operator.

`mode(ell, A, s)` returns these coefficients, with $B=A s^\ell$.

| Field | General value | Match at $s=1$ | Spatial infinity at $s=0$ |
|---|---|---|---|
| `potential` | $sB$ | $A$ | $0$ |
| `radialDerivative` | $-(\ell+1)B s^2/R$ | $-(\ell+1)A/R$ | $0$ |
| `fluxPerSolidAngle` | $-(\ell+1)R B$ | $-(\ell+1)R A$ | $-R A$ for $\ell=0$, otherwise $0$ |

Use the derivative with physical area or the final row with solid angle.
The normal acceleration has the opposite sign. A centered mass has
$\Phi_0=-GM/r$ in the constant-one angular basis, so the integrated
gradient flux is $4\pi GM$ even at infinity.

The independent off-center reference uses $GM=1$, a spherically symmetric
source of radius 1 centered at $(1/2,0,0)$ and $R=2$. In the unnormalized
$P_\ell(x/r)$ basis the [Legendre generating function, DLMF
18.12.11](https://dlmf.nist.gov/18.12.E11) gives $A_\ell=-4^{-\ell}/2$.
The quadrupole at the match has potential $-1/32$ and radial derivative
$3/64$. The tests project the direct potential and normal derivative
separately with 20-point Gauss–Legendre quadrature. They also integrate the
Cartesian gradient against the six oriented wedge areas and compare the
result with the monopole flux at infinity. Through degree $p$, for
$z=1/(2r)$, the omitted potential and derivative have absolute bounds

$$
 T_\Phi=\frac{z^{p+1}}{r(1-z)},\qquad
 T_{\partial_r\Phi}=\frac{T_\Phi}{r}\left(p+2+\frac{z}{1-z}\right).
$$

These follow by summing the omitted series with $|P_\ell|\le1$. Both are
attained on the positive x-axis. This separates angular truncation from the
radial equation check, which uses centered differences on 16, 32, 64 and
128 intervals. The latter is exact through the cubic branch in exact
arithmetic and has maximum residual $2h^2(1-h)^2$ for $s^4$, $h=1/N$.

## One outgoing scalar

`OutgoingLayer(R,L,c)` describes $q=r^2 E$ satisfying $q_t+c q_r=0$
with constant $c>0$. [Zenginoğlu, Eqs. 28–32](https://arxiv.org/pdf/1008.3809#page=9)
chooses a time transformation to preserve outgoing speed. For this scalar
use

$$
 r=R+\frac{L\xi}{1-\xi},\quad
 \tau=t-h(r),\quad h=\frac{r-R-L\xi}{c},\quad
 h'=\frac{\xi(2-\xi)}{c}.
$$

At the match $h=h'=0$. Along the outgoing ray $d\xi/dt=(c/L)(1-\xi)^2$
and $d\xi/d\tau=c/L$. Thus $q(\tau,\xi)=q_R(\tau-L\xi/c)$.
`sample(xi)` returns $1/r$, $h'$, both speeds and the delay $L\xi/c$.
At $\xi=1$ these are $0$, $1/c$, $0$, $c/L$ and $L/c$.
Neither $r$ nor $h$ needs to be formed there. For a spherical pulse the
regular luminosity is $4\pi c q$. The tests check the analytic arrival,
peak, support width and integrated luminosity at fixed observers and the
endpoint. This equation has only one characteristic family.

## Verification scope

Include [the CMake fragment](../cmake/coord_outer.cmake) in the root
`BUILD_TESTING` block after GoogleTest setup. In Debug and Release run
`ctest -R '^Coord[.]Outer' --output-on-failure`. The [analytic checks](../tests/coord_outer.cpp)
allow rounding error at the physical scale in addition to the explicit
truncation bounds. The connected forest and pulse cases use
[coord_outer_shell.cpp](../tests/coord_outer_shell.cpp). Both Debug targets
compile and link with AddressSanitizer and UndefinedBehaviorSanitizer.

Configuration checks retain positive scales in $[2^{-510},2^{510}]$ to keep
squares and ratios representable. Shell gaps must exceed $64\epsilon b$.
Each finite root and each individual layer must also meet the geometry
contract. Debug assertions check sample coordinates and finite coefficients.
Choose resolved intervals, modes and field scales in binary64.

The finite evolution leaves the elliptic interior solve, mapped angular
transforms, gas dynamics, coupled radiation, GR and numerical evolution at
infinity outside its scope. It adds no production dispatch or HPX actions.
