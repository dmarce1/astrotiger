# Outer-domain reference solutions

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
`ctest -R '^Coord[.]Outer$' --output-on-failure`. The
[tests](../tests/coord_outer.cpp) use the phase 01 geometry header for finite
interfaces only. They allow rounding error at the physical scale in addition
to the explicit truncation bounds.

Configuration checks retain positive scales in $[2^{-510},2^{510}]$ to keep
squares and ratios representable. Shell gaps must exceed $64\epsilon b$.
Each finite root and each individual layer must also meet the geometry
contract. Debug assertions check sample coordinates and finite coefficients.
Choose resolved intervals, modes and field scales in binary64.

Numerical reflection, boundary losses, stability and evolution errors need
later solver comparisons. This phase leaves the interior solve, angular
transforms on a mapped mesh and coupled radiation or GR extraction to later
work. The literature search found no validation of that combination in OctoII.
