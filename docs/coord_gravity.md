# Newtonian gravity references on finite mapped leaves

[gravity_reference.hpp](../include/coord/gravity_reference.hpp) evaluates the
3D free-space field with potential zero at infinity. The results are a scalar
potential and an acceleration in physical Cartesian components. This field evaluator has no periodic images, tree or time evolution.
The [modal coupling](#prescribed-gravity-with-mapped-modal-euler) below
uses a static field to advance the gas and transfer energy during a regrid.
Both are local CPU references. Mapped production gravity remains unqualified.

## Evaluating the field

Use `coord::gravity_reference` and a rule on $[-1,1]$ as in
[geometry v1](coord_geometry.md). Give each owned leaf once, excluding ghost
copies and covered parents. A density callback `density(x)` receives a physical
point and returns mass per physical volume. With $y$ the target, the isolated
quadrature is

$$
m_i = \rho(x_i)J_iw_i,\quad d_i=x_i-y,\qquad
\Phi(y)=-G\sum_i\frac{m_i}{|d_i|},\qquad
g(y)=-\nabla_y\Phi=G\sum_i\frac{m_i d_i}{|d_i|^3}.
$$

Here $J_i$ includes the leaf size, and $w_i$ is the product of three reference
weights. Apply each once. Positive finite $G$ and a finite target are required.
Use resolved geometry and finite density and source samples. Accumulators use
`long double`, with binary64 positions, sample masses and returned fields.

- `sources<Rule>(root, bounds, density, visit)` emits `Source{x, mass}` at every
  node in axis-zero-fastest order. Cache a batch for multiple targets or
  consume it immediately. Each cached source holds four doubles.
- `direct(points, target, G)` sums a span of point masses. A coincident nonzero
  mass throws. A zero mass contributes nothing. To study distinct pairs only,
  pass the two subspans excluding the target index and add their fields.
- `integrate<Rule>(root, bounds, target, density, G)` integrates a continuous
  density over one leaf. Sum `Field` values using `+=`. An open rule such as
  Gauss–Legendre is required. Every incident leaf contributes at a seam.
- `cubicNode(lattice, node, h, G)` is a separate control for masses sampled on
  a uniform cubic lattice of spacing $h$. The caller supplies that layout.
  The indexed diagonal contributes $-2.837297479480619\ldots\,Gm/h$ and zero
  acceleration. This is the [default unsmoothed FMM potential convention](../benchmark/gravity_fmm.md).
  The returned acceleration differentiates the off-diagonal Newton kernel.
  The production FMM differentiates sampled potentials with a finite stencil.
  Its smooth option also changes the near weights. No equivalence of those
  force approximations is assumed.

### Continuous self integral

[Uieda, Barbosa and Braitenberg, equations 14–15](https://www.pinga-lab.org/pdf/paper-tesseroids-2016.pdf#page=3)
treat volume quadrature as weighted point masses and refine near a target.
[Duffy](https://doi.org/10.1137/0719090) transforms a vertex singularity on a
pyramid. [Malhotra and Biros, Appendix A](https://users.flatironinstitute.org/~dmalhotra/files/pubs/pvfmm.pdf#page=24)
apply this idea to cubic volume potentials. Here the pyramids live in **leaf
coordinates** and each transformed node still uses the physical map and $J$.
The literature search found no direct precedent validating this combination
on OctoII's seven-root ball with a fixed 2:1 seam.

If the target has leaf coordinates $a$, join $a$ to each face $v$ with
$v_k=\sigma=\pm1$. Skip zero-height pyramids. For a radial rule point $u$,
set $s=(1+u)/2$ and $t=a+s(v-a)$. Multiply the rule weight by
$\tfrac12|\sigma-a_k|s^2$. The $s^2$ factor cancels the $1/s^2$ acceleration
singularity on a regular chart. The original diagonal point has zero volume.
An unsplit full annulus at its angular seam has two preimages. Split it in
angle first. For targets outside the leaf the ordinary tensor rule applies.
Very close exterior targets, slender pyramids and distorted charts can still
need subdivision or a higher order. Check convergence explicitly.

For $p$ nodes per axis each leaf takes $p^3$ samples for an exterior target
and up to $6p^3$ for a target in the leaf. Each evaluation uses constant
workspace with no heap allocation by the reference. A direct sum over $N$
sources and $T$ targets takes $NT$ point interactions. There are zero
interlocality messages and zero network bytes in these local checks.

## Independent checks

Include [coord_gravity.cmake](../cmake/coord_gravity.cmake) inside
`BUILD_TESTING` with GoogleTest and the geometry and forest headers available.
Run `ctest -R '^Coord[.]GravityReference$' -V`. The
[tests](../tests/coord_gravity.cpp) passed in GCC 15.2 Debug and Release
(`-O3 -DNDEBUG`). Signed errors below are computed minus exact values.

1. A physical affine subbox checks the mass and a single source at two
   distances. An independent Ewald sum at splitting parameter $\sqrt{\pi}$
   checks the cubic diagonal. The [3D Coulomb quadrature literature](https://www.sciencedirect.com/science/article/pii/S0898122105000556)
   derives central corrections for a sampled lattice.
2. In $[-1,1]^3$, let $I=24\,\mathrm{asinh}(1/\sqrt2)-2\pi$ as in
   [Seidov and Skvirsky, equation 16](https://arxiv.org/pdf/astro-ph/0002496#page=3).
   For $\rho=1+x/2$ and $G=1$, symmetry gives $\Phi(0)=-I$ and $g_x(0)=I/6$.
   An adjacent target for a constant density uses analytic rectangular face
   integrals from the divergence theorem.
3. The seven-block ball has $G=M=1$, $R=2$, core half-width $1/2$, and
   $\rho_0=3/(32\pi)$. The interior solution is $\Phi=-3/4+r^2/16$ and
   $g=-x/8$. With two leaves per root axis and 16 points per leaf axis, six
   probes including seams and the surface gave maximum potential and
   acceleration component errors of $3.44\times10^{-15}$ and $2.80\times10^{-13}$.
   Spherical symmetry reduces binding energy to
   $2\pi\rho_0\int_0^2 r^2\Phi(r)\,dr$. Three radial Gauss points using the
   computed potential on the positive x axis gave
   $U-(-3/10)=-6.17\times10^{-11}$.
   A separate density $\rho_0[1+(r/R)^2P_2(x/r)]$ adds a pure quadrupole with
   moment $3R^2/35$. The tests check potential and all three acceleration
   components at two off-axis exterior radii.
4. Center a compact profile at $d=(1/2,0,0)$ with
   $\rho=(3465/(512\pi))\max(0,1-|x-d|^2)^4$. It has unit mass and spans
   the core and wedges. Use six Gauss points per axis, with the positive x
   wedge one level finer than the other roots. At $R=2$, compare 12 points
   along an oblique meridian against $-1/|x-d|$ and its negative gradient.
   Project the full field onto $P_2(x/r)$ along this meridian. For the exact
   axisymmetric solution the coefficients are $-1/32$ for potential and
   $+3/64$ for its outward radial derivative.

| Base level | Mass error | Max potential error | Max component error | Potential $P_2$ error | Radial derivative $P_2$ error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | +3.87e-4 | 2.36e-4 | 1.18e-4 | +8.76e-6 | −1.17e-5 |
| 1 | −4.88e-7 | 4.71e-7 | 3.21e-7 | +5.98e-8 | −1.09e-7 |
| 2 | +3.48e-8 | 2.09e-8 | 1.06e-8 | +5.31e-10 | −6.77e-10 |

The compact center is on the hanging interface. At level 2, the error in
$\Phi(d)=-3465/1280$ was $-3.42\times10^{-8}$ and the residual $g_x(d)$
was $-7.31\times10^{-7}$. A separate 376-source distinct-pair fixture gave
Release net force and torque magnitudes $4.70\times10^{-16}$ and
$1.97\times10^{-17}$. The discrete virial $\sum_i m_i x_i\cdot g_i$ agreed
with $\frac12\sum_i m_i\Phi_i$ within $6.67\times10^{-16}$. This identity
excludes the diagonal and tests pair reciprocity. Evolving self-gravity and field solver accuracy require separate runs.

## Prescribed gravity with mapped modal Euler

[Prescribed<D,N>](../include/coord/gravity_modal.hpp) wraps the existing
[mapped LLF operator](coord_modal_hydro.md) on one CPU locality. Supply a
side-effect-free `gravity(x)` returning `potential` and `acceleration` in
physical coordinates. The first $D$ components must satisfy $g=-\nabla\Phi$.
The potential must be static and single valued across every seam. A translated
periodic connection would require a compatible periodic field. The tests
use finite charts and a zero-shift angular identification.

The conserved energy is $E_{\rm gas}+\rho\Phi$ for a prescribed external
field. The gas does not generate this potential. Evolving self-gravity
would require the change in binding energy $\tfrac12\int\rho\Phi\,dV$,
a compatible field solve and time centering. This reference provides no
such solve, subcycling, floors, shock treatment or production route.

### Stage work

[Mullen, Hanawa and Gammie, equation 57 and following text](https://arxiv.org/pdf/2012.01340#page=8)
use the same Riemann mass flux for transport and gravity work.
[Zhang, Xing and Endeve, section 3.5.1](https://arxiv.org/pdf/2205.04448#page=7)
integrate gravitational work by parts using the DG density derivative in
spherical symmetry. Here we apply the constant-test-function identity to
each mapped leaf. The literature search found no exact precedent for this
combination with OctoII's canonical 2:1 tiles and synchronized modal transfer.

For a leaf $K$, choose $a_K$ as the potential at its mapped midpoint.
Let $M$ be the physical modal mass matrix, $b$ the basis, $R_\rho=M\dot\rho$
the assembled weak density moments, and $c=M^{-1}\int_K b(\Phi-a_K)\,dV$.
Use the same physical quadrature for the projection and stage assembly.
The energy moment for the constant test function becomes

$$
R_{E,0} =
-\sum_{q\in\partial K}
  \big[\widehat F_{E,q}+(\Phi_q-a_K)\widehat F_{\rho,q}\big]
-c^T R_\rho .
$$

Fluxes include quadrature and physical area, oriented outward. Each tile
has one solve, one potential sample per point, and opposite signs for its
two neighbors. By symmetry of $M$, the last contraction integrates
$(\Phi-a_K)\dot\rho$. The terms in $a_K$ cancel by the cell mass equation.
Thus each leaf transports gas plus potential energy with its neighbors,
even for a discontinuous density. The higher energy test moments retain
the physical volume source $m\cdot g$ with momentum density $m$.
All momentum moments receive $\rho g$. The update precedes the inverse
mass solve and the SSPRK convex combination.

Call `Prescribed<D,N>::advance(op,u,scratch,t,maxDt,cfl,boundary,gravity)`.
The result's `gas` reports the accepted step with corrected gas work.
`potentialOutflow` gives the accepted time integral of outward $\Phi\widehat F_\rho$ on physical boundaries. Add this to `gas.boundary.getEnergy()` for
the total boundary term. Rejected trials contribute nothing. An optional
stage audit receives the modal audit arguments followed by the instantaneous
potential outflow rate. Audit observations remain provisional until acceptance.

The added scratch per leaf holds $K_m+2$ doubles for $K_m$ modes, or 40
bytes for linear 2D and 48 bytes for linear 3D. Step entry rebuilds the
projection even when a regrid changes locations without changing the leaf
count. No source quadrature cache, extra stage field or network messages
are required. These are storage counts for a reference implementation.

### Synchronized transfer

Call `Prescribed<D,N>::regrid(op,u,tags,build,gravity)` between accepted
steps. It uses the phase 06 balance, family validation, transfer and transactional
publication path. The budget energy component includes $\rho(\Phi-a)$
with a single $a$ at the old first leaf midpoint. Restriction can change
the density-potential correlation. Add the old family potential energy
minus the new parent potential energy, divided by parent volume, to the
constant gas energy coefficient. This preserves family total energy while
leaving mass and momentum unchanged. Prolongation uses the nested polynomial
directly. A family that fails the integrated energy check, for example
because of insufficient quadrature, fails before publication.

The gas limiter preserves gas means but can change $\int\rho\Phi\,dV$.
This smooth-flow reference rejects limited stages and transfers. The caller
retains the starting field and mesh on failure. The accepted tests check
thermal positivity through the existing Euler policy.

### Coupling checks

Run `ctest -R '^Coord[.]Gravity(Reference|Modal)$' -V`.
[Coord.GravityModal](../tests/coord_gravity_modal.cpp) uses two fixed
masses of 0.3 at $(1/8,-1/4,\pm1.2)$ in simulation units with $G=1$.
The midplane annulus spans radii 0.65 to 1.7. At three successive
synchronizations the test refines a radial band, moves it inward by one
band width with the same leaf count, then coarsens it. Each regrid is
followed by a step of length 0.002 with linear modes. The test independently
replays the gas flux at each stage and integrates the analytic potential
and force with 18 Gauss points per axis. The force comparison isolates
the gravitational part of the computed momentum derivative.

| Base cells per axis | Splits and merges each | Max cell energy rate error | Max force component error per cell | Max step energy defect | Max remap energy defect | Max projected torque magnitude |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 8 | 5.55e-16 | 7.42e-16 | 6.53e-16 | 4.30e-16 | 9.20e-5 |
| 8 | 32 | 2.39e-16 | 2.27e-16 | 2.23e-16 | 1.94e-16 | 5.03e-7 |
| 16 | 128 | 2.01e-16 | 1.73e-16 | 7.68e-17 | 1.28e-16 | 7.55e-9 |

These are absolute residuals from focused GCC 15 Release and ASan/UBSan
Debug checks. The coarsest remap changed gas energy by up to $7.85\times10^{-8}$.
Repeating that run with $\Phi+8$ changed the final modal coefficients by
at most $2.23\times10^{-16}$. Torque is measured about the projected source
center. Pointwise gravity is central, but a curved cell's linear modal space
does not generally contain the physical lever arm. The projection leaves
a measurable torque bias that decreases under refinement in this test.

A 3D seven-root ball with a refined positive x wedge under constant
acceleration checks impulse, kinetic work and boundary transport. The
kinetic work error was $1.98\times10^{-15}$. Other controls check harmonic
hydrostatic balance on one annulus, solid rotation on an affine 2:1 mesh,
discarded CFL trials, limiter rejection and failed-transfer rollback.
These smooth equilibrium cases do not establish general well balancing.
