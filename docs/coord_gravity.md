# Isolated Newtonian gravity reference on finite mapped leaves

[gravity_reference.hpp](../include/coord/gravity_reference.hpp) evaluates the
3D free-space field with potential zero at infinity. The results are a scalar
potential and an acceleration in physical Cartesian components. The CPU
reference has no time stepper, periodic images, hydro coupling, AMR transfer,
tree construction, solver dispatch or communication. It registers no HPX
actions. Mapped production gravity remains unqualified.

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
excludes the diagonal and tests pair reciprocity. Coupled work, energy
conservation through regrids and solver accuracy require separate runs.
