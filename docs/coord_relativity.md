# Relativistic fields on a static leaf

[coord/relativistic.hpp](../include/coord/relativistic.hpp) provides pointwise
operations for regular three-dimensional charts in the solver's geometric units.
The tests exercise the CPU header directly. There is no mapped evolution,
matter coupling, tetrad transport, moving mesh or distributed route here.

## Basis and measure

Write \(A^a{}_i = \partial X^a/\partial \xi^i\) for the **leaf** map,
\(J=\det A>0\) and \(G=JA^{-1}\). The shared geometry includes all leaf
scalings. Use the following two representations separately.

* For stored FO-CCZ4 components, `physicalGradient` replaces the three rows of
  local derivatives in place by \(\partial_a u_f = G^i{}_a\partial_i u_f/J\)
  for every field \(f\). The tensor indices of the fields retain their original
  basis. This follows the common frame in
  [Pollney et al., p. 4, Eq. (5a)](https://arxiv.org/pdf/0910.3803#page=4).
  Adding chart Christoffel terms to these partials would double count the
  basis change.
* For explicit chart components, `chartVector` applies \(A^{-1}\) to a
  contravariant spatial vector. `Slice::spacetime` returns
  \(B^T g B\), with \(B=\mathrm{diag}(1,A)\), in time-first order.
  It uses \(A^T\gamma A\), shift \(A^{-1}\beta\), and unchanged lapse
  \(\alpha\) in the line element
  \(-\alpha^2 dt^2+\gamma_{ab}(dX^a+\beta^a dt)(dX^b+\beta^b dt)\).
  Covariant derivatives of transformed fields require the transformed
  connection.

Use `Slice` at the same physical point as the map or face sample.
With \(\gamma=\tilde\gamma/\phi^2\), its volume factor is
\(s=\sqrt{\det\tilde\gamma}/\phi^3\), including non-unit conformal
determinants in intermediate states. These weights use the
[3+1 volume relations of Gourgoulhon, Ch. 4](https://arxiv.org/abs/gr-qc/0703035).

| Integrand | Factor on reference quadrature weight |
| --- | --- |
| Scalar per proper spatial volume, such as \(\rho W\) | `properWeight` applies \(Js\) |
| Valencia stored mass, covariant momenta or energy, already densitized | `densitizedWeight` applies \(J\) |
| Spacetime scalar per coordinate time | \(\alpha Js\) |
| Flux through the spatial slice's face | `surface` supplies area \(sN\) and outward physical-basis covector \(C_a/N\), where \(C\) is the signed face cofactor and \(N^2=C_a\gamma^{ab}C_b\) |

## Validation

`Coord.Relativity` differentiates linear fields from mapped positions on a
cubed-sphere leaf and checks the spacetime matrix against an independent
orthonormal frame. It integrates baryon mass over two annular leaves, and
checks proper face area and orientation against transformed tangents.

The connection and curvature routines are test-only. They apply centered
fourth-order differences to the returned metric and its Levi-Civita
connection, using the convention in
[Carroll, Eq. (3.67)](https://vo.ned.ipac.caltech.edu/level5/March01/Carroll3/Carroll3.html).
For \(r=2+\xi^1\), \(\theta=\pi(1+\xi^2)\), the flat case has
\(\Gamma^1{}_{22}=-\pi^2 r\) and
\(\Gamma^2{}_{12}=\Gamma^2{}_{21}=1/r\). The covariant derivative of
a constant Cartesian vector and all 256 Riemann components must vanish
within stencil error. A curved control with
\(\alpha=1+x^2/2\), \(x=2\xi^1\) independently requires
\(R^1{}_{010}=\alpha\) and \(R^0{}_{101}=-4/\alpha\).
