# Tensor Hermite gravity

The scalar and SIMD stellar drivers share this experimental option. Leave
`ASTROTIGER_GRAVITY_HERMITE` unset or set it to `0` to use the
[trilinear James coupling](nodal_gravity.md). Select `james1`, `james2` or
`james3` for reciprocal Hermite interpolation with a single James solution.
For [independent reciprocal solves](nodal_hermite_independent.md) select
`jet1`, `jet2` or `jet3`. Each derivative has a separate projected source
and its own James solve. Both reciprocal methods skip the global thermal
correction. For ordinary multipole boundaries select `1`, `2` or `3` for
derivatives of the DG polynomial, or `fv1`, `fv2` or `fv3` for reconstruction
from subcell averages. For example, run the expanding star with

```sh
cmake --build build --target nodal_star_multigrid_simd
ASTROTIGER_GRAVITY_HERMITE=james1 ./build/nodal_star_multigrid_simd HLLC 8 kick wb 0.1 0.24 neighbor angular directed
```

## Reciprocal Hermite transfer

For `nodal::HermiteOptions{.degree = 1, .james = true}`, each center supplies
the same eight quantities used by a tricubic polynomial. Only the scalar
potential is solved for. Compute the derivative data by applying linear
stencils to that mesh field. Degrees two and three work similarly. This
changes the discrete field from the independently solved case below.

Let $B$ map grid values to DG potentials, including derivative stencils,
Hermite weights and boundary rows. Let $W$ contain the physical LGL volumes
and $V=h^3 I$ the grid volumes. Use the following two transfers and the
[fixed symmetric James solver](nodal_gravity.md) $S$.

$$
\rho_g=V^{-1}B^T W\rho,\qquad \Phi=B S\rho_g=K\rho.
$$

Here $VS=S^T V$, so $WK=K^T W$. For any accepted change in density,

$$
\Delta\left(\tfrac12 \rho^T W\Phi\right)
=\Delta\rho^T W(\Phi^0+\Phi^1)/2 .
$$

The existing midpoint mass work accounts for the entire binding energy
change. The Euler stage skips `balanceBinding` and RK mixing is unchanged.
Both equilibrium and live evolution use the same operator. Acceleration
comes from differentiating the interpolation with respect to position.

[The implementation](../include/nodal_reciprocal.hpp) caches one-dimensional
rows per element position and contracts them one axis at a time in both
directions. It deposits into the multigrid right-hand side. No
derivative planes or volume-sized transfer matrices are needed.
The [independent derivation and benchmark](nodal_hermite_independent.md)
explain how to extend the adjoint pair to every tensor component.

The two gravity centers per DG element sample different phases of the LGL
quadrature. Straight cubic interpolation with unfiltered center values
produced an alternating error when depositing linear density. The seven-point
value row $[1,-6,15,44,15,-6,1]/64$ preserves polynomials through degree five
and removes this alternating mode. At higher degrees the odd derivative
rows also need a zero alternating first moment. The one-sided closures
use up to five interior centers and are included in the transpose. They
preserve reciprocity even at the boundary. The interior linear density
test applies away from those closures.

## Differentiated multipole solves

At each gravity center the unknowns are the physical derivatives
$D^\alpha\Phi$ for $0\leq\alpha_x,\alpha_y,\alpha_z\leq n$.
The [multigrid solver](../src/gravity.cpp) solves one equation per component,

$$
\nabla^2(D^\alpha\Phi)=4\pi G D^\alpha\rho.
$$

| Tensor degree $n$ | Poisson solves | Polynomial degree per axis | Entries in a full derivative array |
|---:|---:|---:|---:|
| 1 | 8 | 3 | 64 |
| 2 | 27 | 5 | 216 |
| 3 | 64 | 7 | 512 |

At degree one each corner supplies the value, $x,y,z,xy,xz,yz,xyz$ derivatives.
[Tensor Hermite interpolation](../include/gravity_hermite.hpp) uses all eight
corners. The stellar update evaluates only the potential and its negative
gradient. The full array includes all mixed derivatives through $2n+1$ on
**each** axis. Derivatives above $n$ can have different limits on opposite
sides of a cell boundary. Choose the cell explicitly to select the trace.

Set `gravity::Options::hermiteDegree` independently of stencil `order` and
multipole `degree`. The underlying solver supports periodic or ordinary
multipole boundaries. The stellar drivers use fourth-order differences,
degree-four multipoles and 24 fixed symmetric interior cycles. James screening
has no derivative boundary rule here. The drivers still build with
`ASTROTIGER_JAMES=ON` so the default control is available.

Example using a span of $N_g^3$ finite-volume averages on a cube of width
$L$ and spacing $h=L/N_g$, with `N_g` a power of two and at least four.

```cpp
#include "gravity.hpp"
#include "gravity_density.hpp"
#include "gravity_hermite.hpp"

using H = gravity::Hermite<1>;
gravity::Solver solver(Ng, L, {.order = 4, .hermiteDegree = 1});
auto source = solver.hermiteSources();
gravity::finiteVolumeDensity<1>(Ng, h, averages, source);
auto const result = solver.solve(source);
auto const cell = solver.hermiteCell(i, j, k, 1);
auto const jet = H::jet({0.5, 0.5, 0.5}, h, cell);
double const phi_xxyzzz = jet[(2 * H::width + 1) * H::width + 3];
```

For supplied density derivatives the compact input uses one $N_g^3$ plane
per component, $k$ contiguous. Use `H::index(a,b,c)` to select the plane.
`hermiteSources()` borrows the output storage. The solver expands planes
in reverse order, so it retains only one hierarchy and one complete ghost
shell per field. The next solve or workspace request invalidates cell views.
The reported cycle count and relative residual are maxima over the solves.

## Sources and boundary conditions for multipole solves

* [DG sampling](../include/gravity_density.hpp) evaluates the cubic LGL polynomial
  at reference positions $\pm1/2$ along each axis. These are point samples.
  Derivatives taken inside an element omit jumps between elements.
* FV sampling integrates that polynomial on each of the eight gravity cells
  and fits seven neighboring cell averages per direction, extending vacuum
  by zero. The fit yields a point density and its physical derivatives. It
  can overshoot near sharp surfaces. External FV callers can pass averages
  directly to `finiteVolumeDensity` with the same vacuum convention.
* [Boundary evaluation](../src/gravity_multipole.cpp) forms one set of moments
  and analytically differentiates the same exterior spherical harmonics.
  The stellar drivers supply the original LGL quadrature masses. This keeps
  the monopole equal to the hydro mass and keeps the FV stencil from
  broadening the exterior source. For standalone calls, `solve(source)`
  computes moments from the undifferentiated density plane. Pass a
  `gravity::MultipoleMoments` as a second argument to supply a separate
  mass quadrature. Its positions are offsets from the box center divided
  by the box length and its weights are masses divided by $h^3$.
* A zero derivative source can still have nonzero boundary data. Faces,
  edges and corners share this expansion. `outside_expansion=1` flags
  any nonzero quadrature mass at or beyond the innermost ghost radius
  during the run. Check the source extent before interpreting the field
  there. A multipole expansion requires a vacuum margin.

## Why the multipole variants need a thermal correction

Both stellar drivers use the same field operator for equilibrium recovery
and live evolution. The interpolated field is shared at coincident traces.
For multipole solves the source and Hermite gather do not form a weighted
transpose pair. For example, moving a fixed mass between coincident DG
traces changes the element used for sampling, even though both traces see
the same potential. Ordinary multipole forcing adds a second asymmetry.
Moments determine ghost values without a matching transpose contribution
from the boundary back to the mass nodes. Tightening the Poisson tolerance
cannot repair these transfer mismatches.

Let $W$ contain the nodal volumes. After midpoint mass work, the correction
to **gas** energy required by $E_g=\tfrac12\rho^T W\Phi$ is

$$
C=\tfrac12\left(\Delta\rho^T W\Phi^0-(\rho^0)^T W\Delta\Phi\right).
$$

[The Euler stage](../include/nodal_stellar.hpp) distributes $C$ over wet nodes
in proportion to their resolved thermal energy. The correction changes gas
energy globally and leaves density, momentum and the entropy tracer alone.
A step that exhausts the thermal reserve triggers the existing retry logic.
The RK mixing formula is unchanged. The CSV column `peak_binding_correction`
is the largest absolute stage correction divided by the absolute initial
total energy. It measures the size of the correction even when the final
energy balance is at roundoff. James runs skip this correction.

## Verification on Sagan

### Reciprocity and smooth-field accuracy

For a direct exchange test, take $8^3$ elements on a unit cube with $G=1$
and set both sources to zero outside the central $4^3$ elements. For
zero-based nodal index $i$ in element-major order, let $a_i=2$ on multiples
of 13 and zero elsewhere. Set $b_i=1/(1+i\bmod19)$ except on multiples
of 71, where it vanishes. Both sources fit inside the multipole convergence
radius. Define $P(a,b)=a^T W Kb$. The last two columns give the maximum
absolute force component error on the separate smooth sphere test below.

| Method | Relative exchange defect $\lvert P(a,b)-P(b,a)\rvert/\lvert P(a,b)\rvert$ | Force, $8^3$ | Force, $16^3$ |
|---|---:|---:|---:|
| Trilinear James | 1.02e-16 | 1.08e-2 | 2.77e-3 |
| DG degree 1 | 1.94e-3 | 5.36e-4 | 3.31e-5 |
| FV degree 1 | 2.02e-4 | 3.37e-4 | 1.96e-5 |
| James degree 1 | 2.67e-16 | 7.71e-4 | 5.98e-5 |
| James degree 2 | 1.84e-17 | 8.41e-4 | 6.02e-5 |
| James degree 3 | 1.30e-16 | 8.45e-4 | 6.04e-5 |

Here the reciprocal cubic transfer improves the force over trilinear
interpolation but gives larger errors than the degree-one DG and FV
multipole solves. Increasing the Hermite degree alone gave no force improvement
on these meshes. The [regressions](../tests/test_nodal_gravity.cpp) also
check exchange over full boxes, including padded domains, and move mass
between coincident DG traces.

### Stellar evolution

The [reciprocal runs](results/nodal_hermite_reciprocal_sagan.csv) repeat
the ten cases below at each degree. All 30 scalar/SIMD pairs matched to
the printed precision, with zero retries and no binding correction.
A further $16^3$ degree-one HLLC automatic rotating equilibrium step
had peak density drift of 1.09e-15 and relative energy error of 8.91e-16.

| Degree | Maximum equilibrium density drift | Relative mass error | Relative total energy error |
|---:|---:|---:|---:|
| 1 | 3.11e-15 | 3.04e-16 | 8.74e-16 |
| 2 | 2.66e-15 | 1.22e-16 | 1.84e-15 |
| 3 | 3.40e-15 | 1.29e-16 | 2.00e-15 |

The [DG](results/nodal_hermite_dg_sagan.csv) and
[FV](results/nodal_hermite_fv_sagan.csv) tables compare scalar and SIMD
evolution for tensor degree one, with $8^3$ DG elements and $16^3$ gravity
centers. For each source, both LLF and HLLC ran the stationary, expanding,
translating and two rotating cases for 0.1 dynamical times. The final
metrics matched to the printed precision and all runs finished with zero
retries and zero mass outside the expansion radius.

| Maximum over the ten cases | DG derivatives | FV reconstruction |
|---|---:|---:|
| Absolute density drift in the three equilibrium cases | 3.33e-15 | 3.11e-15 |
| Relative mass balance error | 6.95e-17 | 2.59e-16 |
| Relative total energy balance error | 3.02e-16 | 7.80e-16 |
| Stage binding correction / initial total energy magnitude | 5.39e-5 | 1.43e-5 |

Each file ends with a separate $16^3$ HLLC test of automatic rotating
equilibrium recovery over one step of 0.01 dynamical times. The scalar
and SIMD metrics again matched. Peak density drift was 1.75e-15 for
DG and 1.25e-15 for FV. The table above covers the $8^3$ runs only.

The [smooth sphere test](../tests/test_nodal_gravity.cpp) uses
$4\pi G=1$ and $\rho=\max(1-r^2,0)^4$. Doubling the element count per
axis from 8 to 16 reduced the maximum absolute force component error from
$5.36\times10^{-4}$ to $3.31\times10^{-5}$ with DG derivatives and
$3.37\times10^{-4}$ to $1.96\times10^{-5}$ with FV derivatives.
This is one refinement interval on a smooth problem. The polynomial
degree alone gives no convergence guarantee at jumps or free surfaces.

Reproduce the ten paired cases for each of the five configurations from the
repository root with

```sh
cmake --build build --target gravity_tests nodal_star_checks nodal_star_simd_checks nodal_star_multigrid nodal_star_multigrid_simd
ctest --test-dir build -R '^(Gravity|NodalGravity)\.' --output-on-failure
for source in 1 fv1 james1 james2 james3
do
  ASTROTIGER_GRAVITY_HERMITE=$source python3 benchmark/nodal_gravity_compare.py \
    build/nodal_star_multigrid build/nodal_star_multigrid_simd "hermite_$source.csv"
done
```

## Prior work

[Hardy et al. (2015)](https://doi.org/10.1021/ct5009075) use paired grid
transfers and eight-component Hermite data for multilevel electrostatics.
[Stable and Accurate Filtering Procedures](https://doi.org/10.1007/s10915-019-01116-9)
discusses removing the alternating mode with high-order differences. The
choice of rows here accounts for AstroTiger's two-center LGL quadrature.
The literature search found no direct precedent for this combination with
James screening.

[Lekien and Marsden (2005)](https://doi.org/10.1002/nme.1296) give the
64-condition tricubic reconstruction. [McCorquodale and Colella (2011)](https://msp.org/camcos/2011/6-1/camcos-v6-n1-p01-s.pdf)
describe high-order conversion between averages and point values.
[Mullen, Hanawa and Gammie (2021)](https://arxiv.org/abs/2012.01340)
derive conservative work from mass fluxes and gravitational fields.
The experimental OctoTiger `dg4` branch on MrCharlie used a tensor Hermite
finite-element operator with integrated DG loads (commits `4a514cb10` and
`60c60b68c`). The differentiated multigrid equations and thermal correction
above are specific to this experiment.
