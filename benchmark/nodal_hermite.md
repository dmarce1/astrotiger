# Tensor Hermite gravity

The scalar and SIMD stellar drivers share this experimental option. Leave
`ASTROTIGER_GRAVITY_HERMITE` unset or set it to `0` to use the
[reciprocal James coupling](nodal_gravity.md). Select `1`, `2` or `3` for
derivatives of the DG polynomial, or `fv1`, `fv2` or `fv3` for reconstruction
from subcell averages. For example, run the expanding star with

```sh
cmake --build build --target nodal_star_multigrid_simd
ASTROTIGER_GRAVITY_HERMITE=1 ./build/nodal_star_multigrid_simd HLLC 8 kick wb 0.1 0.24 neighbor angular directed
```

## Solved and reconstructed fields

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

## Sources and boundary conditions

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

## Energy accounting

Both stellar drivers use the same field operator for equilibrium recovery
and live evolution. The interpolated field is shared at coincident traces.
The differentiated source and Hermite gather do not form a weighted
transpose pair. Ordinary multipole boundary forcing also breaks reciprocity.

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

Reproduce the ten paired cases for each degree-one source from the
repository root with

```sh
cmake --build build --target gravity_tests nodal_star_checks nodal_star_simd_checks nodal_star_multigrid nodal_star_multigrid_simd
ctest --test-dir build -R '^(Gravity|NodalGravity)\.' --output-on-failure
for source in 1 fv1
do
  ASTROTIGER_GRAVITY_HERMITE=$source python3 benchmark/nodal_gravity_compare.py \
    build/nodal_star_multigrid build/nodal_star_multigrid_simd "hermite_$source.csv"
done
```

## Prior work

[Lekien and Marsden (2005)](https://doi.org/10.1002/nme.1296) give the
64-condition tricubic reconstruction. [McCorquodale and Colella (2011)](https://msp.org/camcos/2011/6-1/camcos-v6-n1-p01-s.pdf)
describe high-order conversion between averages and point values.
[Mullen, Hanawa and Gammie (2021)](https://arxiv.org/abs/2012.01340)
derive conservative work from mass fluxes and gravitational fields.
The experimental OctoTiger `dg4` branch on MrCharlie used a tensor Hermite
finite-element operator with integrated DG loads (commits `4a514cb10` and
`60c60b68c`). The differentiated multigrid equations and thermal correction
above are specific to this experiment.
