# Cell-centered fast multipole gravity

Choose `--gravity.solver=fmm` or set `gravity::Options::method` to
`gravity::Method::fmm`. The [implementation](../src/gravity_fmm.cpp) is a CPU
solver on a uniform power-of-two grid. Reuse a [solver](../include/gravity.hpp)
at fixed width and box length. A local AMR calculation continues to deposit
on its existing auxiliary grid and gather by the volume adjoint.

| Option | Effect on FMM |
| --- | --- |
| `gravity.dimensions=2` | Square grid, logarithmic gravity, mass per unit depth |
| `gravity.dimensions=3` (default) | Cubic grid, Newtonian gravity |
| `run.mode=periodic` | Ewald sum, mean density removed and mean potential set to zero |
| `run.mode=multipole` or `james` | Isolated volume potential, including exterior ghost cells |
| `grid.order=2` or `4` | Centered gradient with one or two ghost layers |

The last two isolated names select different boundary constructions for
multigrid. Both lead to the same free-space problem for FMM, including
when a source lies outside the central expansion sphere. Neither construction
is needed to evaluate the volume integral directly. FMM works with
`ASTROTIGER_JAMES=OFF`. Hydrodynamic boundary conditions remain independent.

## Discretization

As in [Ethridge and Greengard](https://math.nyu.edu/~greengar/poiss2d.pdf),
the solve evaluates a volume potential. For cell width h, box length L = nh
and integer cell separation j, a source contributes G h² ρ times

* −1/|j| in three dimensions
* 2 log(|j|/n) in two dimensions.

Both choices give ∇²Φ = 4πGρ. The 2D potential is that of a distribution
uniform along the omitted axis. A unit point source has zero potential at
distance L in free space.

For the singular sample j = 0 use a corrected trapezoidal rule, a local
quadrature correction of the kind discussed by
[Aguilar and Chen](https://math.nyu.edu/~yuchen/onr/logcorr2.pdf) for the
logarithm and in the [3D Coulomb quadrature literature](https://www.sciencedirect.com/science/article/pii/S0898122105000556).
Let C be the regular part of the mean-zero periodic unit-box Green
function at the origin. The diagonal weight is −C in 3D and
−C − 2 log n in 2D. These weights cancel the regular field of a uniform
lattice of spacing h. This treats the input as samples at cell centers.
A piecewise constant reconstruction integrated over every source cell
would define a different quadrature.

## Translations and cost

[Dehnen](https://arxiv.org/abs/astro-ph/0202512) describes symmetric
Cartesian cell interactions. This implementation adapts CosmicTiger's
compact Cartesian basis, full quadratic tensor and scaled translations.
The reference paths in CosmicTiger are `docs/generated_fmm.md`,
`tools/cartesian/ewald.py` and `cosmictiger/gravity/periodic_fmm.hpp`.
The grid geometry permits reuse of translation operators by relative
position, as in [Ying, Biros and Zorin](https://web.stanford.edu/~lexing/fmm.pdf).
No generated particle kernel or cosmological unit conversion is required.

The defaults below use degree 12, squared separation 9 and no order
reductions. The solver-local `gravity::FmmOptions` also supports even
degrees 6 through 14, squared separations 4 through 16 and leaf widths
4 or 8 in 3D. In either dimension, set `degreeCuts2` to increasing
squared distances in box widths. At each threshold the ordinary M2L
drops two ranks, down to a minimum of six. The Ewald root, combined
coarse image tensors and parent-child shifts retain the full degree.
See the [calibrated schedules and comparisons](gravity_compare/optimized/README.md)
for a C++ example and accuracy limits.

1. A default leaf spans up to 4³ or 8² cells. Accumulate signed divided powers
   of the source offsets and shift the multipoles up the tree (P2M, M2M).
2. Boxes closer than three box widths open together. At each child translate
   the other children of nearby parents into its local expansion (M2L).
   The translations retain all pairs of ranks whose sum is at most the
   selected degree, including that source rank for the scalar.
   The local derivative and source moment bases are dual. Above rank two
   the Laplace trace identity eliminates two or more derivatives along the
   last axis. At degree 12 a 3D box stores 170 coefficients and a 2D box stores 26.
3. Propagate local expansions depth first (L2L). Evaluate them at cell
   centers (L2P) and add the tabulated near field (P2P). Isolated ghost
   targets follow the same tree with zero exterior density. Periodic ghosts
   copy the corresponding interior values.

Work and source storage are linear in the number of cells at fixed degree.
The local expansion stack grows with tree depth. All levels reuse one
set of Green derivatives, grouped by reflection. At a given target rank,
adjacent Cartesian powers access contiguous derivatives. On the two
coarsest periodic levels, multiple translations from the same physical
box are summed before contraction. For example, the first 3D subdivision
requires only eight translations per target after this reduction.

## Periodicity

[Yan and Shelley](https://www.sciencedirect.com/science/article/pii/S0021999117308501)
split periodicity into a finite near field and a precomputed far-field
translation. Here a single root M2L represents the periodic Green function
minus the same explicitly traversed lattice images with |m|² below
`separation2` (default 9). The
unwrapped displacement identifies each image even if two images fold
onto the same source box.

In unit-box coordinates, take α = 2. The real-space summand at r = |x + m|
is −erfc(αr)/r in 3D and Ei(−α²r²) in 2D. Both reciprocal sums use the
nonzero integer waves k with coefficient

$$
-\frac{\exp(-\pi^2 |k|^2/\alpha^2)}{\pi |k|^2}
\cos(2\pi k\cdot x).
$$

Add π/α² to remove the real-space mean. Differentiate at the origin after
analytically removing the central singularity. The implementation sums
|m| ≤ 5 and |k| ≤ 6 in extended precision at setup. The neutralizing
background gives the regular kernel a constant Laplacian of −4π, which
is why the full Hessian and second moments are needed.

## Work on the AMR mesh

In local 3D AMR the mesh deposits the gas and particle masses together.
Let $q$ denote those cell masses and $\Phi = Kq$ the periodic FMM
potential. At a fixed resolution the projected map $K$ is symmetric,
including the self term. Consequently

$$
\frac{q_1^T\Phi_1-q_0^T\Phi_0}{2}
= (q_1-q_0)^T\frac{\Phi_1+\Phi_0}{2}.
$$

The [AMR coupling](../include/amr_gravity.hpp) uses the accepted face mass
transfers and the midpoint potential, following the time centering in
[Mullen, Hanawa and Gammie, equations 57–59](https://arxiv.org/pdf/2012.01340#page=8).
The particle term uses the old and new CIC weights. The seven-point
Laplacian residual correction applies only to multigrid. FMM skips both
that correction and its density and residual buffers. When the grid
changes, the AMR remap separately accounts for the change in binding
energy.

The [AMR tests](../tests/test_amr_gravity.cpp) check per-cell work across
coarse and fine faces and total energy and momentum with moving particles
through remeshing. They exercise RK and ADER with synchronized steps and
subcycling.

## Accuracy and checks

The FMM truncation and quadrature errors differ from a multigrid stencil
residual. The multigrid tolerance, exterior multipole degree and cycle
limit do not tune the tree. Both cycle counters and residual slots are
unused and zero. At fixed settings refinement eventually
reaches a truncation floor. Reciprocity concerns the potential map.
A centered gradient of the approximate field can still have a net force
defect. Existing kick corrections remain in the coupling paths.

The [unit tests](../tests/test_gravity_fmm.cpp) use direct point-pair sums,
an independent periodic sum at α = 2.7, signed sources, ghost cells, a
constant offset, reciprocity and the analytic wave, sphere and disk.
The executable cases also exercise the solver selection and time-dependent
gravity callers.

### Integration checks on MrCharlie

The CPU Release build with James enabled passed the gravity and dark matter
unit suites, the AMR gravity and options tests, 33 application checks and
the HPX-only source check. A separate Debug build with James disabled
passed all 35 tests selected by `GravityFmm.*:Gravity.*` under GCC
AddressSanitizer and UndefinedBehaviorSanitizer.

The FMM dark-matter restart reproduced the uninterrupted particle CSVs
byte for byte. A mixed 3D AMR run on a refined Jeans wave with 37 particles
recovered the same gas and particle diagnostics at the checkpoint and
rejected a multigrid restart of the FMM data.

### Field errors on MrCharlie

Whole-grid relative L2 errors with G = 1, L = 2, M = 0.75, a fourth-order
centered gradient and expansion degree 12. The Release gravity library used
GCC, `-O3 -march=native`, James enabled and CUDA off. A small harness called
`problems::runGravity` with output disabled. Each row reports errors in the
potential and in the vector acceleration, respectively.

| Problem | Width | Potential | Acceleration |
| --- | ---: | ---: | ---: |
| 2D disk | 16 | 1.3672e-4 | 3.6734e-3 |
| | 32 | 8.4110e-6 | 2.5938e-4 |
| | 64 | 5.2369e-7 | 1.6748e-5 |
| 2D periodic wave | 16 | 3.6667e-4 | 4.1191e-4 |
| | 32 | 2.2967e-5 | 2.6352e-5 |
| | 64 | 1.4318e-6 | 1.6629e-6 |
| 3D sphere | 16 | 2.7675e-4 | 5.7994e-3 |
| | 32 | 1.7164e-5 | 4.1445e-4 |
| | 64 | 1.0709e-6 | 2.6855e-5 |
| 3D periodic wave | 16 | 7.4684e-4 | 3.2036e-5 |
| | 32 | 4.7110e-5 | 2.2958e-6 |
| | 64 | 2.9293e-6 | 9.3571e-7 |

The initial degree-eight 3D trial gave a 1.10e-3 absolute error at the
32³ periodic dipole corner and wave acceleration errors of 3.72e-5,
4.02e-5 and 5.70e-5 at widths 16, 32 and 64. Raising the degree to 12
passed the original 2e-4 absolute dipole check. At width 64, the periodic
3D acceleration already converges more slowly than the potential.

### Reproduce

```sh
cmake --build build --target gravity_tests dark_matter_tests astrotiger
ctest --test-dir build -R 'GravityFmm|GravityBadSolver' --output-on-failure
./build/astrotiger --run.problem=gravity --gravity.solver=fmm --gravity.dimensions=2 --run.mode=periodic --grid.order=4 --grid.cellsPerAxis=64 --output.enabled=false
```
