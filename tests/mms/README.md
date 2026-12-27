# Composable manufactured solutions

`mms_physics` checks AstroTiger physics kernels separately and in combination
using a common second-order, periodic, cell-centered test integrator. For
orders 1 through 4 on the production spatial solvers see
[the 3D DG study](dg.md). The original `mms_convergence` driver also
supports Euler ADER comparisons.

[Measured convergence](validation.md) includes all 47 selections and five finer studies.

## Build and run

Use a double-precision hpxfft checkout and HPX 2 with its MPI parcelport on,
TCP off and allocator caching off. The FFT library checks these requirements
at configure time. One HPX locality runs both the Fourier reference and the
mesh study. No external launcher is required.

```sh
git submodule update --init --recursive -- hpxfft
./hpxfft/hpx/prepare-codelets.sh
cmake -S . -B build-mms -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR" \
  -DASTROTIGER_BUILD_PHYSICS_MMS=ON -DASTROTIGER_NUCLEAR_NETWORK=aprox13
cmake --build build-mms --target mms_physics
driver=build-mms/tests/mms/mms_physics
"$driver" --physics=single --check
"$driver" --physics=coupled --check
"$driver" --physics=hydro+gr+nuclear --min-width=16 --max-width=64 --check
ctest --test-dir build-mms -R '^PhysicsMMS[.]' --output-on-failure
```

An existing FFTW 3.3.11 tarball can replace the codelet preparation command
by passing `-DFFTW_ARCHIVE=/absolute/path/to/fftw-3.3.11.tar.gz`. Omit the
nuclear option to build without a network. Requesting nuclear explicitly on
such a build is an error. With this study enabled, James and the original
MMS use the same bundled local FFTW as hpxfft.

## Selecting physics

Use `--physics=all` for singles followed by the coupled regression cases,
or join module names with `+` in any order. Use `--physics=matrix` to run
every distinct selection in increasing module count (47 with a network,
23 without). Magnetic fluid includes hydro, so the matrix counts it once.
The registry selects state blocks
and additive interactions separately. A combination with no applicable
interaction still runs each selected equation on the same mesh.

| Module | Equations and interactions |
| --- | --- |
| `hydro` | Euler LLF flux and entropy tracer. With GR, use Valencia hydro, geometric sources and stress-energy backreaction. |
| `mhd` | Magnetic fluid in place of Euler, HLL with constant normal field. With GR, use Valencia GRMHD with a transverse field. The cleaning wave is unexcited. |
| `gravity` | Periodic 3D multigrid Poisson solve, potential and all three accelerations. Feed the current gas density to every stage, or the prescribed density in the absence of gas. Apply momentum and energy sources to the gas. |
| `gr` | FO-CCZ4 volume operator and face fluctuations, with a forced harmonic gauge wave. Fluid data are at rest on the exact wave. |
| `radiation` | M1 transport and HLL fluxes. Newtonian gas adds mixed-frame energy and momentum exchange with absorption 0.2 and total opacity 0.4. With GR, M1 is a separate flat-space transport check. |
| `nuclear` | Evolve all network mass fractions and heat the gas. With no gas, evolve a thermal variable at prescribed density. |

The harness combines production kernels in a controlled problem. A GR run
with Newtonian gravity adds an artificial body force to the Valencia system.
GR with nuclear heating tests a manufactured matter coupling. Neither case
establishes a physical stellar model, a new production driver or an
Einstein constraint solution. Local closures reused by both sides of the
test can have common errors. Retain their independent unit tests.

## Reference and convergence criterion

Write `s = x − t/2` on a unit periodic domain. For a conservative balance
law with physical source S, add

```text
Q(s) = d/ds [F(U*(s)) − U*(s)/2] − S(U*(s)).
```

The HPX FFT computes the derivative on a separate grid of 8 times the finest
width. It transforms two real fields per complex line, zeros the mean and
even Nyquist mode, and normalizes the inverse. Analytic mode tests run before
the study. A timestep of 1/(4N) aligns the predictor and corrector samples
with this grid at every refinement. The run uses N/2 steps to reach t = 1/8.
Each step uses unlimited piecewise linear reconstruction, one oriented face
solve per interface and Heun's two-stage update. The numerical rates always
use the evolving state. Only the added forcing is prescribed.

* The reference density is 1 + 0.08 cos(2πs). The potential is its zero-mean
  perturbation times −4πG/(2π)² with G = 1. Differentiate its negative for
  the acceleration. The solver extrudes the density across y and z and the
  final norms include the entire cube.
* On the unit-speed vacuum gauge wave the FO-CCZ4 operator equals −∂x g.
  Hence its effective reference flux on this profile is g. The numerical
  side uses the nonconservative operator. The exact matter projections
  independently supply the stress terms. GR scales the gas density and
  pressure by 0.01.
* The network exposes finite burns. Evaluate a fixed 10⁻⁸ s probe with
  `Network::burn` and scale the changes to 10⁻⁵ s per code time unit.
  Inputs use 10⁷ g/cm³ and 10⁹ K as reference scales. Temperature follows
  p/(0.08ρ) in gas runs. The specific energy scale is 10¹⁷ erg/g in the
  Newtonian test and c² in Valencia. The isotope equation uses
  ∂t X = α(R/W − vˣ∂x X) with zero shift. The heating four-force contributes
  αDq( vᵢ, 1 ) to densitized momentum and energy. The exact composition
  derivative is analytic. A separate short helium burn checks mass, signs
  and heat per gram against the triple-alpha Q value. Refinement measures
  the outer coupling and time integration at a fixed burn interval.

CSV rows report relative L1, L2 and maximum norms across each field block.
The rate is log₂ of the previous L2 error divided by the current error.
`--check` requires at least two widths and a finite rate of at least 1.5
for every block on every doubling. Gravity has separate potential and
acceleration checks. The first width has no observed order.

## Extending the study

Allocate a block in `Physics`, supply its exact state, continuum flux and
physical source in `exact`, then connect its production cell and interface
operators in `volume` and `face`. Include terms exchanged with other blocks
on both sides. Register an isolated test and an interacting case in
`study.cpp`. For a nonconservative operator supply the corresponding exact
profile contribution, as in `exactGr`. No new integrator or FFT plan is
required for an additional field.

## Prior work

* [Salari and Knupp, SAND2000-1444](https://www.osti.gov/biblio/759450)
  describe imposing an exact solution by forcing and measuring observed order.
* [Johnson, Notes on FFT-based differentiation](https://math.mit.edu/~stevenj/fft-deriv.pdf)
  explains periodic derivatives and the even-grid Nyquist convention.
* [Dumbser et al., Eqs. 52–53](https://arxiv.org/abs/1707.09910) give the
  FO-CCZ4 gauge wave used here with a modified phase speed.
* [Freno, Carnes and Weirs](https://arxiv.org/abs/2007.14376) separate
  transport verification from reacting source checks. No close precedent
  was found for this specific combination of FO-CCZ4, Valencia and a
  fixed-interval nuclear burn.
