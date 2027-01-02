# Linear Einstein–Boltzmann transfers

The `cosmology` library includes the CPU solver from CosmicTiger
`62522bf3d9bdf7c77ceccef51226c3263fbb14a3`. Include
[`boltzmann.hpp`](../include/boltzmann.hpp) and link the `cosmology` target.
The example samples the signed CDM and baryon density contrasts at redshifts
49 and 0 for one comoving wavenumber.

```cpp
#include <cstdio>

#include "boltzmann.hpp"

int main() {
    cosmology::BoltzmannBackground const background;
    auto const modes = cosmology::solveBoltzmannTransfers(background, 0.1, {0.02, 1.0});
    for (auto const& mode : modes) {
        std::printf("%.8g %.12g %.12g\n", mode.scaleFactor, mode.deltaCdm, mode.deltaBaryon);
    }
}
```

Build one background for each cosmology and share it read-only across
wavenumbers. The constructor takes `BoltzmannParameters` and an optional
maximum scale factor (default 1.1). The densities are present-day fractions
of critical density, `hubble` is H₀ in units of 100 km/s/Mpc, and
`cmbTemperature` is in kelvin. The code computes photon and massless neutrino
densities from that temperature and `nEff`. Set `nEff = 0` to omit neutrinos.
Flatness fixes the cosmological constant.

Supply **k in Mpc⁻¹** and nondecreasing scale factors a = 1/(1+z) between
`minScaleFactor()` and `maxScaleFactor()`. The fourth argument,
`BoltzmannSolverOptions`, controls the error tolerances, maximum step in
ln a, maximum multipole and step budget. One integration returns all requested
epochs. A repeated epoch takes no additional steps.

## Conventions and scope

The equations use [Ma and Bertschinger (1995)](https://arxiv.org/abs/astro-ph/9506072),
synchronous gauge with CDM at rest. Equation 96 supplies the adiabatic
initial mode with η → +1. This reverses CAMB's unit-curvature sign.
Primes are derivatives with respect to ln a, the baryon velocity variable
is θᵦ/k, conformal time is in Mpc and the quadrupoles satisfy F₂ = 2σ.
The code evolves the Einstein trace independently to check the Hamiltonian
constraint. The returned `constraintResidual` is normalized by the sum of
the absolute constraint terms.

CosmicTiger's native H/He background uses the RECFAST 1.5.2 effective atom
with hydrogen switch 1 and helium switch 6. See
[Wong, Moss and Scott (2008)](https://arxiv.org/abs/0711.1357) and the
[RECFAST attribution and terms](../src/eb/recombination.cpp).
The background tabulates Thomson scattering and baryon sound speed on a
uniform ln a grid. The perturbation solver evolves photons, polarization
and massless neutrinos together with the metric and matter using the
original three-stage implicit method. It eliminates the tridiagonal
hierarchies before solving the 14-variable core. The port reuses per-mode
stage storage and uses a partial-pivot solve for both the core and the
three-variable recombination correction.

The solver returns linear transfers without a primordial spectrum or σ₈
normalization. It excludes massive neutrinos and late stellar reionization.
The default accuracy controls target matter transfers. CMB spectra are
outside the solver's scope.

## Periodic 2LPT initial conditions

With FFTW3 available, select the generator explicitly for the uniform
dark matter problem. For example, the following command
starts 32³ particles at redshift 49 in a 100 Mpc periodic cube.

```sh
./build/octoII --run.problem=dark_matter --run.mode=2lpt \
  --grid.scale.initial=0.02 --grid.boxLength=100 --initial.particleCount=32768 \
  --grid.cellsPerAxis=32 --lpt.seed=42 --run.finalTime=4 --checkpoint.interval=1
```

The particle count sets the Fourier resolution N independently of the
gravity mesh. Use N³ particles (N ≥ 3), or 2N³ with `--lpt.closePack=true`.
The ordinary lattice starts at integer nodes. The two close-packed lattices
start at offsets ¼ and ¾ of a cell in each direction, interleaved per node.
Rows have z varying fastest. The defaults are N = 32, a = 0.02 and L = 100
Mpc. Times are in Mpc/c, relative to the initial epoch. The default sphere
and the explicit wave mode are unchanged.

Set the flat background with `lpt.hubble`, `lpt.omegaB`, `lpt.omegaC`,
`lpt.heliumMassFraction`, `lpt.cmbTemperature` and `lpt.nEff`. The defaults
are in [BoltzmannParameters](../include/boltzmann.hpp). The driver derives
H₀, radiation, total matter and Λ from that same background. The box mass
is 3 H₀² (Ωc + Ωb) L³ / (8πG). Only `grid.scale.initial` may be set among
the scale options. Omit `initial.totalMass`. To restart, repeat the box,
gravity and background settings and supply `--checkpoint.restart=dark_matter.1.chk.h5`.
The checkpoint supplies the particles and epoch. Restart skips the EB solver
and all Fourier work, even in builds without FFTW3.

The [generator](../include/lpt.hpp) in the `lpt` target adapts CosmicTiger's
`src/cosmology/initialize.cpp`, `cosmictiger/cosmology/linear_power.hpp`
and `cosmictiger/cosmology/lpt.hpp` at the revision above. This port samples
one total matter field on the Fourier lattice. The standalone solver keeps
it collisionless. The coupled solver splits it into gas and particles.
The serial reference uses double-precision FFTW3 with independent
wavenumber integrations on the local HPX workers.

1. Solve the signed transfers at the initial epoch and today on the same
   logarithmic grid. Form δcb = (1 − fb) δc + fb δb and
   δ′cb = −h′/2 − fb (k/ℋ) (θb/k), with ℋ = a H/c and fb = Ωb/(Ωc + Ωb).
   Weight both amplitudes by k^((ns − 4)/2), with `lpt.spectralIndex=0.96605`.
2. Normalize the ensemble using the present-day power and the 8/h Mpc
   top-hat variance. The default is `lpt.sigma8=0.8607`. Zero gives a cold,
   homogeneous lattice and skips the solve. Use the same Gaussian modes for
   δcb and δ′cb, omitting DC and Nyquist planes. At fixed box length and
   `lpt.seed` (default 42), every shared, retained wavevector gets exactly
   the same complex Gaussian draw at every resolution. The counter uses
   signed integer wave numbers, so fresh starts differ from older versions
   that indexed by FFT storage position. Finer grids add short waves that
   also contribute to the quadratic displacement. For comparison, see the
   [N-GenIC seed convention](https://wwwmpa.mpa-garching.mpg.de/gadget4/05_parameterfile.html).
3. For ∇²φ = δcb, construct S = Σᵢ<ⱼ (φᵢᵢ φⱼⱼ − φᵢⱼ²) on the unshifted grid.
   With F(k) = i k / |k|², the Fourier displacements are Ψ₁ = F δcb and
   Ψ₂ = (3/7) F S. The canonical momentum per mass is
   a²H [F δ′cb + f₂ Ψ₂]. CosmicTiger uses the Einstein–de Sitter kernel and
   f₂ ≈ 2 [Ωm / (Ωm + a³ (1 − Ωm))]^(6/11). The EB input already includes
   growth to the initial epoch. See [Jenkins §2.1](https://arxiv.org/pdf/0910.0258#page=2)
   and [Crocce, Pueblas and Scoccimarro, Appendix A](https://arxiv.org/pdf/astro-ph/0606505#page=13).

## Gas and dark matter

The [coupled driver](../README.md#shared-2lpt-start-for-amr-gas-and-dark-matter)
uses the single-species initialization described in the
[Nyx guide](https://amrex-astro.github.io/Nyx/docs_html/ICs.html). Both
components trace the same total-matter realization. For each mass element
the particle keeps Ωc/(Ωb + Ωc) of its mass. The remaining Ωb/(Ωb + Ωc)
and its share of the momentum are deposited with the same periodic
cloud-in-cell weights on the base gas mesh. Omit `initial.totalMass`.
Both fractions must be positive. Use enough samples to cover the base
cells. Empty cells are rejected before evolution. Increasing the lattice
resolution or reducing the gas mesh width improves coverage.

The initial epoch a defaults to 0.02. The default stationary solver
uses physical positions a x and peculiar velocities p/a. With
[`--lpt.live=true`](ABEL.md#live-expansion-from-2lpt), the solver keeps
comoving x and canonical p and evolves the scale factor. Each gas
contribution starts with the homogeneous RECFAST pressure to density
ratio at a. In the live frame its specific thermal energy gains the
same factor of a² as the specific kinetic energy. The solver deposits its thermal and kinetic energy.
The cell's energy in excess of bulk motion includes the velocity variance
within the cell and sets the entropy tracer. This conserves the total
deposited energy without a separate subgrid turbulence field. See
[Schmidt et al.](https://arxiv.org/abs/1309.3996) for the distinction
between resolved and unresolved kinetic energy in AMR.
The initial DG data are cell means with zero higher modes. Conservative
AMR refinement and the usual patch ownership and migration follow.
Gas Silo coordinates span the physical box from zero to `a × grid.boxLength`.
In a frozen run the particle CSV also uses this physical box. In a live
run the CSV stores x and p with the current a, as for particle-only 2LPT.
The reported gas `mass` is the mean density in the solver frame. Multiply by
the comoving volume for a live run or the physical volume for a frozen run
before comparing it with the integrated particle mass.

On a distributed start, each HPX locality generates its own hpxfft lattice
slab and deposits the gas in its assigned base-grid x planes. The particle
lattice and the gas grid may have different widths. Wrapped clouds go only
to the owners of planes with nonzero weight. Each owner visits contributions
in global lattice order, including those crossing the periodic seam, and
sends the five conserved cell means directly to the corresponding leaf
owners. These owners compute the entropy tracer and keep the DG modes
and partial densities across step boundaries. They exchange the two
means used by the refinement indicator at shared faces. The console
combines marked tiles into the next layout. Patches that need remote
data receive the overlapping donor cells directly, including the old
potential when a change of binding energy must be applied.

The console holds the layout, its own patches and compact halo data.
Silo and HDF5 output visit one patch at a time. The checkpoint reader
uses the saved layout to choose new owners before reading any gas modes.
No global gas field is assembled during refinement, output or restart.

The particles move from their lattice slabs to the owners of their AMR
leaves and stay there between steps, migrating as needed. The distribution
therefore depends on the patch layout, including the single-owner case
when the mesh has just one patch. Force moments and particle diagnostics
use contiguous ID ranges and pass the running sums between owners in order.
CSV and joint HDF5 I/O stream at most 8192 particle rows per block in
global ID order. Restarts use the saved particle count and skip deposition.
A fresh distributed run with output disabled needs no particle I/O buffer.

## Distributed generation with hpxfft

Configure with `OCTOII_DISTRIBUTED_2LPT=ON` for multi-locality starts.
The default build still uses local FFTW3. The distributed build uses the
[pinned HPX 2 FFTW3 submodule](../hpxfft) for both local and distributed
transforms. It shares a single build with `OCTOII_BUILD_PHYSICS_MMS`.
Use double precision and HPX 2 with networking enabled, the MPI parcelport
enabled, the TCP parcelport disabled and allocator caching disabled
(`HPX_ALLOCATOR_SUPPORT_WITH_CACHING=OFF`). The pin checks that HPX 2.0.0
includes the scheduler shutdown fix (HPX #7864).

```sh
git submodule update --init --recursive -- hpxfft
./hpxfft/hpx/prepare-codelets.sh
cmake -S . -B build-lpt -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR" \
  -DOCTOII_DISTRIBUTED_2LPT=ON -DOCTOII_AMR_LAUNCHER="mpiexec -n 2"
cmake --build build-lpt --target octoII lpt_tests lpt_distributed_tests
mpiexec -n 2 ./build-lpt/octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --run.problem=dark_matter --run.mode=2lpt \
  --initial.particleCount=32768 --grid.boxLength=100 --run.finalTime=4
ctest --test-dir build-lpt -R '^LptDistributed[.]' --output-on-failure
```

The console starts a single collective on fresh runs with multiple HPX
localities. Each locality solves a cyclic subset of the log-k grid, shares
three scalars per sample and integrates σ₈ in the original order. Gaussian
draws use global Fourier indices. The [transposed layout](https://fftw.org/fftw3_doc/Transposed-distributions.html)
keeps the complex field in y slabs and the real field in x slabs, saving a
redistribution per transform. Each locality stores only its own portions
of the Fourier fields, Hessian products and particle lattice. The common
one-dimensional spectrum and squared-radius lookup tables have no N³ term.

For a distributed consumer, call `dark_matter::generate2LptSlab` once per
initial HPX locality, in the same order with identical arguments.
Serialize calls with other FFTW planning or cleanup. Even a site with no
rows participates. Each block contains the particles of its original
Lagrangian x slabs in global row order. Particle i has stable ID
`block.firstId + i`. Displacement can move a particle outside its original
slab. An Eulerian mesh consumer must assign owners from wrapped positions.

For [distributed standalone evolution](../README.md#standalone-dark-matter-on-hpx-localities),
add `--amr.distributed=true` to the two-locality example above. Each
worker keeps its own initial block, evolves it and routes cloud-in-cell
queries to the field owners. The console streams output in lattice order.
Restart reads the same checkpoint format across locality counts and
bypasses generation. Keep the original box length and expansion settings.

With local evolution and multiple HPX localities, the driver calls
`generate2LptDistributed` on the console. After the transforms it collects
only positions and momenta in bounded batches (default 262144 particles
per site, tunable via `batchParticles` from 1 to 1048576). The console
stores the complete particle array in this mode. With one locality the
driver continues to use the original serial generator.

## Verification

In a configured build with testing enabled, run

```sh
cmake --build build --target boltzmann_tests
ctest --test-dir build -R '^Boltzmann\.' --output-on-failure
```

[The tests](../tests/test_boltzmann.cpp) check the native CosmicTiger transfers
and the signed CAMB 1.6.5 reference values from CosmicTiger's
`tests/boltzmann.cpp` at k = 0.1 Mpc⁻¹. The convergence test compares
the default hierarchy (ℓ = 64, relative tolerance 10⁻⁶) to ℓ = 128 at
10⁻⁸ for six wavenumbers between 10⁻⁶ and 10 Mpc⁻¹.

With FFTW3, build `lpt_tests` and `octoII` as well. Run
`ctest --test-dir build -R '^(Lpt[.]|Problems[.]DarkMatter2Lpt)' --output-on-failure`.
The kernel tests compare both positions and momenta with analytic plane
waves. The driver test generates nonzero EB perturbations and compares
the restarted and uninterrupted particle files byte for byte.
