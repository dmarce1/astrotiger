<p align="center">
  <img src="docs/images/octoII-logo.png" alt="Octo II" width="320">
</p>

# Octo II

[OctoII: High-Order Adaptive Multiphysics Methods for Computational Astrophysics (PDF)](paper/octoII.pdf)

[Methods index](paper/methods.csv) · [Source and measurements (ZIP)](paper/octoII-source.zip) · [Project timeline and physics chart](docs/timeline/index.html)

Download the timeline HTML and open it in a browser to explore the milestones, physics implementations and films offline.

The [physical constants reference](docs/physical_constants.md) documents the
CGS values, unit conversions and language bindings shared by the solvers.

See the [source and library guide](docs/source_guide.md) for file extensions,
compiled libraries, and required and optional dependencies.

Build with GCC 13 or newer, CMake, HPX, Boost.Units and Boost.Stacktrace
headers, libbacktrace, HDF5 (C and C++) and Silo with its HDF5 driver
(`libsilo-dev` on Debian/Ubuntu). The [fatal signal diagnostics](tests/stacktrace/README.md)
can use the copy of libbacktrace bundled with GCC.
Set `HPX_DIR` to the directory containing `HPXConfig.cmake` if HPX is outside
the CMake search path.
The manufactured solution study and James gravity boundaries use FFTW3
via pkg-config. James is enabled by default when FFTW3 is found. Configure
with `-DOCTOII_BUILD_MMS=OFF -DOCTOII_JAMES=OFF` to omit both.
The gravity library includes the local FFT solver whenever the FFTW3
target is available, including builds using the FFTW shipped with hpxfft.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
ctest --test-dir build -R '^Dg' --output-on-failure
```

On systems with `/var/tmp`, Make and Ninja builds use it for compiler
temporaries when `TMPDIR` is unset or points to `/tmp` or `/var/tmp` at first
configuration. Other settings, such as job-specific scratch, stay under
environment control. Pass `-DOCTOII_COMPILER_TMPDIR=/path/to/scratch` to
select an existing directory or `-DOCTOII_COMPILER_TMPDIR=` to inherit
the environment. The build directory stays in place.

For optional GPU builds, solver coverage and CPU comparison tests, see
[CUDA solvers](docs/CUDA.md). See [local and Slurm launches](docs/cuda_localities.md) for HPX placement per GPU.

For gray implicit Monte Carlo coupled to deterministic diffusion, see
[MCFLD](docs/MCFLD.md) or run `./build/octoII --run.problem=mcfld`.

For constant-density burns, see [Nuclear networks](docs/NUCLEAR.md).
For the helium-triggered white dwarf binary, see [Mehta Double_Det](docs/DWD_MERGER.md).

The [data directory](data/) contains four separately compiled table libraries.
`bsk24_data` and `helmholtz_data` supply the neutron-star and stellar equations
of state. `opal_data` and `tops_data` supply the opacity tables. All four use
hexadecimal C++ literals and require no runtime data files.

OctoII includes the [block floating point library](docs/bfp/README.md) for CPUs and CUDA.
The [DG benchmark](benchmark/dg_bfp/README.md) uses its header-only `bfp` CMake target.
Build the [standalone tests and measurements](benchmark/bfp/CMakeLists.txt)
from the OctoII root. The import preserves the history of
[dmarce1/bfp through 98a5e13](https://github.com/dmarce1/bfp/tree/98a5e133ac53558ff37bf1e7fa36401804a92c8f)
so the comparison scripts can recover the original kernels from a full clone.

The DG operators are header-only C++23 templates. The solver, tests and
benchmarks link the `dg_transforms` CMake interface target. The compiler
instantiates the kernels in each consumer and selects its native SIMD width.
The code uses [sum factorization](https://dealii.org/9.8.0/doxygen/deal.II/step_59.html)
with compile-time one-dimensional matrices. Each square tensor transform uses
one line of scratch space. Total-degree transforms retain compact
slices in graded order. The strong nodal derivative subtracts a common
line value before contraction to [preserve constant states](https://kar.kent.ac.uk/58496/1/4rectdiff.pdf#page=9).

The DG tests cover total and tensor degree for orders 1–4 in one through
four dimensions, including mixed modes, weak derivatives, traces, lifts,
constant flux cancellation, basis conversions and Lobatto face indexing.
The subgrid tests also exercise HPX boundary exchanges, limiting and
Runge–Kutta stepping.

CTest uses an installed GoogleTest package or downloads the pinned release.
For an offline build, set `FETCHCONTENT_SOURCE_DIR_GOOGLETEST` to a GoogleTest
source checkout. Use `-DBUILD_TESTING=OFF` to skip the test dependency or
`-DCMAKE_BUILD_TYPE=Debug` for AddressSanitizer and UndefinedBehaviorSanitizer
on the test executables. Standard tests disable APEX profiling. The optional
[AMR profiling checks](docs/apex.md) run with APEX both disabled and enabled.

## Floating-point arithmetic

All build types use the [same arithmetic rules](src/floating_point.cmake)
for OctoII libraries, applications, benchmarks and tests. Release keeps
its optimization and CPU targeting. GCC and Clang compile C++ with
`-fno-fast-math -ffp-contract=off`. NVCC uses the same host options plus
`--fmad=false --ftz=false --prec-div=true --prec-sqrt=true` for the device.
Do not supply `-Ofast`, `-ffast-math` or `--use_fast_math` in toolchain flags.
Use these same arithmetic rules when compiling a standalone kernel.

* Keep the order of operations explicit, including the order of reductions.
  Preserve finite checks, subnormals and the separate rounding of products
  that must cancel exactly. In particular, fusing just one side of
  `a*b - b*a` can leave a nonzero residual.
* Use `std::fma(a, b, c)` for a deliberate single rounding. For scalar and
  SIMD templates, use `using std::fma;` and an unqualified call so both paths
  fuse the same operations. The Planck tail and Gaussian pulse recurrences
  give examples. Keep loop invariants and shared powers outside inner loops.
  Check the range and rounding before replacing division with multiplication
  by a shared reciprocal. Even a finite quotient can have an infinite reciprocal.
* Compare optimized builds with the same inputs, ordered sums and references.
  Check the original tolerances as well as repeatability. These flags cannot
  force identical results from different math libraries, reduction trees,
  or hardware implementations of transcendental functions.

Build `check_floating_point` and run `ctest --test-dir build -R '^Arithmetic[.]' -V`
to check scalar and SIMD rounding, finite values, subnormals and addition
order. With Python and a CMake compilation database, the second check audits
compiler commands, including targets excluded from the default build.
The policy follows [OctoTiger's CPU arithmetic change](https://github.com/STEllAR-GROUP/octotiger/commit/a607f986bbdb4361683de93564a27e7a2c51a126)
and the [NVIDIA floating-point guide](https://docs.nvidia.com/cuda/floating-point/index.html).

## Selecting a problem

```sh
./build/octoII --run.listProblems
./build/octoII --run.problem=sedov
./build/octoII --run.problem=sod --run.mode=srhd --output.enabled=false
./build/octoII --run.problem=noh
./build/octoII --run.problem=rayleigh_taylor --output.interval=200
./build/octoII --run.problem=kelvin_helmholtz --output.interval=100
./build/octoII --run.problem=gaussian_pulse --run.finalTime=0.2
./build/octoII --run.problem=mms --run.mode=coupled --grid.order=3 --grid.cellsPerAxis=16
```

Use `--help` for the grouped option list. Simulation settings use the same
case-sensitive dotted names on the command line, in INI files and in C++
(for example, `getOptions().hydro.dualEnergy.pressureSwitch`). Spell each key
in full. Problem names accept either underscores or hyphens. Omitting
`--run.problem` runs Sod.

Pass an INI file with `--run.configFile=run.ini`. A section supplies the
prefix for the keys below it. For example, this file runs Sedov to time
0.02 with only the initial and final snapshots.

```ini
run.problem=sedov
run.finalTime=0.02
output.interval=0

[hydro.dualEnergy]
pressureSwitch=0.001
updateSwitch=0.1
```

Explicit command-line settings override the file. For example,
`./build/octoII --run.configFile=run.ini --run.finalTime=0.05`
extends that run to 0.05. Use `--output.enabled=false` to skip solution
files and checkpoints while retaining the printed diagnostics.

### Transported chemical species

Set `hydro.species` at run time, either on the command line or as `species`
under `[hydro]` in an INI file. Zero (the default) disables transport. Positive
counts store one DG polynomial per species per cell. The stage and flux
buffers scale with the number of species. A single species follows the gas
density exactly and needs no separate flux calculations.

```sh
./build/octoII --run.problem=sod --hydro.species=4 --run.finalTime=.01 --checkpoint.interval=1
./build/octoII --run.problem=sod_3d --hydro.species=7 --amr.levels=1 --amr.subcycle=true
```

The examples assign species in equal-width bands along x. Cells straddling a
band boundary use the fractional overlap. To initialize a physical mixture,
call `initializeSpecies` after fluid initialization and before adapting the
mesh. The callback receives a physical quadrature point and a zeroed span
of mass fractions. The solver projects the partial densities at these points
onto the hydro basis. Entries must be nonnegative and sum to one.

```cpp
grid.initializeSpecies(3, [](auto const& x, std::span<double> fractions) {
    fractions[0] = x[0] < 0.5 ? 0.70 : 0.30;
    fractions[1] = 0.98 - fractions[0];
    fractions[2] = 0.02;
});
```

[Transport](include/species.hpp) evolves ρXᵢ (DXᵢ for SRHD) in the same
Legendre basis as gas density. The standard quadratic DG solver is third
order in smooth flow. Each Runge–Kutta stage uses the hydro quadrature and
the same Butcher coefficients. The [ADER predictor](include/species_ader.hpp)
uses the gas space-time velocity to advance deviations from a uniform mixture.
Refinement and coarsening project every partial density. Coarse and fine cells
share the fine-face time integrals, including during subcycling.

At each face quadrature point the upwind mass fractions partition the gas
mass flux, following [Plewa and Müller (1999), §2.3](https://arxiv.org/pdf/astro-ph/9807241#page=3).
If an update would produce a negative mean, the solver limits the correction
to a positive donor-cell flux with a common factor per face, following
[Zalesak (1979)](https://doi.org/10.1016/0021-9991(79)90051-2).
Within a cell it scales deviations from the mean mixture to bound the
polynomials. If a component has a mean within 64 machine epsilons of zero
relative to gas density and a negative Bernstein control, it first reverts
to its own mean fraction of the gas polynomial. This preserves its mass
and keeps roundoff from flattening the other components. Limiting can
reduce accuracy near discontinuities. Noh inflow
takes its mixture from the adjacent cell. The fractions are passive, with
no reactions or feedback on pressure, the Helmholtz composition or opacity.

Species work on the original uniform and adaptive hydro problems, including
SRHD, subcycling and periodic AMR self-gravity. For distributed AMR, enable
`--amr.parallel=true --amr.distributed=true` on two or more HPX localities.
Workers receive the composition of their own patches. A single species needs
no additional transfer because the gas density already contains every mode.
Both owners of a shared face use the same gas and species traces. Species
coefficients travel with the gas halos. If positivity correction is needed,
owners exchange the donor fractions and correction budgets for all
components together.

In a CUDA build, set `OCTOII_CUDA=1` on every GPU owner. Third-order
periodic Euler HLLC in 2D and 3D, and third-order 2D SRHD HLL/HLLC, use
the CUDA gas solver with runtime mixtures. The gas and species share each
Riemann solve. CUDA evaluates the species traces, splits the mass flux,
lifts both sides, and applies the coarse/fine flux correction. ADER retains
the time dependence of the upwind flux until composition has been applied.
HPX exchanges traces and, when needed, donor fractions and limiter budgets.
The host schedules steps, communication and output.

For a local, same-level periodic Euler mesh, synchronized DG3 RK and ADER
steps keep gas and species coefficients on the GPU. CUDA computes the CFL
rate, restores moments and synchronizes entropy. A warm step normally
returns one double for the rate and one integer for status. If the mixture
needs donor corrections, the solver restores the accepted state and retries
with the full face flux registers. Mixed levels, HPX boundaries, rotation,
expansion, split sources and explicit mass flux requests use the existing
paths.

Reading the solution, regridding or switching to CPU execution first
makes the accepted fields available on the host. Reacquire read-only views
after advancing the mesh. Requesting a writable state or species reference
keeps the host copy current after subsequent steps on that layout, so use
a const mesh for diagnostics.

CUDA also supports the species volume terms, ADER prediction, interior
face projection and lift, and positivity correction on total-degree uniform
grids of orders 1–3 in 1D–3D. Configurations without a CUDA gas solver keep
their gas update on the CPU. Order one only needs surface fluxes.
`OCTOII_CUDA=auto` uses the number of cell–species pairs in the batch.
Other bases use CPU transport.
MHD, radiation and the separate literature finite-volume drivers reject
the species option.

Silo writes `rho_species_0` through `rho_species_N-1` as zone averages.
HDF5 checkpoints store `species_count` and a `species` dataset with species
first, followed by the uniform grid axes or the concatenated AMR cells.
The nonconstant coefficients are in `species_modes`, with an extra mode
axis after species. Restart with the same count. Legacy means-only mixtures
restart with cellwise constant mass fractions. Files without composition
still work with transport disabled.
Run `python3 benchmark/check_species.py build/octoII` with h5py and NumPy
for the end-to-end conservation, output and restart checks. The HPX comparison
checks the complete checkpoint against serial CPU transport, including
regridding and restart. Pass `--cuda` to require GPU work on each active owner
of a mixture. These examples use an HPX build with the TCP parcelport.
Select the launcher options for the parcelport configured on your machine.

```sh
python3 benchmark/check_species_hpx.py build/octoII --launcher "hpxrun.py -p tcp"
python3 benchmark/check_species_hpx.py build/octoII --launcher "hpxrun.py -p tcp" --cuda
```

#### Chemical composition of each evolved species

Use `hydro.composition` to give each transported field a fixed chemical
composition. For example, this run evolves two partial densities. Field 0
contains 75% atomic hydrogen and 25% helium by mass. Field 1 is molecular
hydrogen.

```sh
./build/octoII --run.problem=sod --hydro.composition='{{0.75,H},{0.25,He}},H2' --run.finalTime=.01
```

The equivalent INI setting is

```ini
[hydro]
composition = {{0.75,H},{0.25,He}}, H2
```

Each entry is a pure constituent or a list of `{mass fraction, constituent}`
pairs. Entries follow `rho_species_0`, `rho_species_1`, … in order. The count
is inferred. An explicit `hydro.species` must match. Omitting the composition
keeps the count-only behavior. Within each mixture, repeated constituents
combine, zero weights drop out and finite, nonnegative fractions must sum
to one within `1e-12`. The spatial fractions passed to `initializeSpecies`
still specify how much of each field is present in each cell.

* All 118 [mathlib elements](include/third_party/mathlib/README.md) are available
  by name or symbol, case insensitive. Exact molecular and ion symbols take
  precedence, so `CO` is carbon monoxide and `Co` is cobalt.
* Use `H2`, `HD`, `D2`, `H2+`, `HD+`, `D2+`, `H3+`, `H2D+`, `HD2+`, `D3+`,
  `HeH+`, `HeD+`, `LiH`, `LiD`, `LiH+`, `LiD+`, `CO`, `OH`, `H2O`, `OD`, `HDO`, `D2O`,
  `CO+`, `OH+`, `H2O+`, `H3O+`, `OD+`, `HDO+`, `D2O+`, `H2DO+`, `HD2O+`,
  `D3O+`, `HCO+`, `DCO+`, `HOC+`, `DOC+`, `CH`, `CD`, `CH+`, `CD+`,
  `CH2`, `CHD`, `CD2`, `CH2+`, `CHD+` or `CD2+` for molecules,
  and `H+`, `H-`, `D+`, `D-`, `He+` or `He++` for atomic ions.
  The primordial choices follow [Grackle](https://arxiv.org/abs/1610.09591)
  and [Galli & Palla](https://arxiv.org/abs/astro-ph/9803315).
* `D` means `H-2`. Explicit isotope labels such as `H-1`, `He-4` and `C-12`
  retain their mass number A. An unqualified element has A = 0 and
  `neutron` has (Z, A) = (0, 1). The parser checks A ≥ Z but does not check
  isotope stability. Masses use mathlib atomic weights, [NIST masses for
  H-1 and D](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=H)
  and A u for other explicit nuclides. Molecular masses sum the constituent
  atomic masses, ignoring binding energy and electron gain or loss.

The [C++ interface](include/chemistry.hpp) stores the mixtures once per run.
Build a projection once and reuse it on uniform `grid.species()` or AMR
`mesh.species(p)` planes. For the example above, `h2` selects field 1
and `hydrogen` returns 0.75 times field 0 plus all of field 1.

```cpp
auto const& composition = getOptions().hydro.composition;
auto const h2 = composition.particle("H2");
auto const hydrogen = composition.element("H");
double const rhoH2 = h2(grid.species(), cell);
double const rhoH = hydrogen(grid.species(), cell);
```

This extends the mass-weighted mixing calculation of
[Gritton et al.](https://arxiv.org/abs/1411.4902) to each constituent.
Element totals partition a molecule according to the mass of its atoms.
The units match the transported densities. The mapping does not add
conserved fields or start a reaction network.

#### Local mean molecular weight

For each cell, the species densities determine the local mass fractions
Xᵢ. Each transported species can contribute several constituents through
its fixed mixture. The code combines their **numbers per unit mass**, so
equal masses of H and He contribute different particle counts. In C++,
use `composition.meanMolecularWeight(grid.species(), cell)` for the
specified particles or pass `true` as the third argument for a fully
ionized plasma. The result is the mass per particle in atomic mass units.

* With the ideal gas EOS, each atom, molecule or ion counts once. Positive
  net charge supplies free electrons, with negative ions offsetting positive
  ions. At fixed pressure and density pure H2 has twice the temperature of
  atomic H. `EulerState::temperature(species, cell)` returns kelvins using
  `hydro.velocityUnit` in cm/s. The constant-γ law P = (γ − 1)ρe is unchanged.
* With [Helmholtz](#helmholtz-equation-of-state), the local mixture sets
  both the ion and electron number densities. Molecules dissociate and
  atoms fully ionize by default. Set `hydro.sahaMixture=local` for
  [equilibrium charge states](#partial-ionization). The code evaluates the mixture with
  the gas at RK stages, volume nodes and both sides of each face. This
  affects pressure recovery, acoustic speeds and fluxes. For example,
  fully ionized `H2` contributes two nuclei and two electrons.
  With `hydro.sahaH2=true`, equilibrium hydrogen molecules each count
  as one particle in the molecular weight.
* Silo includes `mean_molecular_weight` for local compositions. This uses
  the cell-average partial densities and, for local Saha, the cell-average
  gas state. The diagnostic needs no additional checkpoint arrays.

Silo snapshots and HDF5 checkpoints store the ordered mapping once in
`species_composition`. In h5py, read the checkpoint text with
`file["species_composition"][:].tobytes().decode("ascii")`. Supply the same
mapping on restart. A changed field order or composition is rejected.
Count-only checkpoints remain usable with the same anonymous count.
Run `python3 benchmark/check_chemistry.py build/octoII` for uniform and
AMR output, restart and compatibility checks.

#### Primordial reactions

Enable [primordial chemistry and heating and cooling](docs/ABEL.md) with
`--abel.hydro=true` for Newtonian ideal-gas hydro. The default modern model
transports eleven H, He and D species including HD and infers free electrons.
Select `--abel.model=abel97` for the original nine-species network.
The driver reports signed `abel_heat` and includes it in the energy
balance. Both models support [3D self-gravity and expansion](docs/ABEL.md#self-gravity-and-expansion)
on a periodic gas mesh. The external photon flux defaults to zero. The C++ library
also supports standalone parcels and fixed-temperature chemistry.

### Additional literature benchmarks

The [hydro](benchmark/literature_hydro.md), [gravity](benchmark/literature_gravity.md),
[ideal MHD](benchmark/literature_mhd.md) and [gray radiation](benchmark/literature_radiation.md)
guides describe 34 further problems with published references, boundary conditions,
units and example commands. Run `--run.listProblems` for all names and defaults.
Each radiation case has `_m1`, `_m2` and `_m3` variants. The new uniform hydro
and Euler–Poisson cases write CSV profiles and use finite volumes. The MHD
cases use the existing DG driver, including patch refinement in two dimensions.
Isolated gas evolution uses James boundaries with FFTW3 by default.
Set `--gravity.solver=fmm` to use the free-space kernel without FFTW3.
The [Queen Bee study](benchmark/literature_suite/README.md) includes all 61 runs,
mesh choices, plotting scripts and M1, M2 and M3 comparisons.

```sh
./build/octoII --run.problem=shu_osher
./build/octoII --run.problem=jeans_unstable
./build/octoII --run.problem=mhd_rotor
./build/octoII --run.problem=emitting_sphere_m3 --run.mode=opaque
ctest --test-dir build -R Literature --output-on-failure
```

### Three-dimensional benchmark suite

The [hydro](benchmark/volume_hydro.md), [MHD](benchmark/volume_mhd.md) and
[gray radiation](benchmark/volume_radiation.md) guides cover 18 additional
Newtonian cases, 11 MHD cases, and 21 radiation problems each for M1, M2 and M3.
Use `_3d` for a hydrodynamic or magnetic volume and `_3d_m1`, `_3d_m2` or
`_3d_m3` for a radiation volume. The [gravity problems](benchmark/literature_gravity.md)
already use three spatial dimensions. The [resolution study](benchmark/volume_study.md)
describes the reference solutions, measured rates and movie commands.

```sh
./build/octoII --run.problem=rayleigh_taylor_3d --grid.cellsPerAxis=32 --output.interval=48
./build/octoII --run.problem=mhd_blast_3d --grid.cellsPerAxis=40 --output.interval=2
./build/octoII --run.problem=double_shadow_3d_m3 --grid.cellsPerAxis=60 --output.interval=5
ctest --test-dir build -R Volume --output-on-failure
```

### Original problem catalog

| Problem | Grid | Order | End time | Output |
| --- | ---: | ---: | ---: | --- |
| `gravity` | 32³ | 2 (stencil) | Static | Potential and acceleration CSV |
| [`dark_matter`](#collisionless-dark-matter) | 32³ | 2 (stencil) | 1 | Particle CSV and HDF5 restart |
| `sod` | 64² | 3 | 0.125 | Silo snapshots, prefix `X` |
| `sedov` (also `blast`) | 64² | 3 | 0.1 | Silo snapshots |
| `sod_3d` | 16³ | 3 | 0.125 | Periodic 3D shock tube, Silo multimesh |
| `sedov_3d` | 16³ | 3 | 0.01 | Spherical blast, Silo multimesh |
| `noh` | 64² | 3 | 0.6 | Silo snapshots |
| `noh_wall`, `noh_wall_3d` | 200, 24³ | 2 | 0.6 | Planar wall shock, CSV with exact cell averages |
| `rayleigh_taylor` | 64² | 3 | 5 | Silo snapshots |
| `kelvin_helmholtz` | 64² | 3 | 1.5 | Silo snapshots |
| `gresho` | 64² | 3 | 3 | Silo snapshots |
| `brio_wu` | 256 | 2 | 0.08 | Silo snapshots |
| `alfven_wave` | 32² | 3 | 1/√2 | Silo snapshots |
| `orszag_tang` | 64² | 2 | 0.5 | Silo snapshots |
| `radiation_front` | 256 | 1 | 0.15 | Final CSV profile |
| `marshak`, `marshak_m2`, `marshak_m3`, `marshak_m4` | 256 | 1 | 1 | Final CSV including material energy |
| [OctoTiger M1, M2 and M3 suite](benchmark/radiation_campaign.md) | Various | 1 | By problem | Gaussian diffusion, streaming wave and front, thermal and equilibrium spheres, shocks and radiating blast |
| [`gaussian_pulse_pN`](#linear-pn-radiation) | 256 | 3 | 0.2 | Legendre DG scattering, replace N with a nonnegative integer |
| [`radiation_pN`](#linear-pn-radiation) | 64 | 3 | 0.05 | Gray slab exchange with stationary (N=0) or moving (N≥1) material |
| [`gaussian_pulse_3d_pN`](#linear-pn-radiation) | 16 | 1 | 0.2 | Full spherical harmonics in a periodic cube |
| `gaussian_pulse` (also `gaussian`) | 256 | 3 | 0.2 | Final CSV profile with exact P1 cell averages |
| `gaussian_pulse_m0`, `gaussian_pulse_p0` | 256 | 3 | 0.2 | Stationary isotropic pulse with P1 comparison |
| `gaussian_pulse_3d_m0`, `gaussian_pulse_3d_p0` | 16³ | 1 | 0.2 | Stationary isotropic pulse in a cube |
| `gaussian_pulse_m1` | 256 | 3 | 0.2 | Final CSV profile with P1 comparison |
| `gaussian_pulse_m2` | 256 | 3 | 0.2 | Final CSV including Pxx and P1 comparison |
| `gaussian_pulse_m3` | 256 | 3 | 0.2 | Final CSV including Pxx, Qxxx and P1 comparison |
| `gaussian_pulse_m4` | 256 | 3 | 0.2 | Final CSV including Pxx, Qxxx, Rxxxx and P1 comparison |
| `radiation_fld` | 16³ | 1 | 0.05 | 3D FLD pulse, gas and group energies in a final CSV |
| `radiation_m0`, `radiation_p0` | 64 | 3 | 0.05 | Local absorption and emission with stationary gas |
| `radiation_3d_m0`, `radiation_3d_p0` | 8³ | 1 | 0.05 | Local exchange with stationary gas in a cube |
| `radiation_m1` | 64 | 1 | 0.05 | Final CSV including pressure and gas energy and momentum |
| `radiation_m2` | 64 | 3 | 0.05 | Final CSV including pressure and gas energy and momentum |
| `radiation_m3` | 64 | 3 | 0.05 | Final CSV including Pxx, Qxxx and gas energy and momentum |
| `radiation_m4` | 64 | 3 | 0.05 | Final CSV including Pxx, Qxxx, Rxxxx and gas energy and momentum |
| `radiation_diffusion` | 16³ | 3 | 0.05 | Silo snapshots at cell optical depth 10⁴ |
| `mms_hydro`, `mms_radiation`, `mms_coupled` | 16³ | 3 | 0.05 | Aggregate relative L2 error |

Hydro and MHD write the initial and final state. Sod also writes every
step by default. Set `--output.interval=N` to change the step interval or
use zero for endpoints only. Files use the canonical problem name except
for default Sod (`X`), the `helmholtz_` prefix with the Helmholtz EOS
and the `srhd_` prefix in relativistic mode.
CSV columns `x,E,F` give cell centers and
cell averages of radiation energy and flux. The [radiation suite](benchmark/radiation_campaign.md)
documents each physical domain, time unit and boundary condition.
The other time-dependent problems use the unit interval in each direction,
with physical boundaries for Noh, Rayleigh–Taylor, Brio–Wu and Marshak.

MMS accepts grid widths 8, 16 and 32 and orders 1–4. The DG drivers
`gaussian_pulse_m2`, `gaussian_pulse_m3`, `radiation_m2` and `radiation_m3`
accept `--grid.order=1` through `--grid.order=4` at their listed widths.
`--run.problem=mms` defaults to coupled with RK and hydro with ADER. It accepts `--run.mode=hydro`,
`--run.mode=radiation` or `--run.mode=coupled`. The standalone `mms_convergence`
and `radiation_diffusion` executables still run their full parameter sweeps.
The [problem catalog](src/problems.cpp) contains the defaults and dispatches
each request once, before the numerical loop.

### Newtonian gravity

Use [stellar SCF](docs/SCF.md) to build a single star or synchronized binary
with polytropic or bipolytropic structure. For example,
`./build/octoII --run.problem=scf --run.mode=binary --scf.contact=0.25`
constructs a binary with a common envelope and writes `scf_binary.csv`.

`--run.problem=gravity` defaults to 3D multigrid on a uniform cube with
isolated multipole boundaries and a second-order stencil. Select the fast
multipole method with `--gravity.solver=fmm`, Fourier gravity with
`--gravity.solver=fft`, or 3D particle–particle particle–mesh gravity
with `--gravity.solver=p3m`. All four solvers accept
`--run.mode=multipole`, `james` or `periodic` and `--grid.order=2` or `4`.
For a square mesh add `--gravity.dimensions=2` to an FMM or FFT run.

```sh
./build/octoII --run.problem=gravity --run.mode=multipole --gravity.multipoleDegree=8 --grid.order=4 --grid.cellsPerAxis=64
./build/octoII --run.problem=gravity --run.mode=james --grid.order=4 --grid.cellsPerAxis=64
./build/octoII --run.problem=gravity --run.mode=periodic --grid.order=2 --grid.cellsPerAxis=64
./build/octoII --run.problem=gravity --gravity.solver=fmm --run.mode=periodic --grid.order=4
./build/octoII --run.problem=gravity --gravity.solver=fmm --gravity.dimensions=2 --run.mode=james
./build/octoII --run.problem=gravity --gravity.solver=fft --run.mode=periodic --grid.order=6 --grid.cellsPerAxis=64
./build/octoII --run.problem=gravity --gravity.solver=fft --gravity.dimensions=2 --run.mode=multipole --grid.order=4
```

The driver uses `--grid.boxLength` for box length and `--initial.totalMass` for the mass
in code units. Choose a power of two for `--grid.cellsPerAxis` (at least 4).
The isolated example uses a sphere or disk with density proportional to
`(1 - r²/R²)^6` inside R = 3L/8. The periodic example uses an oblique
cosine wave on a uniform background. Both print whole-domain relative L2
errors in potential and acceleration. Multigrid also prints its residuals.
`--output.enabled=false` skips the cell-centered `gravity_<mode>.csv` with
columns `x,y,z,rho,phi,gx,gy,gz` (omit `z,gz` in 2D).

#### P3M gravity

```sh
./build/octoII --run.problem=gravity --run.mode=periodic --gravity.solver=p3m \
  --grid.cellsPerAxis=32 --grid.order=4 --output.enabled=false
./build/octoII --run.problem=dark_matter --gravity.solver=p3m \
  --grid.cellsPerAxis=32 --initial.particleCount=4096 --run.finalTime=0.01
./build/octoII --run.problem=sedov_3d --gravity.solver=p3m --gravity.darkMatter=true \
  --grid.cellsPerAxis=12 --amr.layout=octree --amr.levels=1 \
  --initial.particleCount=177 --initial.totalMass=0.03 --run.finalTime=0.00001
```

P³M uses FFTW3 on the CPU. Distributed runs use the same HPX 2 and
`OCTOII_DISTRIBUTED_GRAVITY=ON` build as [Fourier gravity](#fourier-gravity).
The [P³M algorithm](https://arxiv.org/abs/astro-ph/9805096) splits gravity
into a mesh calculation and a direct sum over nearby sources. OctoII uses
the Gaussian split of [Springel (2005), equations 20–21](https://arxiv.org/pdf/astro-ph/0505010#page=8).
For mesh spacing $h$ and split length $s$, the long-range periodic multiplier
is $-4\pi G\exp(-k^2s^2)/k^2$ for $k\ne 0$. The direct potential per unit
mass is $-G\operatorname{erfc}(r/(2s))/r$ outside the softened core.

* **Grid gravity** treats cell masses as centered sources. The
  [short-range stencil](src/gravity_p3m_grid.hpp) uses $s=0.6h$ and
  $r<3h$. The finite self coefficient makes the stencil integral equal
  to $-4\pi Gs^2$. Both isolated modes use a zero-padded convolution
  with $-G\operatorname{erf}(r/(2s))/r$. The grid gradient acts on the
  combined potential. Static runs support orders 2, 4 and 6, and pure gas
  AMR uses its usual second-order projection. CPU slab owners exchange up to
  two neighboring source planes per face for the direct sum.
* **Standalone dark matter** uses $s=h$ and removes the two CIC windows
  from the filtered Fourier multiplier. A [chaining mesh](include/dark_matter_p3m.hpp)
  finds distinct particle pairs and their periodic images with $r<5h$.
  Inside $b=h/4$ the Newtonian potential is replaced by the uniform-sphere
  potential $-G(3-r^2/b^2)/(2b)$ before subtracting the smooth contribution.
  The displacement limits use $b$. The energy diagnostic includes
  the CIC mesh binding energy and the pair potential shifted to zero
  at the cutoff. Kicks remove the net force. A periodic box can
  [exchange angular momentum with its images](https://arxiv.org/abs/1312.7008),
  so P³M omits the global torque correction.
  Checkpoints require the same gravity solver when restarting.
* **Mixed gas and dark matter** uses the grid field for gas self-gravity and
  both directions of gas–particle coupling. A second solve on particle
  density replaces the grid contribution between particles with the same
  screened CIC field and direct forces used for standalone dark matter.
  Both solves share FFT plans and storage. The [work update](benchmark/amr_gravity.md#face-work)
  balances the particle binding change across drift, migration and regridding.

P³M requires three dimensions. Use `--gravity.darkMatter=true` on a
stationary periodic gas problem, or `--run.problem=cosmology_3d` for a
mixed 2LPT start. For particle-only 2LPT use `--run.problem=dark_matter --run.mode=2lpt`.

##### TreePM

Select `--gravity.solver=treepm` for periodic dark matter, including
mixed gas runs and cosmological initial conditions. For example,

```sh
./build/octoII --run.problem=dark_matter --gravity.solver=treepm --grid.cellsPerAxis=32
./build/octoII --run.problem=sedov_3d --gravity.darkMatter=true --gravity.solver=treepm
```

Following [Bagla](https://arxiv.org/abs/astro-ph/9911025), TreePM keeps
the Gaussian mesh filter and evaluates the short-range particle force
with an [octree](include/treepm_tree.hpp). Outside the softened core and
below the cutoff, a source of mass $m$ at displacement $\mathbf r$ contributes

$$
\mathbf g_\mathrm{short} = \frac{Gm\mathbf r}{r^3}
\left[\operatorname{erfc}(u) + \frac{2u}{\sqrt{\pi}} e^{-u^2}\right],
\qquad u = \frac{r}{2h}.
$$

The [walk](include/treepm_walk.hpp) accepts a mass at its center of mass
only for nodes with more than 16 sources, side at most $h/4$ and side
less than one eighth of the nearest distance to the box. Nodes touching
the core or cutoff, or containing the target, open to finer nodes or
individual pairs. This is an approximation. Use `p3m` for direct pairs.
Both solvers use the same gas field, gas–particle coupling and net-force
correction. A restart must keep the selected solver.

Each locality builds its tree on the host using the existing particle
halo. CPU and CUDA share the traversal order. No tree nodes cross
localities. The CUDA settings below also apply to TreePM.

##### CUDA P³M

In a CUDA build (`-DOCTOII_CUDA=ON` with FFTW and cuFFT), prefix any of
the commands above with `OCTOII_CUDA=1`. Set it on every locality for
distributed runs. Leave it unset for CPU execution or use `auto` to select
by work size and device availability.

The [local solver](src/cuda_p3m_mesh.cu) uses double-precision, in-place
cuFFT with shared scratch space. The periodic multiplier includes the
compact grid stencil. Isolated solves cache the real octant of the
combined Green function. The [particle kernel](src/cuda_p3m_pairs.cu)
gathers neighbors in a fixed order without atomic force updates. Extreme
scales and tiny components that need wider arithmetic use the CPU pair
calculation before any force or energy updates are applied.

Distributed transforms still use HPX FFTW3. Each GPU multiplies its own
transposed modes in bounded batches. Including the stencil avoids the
extra density-plane exchange. Particle routing, CIC assignment and
interpolation retain their existing host paths. Run the local parity
checks with `ctest --test-dir build -R CudaP3m` and the distributed checks
with `ctest --test-dir build -R AmrDistributed.CudaP3M` when a launcher
is configured.

#### Fourier gravity

Select `gravity::Method::fft` in the [solver API](include/gravity.hpp).
The [CPU FFT solver](src/gravity_fft.cpp) inverts the continuum Laplacian
on periodic meshes, removing the density mean and setting the potential
zero mode to zero. Both isolated labels use a zero-padded convolution
with the free-space Green's function. This keeps the net mass and the
2D reference potential at one box length. The solver caches its FFTW
plans and isolated kernel, so reuse the solver for repeated solves.

`grid.order` selects the centered gradient. FFT also accepts order 6
with at least eight cells per axis. Use 2D for the static driver or the
scalar API. Restart with the same solver. Fixed V-cycles and Hermite
derivatives require multigrid. See [the local MrCharlie comparison](benchmark/gravity_compare/fft/README.md)
for accuracy, memory use and the separate cost of kernel setup.

Enable `OCTOII_DISTRIBUTED_GRAVITY=ON` for [distributed FFT gravity](include/distributed_fft.hpp).
Use the same [HPX 2 and hpxfft prerequisites](docs/BOLTZMANN.md#distributed-generation-with-hpxfft)
as distributed 2LPT. The two options can be enabled independently.

```sh
cmake -S . -B build-fft -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR" \
  -DOCTOII_DISTRIBUTED_GRAVITY=ON
cmake --build build-fft --target octoII gravity_distributed_tests gravity_scaling
mpiexec -n 2 ./build-fft/octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --run.problem=gravity --gravity.solver=fft \
  --amr.distributed=true --run.mode=multipole --gravity.dimensions=3 \
  --grid.cellsPerAxis=64 --grid.order=4
```

The distributed static driver accepts FFT in 2D and 3D and P³M in 3D
with `periodic`, `multipole` or `james`. For [isolated multigrid](benchmark/gravity_compare/isolated.md)
use the same build and launch with `--gravity.solver=multigrid`,
`--run.mode=multipole`, `--gravity.dimensions=3` and `--grid.order=2`.
The exterior degree is set by `--gravity.multipoleDegree` (0 through 16).
Keep the mass inside the expansion sphere for a convergent exterior series.

Each locality owns a consecutive range of x planes and writes its own optional
CSV shard. Both solvers keep the density and field distributed. For periodic
3D AMR, mixed gas and particles, and standalone
dark matter, the same flag selects CPU FFT slabs with second-order forces.
Multigrid remains the default. See [strong scaling](benchmark/gravity_compare/distributed.md).

#### Fast multipole gravity

The [CPU FMM](src/gravity_fmm.cpp) computes a cell-centered volume potential
for ∇²Φ = 4πGρ. Both isolated labels select the same free-space sum.
The FMM needs neither James screening nor a single exterior expansion sphere.
The 3D kernel is −G/r. In 2D the source is invariant along the third axis,
mass is per unit depth and the kernel is 2G log(r/L), fixing the isolated
potential reference at one box length. For periodic data the solver removes
the mean density, applies an Ewald lattice correction and sets the mean
potential to zero. `grid.order` selects the centered gradient and ghost depth.
The [method notes](benchmark/gravity_fmm.md) describe quadrature, truncation
and validation.

```cpp
gravity::Solver solver(width, length, {.boundary = gravity::Boundary::periodic,
    .order = 4, .method = gravity::Method::fmm, .dimensions = 2});
solver.solve(density);    // width² values indexed by i * width + j
double const phi = solver.potential(i, j);
auto const g = solver.acceleration(i, j);    // {gx, gy, 0}
```

Omit `.dimensions` for the existing 3D layout. The 3D option also works with
the literature gravity problems, Euler–Poisson runs, dark matter and local
AMR self-gravity. On restart select the same solver as the saved run.
Older checkpoints use multigrid. Distributed AMR, Hermite derivative planes
and fixed V-cycles require multigrid. The 2D command-line option applies to
the static gravity problem.

#### Multigrid gravity

To use the [gravity library](include/gravity.hpp) with a 3-D
`HyperSubgrid`, construct a solver once per mesh. The density means are
contiguous in `Box<3>` order, with the last axis varying fastest.

```cpp
gravity::Solver solver(width, length, {.boundary = gravity::Boundary::james,
    .order = 4, .gravitationalConstant = getCodeConstants().g});
auto const& rho = grid.state().getDensity()[0];
auto const result = solver.solve({std::begin(rho), rho.size()});
double const phi = solver.potential(i, j, k);
auto const g = solver.acceleration(i, j, k);
```

The solver computes ∇²Φ = 4πGρ and **g** = −∇Φ. It uses a cell-centered
seven-point or 13-point Laplacian and a centered gradient of matching
order. In each direction the fourth-order numerator has coefficients
`[-1, 16, -30, 16, -1]` with divisor `12h²`. Smooth point samples give
point values. With DG means the fields represent cell averages. Higher
DG modes and hydrodynamic time stepping are outside this solve.

The default V-cycle uses two pre- and two post-smoothing sweeps of multicolor
Gauss-Seidel, volume-average restriction of the defect and trilinear
prolongation of the error. Coarse corrections use the seven-point
operator. The stopping test uses the **requested fine stencil**. Each
solve stops when the L2 residual relative to the source reaches
`Options::tolerance` (default 1e-10) and throws on failure within
`Options::maxCycles` (default 50). A zero source returns zero immediately.
The hierarchy holds potential and source per level. Restriction computes
the residual without a separate volume. Acceleration is evaluated on demand.

Second- and fourth-order grids use [SIMD smoothing](benchmark/nodal_gravity_smoother.md)
when a row contains whole packs of each color. The two-color coarse levels
and the fine grid share one scratch row of at most `width + order` doubles.
Each color pass refreshes the ghost cells before the next pass. Residuals,
restriction and prolongation use packed rows where possible, preserving the
order of the scalar convergence sum. Set `options.simdSmoother = false` for
scalar multigrid cycles. `solver.smootherWidth()` reports the fine-grid lane
count. Source scaling, multipole evaluation and James boundary contractions
use independent SIMD loops regardless of this setting.

- **Periodic** subtracts the mean density and fixes the mean potential to zero.
- **Multipole** computes real spherical moments about the box center
  through `Options::degree` (0–16, default 4), then evaluates the
  exterior expansion at every face ghost center. It takes one Poisson
  solve. The expansion requires all sources to be closer to the origin
  than the evaluation point. `result.outsideExpansion` warns of a violation.
  Use James for extended or near-boundary mass. At fixed degree,
  multipole truncation can limit accuracy independently of the MG residual.
- **James** first grounds all face ghosts, solves for Ψ, constructs the
  screening correction on the faces, then solves again with the corrected
  boundary. For A = −h²∇² the source for the boundary convolution is
  −AΨ on exterior cells. At second order it is the nearest interior Ψ₁.
  At fourth order the two layers carry (16Ψ₁ − Ψ₂)/12 and −Ψ₁/12.
  The discrete Green’s function matches the stencil including its finite
  self-term. `result.screening` and `result.final` report the two solves.

The James implementation integrates the separable heat kernel of the
infinite lattice. Parallel faces use zero-padded 2-D transforms.
Perpendicular faces contract along one axis, convolve along their shared
axis with a 1-D transform, and spread onto the target face. The extra
boundary storage scales as O(N²), with O(N² log N) work per application
for the dyadic quadrature. FFTW plans and kernel tables are reused.
Construct and destroy James solvers serially because FFTW planning uses
[global state](https://www.fftw.org/fftw3_doc/Thread-safety.html).

The [gravity tests](tests/test_gravity.cpp) compare multipoles to a Legendre
sum, James to independent infinite-lattice integrals, and both isolated
methods to an off-center Gaussian. To reproduce the measured orders below,
run the gravity driver at widths 32 and 64 with `--output.enabled=false` and compute
log₂(error₃₂/error₆₄) from its relative L2 errors. The isolated driver uses
the centered sphere and the default degree 4.

| Boundary | Stencil order | Potential order | Acceleration order |
| --- | ---: | ---: | ---: |
| Multipole | 2 | 2.01 | 2.00 |
| James | 2 | 2.01 | 2.00 |
| Periodic | 2 | 2.00 | 2.00 |
| Multipole | 4 | 3.98 | 3.96 |
| James | 4 | 3.97 | 3.96 |
| Periodic | 4 | 4.00 | 3.99 |

The multigrid and moment approach follows
[Tomida & Stone (2023), §2 and Appendix A](https://arxiv.org/abs/2302.13903).
The screening construction follows
[James (1977)](https://doi.org/10.1016/0021-9991(77)90013-4) and
[Moon, Kim & Ostriker (2019), §4](https://arxiv.org/abs/1902.08369).
For the lattice Green’s function integral see
[Gabbard & van Rees (2024), §3](https://arxiv.org/abs/2309.13503).

#### Coupled nodal stellar benchmark

The [nodal gravity coupling](benchmark/nodal_gravity.md) evolves an isolated
star with cubic LGL elements, subcell limiting, SSPRK(10,4) and the fourth-order
James solver. With FFTW3 and `OCTOII_JAMES=ON`, run a radial expansion with

```sh
cmake --build build --target nodal_star_multigrid_simd
./build/nodal_star_multigrid_simd HLLC 8 kick wb 0.1 0.24 neighbor
```

Both stellar drivers and the C++ evolution class default to
[`angular`](benchmark/nodal_angular.md) and [`directed`](benchmark/nodal_transport.md).
The first conserves global linear and angular momentum including outflow.
The second moves mass between neighboring surface nodes so the center of
mass follows the total momentum, accounting for outflow. It requires a
resolved finite-volume surface. The heat policy still defaults to `positive`.
To reproduce the previous defaults, append `positive unprojected original`
after the CFL number. Use `positive momentum original` for linear momentum alone.

The [SIMD solver](include/nodal_simd_gravity.hpp) packs interior DG elements
and [finite-volume lines at the free surface](benchmark/nodal_gravity_surface.md).
Set `OCTOII_SURFACE=scalar` to keep SIMD in the DG interior and use
the scalar surface control. The `nodal_star_multigrid` target runs scalar
hydro throughout. Both drivers use the same SIMD gravity smoother by
default. Set `OCTOII_GRAVITY_SMOOTHER=scalar` to select scalar smoothing.
The [paired checks](benchmark/nodal_gravity.md#reproduce-the-checks)
compare LLF and HLLC for hydrostatic, expanding, translating and rotating stars.
The [single-core timings](benchmark/nodal_gravity.md#single-core-timings)
separate hydro and gravity for each case. The [profile](benchmark/nodal_gravity_profile.md)
shows the costs of scalar surface work, multigrid sweeps and James screening.

Both stellar drivers also support [experimental tensor Hermite gravity](benchmark/nodal_hermite.md).
Set `OCTOII_GRAVITY_HERMITE=james1` for reciprocal cubic interpolation.
This uses one symmetric James solve and conserves energy without a global
thermal correction. Select [`jet1`, `jet2` or `jet3`](benchmark/nodal_hermite_independent.md)
for reciprocal, independently solved derivatives using 8, 27 or 64 James
solves per field evaluation. Select `1` for eight differentiated Poisson solves with
DG density data or `fv1` for derivatives reconstructed from subcell averages.
These two variants use ordinary multipole boundaries and require a global
thermal correction. Replace the final digit by 2 or 3 for higher degrees.
The default remains trilinear James coupling.

The standalone `--run.problem=gravity` driver remains static. Set
`gravity::Options::symmetricCycles` to a positive count for a fixed symmetric
V-cycle sequence with periodic or James boundaries. This replaces the adaptive
cycle limit and checks the residual once at the end of each solve. Zero keeps
the original adaptive solver.

### Collisionless dark matter

`--run.problem=dark_matter` evolves particles on a periodic 3D Poisson mesh.
The default `sphere` starts 10,000 equal masses at rest in a ball of radius
$L/4$ at the box center. `wave` starts a cold cubic lattice with a sinusoidal
displacement $x/L=q-0.05\sin(2\pi q)/(2\pi)$ in one direction, where $q$ is
the initial fractional coordinate. This mode defaults to $32^3$ particles
and requires a cube count. Both examples have total mass 0.001 by default.
The mesh width must be a power of two of at least four. `grid.order` selects
the second- or fourth-order gradient and, for multigrid, the matching
Poisson stencil. Local FFT and P³M also accept a sixth-order gradient.

```sh
./build/octoII --run.problem=dark_matter --grid.cellsPerAxis=32 \
  --initial.particleCount=10000 --initial.totalMass=0.001 --run.finalTime=1

./build/octoII --run.problem=dark_matter --run.mode=wave \
  --grid.cellsPerAxis=16 --initial.particleCount=4096 --grid.order=4 \
  --grid.scale.initial=0.5 --grid.scale.hubbleConstant=1 \
  --initial.totalMass=0.03580986219567645 --run.finalTime=0.1
```

The [particle-mesh solver](include/dark_matter.hpp) uses the same eight
cell-centered cloud-in-cell weights for mass deposition and force interpolation,
including across periodic faces. The periodic solver subtracts the mean density.
With comoving position $x$, comoving mass density $\rho_c$, specific canonical
momentum $p=a^2\dot x$ and peculiar velocity $p/a$, the equations are

$$
\nabla_x^2\phi=4\pi G(\rho_c-\bar\rho_c),\qquad
\dot p=-\nabla_x\phi/a,\qquad \dot x=p/a^2 .
$$

The transfers and kick–drift–kick sequence follow
[Nyx, sections 3.3–3.4](https://ccse.lbl.gov/Publications/almgren/nyx.pdf#page=8)
and [RAMSES, section 2.2](https://www.aanda.org/articles/aa/pdf/2002/13/aa1593.pdf#page=4).
As in [GADGET-2, equations 27–30](https://arxiv.org/pdf/astro-ph/0505010#page=11),
each kick integrates $dt/a$ over its physical half step and the drift integrates
$dt/a^2$ over the whole step. Each step needs one new solve after initialization.
The mesh sets the force resolution unless [P³M](#p3m-gravity) or [TreePM](#treepm) is selected.
P³M adds subcell pair forces. All choices evolve collisionless particles.

The [self-gravity kicks](benchmark/amr_gravity.md#force-and-torque-at-synchronization)
cancel total force and, except in P³M runs with particles, torque to roundoff.
On coupled grids the correction
includes particles and gas on all active levels, even with hydro subcycling.
The center of mass follows the total momentum, with the appropriate drift
time and changes from material crossing the periodic seams.

In stationary periodic Euler–Poisson runs, the
[gravitational work](benchmark/amr_gravity.md#conservative-gravitational-work)
balances gas energy, particle kinetic energy and gravitational binding
energy at every synchronization and regrid. This applies to RK and ADER
on uniform and mixed-level grids. Each accepted face mass transfer does
work against the time-centered potential drop. Regridding transfers
binding energy with the mass. A cold cell can draw heat only through
its own faces.

The [background expansion](#uniform-time-dependent-scale-of-the-3d-mesh) is
prescribed separately from the deposited density. For particles representing
all matter in a Friedmann model, choose $M/L^3=3H_0^2\Omega_m/(8\pi G)$
at $a=1$ ([density parameter definition](https://ned.ipac.caltech.edu/level5/Hogg/Hogg2.html)).
The wave example uses $L=G=H_0=1$ and $\Omega_m=0.3$.
The default fixed box has $a=1$. The [particle tests](tests/test_dark_matter.cpp)
also initialize the growing mode of the [Zel’dovich pancake, section 3](https://arxiv.org/pdf/1503.05969#page=5).
They compare comoving displacements with $x(q,a)-q=aD(q)$ before orbit
crossing in an Einstein–de Sitter universe.

Snapshots `dark_matter.<cycle>.csv` contain a stable zero-based particle index,
physical time, scale factor, mass, position and specific canonical momentum.
`output.interval` adds intermediate snapshots. `checkpoint.interval` controls
HDF5 checkpoints and zero disables them. To resume the first example from
a completed cycle, use `--checkpoint.restart=dark_matter.<cycle>.chk.h5`
with a later `--run.finalTime` and the same mesh and scale parameters.
The [checkpoint](include/dark_matter_io.hpp) supplies all masses and phase
coordinates, the cycle, physical time and signed expansion state. A restart
rebuilds the field. `output.enabled=false` suppresses both file types.

For [past light-cone views](docs/LIGHTCONE.md), add `--lightcone.enabled=true`.
Local and distributed drifts project particle mass onto CosmicTiger-compatible
HEALPix maps for a comoving observer at the box origin. Set
`--lightcone.observerTime` to the eventual observation time when restarting
a run with a later endpoint.

Add `--rockstar.enabled=true` to `dark_matter` or `cosmology_3d` to write
[ROCKSTAR halo catalogues](docs/ROCKSTAR.md) at each particle snapshot. The
finder reports bound halos, subhalos, exclusive particle IDs and descendant
overlaps, using equal-mass dark matter and the current expansion epoch.

### Standalone dark matter on HPX localities

Add `--amr.distributed=true` to the standalone `dark_matter` problem with
at least two HPX localities. The distributed solver uses second-order forces
on a uniform periodic mesh with multigrid, [FFT](#fourier-gravity) or P³M.
Higher-order and FMM runs use the local solver. Enable
`OCTOII_DISTRIBUTED_GRAVITY` for FFT or P³M.
For fresh distributed `2lpt` starts enable
[`OCTOII_DISTRIBUTED_2LPT`](docs/BOLTZMANN.md#distributed-generation-with-hpxfft).

```sh
mpiexec -n 2 ./build-lpt/octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --run.problem=dark_matter --run.mode=2lpt \
  --amr.distributed=true --grid.cellsPerAxis=32 --initial.particleCount=32768 \
  --grid.boxLength=100 --run.finalTime=4 --checkpoint.interval=1
```

Each worker evolves its own consecutive particle IDs. For 2LPT these are
the rows produced by its local transform slab. Cloud-in-cell queries follow
the wrapped positions to the one or two Poisson slabs that own their cells.
P³M extends these same four-double requests to the slabs that can have
targets within the cutoff. The slab owners deposit in ID order, add any
direct pair contributions and return the acceleration and potential. The
workers pass the running force and any torque sums in ID order, then use the
same correction and global timestep bounds for both kicks. Empty owners
still join each exchange. See [PMFAST](https://arxiv.org/abs/astro-ph/0402443)
for slab decomposition and [FastPM §2.2](https://arxiv.org/pdf/1603.00476#page=3)
for particle IDs and mesh ownership.

The console streams CSV and HDF5 in bounded batches and preserves the
single-locality file format. Restart reads those rows in ID order and
rebuilds gravity on the selected localities. It skips initial generation,
including Fourier transforms, and permits a different locality count.
Without `--amr.distributed=true`, evolution stays local.

### Shared 2LPT start for AMR gas and dark matter

Use `cosmology_3d` for a single 2LPT realization split into an ideal gas
and collisionless particles. The problem enables both components and
periodic self-gravity automatically. Its default octree layout distributes
the base mesh even before refinement. Build with
[`OCTOII_DISTRIBUTED_2LPT=ON`](docs/BOLTZMANN.md#distributed-generation-with-hpxfft)
for a fresh start across HPX localities.

```sh
mpiexec -n 2 ./build-lpt/octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --run.problem=cosmology_3d --run.mode=2lpt \
  --amr.distributed=true --grid.cellsPerAxis=8 --amr.layout=octree \
  --amr.blockSize=4 --amr.levels=1 --amr.threshold=0.001 --amr.subcycle=true \
  --grid.scale.initial=0.02 --grid.boxLength=100 --initial.particleCount=512 \
  --lpt.sigma8=0.78 --lpt.seed=12345678901 --run.finalTime=0.0001 --checkpoint.interval=1
```

The input length is comoving in Mpc. By default the solver holds the epoch
fixed and evolves physical positions and peculiar velocities in a periodic
box of side `a × grid.boxLength` (2 Mpc here). Elapsed time is in Mpc/c.
Add `--lpt.live=true` to evolve both components in the expanding 2LPT
background. Add `--abel.hydro=true` for [primordial chemistry and cooling](docs/ABEL.md#live-expansion-from-2lpt).
Keep both options on restart.
See the [mass split and thermal initialization](docs/BOLTZMANN.md#gas-and-dark-matter).
Distributed starts deposit the gas on x slabs without gathering the
particle lattice on locality zero. Slab owners send the conserved means
directly to the owners of the initial gas patches.
The startup counters report local and remote lattice counts, remote gas
cells and logical deposition traffic, excluding the FFT. After evolution
`console_owned_particles` counts the particles on the console's patches
and `console_io_peak` gives the largest particle I/O block in rows.

For a restart, keep the box, initial scale and mesh settings, add
`--checkpoint.restart=cosmology_3d_gravity_dm.1.chk.h5` and increase
`--run.finalTime`. The joint checkpoint supplies both states and the AMR
layout. The generator and thermal history are skipped.

### Enzo star formation

Add `--starFormation.enabled=true` to a periodic 3D gas and particle
run for Cen–Ostriker star creation on one or more HPX localities. Add
`--starFormation.feedback=true` to return stellar mass, momentum, heat
and tracked metals to each star's host cell. For a seven-cell stencil,
set `--starFormation.feedbackDistRadius=1 --starFormation.feedbackDistCellStep=1`.
Use `--starFormation.radiativeFeedback=true` for 21 eV stellar emission
with M1 transport. Add `--starFormation.ionizationChemistry=true` for
live hydrogen ionization, recombination and cooling. Enable
`--starFormation.radiationPressure=true` to transfer absorbed photon
momentum to the gas. The [formation and feedback
guide](docs/star_formation.md) covers the criteria, units, metal tracers
and joint restart.

### Dark matter with distributed AMR gas

Set `--gravity.darkMatter=true` on a [periodic 3D Euler–Poisson
problem](benchmark/amr_gravity.md). This enables self-gravity and adds the
cold sphere to the gas. `initial.particleCount` and `initial.totalMass`
control only the particles. For example, on an MPI-enabled HPX build, run
two localities with

```sh
mpiexec -n 2 ./build/octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
  --run.problem=sedov_3d --gravity.darkMatter=true --grid.cellsPerAxis=12 \
  --amr.layout=octree --amr.levels=1 --amr.subcycle=true \
  --initial.particleCount=177 --initial.totalMass=0.03 --run.finalTime=0.00001
```

Run the same gas and particle problem locally by omitting the first two
lines and invoking `./build/octoII` with the remaining options. The
mixed solver in this example uses a stationary ideal gas box. Both RK and
ADER support synchronized steps and hydro subcycling. Particle-only runs
use `--run.problem=dark_matter` and can include expansion.

Each locality advances the particles in its AMR leaves. After each accepted
drift, particles crossing a partition boundary move to the new patch owner
before the second kick. Regrids and restarts redistribute by position,
preserving checkpoint order. HPX localities split the Poisson grid into
slabs. Each slab owner deposits gas and particle mass, solves for
periodic gravity and samples forces on its slab.
The mixed solver keeps each patch's gas fields on its owner across batches,
regrids and output. Locality zero keeps the layout, computes the joint force
and torque correction and streams checkpoints in patch and particle ID
order. All owners share a particle timestep bound. The [communication details](benchmark/amr_gravity.md#gas-and-particle-batches)
describe the remaining memory cost on locality zero and how to check migration.

Compare `console_owned_gas_cells` with `resident_gas_cells` to see the
console's share of the final leaves. `console_gas_io_peak` reports the
largest staged patch in cells. It is zero on a fresh run without output.
A single patch has a single owner. Use multiple octree blocks to distribute
the gas even on a uniform grid.

Mixed runs write matching `<problem>_gravity_dm.<cycle>.silo` gas snapshots
and `.csv` particle snapshots in the same physical box. The version 8 AMR `.chk.h5` file holds both
states at the same cycle. Resume with `--gravity.darkMatter=true`,
`--checkpoint.restart=<file>`, the same problem and grid settings and a
later final time. Restart restores particle masses and phase coordinates
and permits a different number of localities. The reader rejects a
gas-only checkpoint for a mixed run and vice versa.

For two-way coupling in C++, pass a mutable span of particles to
[amr::PeriodicGravity](include/amr_gravity.hpp) on a stationary local 3D
Euler mesh. Keep the backing storage alive without modifying it between steps.

```cpp
std::vector<dark_matter::Particle> particles{
    {{0.25, 0.5, 0.5}, {0., 0.1, 0.}, 0.001},
    {{0.75, 0.5, 0.5}, {0., -0.1, 0.}, 0.001}};
amr::PeriodicGravity gravity(mesh, 1., 1., particles);
double const dt = gravity.advance(0., 0.01, amr::TimeStepping::subcycle);
```

For a distributed interval, call the [launcher](include/amr_launch.hpp)
on locality zero with the same particle storage as its last argument,
for example `amr::distributed::advance(mesh, 0., 0.01, 4,
amr::TimeStepping::subcycle, 1., 1., particles)`. Gas momentum and
potential energy use the hydro volume normalization, so the particle
contribution to mean momentum is $\sum_i m_i p_i/L^3$.

### Hydrodynamics

The default spatial discretization is modal DG. Select [nodal DG with cubic
density bounds](#nodal-euler) with `--hydro.reconstruction=nodal` or
[finite-volume WENO](docs/WENO.md) with `--hydro.reconstruction=weno`.

In uniform reacting gas without an additional source, and in unscaled
uncoupled AMR gas, the first reaction half step can increase the sound
speed before transport. The driver divides the proposed CFL step by
`sqrt(1 + f/2)` before clipping it to the remaining time. Here `f` is
`abel.maxEnergyFraction` or `burn.maxEnergyFraction` for the active
reaction network. This margin also applies during cooling. The driver
still checks the actual post-reaction state and can retry a shorter step.

Newtonian modal DG uses the same hierarchical moment limiter with ideal gas
and Helmholtz, on uniform grids and AMR patches. Each cell freezes the
[primitive jump transform](include/primitive_jumps.hpp) at its mean velocity
`v`. It limits density, `dm - v dρ`, `dE - v·dm + |v|² dρ/2` and, when
present, the dual-energy tracer. This uses the thermal energy jump even
when the tracer supplies the pressure. The transform needs no EOS inversion.
The sweep starts at the highest total degree and descends for each primitive
component only when that component changed above roundoff at the previous
degree. A flagged cell can retain higher modes. Only nonconstant modes
receive corrections.

By default `--hydro.fuShuThreshold=0` runs the sweep in every cell.
A positive value enables the modified Fu–Shu detector
([Kochi & Ramakrishna, Eqs. 9–11](https://arxiv.org/html/2309.11973v2)).
For density and total energy separately, extrapolate the cell polynomial
into each face neighbor and sum the absolute differences from the neighbor
means. Run the sweep if either sum exceeds the threshold times the largest
absolute mean of that field across the cell and its face neighbors. For
example, `--hydro.fuShuThreshold=0.03` tests a dimensionless threshold of
0.03. The [paired benchmark](benchmark/dg_limiters/README.md) describes
the limitations of this choice. Positivity, EOS recovery and applicable
moment conservation corrections still run with the detector enabled.

The default Newtonian mode uses the HLLC Euler solver with γ = 5/3. Sod places the
two jumps at x = 1/4 and 3/4. The cylindrical Sedov blast follows
[Bauer §6.6.3](https://www.imprs-hd.mpg.de/66114/thesis_bauer.pdf#page=140).
Four central cells share unit excess energy in a gas at rest with density
1 and pressure 10⁻⁴. The end time keeps the shock away from the periodic
edges. The modal [dual-energy limiter](#whole-cell-hydro-positivity) preserves
cell averages and bounds density, total energy and entropy tracer throughout
each cell.

The limited modal ideal-gas DG solvers also [preserve the first mass moment and
angular momentum](benchmark/euler_moments.md) on uniform grids and across
AMR levels. The center of mass follows the integrated momentum of the gas.
Both balances include numerical fluxes across the periodic seams, so neither
the centroid nor the angular momentum inside the box has to stay fixed.

The [McNally et al. shear layers, equations 1–5](https://arxiv.org/pdf/1111.1764#page=3)
have exponential transitions of width 0.025, pressure 2.5 and a transverse
perturbation `vy = 0.01 sin(4πx)`. The [Gresho vortex, Springel §8.5](https://arxiv.org/pdf/0901.4107#page=42)
is centered at (1/2, 1/2). Its azimuthal speed rises to 1 at radius 0.2
and falls to zero at 0.4. The radial pressure gradient balances rotation.

#### Helmholtz equation of state

The default build uses the ideal-gas solver. With `OCTOII_HELMHOLTZ=ON` or a
nuclear network enabled, CMake 3.25 or newer builds
[OctoII’s Helmholtz EOS](docs/helmholtz/README.md) from `src/helmholtz/`.
The implementation originated in
[dmarce1/helmholtz at c5ada4f](https://github.com/dmarce1/helmholtz/tree/c5ada4f1e10ee5eae159758b404b98187027ca81)
and now uses OctoII’s shared physical constants. No separate checkout or
package is needed. The `helmholtz::helmholtz` target links `helmholtz_data`,
which compiles 21 hexadecimal fields from [data/helmholtz/embedded/](data/helmholtz/embedded/).
The original `data/helmholtz/helm_table.dat` is for validation and regeneration.
See the [Timmes attribution and checksums](docs/helmholtz/THIRD_PARTY_NOTICES.md).

```sh
cmake -S . -B build_helm -DCMAKE_BUILD_TYPE=Release -DOCTOII_HELMHOLTZ=ON
cmake --build build_helm --target octoII astro_helmholtz_tests
ctest --test-dir build_helm -R '^(Helmholtz|Problems\.(Amr)?Helmholtz)' --output-on-failure
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.abar=12 --hydro.zbar=6 --run.finalTime=0.001 --output.enabled=false
```

With `BUILD_TESTING=ON`, the normal build also includes the library's C++
tests. For a standalone check against Timmes' original routines, use a
Fortran compiler and Python 3 with the following commands.

```sh
cmake -S src/helmholtz -B build_eos -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=ON -DHELMHOLTZ_FORTRAN_VALIDATION=ON
cmake --build build_eos
ctest --test-dir build_eos --output-on-failure
```

Use this option for the periodic Newtonian problems `sod`, `sedov` (alias
`blast`), `sod_3d`, `sedov_3d`, `kelvin_helmholtz` and `gresho`. Other problems and SRHD reject
the option. With no chemical labels the defaults describe fully ionized
carbon. To couple the EOS to the transported composition, specify the
chemical constituents and omit the fixed composition controls.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition='{{0.75,H},{0.25,He}},H2,He-4' --run.finalTime=.001
```

For nuclear mass fractions Xᵢ, the ion and electron abundances are
1/Ā = Σ(Xᵢ/Aᵢ) and Yₑ = Σ(Xᵢ Zᵢ/Aᵢ). Then Z̄ = Ā Yₑ and the fully ionized
mean molecular weight is μ = Ā/(1 + Z̄). This follows the
[FLASH multispecies convention, §11](https://flash.rochester.edu/site/flashcode/user_support/flash_ug_devel.pdf#page=220).
The [Helmholtz EOS](https://flash.rochester.edu/site/flashcode/user_support/flash_ug_devel/node113.html)
needs both Ā and Z̄ to treat ions and electrons separately. Every labelled
field must supply positive nuclear charge, even when present on its own.

Explicit `hydro.abar` or `hydro.zbar` keeps the corresponding fixed plasma
model with the other parameter at its default if omitted. A list of
`hydro.sahaMixture` triples likewise fixes the nuclear abundances. These
runs can still carry chemical labels as passive tracers. To replay an
older labelled Helmholtz checkpoint made with the default carbon EOS,
pass `--hydro.abar=12 --hydro.zbar=6` explicitly.

| Parameter | Default | Meaning |
| --- | ---: | --- |
| `hydro.abar` | 12 | Mean mass number Ā |
| `hydro.zbar` | 6 | Mean ion charge Z̄ |
| `hydro.sahaMixture` | unset | Equilibrium ionization using `local` or a fixed list of X:A:Z triples |
| `hydro.sahaH2` | false | Include H₂ dissociation equilibrium with either Saha mixture |
| `hydro.sahaDeuterium` | false | Resolve HD and D₂ separately, requires `hydro.sahaH2=true` |
| `hydro.sahaHydrogenIons` | false | Include H⁻, H₂⁺ and H₃⁺, requires `hydro.sahaH2=true` |
| `hydro.sahaDeuteriumIons` | false | Include D⁻, HD⁺, D₂⁺, H₂D⁺, HD₂⁺ and D₃⁺, requires `hydro.sahaDeuterium=true` and `hydro.sahaHydrogenIons=true` |
| `hydro.sahaHeliumHydrides` | false | Include HeH⁺ and HeD⁺, requires `hydro.sahaDeuterium=true` |
| `hydro.sahaLithiumHydrides` | false | Include LiH, LiD, LiH⁺ and LiD⁺, requires `hydro.sahaDeuterium=true` |
| `hydro.sahaOxygenMolecules` | false | Include CO, OH and H₂O, requires `hydro.sahaDeuterium=true` |
| `hydro.sahaOxygenIons` | false | Include CO⁺, OH⁺, H₂O⁺ and H₃O⁺, requires `hydro.sahaOxygenMolecules=true` |
| `hydro.sahaDeuteratedOxygen` | false | Include OD, HDO and D₂O, requires `hydro.sahaOxygenMolecules=true` |
| `hydro.sahaDeuteratedOxygenIons` | false | Include OD⁺, HDO⁺, D₂O⁺, H₂DO⁺, HD₂O⁺ and D₃O⁺ with both oxygen ions and deuterated oxygen enabled |
| `hydro.sahaFormylIons` | false | Include HCO⁺ and DCO⁺ with `hydro.sahaOxygenMolecules` enabled |
| `hydro.sahaIsoformylIons` | false | Resolve HOC⁺ and DOC⁺ separately with `hydro.sahaFormylIons` enabled |
| `hydro.sahaCarbonHydrides` | false | Include CH, CD, CH⁺ and CD⁺ with `hydro.sahaDeuterium` enabled |
| `hydro.sahaMethylene` | false | Include CH₂, CHD, CD₂ and their singly charged ions with `hydro.sahaCarbonHydrides` enabled |
| `hydro.densityUnit` | 10⁵, or 10⁻⁴ for Sedov | Density unit ρ₀ in g/cm³ |
| `hydro.velocityUnit` | 2 × 10⁸ | Velocity unit v₀ in cm/s |

Initial data, time and output stay in code units. The EOS sees density
ρ₀ρ and specific internal energy v₀²(E − |m|²/(2ρ))/ρ. Pressure and energy
density have unit ρ₀v₀². Sedov needs a dilute ambient medium because its
initial pressure of 10⁻⁴ in code units falls below the dense electron
pressure at the usual density scale. Other choices of units or composition
can also make a prescribed state impossible. The code reports an error
when the EOS cannot represent an initial state.

For full ionization, the [adapter](src/helmholtz_eos.cpp) uses the total
[Timmes and Swesty EOS](https://doi.org/10.1086/313304), including ions,
electrons, positrons, equilibrium photons and the library's Coulomb
corrections. It inverts pressure for initialization and specific internal
energy during evolution. A short Newton iteration uses the table derivatives
in weakly coupled matter, as in [AMReX Microphysics](https://amrex-astro.github.io/Microphysics/docs/dev/eos_implementations.html).
The library's safeguarded inverse handles difficult states. No extrapolation
or ideal-gas fallback is applied. In cold degenerate matter the temperature
can be poorly constrained by energy.

The [conserved state](include/helmholtz_state.hpp) contains momentum,
density and total energy. There is no gamma-law entropy tracer. Neither
`hydro.gamma` nor the dual-energy switches enter this path. The CFL and
HLLC solver use the Newtonian acoustic speed at fixed nuclear composition.
[Coleman (2020), §§3.3 and 4.4](https://arxiv.org/pdf/1909.05274#page=4)
demonstrates HLLC for general equations of state, including Helmholtz.

OctoII uses [Davis (1988)](https://doi.org/10.1137/0909030) estimates
S_L = min(u_L − a_L, u_R − a_R) and S_R = max(u_L + a_L, u_R + a_R)
with normal velocities u. The jump conditions give the contact speed and
common pressure without another table inversion. Supersonic faces use the
upwind flux. If the contact falls outside the two waves or its pressure is
nonpositive or nonfinite, that face point falls back to HLL.

Each DG derivative shares pressure and sound
speed across volume and face fluxes at each Lobatto point. After the
primitive jump limiter, cells with invalid flux nodes drop their nonconstant
modes. An invalid stage mean triggers a smaller step. This checks the
sampled nodes only.

Snapshots and checkpoints use the prefix `helmholtz_<problem>`. Restart
with the same EOS, composition and unit scales. The HDF5 reader verifies
the units and the selected composition model. Both local modes use the
checkpointed species data and ordered labels. The stored
`(helmholtz_abar, helmholtz_zbar)` pair identifies local full ionization
with `(0, 0)` and local atomic Saha with `(-1, 0)`. For both
local and fixed Saha, the stored second value is −3 for pooled H₂ and
−4 for [separate HD and D₂ equilibrium](#separate-hd-and-d₂-equilibrium).
With hydrogen ions enabled the corresponding tags are −5 and −6.
Including deuterium ions uses −7.
Use the same settings on restart. Run `python3 benchmark/check_molecular_weight.py
build_helm/octoII` for uniform and AMR checks with h5py and NumPy.
Add `--launcher "hpxrun.py -p tcp"` for a two-locality comparison on
an HPX build with the TCP parcelport.

##### Partial ionization

To solve for equilibrium ionization using the evolving gas composition,
give each transported species a composition and select `local`.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition='H2,He-4,H,HD' --hydro.sahaMixture=local \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=1.25e6 \
  --run.finalTime=0.00001
```

At each gas sample the solver normalizes the partial densities and sums
nuclei per unit mass for each element. Each isotope contributes according
to its own mass. Isotopes of the same element share the ionization stages.
By default molecules dissociate completely, so `HD` supplies two
hydrogen nuclei. Enable [molecular equilibrium](#molecular-hydrogen-equilibrium)
to let those nuclei form H₂.
The equilibrium solve determines the free charge even for labelled ions
such as `H+`. It leaves all transported densities unchanged.

As in [SNEC §6](https://stellarcollapse.org/codes/snec_notes-1.00.pdf#page=22),
the elemental abundances enter charge neutrality. Ā and nuclear Z̄ stay
fixed during each thermodynamic solve. With q̄ free electrons per nucleus,
the atomic gas has molecular weight μ = Ā/(1 + q̄). All constituents must
have nuclear charge 1 through 30 (H through Zn). Omit `hydro.abar` and
`hydro.zbar` in both Saha modes.

For a fixed mixture, this example uses 75% hydrogen, 23% helium and
2% carbon by mass and starts in the hydrogen ionization region.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=0.75:1:1,0.23:4:2,0.02:12:6 \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=1.25e6 \
  --run.finalTime=0.00001 --output.enabled=false
```

Each entry gives a positive mass fraction X, mass number A and integer
nuclear charge Z from 1 to 30 (H through Zn). Require A ≥ Z and fractions
summing to one within 10⁻¹². The nuclear composition is uniform, independent
of passive tracers. The equilibrium charge varies with density and temperature.
Leaving out `hydro.sahaMixture` selects the original fully ionized path.

The [C++ implementation](src/saha.cpp) follows F. X. Timmes's
[all-stage Saha and density ionization model](https://cococubed.com/code_pages/eos_ionize.shtml).
It uses the [thresholds and statistical weights](src/saha_data.hpp) from
[`public_ionization.f`](https://cococubed.com/codes/ionize/public_ionization.tbz).
For each nucleus, the recombination ratio from stage q to q−1 contains
exp(χ_q/kT + η − ρ/0.1), with ρ in g/cm³ and the reference's exponent limits.
Charge neutrality sets the free electrons per nucleus. The correction to
specific energy uses qχ_q per ion at stage q, with χ_q the individual threshold.
The Coulomb fit uses nuclear Z̄ and the free-electron density. The energy
convention differs from summing successive thresholds for multiply ionized
atoms. In cool, weakly ionized metal-rich gas the Coulomb term can dominate
the pressure. A converged charge solve does not guarantee positive heat
capacity or a unique temperature at fixed energy.

Timmes integrates Fermi functions directly. Here the HELM table supplies
electron and positron thermodynamics and the kinetic chemical potential η.
For cool, nearly neutral gas below the table's electron-density floor, the
classical dilute limit is matched to its edge up to 5 × 10⁷ K. The normal
temperature range is 10³ to 10¹³ K. Derivatives include changes in the
equilibrium charge and hold clipped exponents fixed. The empirical model
need not satisfy Maxwell identities. For hydro we differentiate the actual
Euler closure along de = P dρ/ρ², giving
a² = P_ρ + (P/ρ² − e_ρ) P_T/e_T for specific energy e. The
[tests](tests/test_saha.cpp) check this with an acoustic perturbation and
compare the reference Γ₁ formula separately.

The safeguarded temperature solve checks the residual and rejects nonpositive
pressure, energy, heat capacity or squared wave speed. In cold dense matter
the density-ionization prescription and suppression of a Coulomb correction
that would give nonpositive pressure can produce multiple roots. A pressure
initialization must also reproduce the requested pressure after energy recovery.

###### Molecular hydrogen equilibrium

Set `hydro.sahaH2=true` with either `hydro.sahaMixture=local` or a fixed
list of triples. For example, this Sod run starts in a cool molecular gas.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition=H2 --hydro.sahaMixture=local --hydro.sahaH2=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=4e5 --run.finalTime=.00001
```

Silo's `equilibrium_h2_fraction` gives the **fraction of hydrogen nuclei
bound in H₂**, 2 n(H₂)/n(H,total), or zero in cells without hydrogen.
This equilibrium diagnostic and `mean_molecular_weight` use the cell-mean
gas state. The EOS does not change the transported species. For example,
a cell labelled `H` can form molecules and one labelled `H2` can dissociate.
By default all hydrogen isotopes contribute to the same hydrogen pool
by number. Enable `hydro.sahaDeuterium` to distinguish HD and D₂.
Both modes can also include H⁻, H₂⁺ and H₃⁺ with `hydro.sahaHydrogenIons`.

For H₂ alone, at each temperature and trial electron potential, let a be the
neutral fraction of the unbound hydrogen. The Saha solver finds the
unbound fraction y from 1 − y = 2 n(H,total) a² y² / K(T), simultaneously
with charge neutrality. K = n(H)²/n(H₂) uses the ideal-gas equilibrium
constant and dissociation energy 4.478007 eV from
[Barklem & Collet (2016), Eq. 7 and Table 1](https://arxiv.org/pdf/1602.03304#page=3).
The partition sum includes bound rotational and vibrational levels of
the electronic ground state with equilibrium ortho and para weights,
using [Popovas & Jørgensen (2016), Eqs. 36–39 and Table 2](https://arxiv.org/pdf/1607.04479#page=15).

Each H₂ molecule removes one particle from the atomic gas, giving
μ = Ā / (1 + q̄ − n(H₂)/n(nuclei)). The molecular ground state sets the
zero of hydrogen energy. Dissociated hydrogen carries half the dissociation
energy per nucleus, including when ionized. Internal excitation, binding
and particle counts enter the energy and pressure derivatives used for
sound speed. This model retains the Saha temperature floor of 1,000 K
and the original empirical pressure-ionization and Coulomb terms.
The [tests](tests/test_saha.cpp) compare K to independent thermochemistry
for [atomic H](https://webbook.nist.gov/cgi/cbook.cgi?ID=C12385136&Mask=1)
and [H₂](https://webbook.nist.gov/cgi/cbook.cgi?ID=C1333740&Mask=1)
from the NIST Chemistry WebBook.

###### Separate HD and D₂ equilibrium

Add `--hydro.sahaDeuterium=true` to a molecular Saha run to conserve H and D
separately. For example, start with a transported mix of H and D by mass.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition='{{0.75,H},{0.25,D}}' --hydro.sahaMixture=local \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=3e5 --run.finalTime=.00001
```

`D`, `H-2`, `D+`, `HD` and `D2` supply deuterons. Unspecified `H` uses its
usual atomic mass and contributes only light hydrogen. For a fixed
`hydro.sahaMixture`, the rounded mass A of each Z=1 entry identifies H
(A=1) or D (A=2). Its unrounded mass still converts mass to number.
For example, `--hydro.sahaMixture=0.75:1.008:1,0.25:2.01410177812:1` gives
the same inventory as the local example. Other hydrogen isotopes are
unsupported in this mode.

Silo reports `equilibrium_h2_fraction`, `equilibrium_hd_fraction` and
`equilibrium_d2_fraction`. Each value is twice the number of molecules of
that kind divided by the total number of H and D nuclei. Their sum is
the fraction in neutral molecules. Half the HD value belongs to each isotope. All three
are zero where neither isotope is present. The EOS leaves the transported
species unchanged.

At each trial electron chemical potential, H and D share the atomic
ionization ratio. Neutral densities satisfy the three mass-action laws
n(A)n(B) = K_AB(T) n(AB), with independent H and D conservation. The
solver eliminates one free abundance with the stable quadratic root and
differentiates both conservation equations for pressure, energy and
sound speed. H₂ and D₂ in their ground states set the energy zeros.
The HD ground energy is (D₀(H₂) + D₀(D₂))/2 − D₀(HD), so isotope
exchange contributes to the thermal energy.

The model uses [ground-state dissociation energies for HD and D₂](https://arxiv.org/pdf/1909.01985#page=6),
[reduced-mass scaling of the H₂ Dunham coefficients](https://www.nist.gov/pml/diatomic-spectral-database/diatomic-spectral-database-1s-ground-state-molecules)
and [equilibrium nuclear spin weights](https://doi.org/10.1021/acs.jpca.4c04212).
HD has no even/odd rotational restriction. D₂ weights even J twice as
strongly as odd J. The tests use independent NIST-JANAF Gibbs energies
for [H](https://janaf.nist.gov/tables/H-001.html),
[D](https://janaf.nist.gov/tables/D-001.html) and
[HD](https://janaf.nist.gov/tables/D-005.html).

###### Hydrogen ion equilibrium

Add `--hydro.sahaHydrogenIons=true` to either molecular Saha mode. For example,

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition=H --hydro.sahaMixture=local --hydro.sahaH2=true \
  --hydro.sahaHydrogenIons=true --hydro.densityUnit=1e-4 \
  --hydro.velocityUnit=7e5 --run.finalTime=.00001
```

A fixed `hydro.sahaMixture` works too. The solver uses the available nuclei
regardless of the initial charge or molecule labels. With separate isotope
inventories, only protium forms these three ions. To include deuterated
ions as well, enable `hydro.sahaDeuteriumIons`.

| Silo field | Fraction of the total H + D inventory, N |
| --- | --- |
| `equilibrium_h_minus_fraction` | n(H⁻) / N |
| `equilibrium_h2_plus_fraction` | 2 n(H₂⁺) / N |
| `equilibrium_h3_plus_fraction` | 3 n(H₃⁺) / N |

The [coupled equilibrium](https://arxiv.org/pdf/astro-ph/0309487#page=4)
includes H + e ⇌ H⁻, H + H⁺ ⇌ H₂⁺ and H₂ + H⁺ ⇌ H₃⁺. Each molecular
ion carries one positive charge. Free electrons and H⁻ together balance
all positive charges. Relative to free nuclei, H₂⁺ removes one heavy
particle and H₃⁺ removes two. Binding, excitation and particle counts enter
the EOS and its derivatives. No new species are transported.

The solver uses the [H electron affinity](https://webbook.nist.gov/cgi/cbook.cgi?ID=C12385136&Mask=20),
[H₂⁺ dissociation threshold](https://nat.vu.nl/~mbeyer/molecularions/uploads/papers/beyer2019a.pdf#page=4)
and [0 K proton affinity of H₂](https://atct.anl.gov/~ruscic/reprints/Widicus%20Weaver%202009.pdf#page=4).
Positive sums of Boltzmann factors approximate the partition functions of
[H₂⁺](https://doi.org/10.3847/1538-4357/aa9712) and
[H₃⁺](https://arxiv.org/pdf/1704.04096#page=6), with additional data from
[JANAF](https://janaf.nist.gov/tables/H-051.html) and
[Miller et al.](https://exomol.com/static/papers/489.pdf#page=6).
Above 25,200 K for H₂⁺ or 10,000 K for H₃⁺ these finite sums are
extrapolations. Use the ion abundances for cool molecular gas.

###### Deuterium ion equilibrium

Use the following settings to solve jointly for the neutral molecules,
H⁻, H₂⁺, H₃⁺ and all six deuterium ions.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition=HD --hydro.sahaMixture=local --hydro.sahaH2=true \
  --hydro.sahaDeuterium=true --hydro.sahaHydrogenIons=true \
  --hydro.sahaDeuteriumIons=true --hydro.densityUnit=1e-4 \
  --hydro.velocityUnit=7e5 --run.finalTime=.00001
```

A fixed mixture also works. Each Silo fraction counts all nuclei of the
indicated species divided by the total number of H and D nuclei. All
six fields are zero without D. Mixed ions also require H.

| Composition label | Silo field | H nuclei | D nuclei |
| --- | --- | ---: | ---: |
| `D-` | `equilibrium_d_minus_fraction` | 0 | 1 |
| `HD+` | `equilibrium_hd_plus_fraction` | 1 | 1 |
| `D2+` | `equilibrium_d2_plus_fraction` | 0 | 2 |
| `H2D+` | `equilibrium_h2d_plus_fraction` | 2 | 1 |
| `HD2+` | `equilibrium_hd2_plus_fraction` | 1 | 2 |
| `D3+` | `equilibrium_d3_plus_fraction` | 0 | 3 |

At each trial electron potential the solver conserves the two isotope
inventories separately. Each inventory is cubic in the free abundances.
D⁻ and H⁻ both bind electrons, and each positive molecular ion contributes
one positive charge. The shared atomic H/D ionization ladder is retained.
HD⁺ uses the D + H⁺ dissociation threshold and is counted once.

The [D electron affinity](https://webbook.nist.gov/cgi/cbook.cgi?ID=C16873179&Mask=21),
[molecular dissociation energies](https://arxiv.org/pdf/1703.07972#page=4)
and spin-normalized JANAF fits for [HD⁺](https://janaf.nist.gov/tables/D-006.html)
and [D₂⁺](https://janaf.nist.gov/tables/D-013.html) set the atomic and
diatomic equilibria. The diatomic fits extrapolate above 6,000 K.

For the three-nucleus ions, the solver uses [isotope zero-point shifts](https://www.aanda.org/articles/aa/pdf/2003/28/aah4446.pdf#page=2)
and scales the H₃⁺ partition sum by rigid-rotor and harmonic-oscillator
ratios using [NIST fundamentals](https://srd.nist.gov/jpcrdreprint/1.556017.pdf#page=10).
This approximation also supplies the internal energy and heat capacity.
The [ExoMol reference sums, Table 12](https://arxiv.org/pdf/2306.04524#page=11)
extend to 1,750 K for H₂D⁺, 2,000 K for HD₂⁺ and only 800 K for D₃⁺.
The EOS starts at 1,000 K, so all D₃⁺ results extrapolate beyond the
reference range. Treat the triatomic abundances as estimates for cool gas.
Use the ion options only where molecular equilibrium is appropriate.
In very hot, dilute gas, electron capture can push the equilibrium below
HELM's free-electron density floor. Above 5 × 10⁷ K the solver rejects
such states because the dilute continuation neglects pairs.

###### Helium hydride equilibrium

Enable `hydro.sahaHeliumHydrides` with `hydro.sahaH2` and
`hydro.sahaDeuterium`. You can enable the other molecular ions
separately. For example, use an equal mass mixture
of the two labelled ions as the starting composition.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition='{{0.5,HeH+},{0.5,HeD+}}' --hydro.sahaMixture=local \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true --hydro.sahaHeliumHydrides=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=7e5 --run.finalTime=.00001
```

A fixed Saha mixture works too. Each cell equilibrates He + H⁺ ⇌ HeH⁺
and He + D⁺ ⇌ HeD⁺ while conserving H, D, He and charge. Only free helium
participates in the atomic He, He⁺ and He²⁺ ladder. Each hydride contributes
one positive charge and reduces the heavy particle count by one. The solver
includes binding and excitation in the EOS and differentiates all three
inventories for the thermal response. Keep the same equilibrium options
when restarting.

The Silo fields `equilibrium_heh_plus_fraction` and
`equilibrium_hed_plus_fraction` give n(HeH⁺)/N and n(HeD⁺)/N respectively,
where N counts all H and D nuclei. Each molecule contains one such nucleus.
Both fields vanish without helium or when N is zero.

The [molecular data](src/saha_molecules.ipp) use ⁴He for all helium
isotopes, the dissociation energies of [HeH⁺](https://doi.org/10.1063/1.4768169)
and [HeD⁺, Table S4](https://www.frontiersin.org/api/v4/articles/664693/file/Data_Sheet_1.PDF/664693_supplementary-materials_datasheets_1_pdf/1#page=5),
and positive Boltzmann sums fitted to [Engel et al., Table 5](https://arxiv.org/pdf/astro-ph/0411267#page=5).
The fits extrapolate above 9,000 K. Use these abundances for cool gas.

###### Lithium hydride equilibrium

Enable `hydro.sahaLithiumHydrides` with `hydro.sahaH2` and
`hydro.sahaDeuterium`. For example, this evolves equal mass fractions
of LiH and LiD⁺ and computes all four equilibrium abundances locally.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition='{{0.5,LiH},{0.5,LiD+}}' --hydro.sahaMixture=local \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true --hydro.sahaLithiumHydrides=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=7e5 --run.finalTime=.00001
```

A fixed Saha mixture works too. Each LiX and LiX⁺ binds one lithium
nucleus and one X (H or D). Neutral Li and X form LiX, while Li⁺ and
neutral X form LiX⁺. Only unbound lithium participates in the atomic
ionization ladder. Each ion carries one positive charge, with the
[Li⁺ + X dissociation threshold](https://discovery.ucl.ac.uk/id/eprint/1305680/1/MNRAS-2011-Coppola-487-93.pdf#page=5).
Enable helium hydrides and the other molecular ion sets independently
with their usual prerequisites. Restart with the same options.

The Silo fields `equilibrium_lih_fraction`, `equilibrium_lid_fraction`,
`equilibrium_lih_plus_fraction` and `equilibrium_lid_plus_fraction` give
the number of each molecule divided by the total number of H and D
nuclei. They vanish where the required nuclei are absent. These are
equilibrium diagnostics. The transported labels supply the nuclei.

The [molecular model](src/saha_molecules.ipp) uses ⁷Li spectra for all
lithium, retaining the supplied masses for the inventories. The neutral
binding energies come from [Tung et al., Table VII](https://doi.org/10.1063/1.3554211).
The partition sums approximate bound ground-electronic-state levels
using [Diniz et al.](https://doi.org/10.3847/1538-4365/aab431) and
[NIST rotational constants](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7580678&Mask=1000).
The ionic sums use [LiH⁺ vibrational energies](https://doi.org/10.1063/1.3525679)
and approximate rotation. **LiD⁺ is an isotope-scaled estimate.** The
neutral fits extrapolate above 9,000 K.

###### Carbon monoxide, hydroxyl and water equilibrium

Enable `hydro.sahaOxygenMolecules` with `hydro.sahaH2` and
`hydro.sahaDeuterium`. For example, this supplies equal masses of CO
and water and solves for all three abundances in each cell.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.composition='{{0.5,CO},{0.5,H2O}}' --hydro.sahaMixture=local \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true --hydro.sahaOxygenMolecules=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=2e5 --run.finalTime=.00001
```

A fixed Saha mixture works too. The [inventory solver](src/saha_inventory.ipp)
balances CO, OH and H₂O against the same free neutral atoms used for
ionization and hydrogen chemistry. CO can form without hydrogen. By default, hydroxyl
and water use protium only. The transported labels supply nuclei and
remain unchanged by the equilibrium solve.

The Silo fields `equilibrium_co_fraction`, `equilibrium_oh_fraction`
and `equilibrium_h2o_fraction` each give the fraction of **all oxygen
nuclei** in that molecule. Their sum is at most one. All three vanish
when oxygen is absent. The EOS includes binding, excitation and the
loss of one particle for each CO or OH and two for each H₂O. The
energy origin assigns zero to ground-state CO and H₂O alongside H₂,
using constant offsets per C and O nucleus even where partners are
absent. Restart with the same settings.

The existing empirical Coulomb correction can yield negative heat
capacity, for example near C/O = 1 at 6,500 K and 0.01 g/cm³. The
temperature inversion excludes such roots. Check the density and
temperature range before using the model for dense gas.

The [molecular data](src/saha_molecules.ipp) use ¹²C and ¹⁶O for
molecular translation and retain the supplied masses for abundances.
The [NASA Glenn](https://ntrs.nasa.gov/citations/20020085330) CO and OH
partition fits extrapolate above 9,000 K and the [Vidler and Tennyson
water fit](https://www.ucl.ac.uk/mathematical-physical-sciences/sites/mathematical_physical_sciences/files/263.pdf#page=2)
above 6,000 K. Use these abundances for cool gas. Atomization energies
come from [Gong et al.](https://doi.org/10.1103/PhysRevA.108.042802)
and [ATcT v1.130](https://atct.anl.gov/Thermochemical%20Data/version%201.130/).

###### Deuterated hydroxyl and water

Set `hydro.sahaDeuteratedOxygen=true` alongside the oxygen, H₂ and
deuterium options to include OD, HDO and D₂O. For example, evolve
HDO and equilibrate its nuclei locally with the other molecules.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=local --hydro.composition=HDO \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.sahaOxygenMolecules=true --hydro.sahaDeuteratedOxygen=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=2e5 --run.finalTime=.00001
```

Fixed mixtures also work. Each OD consumes one D, HDO consumes one H
and one D, and D₂O consumes two D. Each competes with CO, OH and H₂O
for one O. Silo reports `equilibrium_od_fraction`,
`equilibrium_hdo_fraction` and `equilibrium_d2o_fraction` as fractions
of all oxygen nuclei. The six oxygen fractions sum to at most one and
vanish where oxygen is absent. Restart with the same options.

The EOS retains the H₂, D₂, CO and H₂O energy references, so isotope
exchange contributes to the energy. The [molecular data](src/saha_molecules.ipp)
use [Boyarkin et al., Table 3](https://www.ucl.ac.uk/mathematical-physical-sciences/sites/mathematical_physical_sciences/files/549.pdf#page=6)
for isotope shifts and separate internal partition sums from
[NASA Glenn for OD](https://ntrs.nasa.gov/citations/20020085330),
[Hewitt et al. for HDO](https://academic.oup.com/mnras/article-pdf/356/3/1123/3138099/356-3-1123.pdf#page=2)
and [Simkó et al. for D₂O](https://www.ucl.ac.uk/mathematical-physical-sciences/sites/mathematical_physical_sciences/files/675.pdf#page=7).
All three fits extrapolate above 6,000 K.

###### Oxygen molecular ions

Add `--hydro.sahaOxygenIons=true` to a run with oxygen chemistry enabled
to equilibrate CO⁺, OH⁺, H₂O⁺ and H₃O⁺. For example, start with one
evolved field containing equal masses of CO and water.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=local '--hydro.composition={{0.5,CO},{0.5,H2O}}' \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.sahaOxygenMolecules=true --hydro.sahaOxygenIons=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=2e5 --run.finalTime=.00001
```

Fixed Saha mixtures work too. Each ion supplies one positive charge
to the electron balance. The H-bearing ions use protium, and can compete
with OD, HDO and D₂O when `hydro.sahaDeuteratedOxygen` is enabled.
The separate hydrogen molecular ion options remain optional. Transported
labels supply nuclei, so their initial charge does not fix the equilibrium
charge. Keep the same options when restarting.

Silo fields `equilibrium_co_plus_fraction`, `equilibrium_oh_plus_fraction`,
`equilibrium_h2o_plus_fraction` and `equilibrium_h3o_plus_fraction` count
ions per oxygen nucleus. These fractions and the neutral oxygen fractions
together sum to at most one.

The [solver](src/saha.cpp) couples mass action to element and charge
conservation as in [FastChem](https://arxiv.org/abs/1804.05010).
CO⁺, OH⁺ and H₂O⁺ use the ionization thresholds of
[CO](https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Mask=28),
[OH](https://webbook.nist.gov/cgi/cbook.cgi?ID=C3352576&Mask=28)
and [water](https://atct.anl.gov/Thermochemical%20Data/version%201.176/species/?species_number=495).
Hydronium forms from H₂O and a proton, using the 0 K proton affinity
of 683.291 kJ/mol from [ATcT v1.202](https://atct.anl.gov/Thermochemical%20Data/version%201.202/).
[Partition sums](src/saha_molecules.ipp) fit the internal thermodynamics
from [NASA Glenn CEA](https://github.com/nasa/cea/blob/main/data/thermo.inp)
with nuclear spin factors removed. They extrapolate above 6,000 K for
the first three ions and above 9,000 K for hydronium.

###### Deuterated oxygen ions

Enable `hydro.sahaDeuteratedOxygenIons` together with
`hydro.sahaOxygenIons` and `hydro.sahaDeuteratedOxygen`. A single evolved
HDO field supplies H, D and O for all six new ions. For example,

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=local --hydro.composition=HDO \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.sahaOxygenMolecules=true --hydro.sahaOxygenIons=true \
  --hydro.sahaDeuteratedOxygen=true --hydro.sahaDeuteratedOxygenIons=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=2e5 --run.finalTime=.00001
```

Fixed mixtures work too. The six Silo fields
`equilibrium_od_plus_fraction`, `equilibrium_hdo_plus_fraction`,
`equilibrium_d2o_plus_fraction`, `equilibrium_h2do_plus_fraction`,
`equilibrium_hd2o_plus_fraction` and `equilibrium_d3o_plus_fraction` give the
number of ions per oxygen nucleus. Each ion contributes one positive charge.
Gas with D and O but no H can form OD⁺, D₂O⁺ and D₃O⁺. The hydrogen and
deuterium molecular ion switches remain optional. Keep the new switch
unchanged across a restart. Its default is off for earlier checkpoints.

OD⁺, HDO⁺ and D₂O⁺ use the measured thresholds for
[OD](https://webbook.nist.gov/cgi/cbook.cgi?ID=C13587547&Mask=20)
and [deuterated water](https://doi.org/10.1080/00268976.2015.1049971).
The [molecular model](src/saha_molecules.ipp) scales the corresponding
hydrogen ion partition sums by [rigid-rotor and harmonic-oscillator
ratios](https://web.gps.caltech.edu/classes/ge140a/Stable_Isotope_W19/Readings_files/Bigeleissen%26Mayer1947.pdf#page=3).
The rotor symmetry factors include the equivalent isotope placements once.
The same ratios determine the energy and heat capacity corrections.

Published [hydronium isotope calculations](https://doi.org/10.1039/C6CP04661D)
cover low temperatures up to 200 K. For the hotter Saha regime, the three
deuterated hydronium sums and binding shifts are **estimates**. A common
harmonic force field uses the H₃O⁺ geometry and fundamentals from Table 1
with separate symmetric and asymmetric stretching and bending terms.
Changing the isotope masses gives zero-point shifts of about 642, 1,298
and 1,965 cm⁻¹ for H₂DO⁺, HD₂O⁺ and D₃O⁺. The existing H/D atomic ladder
supplies one proton or deuteron. The parent fits extrapolate above 6,000 K
for OD⁺ and the water ions, and above 9,000 K for the hydronium ions.

###### Formyl ions

Enable `hydro.sahaFormylIons` to solve for HCO⁺ and DCO⁺ in a fixed
or locally evolved mixture. For example,

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=local '--hydro.composition={{0.5,HCO+},{0.5,DCO+}}' \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.sahaOxygenMolecules=true --hydro.sahaFormylIons=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=2e5 --run.finalTime=.00001
```

The input labels supply nuclei. The solver redistributes them in equilibrium.
CO binds a proton to make HCO⁺ or a deuteron to make DCO⁺. Each reaction
transfers the ion's positive charge and depletes the same CO reservoir.
Both require carbon and oxygen. DCO⁺ needs D in the mixture, with no
additional molecular ion or deuterated water switches required. Silo reports
`equilibrium_hco_plus_fraction` and `equilibrium_dco_plus_fraction` in ions
per oxygen nucleus. Keep the switch unchanged on restart. Older checkpoints
use the default of `false`.

The [partition sums](src/saha_molecules.ipp) approximate each ion as a
spin-normalized linear rigid rotor with harmonic vibrations. Each ladder is
truncated separately at dissociation. This approximation is least reliable
at high temperatures. The model uses
[0 K formation enthalpies](https://atct.anl.gov/Thermochemical%20Data/version%201.202/)
and the [isotope zero-point shift](https://arxiv.org/pdf/1404.5487#page=4)
of 580.38 cm⁻¹ for DCO⁺. The same sums determine abundance, energy and
heat capacity using CDMS rotational constants for
[HCO⁺](https://cdms.astro.uni-koeln.de/cgi-bin/cdmsinfo?file=e029507.cat)
and [DCO⁺](https://cdms.astro.uni-koeln.de/cgi-bin/cdmsinfo?file=e030510.cat),
[HCO⁺ fundamentals](https://webbook.nist.gov/cgi/cbook.cgi?ID=C17030749&Mask=800)
and DCO⁺ [stretching](https://www.sciencedirect.com/science/article/pii/S1387380698141131)
and [bending](https://docs.lib.purdue.edu/dissertations/AAI3033086/) frequencies.

###### Isoformyl ions

Enable `hydro.sahaIsoformylIons` together with `hydro.sahaFormylIons` to
resolve the oxygen-bound isomers HOC⁺ and DOC⁺. For example,

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=local '--hydro.composition={{0.5,HOC+},{0.5,DOC+}}' \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.sahaOxygenMolecules=true --hydro.sahaFormylIons=true \
  --hydro.sahaIsoformylIons=true --hydro.densityUnit=1e-4 \
  --hydro.velocityUnit=2e5 --run.finalTime=.00001
```

Both fixed and evolved mixtures work. HOC⁺ and HCO⁺ consume the same
nuclei and carry one positive charge each. The same holds for DOC⁺ and
DCO⁺ with D replacing H. Silo reports `equilibrium_hoc_plus_fraction` and
`equilibrium_doc_plus_fraction` in ions per oxygen nucleus. The HCO⁺ and
DCO⁺ fields count only their respective carbon-bound ions. Keep the switch
unchanged on restart and leave it off for older checkpoints.

At temperature $T$, the equilibrium ratio is
$n_{\rm HOC^+}/n_{\rm HCO^+}=(Q_{\rm HOC^+}/Q_{\rm HCO^+})\exp[-\Delta E/(kT)]$,
where each internal partition sum starts at its own ground state. The D pair
has its own sums and energy gap. The solver adds the two weights for each
isotope in the shared carbon and oxygen balance and includes the effect of
redistribution between isomers on heat capacity. This is thermal equilibrium.
A reaction network is needed for a kinetic abundance ratio.

The [ATcT 0 K formation enthalpies](https://atct.anl.gov/Thermochemical%20Data/version%201.202/)
put HOC⁺ 158.244 kJ/mol above HCO⁺. The DOC⁺ binding energy relative to
CO and D⁺ increases by 513.47 cm⁻¹ over the HOC⁺ value, using the
[calculated zero-point energies in Table 1](https://arxiv.org/pdf/1404.5487#page=4).
The rotor constants come from CDMS for
[HOC⁺](https://cdms.astro.uni-koeln.de/cgi-bin/cdmsinfo?file=e029504.cat)
and [DOC⁺](https://cdms.astro.uni-koeln.de/cdms/portal/species/121?pf=catalog).

The vibrational model is approximate. It uses the
[measured OH stretch](https://srd.nist.gov/JPCRD/jpcrd626.pdf#page=34)
and estimates the doubly degenerate bend at 242.2 cm⁻¹ from the
[first excited bending level](https://cdms.astro.uni-koeln.de/cdms/portal/species/100?pf=catalog)
after subtracting the rotational contribution.
The CO stretch in HOC⁺ and all three DOC⁺ frequencies are theoretical
estimates from [Jensen and Kraemer, Table IV, MORBID calculations](https://doi.org/10.1016/0022-2852%2888%2990268-8). The soft bend and highly excited
states near the isomerization barrier are the main limitations of this
independent-oscillator model.

###### Carbon hydrides

Enable `hydro.sahaCarbonHydrides` with `hydro.sahaH2` and
`hydro.sahaDeuterium` for fixed or evolved mixtures. For example,

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=local '--hydro.composition={{0.5,CH+},{0.5,CD+}}' \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.sahaCarbonHydrides=true --hydro.densityUnit=1e-4 \
  --hydro.velocityUnit=7e5 --run.finalTime=.00001
```

`CD` is carbon deuteride. `Cd` remains cadmium. Input labels specify
the nuclei available to equilibrate. Oxygen is optional. When enabled,
CO and formyl species compete for the same carbon. The Silo fields
`equilibrium_ch_fraction`, `equilibrium_cd_fraction`,
`equilibrium_ch_plus_fraction` and `equilibrium_cd_plus_fraction`
give molecules per carbon nucleus and are zero in carbon-free cells.
Keep this option off when resuming an older checkpoint.

The neutral molecules form from C and H or D. Their ions form from C⁺
and H or D, with the carbon ionization energy counted once. The model
uses a rigid rotor and a harmonic oscillator, each truncated at the
dissociation energy. It includes only the ground electronic terms
(X²Π for CH and CD, X¹Σ⁺ for their ions) with unresolved fine structure.
Electronic excitation and anharmonicity limit accuracy at high temperatures.
These are LTE abundances and do not include kinetic production of CH⁺.

[ATcT 1.202](https://atct.anl.gov/Thermochemical%20Data/version%201.202/)
gives a CH dissociation energy of 334.450 kJ/mol from the 0 K formation
enthalpies. The [CH⁺ threshold](https://atct.anl.gov/Thermochemical%20Data/version%201.202/species/?species_number=655)
is 32946.7 cm⁻¹. The model estimates CD and CD⁺ thresholds by adding the
vibrational zero-point shifts of 372.49 and 372.42 cm⁻¹ respectively,
assuming the same electronic well for each isotope pair. Rotational
constants and vibrational fundamentals use the spectroscopy of
[CH](https://ace.scisat.ca/static/publications/pdfs/CH-solar.pdf#page=2),
[CD](https://repozytorium.ur.edu.pl/server/api/core/bitstreams/8220312c-7284-4757-8e3a-51ecc544d66c/content#page=6),
[CH⁺](https://arxiv.org/pdf/1802.10032#page=5) and the
[CD⁺ isotopologue fit](https://arxiv.org/pdf/1004.5271#page=2).

###### Methylene

With carbon hydrides enabled, add `--hydro.sahaMethylene=true` to
equilibrate CH₂, CHD, CD₂, CH₂⁺, CHD⁺ and CD₂⁺ for fixed or local
mixtures. For example, the following local mixture supplies both
isotopes and carbon without oxygen.

```sh
./build_helm/octoII --run.problem=sod --hydro.eos=helmholtz \
  --hydro.sahaMixture=local '--hydro.composition={{0.5,CH2},{0.5,CD2+}}' \
  --hydro.sahaH2=true --hydro.sahaDeuterium=true \
  --hydro.sahaCarbonHydrides=true --hydro.sahaMethylene=true \
  --hydro.densityUnit=1e-4 --hydro.velocityUnit=7e5 --run.finalTime=.00001
```

The Silo fields `equilibrium_ch2_fraction`, `equilibrium_chd_fraction`,
`equilibrium_cd2_fraction`, `equilibrium_ch2_plus_fraction`,
`equilibrium_chd_plus_fraction` and `equilibrium_cd2_plus_fraction`
count molecules per carbon nucleus. They are zero without carbon.
The new species share carbon with CH, CD, their ions and any CO and
formyl channels. The switch must match the checkpoint at restart.
Leave it off for older checkpoints.

The [ATcT 1.202](https://atct.anl.gov/Thermochemical%20Data/version%201.202/)
0 K atomization energies are 752.385 kJ/mol for CH₂ to C + 2H and
[836.703 kJ/mol for CH₂⁺](https://atct.anl.gov/Thermochemical%20Data/version%201.202/species/?species_number=397)
to C⁺ + 2H. The ion retains the carbon charge and ionization energy.
The LTE model uses the triplet and first singlet of neutral methylene
([NIST](https://webbook.nist.gov/cgi/cbook.cgi?ID=C2465567&Mask=800),
[Furtenbacher et al., Table 2](https://www2.sci.u-szeged.hu/czako/papers/JMStr_780-781_283_CH2.pdf#page=3))
and the first two doublets of the ion
([Coudert et al., Table V](https://doi.org/10.1063/1.5062834)).
The excited ion uses the lower doublet's rotational and vibrational
constants and a common 2980.1 cm⁻¹ gap for all three isotopes.

Rotational factors use [neutral geometries](https://www.mdpi.com/1422-0067/6/1/157)
and the [cation geometry](https://okaionfactory.web.illinois.edu/publications/PDF/GottfriedThesis_Web.pdf#page=127).
Rotational symmetry numbers are 2, 1 and 2, respectively. They count
the mixed isotope arrangements once. Nuclear spin weights cancel.
The model estimates deuterated frequencies by changing the masses
with a diagonal force matrix in symmetry coordinates, retaining kinetic
coupling. Half the reduction in summed frequencies raises the binding
energy by 497.94 and 1006.22 cm⁻¹ for CHD and CD₂, and by 459.31 and
928.01 cm⁻¹ for their ions. The finite rotor and independent oscillator
model approximates large bending motion and omits explicit vibronic
coupling. These limitations matter especially for hot gas and the
nearly linear cation.

#### Planar Noh wall shock

Use `--run.problem=noh_wall` in one dimension or `--run.problem=noh_wall_3d`
in a cube. Both use a reflecting left wall and a supersonic right inlet.
The [exact jump conditions](benchmark/literature_hydro.md#planar-noh-wall-shock)
include the finite upstream pressure. Compare `e_wall` with `e_post` for
wall heating and `shock_x` with `shock_exact` for the shock position.

#### Noh implosion

`--run.problem=noh` follows [Liska and Wendroff §4.5](https://www.math.umd.edu/~tadmor/centpack/publications/files/Liska-Wendroff_1-2D_comparison_tests_SISC2003-6-centpack.pdf#page=13)
on a full square centered on (1/2, 1/2). The initial gas has density 1,
pressure 10⁻⁶ and inward radial speed 1. At every Runge–Kutta stage all four
faces receive the supersonic inflow with density `1 + t/r`, the initial
velocity and the initial pressure. In the cold limit the shock radius is
`t/3` and the stationary postshock gas has density 16 and pressure 16/3.
The shock reaches the nearest edge at t = 1.5, the latest allowed end time.

The near-zero upstream pressure makes the high Mach number flow sensitive
to momentum overshoots. Noh alone uses an extra [Zhang–Shu scaling
step](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf#page=12).
It bounds the thermal energy on matching Bernstein controls without
changing the conserved means. When the mean thermal residual is unresolved,
the cell uses its mean and the existing entropy tracer for pressure.

The driver checks integrated boundary fluxes from the start or restart time.
Since t = 0 the mass gain is `ΔM = 4 asinh(1) t + π t²` and the energy gain
is `ΔE = ΔM/2 + 10 p₀ asinh(1) t`.

#### Rayleigh–Taylor instability

`--run.problem=rayleigh_taylor` adapts [Springel §8.8, Eq. 125](https://arxiv.org/pdf/0901.4107#page=51)
to the unit square and γ = 5/3. Uniform external gravity `g_y = −0.5` acts
on gas of density 1 below y = 1/2 and 2 above. The hydrostatic pressure is
`p = 2.5 + ρ g_y (y − 1/2)`. The initial horizontal velocity vanishes and
`v_y = 0.0025 (1 − cos(2πx)) (1 − cos(2πy))` seeds one wavelength.
The x boundaries are periodic. The top and bottom are reflecting slip
walls. The limiter reflects each Legendre mode with the sign
`(−1)^k`, where `k` is the power normal to the wall. Normal momentum
gets a second sign reversal. The hydrostatic pressure gradient continues
through the wall so that a stationary linear pressure profile stays in balance.

Each stage adds `ρ g_y` to the vertical momentum derivative and `m_y g_y`
to the gas energy derivative for every mode. This prescribed field requires
no Poisson solve. The driver checks mass conservation and compares the
change in gas energy with the Runge–Kutta integral of gravitational work.

### Special relativistic hydrodynamics

Use `--run.mode=srhd` with `sod`, `sedov` (or `blast`), `kelvin_helmholtz`
or `gresho`. The same options work in a config file. Omitting the mode
or specifying `--run.mode=newtonian` selects the original Euler solver.
By default SRHD uses the same 64² periodic mesh, third-order modal DG
and SSP Runge–Kutta integration. It evolves an ideal gas in flat spacetime
with c = 1 and 1 < `--hydro.gamma` ≤ 2 (default 5/3). Gravity, radiation
exchange and the Newtonian dual-energy switches do not enter this mode.

```sh
./build/octoII --run.problem=sod --run.mode=srhd --output.enabled=false
./build/octoII --run.problem=sedov --run.mode=srhd --hydro.gamma=1.3333333333333333
./build/octoII --run.problem=kelvin_helmholtz --run.mode=srhd --output.interval=25
```

For rest density ρ, pressure p and velocity v, define W = (1 − |v|²)⁻¹ᐟ²
and h = 1 + γp/((γ − 1)ρ). The [state](include/srhd_state.hpp) stores
momentum S = ρhW²v, lab density D = ρW and reduced energy e = ρhW² − p − D.
The printed mass and energy are the integrals of D and e. Adding them
gives total energy including rest mass. The reduced form retains cold-gas
precision [as discussed by Tseng et al.](https://arxiv.org/abs/2012.11130).
For very cold, highly boosted flows, pressure can still fall below the
precision of the stored energy and momentum. This model has no auxiliary
entropy tracer or pressure floor. It requires strictly positive pressure
and rest density.

SRHD defaults to HLLC, which resolves the contact wave, including jumps
in density and tangential velocity. Set `--hydro.srhdSolver=hll` to use
the two-wave HLL flux. Both solvers recover p with
[Cai, Qiu and Wu's NR-II method, Algorithm 2.3](https://arxiv.org/pdf/2305.14805#page=16)
and use [Mignone and Bodo's multidimensional acoustic bounds, equations 21–24](https://arxiv.org/pdf/astro-ph/0506414#page=4).
Their relativistic HLLC construction matches pressure and normal velocity
across the contact. In an expansion the auxiliary pressure can be negative.
The solver checks the conserved state on the upwind side of the contact and
uses HLL at that face if the wave ordering or intermediate state is invalid.

After componentwise slope limiting, a common factor scales all nonconstant
modes toward the mean to enforce [Wu and Tang's admissibility condition](https://arxiv.org/abs/1504.07707)
on matching Bernstein controls. It requires D > 0 and
e + D > √(D² + |S|²). An inadmissible stage mean triggers a shorter timestep.

Sod and the shear layer keep their primitive data. The blast still adds one
unit of energy. The Newtonian Gresho velocity reaches c, so the SRHD vortex
uses a scaled **proper** velocity. For a = (γ − 1)/γ and Newtonian profiles
vₙ and pₙ, set Wv = √a vₙ and p + a = (5 + a) exp(pₙ − 5).
This preserves the central pressure and satisfies the
[relativistic radial balance](https://arxiv.org/pdf/1602.00633#page=31)
r dp/dr = ρh W² |v|² at ρ = 1.

### Ideal magnetohydrodynamics

Choose an MHD problem directly. Uniform examples use a fixed width and
order. Adaptive examples accept a base width and keep the problem order.
All three components of velocity and magnetic field evolve even on the
one-dimensional mesh.

```sh
./build/octoII --run.problem=brio_wu --output.interval=25
./build/octoII --run.problem=alfven_wave --output.enabled=false
./build/octoII --run.problem=orszag_tang --checkpoint.interval=50
./build/octoII --run.problem=orszag_tang --checkpoint.restart=orszag_tang.50.chk.h5
```

The periodic Alfvén wave and Orszag–Tang vortex support patch AMR. For
the 2D cases, select a positive level limit or the octree layout. The
3D wave always uses the patch solver. Refined levels take `amr.ratio` fine steps
per parent step by default. Use `--amr.subcycle=false` for a common step.
For CT and GLM on stationary patches, select [MHD ADER](benchmark/amr_mhd_ader.md)
with `--hydro.integrator=ader`. Both stepping modes are supported. The
one-dimensional shock tubes and the uniform MHD solver retain Runge–Kutta.

```sh
./build/octoII --run.problem=alfven_wave --grid.cellsPerAxis=16 \
  --amr.levels=1 --amr.regridInterval=4 --output.enabled=false
./build/octoII --run.problem=alfven_wave_3d --grid.cellsPerAxis=8 \
  --amr.levels=1 --amr.subcycle=true --run.finalTime=0.02 --output.enabled=false
```

The wave has constant density and energy. To exercise moving interfaces
the driver tags the intersection of one traveling crest with the x-axis
when the threshold is at most its amplitude (0.1). Set
`--amr.regridInterval=0` to freeze the initial layout. The vortex uses
density and energy jumps. A small base or a broad set of tags can refine
the entire domain. Check `coarse_fine_faces` for the number of active
subfaces at the end.

MHD defaults to [HLLD](https://doi.org/10.1016/j.jcp.2005.02.017), which
resolves the contact and both Alfvén waves. Set `--hydro.mhdSolver=hll`
for the two-wave HLL flux, or `--hydro.mhdSolver=hlld` to select HLLD
explicitly. HLLD falls back to HLL at individual face points if the
wave ordering or intermediate states are inadmissible.

For finite conductivity, see [resistive MHD](docs/resistive_mhd.md).
Set `--hydro.magneticDiffusivity` in code length squared per time.
Zero retains ideal MHD.

Both solvers default to [constrained transport](include/constrained_transport.hpp)
(`--hydro.mhdCleaning=ct`). The DG magnetic field has a shared normal
polynomial on every face. A discrete curl preserves zero divergence
inside each cell through every Runge–Kutta stage. Use
`--hydro.mhdCleaning=glm` to propagate and damp divergence errors instead.

The [ideal-gas state](include/mhd_state.hpp) uses μ₀ = 1 and
`hydro.gamma` > 1, defaulting to 2 for Brio–Wu and 5/3 otherwise.
Brio–Wu uses constant extrapolation at both ends. The wave and vortex
are periodic. The [driver](src/mhd_run.cpp) reports minima over cell
means. Uniform runs include the centered divergence of the cell averages.
That difference can be nonzero even with CT. `divB_modal_max` measures
the largest absolute divergence coefficient of the actual polynomial.
Patch runs also report `Bn_jump_max`, the maximum mismatch in the
normal field across all faces, including coarse–fine interfaces.
The Alfvén driver reports volume-weighted absolute errors against exact
cell means in density and in one transverse momentum and field pair
($(m_z,B_z)$ in 2D).

Snapshots and checkpoints store `mx`, `my`, `mz`, `rho`, `E`, `Bx`, `By`,
`Bz` and the cleaning scalar `psi` (zero with CT). Uniform CT checkpoints also
store the full magnetic moments in `ct_magnetic`. Patch CT checkpoints
store `ct_potential` and `ct_background` with the hierarchy. Repeat
the same grid and AMR options on restart. Silo files contain
their projection onto the fluid modes. Use the same problem,
gamma and divergence treatment on restart. Select `--hydro.mhdCleaning=glm`
to read older GLM checkpoints. Both solvers read the same checkpoints. Repeat
`--hydro.mhdSolver=hll` to continue with HLL after a restart.
See the [MHD equations and validation](benchmark/mhd.md)
for fluxes, the CFL bound, diagnostic definitions and reference runs.

### Radiation profiles

For [implicit gray or multigroup flux-limited diffusion](docs/FLD.md) on a
periodic 3D cube, run `./build/octoII --run.problem=radiation_fld`.
Use `--radiation.groupEdges=2,5` for three bands. Add `--amr.levels=1`
to refine and `--amr.distributed=true` on multiple HPX localities.
Adaptive CPU multigroup FLD accepts `--run.mode=periodic` (default) or
`--run.mode=reflecting` for zero normal flux. See [FLD restart and mesh
options](docs/FLD.md#adaptive-meshes-and-multiple-hpx-localities).
For periodic runs in CUDA builds, set `OCTOII_CUDA=1` on each locality
for GPU transport and material coupling on uniform or adaptive meshes.

For the [OctoTiger benchmarks](benchmark/radiation_campaign.md), append
`_m1`, `_m2` or `_m3` to the problem name, for example
`--run.problem=ensman_heating_m3` or `--run.problem=subcritical_shock_m1`.
An unsuffixed benchmark name selects M1.

```sh
./build/octoII --run.problem=radiation_m1
./build/octoII --run.problem=radiation_m2 --radiation.clightRsla=4
./build/octoII --run.problem=gaussian_pulse_m2 --grid.order=4
./build/octoII --run.problem=gaussian_pulse_m3 --grid.order=4
./build/octoII --run.problem=radiation_m3 --radiation.clightRsla=4
./build/octoII --run.problem=gaussian_pulse_m4 --grid.order=4
./build/octoII --run.problem=radiation_m4 --radiation.clightRsla=4
```

The `radiation_m1` through `radiation_m4` cases perform periodic radiation
transport and local implicit exchange with moving material. The gray M1 case
uses backward Euler.
M2 through M4 use the same DG and IMEX orders as the scattering pulse, with
backward Euler at order 1. All four hold density fixed and omit hydrodynamic fluxes.
A 25% cosine perturbation in radiation energy
relaxes against gas initially moving at 0.01 c, with absorption 10 and
extinction 40 per unit length. These runs check total energy and longitudinal
momentum. Use `mms_coupled` for the Euler plus M1 convergence problem.

Set `--radiation.clightRsla=R` to use a reduced speed of light
𝑐̂ = c/R. The default R = 1 uses physical c. R must be finite and at least 1.
Following [He, Wibking & Krumholz, equation 26](https://arxiv.org/pdf/2404.08247#page=5),
divide radiation transport and radiation source rates by R. Leave gas rates,
opacities, optical depths and the physical ratios **β** = **v**/c and
**H** = **F**/c unchanged. In a closed system the conserved combinations are
`Eg + R E` and `ρv + R H/c`. In a moving medium the reduced diffusion time
scale grows by R. Compare against full c when the diffusion and advection
times compete. The standalone convergence and diffusion benchmarks use full c.

#### Frequency groups

Use `radiation_m1`, `radiation_m2` or `radiation_m3` with the same group
options. Grouped `radiation_m4` supports full relativistic exchange with
or without pair reactions. For example, this run has three bands, from zero to 2, 2 to 5,
and 5 to infinity in units of `hν/(k_B T_ref)`.

```sh
./build/octoII --run.problem=radiation_m3 --grid.order=3 \
  --radiation.groupEdges=2,5 --radiation.absorption=1,10,40 \
  --radiation.scattering=30,3,0 --radiation.clightRsla=3
```

- `radiation.groupEdges` lists strictly increasing, positive internal edges.
  The code converts them once using the initial gas temperature
  `T_ref`, by default `(10⁻⁴/a_R)^(1/4)` without Comptonization.
  The frequencies stay fixed as the gas evolves.
  Each band starts with its Planck fraction of the same cosine profile.
- `radiation.absorption` and `radiation.scattering` are nonnegative inverse
  code lengths. Supply a single value for all groups or one value per group
  in order of increasing frequency. Defaults are 10 and 30, respectively.
  The extinction of group g is `χ_g = κ_g + σ_g`.
- With group edges, `radiation.redistribution=doppler` (default) transfers
  scattered radiation between bands. Use `radiation.redistribution=none`
  to suppress the separate low-speed shift. In full mode the Lorentz
  transformation always includes the bulk shift. Explicitly setting
  this option requires `radiation.groupEdges`.
- Any group option selects the grouped solver. To run its one-band limit,
  supply just `--radiation.absorption=10`. Omitting all three options keeps
  the original gray solver and CSV format. Other problem drivers reject
  these options. The same keys work in the INI file.
- All four grouped models accept `grid.order` from 1 through 4. The CSV
  retains summed moments and the single gas state, then appends `E_g0`,
  `F_g0`, `Pxx_g0` (also `Qxxx_g0` for M3 and M4 and `Rxxxx_g0` for M4),
  and so on. As in the gray
  driver, F denotes the longitudinal flux divided by c. For M1 the total
  pressure is the sum of the individual closures.

[MultigroupDG](include/multigroup_dg.hpp) transports and limits each band
separately with its own optical depth and the existing angular closure.
This extends the groupwise M1 treatment of
[Vaytet et al.](https://arxiv.org/abs/1101.4955) to the existing M2 and M3
gray angular laws within each band. All grids share the CFL limit, IMEX
stages and step acceptance. At order one, transport precedes backward Euler.

At each node [MultigroupExchange](include/multigroup.hpp) solves for one
material velocity and temperature. Its API takes upper edges in `hν/k_B`
with the last equal to positive infinity. All ranks have the same first
four entries `(E, Hx, Hy, Hz)`. In a closed system the conserved totals are
`Eg + R Σ E_g` and `ρv + (R/c) Σ H_g` for Newtonian gas. Full mode uses
relativistic material momentum and energy below. The implicit solve eliminates gas
momentum by conservation. Each angular iteration fixes the directional
and spectral shapes and solves for all group energies. The system is
tridiagonal for coherent and Kompaneets scattering and dense for the
relativistic model.
Without Comptonization, a transposed solve against the vector of ones gives the total energy
response to the thermal sources. This keeps the bracketed Newton iteration
for the shared temperature and the final solve linear in the number of
groups. With Comptonization off, isotropic radiation and gas at rest give

```text
x = hν/(k_B T)
B_g(T) = a_R T⁴ (15/π⁴) ∫[x_lo,x_hi] x³/(exp(x)−1) dx
k_g = (c/R) Δt κ_g
E_g' = (E_g + k_g B_g(T'))/(1 + k_g)
e' + R Σ E_g' = e + R Σ E_g
```

The [Planck integral](src/planck.cpp) uses direct quadrature for narrow
bands and exponential tails for wider intervals, following
[Lewis & McClarren, §§5.1 and 5.3](https://arxiv.org/abs/2503.08892).
For constant per-band absorption the moving thermal source includes
the first-order frequency-edge term from
[He, Wibking & Krumholz, equations 13–14](https://arxiv.org/pdf/2407.18304#page=4).
Writing `D_g = 4 B_g − T dB_g/dT`, the correction inside the H source
is `−κ_g D_g β/3`. The corresponding Q correction is
`−κ_g D_g (δij βk + δik βj + δjk βi)/15`. These terms sum to zero for
uniform absorption. The expansion assumes low velocities
and `|β| hν/(k_B T) ≪ 1` at significant edges. Very distant Wien-tail
bands can violate realizability outside that regime.

##### Doppler redistribution in scattering

Scattering is coherent and isotropic in the material frame. For an incoming
direction cosine `x` and outgoing cosine `t` along the velocity, the lab-frame
shift is `Δ ln ν = |β| (t − x)` to first order in speed. This follows from
[Hubeny & Burrows, equations 19 and 25](https://arxiv.org/pdf/astro-ph/0609049#page=5).
The [frequency flux](src/doppler.hpp) integrates the positive and negative
parts separately against the incident angular distribution and isotropic
outgoing directions. Each interior face subtracts and adds the **same**
signed transfer in all represented moments. The two outer fluxes vanish.
For matching spectral traces and constant scattering coefficient the
additional source per unit path length in each band is

```text
D_X = [ν σ X_ν]upper − [ν σ X_ν]lower
ΔS_E = β · D_H                     ΔS_H = −β D_E / 3
ΔS_P = I (β · D_H) / 3             ΔS_Q,ijk = −(δij βk + δik βj + δjk βi) D_E / 15
```

Each side uses its donor's scattering coefficient and a Planck spectrum
at the local temperature normalized to that band's actual energy. The
angular shape is constant within a band. Missing projected angular moments
use realizability bounds following [Schneider, section 4](https://arxiv.org/abs/1511.02714).
The flux vanishes for stationary material. A transparent band can receive
radiation scattered across an edge by its neighbor.

This approximation resolves one neighboring band per scattering. Use
`2 |β| ≪ Δ ln ν` for resolved finite bands. When a shift spans a narrow
band, the solver caps outgoing transfers by the available angular scattering
gain. This preserves stability but cannot resolve a jump across several
edges in a single interaction.

##### Thermal Comptonization

Enable thermal scattering in any of the three grouped exchange problems.
For example, this five-band run includes Doppler redistribution and no
absorption.

```sh
./build/octoII --run.problem=radiation_m3 --grid.order=3 \
  --radiation.groupEdges=1,2,4,8 --radiation.compton=true \
  --radiation.gasTemperature=1e7 --radiation.absorption=0 --radiation.scattering=100
```

- `radiation.compton` defaults to false. Enabling it requires at least two
  bands and a common positive Thomson scattering coefficient per code length.
  The angular operator counts this scattering once. Absorption may vary by band.
  Outside full mode, `radiation.redistribution=none` disables the bulk Doppler term.
- `radiation.gasTemperature` sets the initial material and electron
  temperature in kelvin. The default is 10⁷ K for `true` or `kompaneets`
  and 10⁹ K for `relativistic` or `full`.
  Supplying a temperature or enabling Comptonization sets the slab background
  to `a_R T_ref⁴` and scales density, momentum and heat by the same factor
  relative to the original slab. For an elastic control use the same
  explicit temperature and `radiation.compton=false`.

With `true` or `kompaneets`, the [frequency operator](src/kompaneets.hpp)
uses the isotropic Kompaneets equation with thermal diffusion, recoil and
stimulated scattering, following
[Jiang (2022), §§2.4 and 3.3](https://arxiv.org/abs/2209.06240).
Here each band has a fixed representative photon energy `k_B s_g` at its
midpoint. For the last midpoint only, extend the previous width into the
open tail. The Planck integral still extends to infinity. With
`T_* = m_e c²/k_B` and `s_f = hν_f/k_B` at the face between L and R, the
exponentially fitted photon flux toward higher frequency in units of
`k_B` per unit path is

```text
n_g = (E_g / B_g(T)) / expm1(s_g / T)
A   = 1 / expm1((s_R − s_L) / T)
J_f = (15 a_R / π⁴) σ s_f⁴ / T_* [A n_L − (1 + A + n_L) n_R]
dE_g/dt = (c/R) s_g (J_low − J_high)   (thermal term at rest)
```

Both outer fluxes vanish. This term conserves the discrete photon number
`Σ E_g/(k_B s_g)`. Gas receives the opposite RSLA-weighted energy change.
At rest the thermal flux vanishes for every discrete Bose–Einstein
distribution `n_g = 1/(λ exp(s_g/T) − 1)`, including the band-integrated
Planck spectrum at λ = 1. Photon conservation here applies to the thermal
term alone. Absorption and the separate lab-frame Doppler discretization
can change that sum.

The same implicit stage solves for thermal and Doppler transfer, absorption
and material motion. A bracketed secant iteration recomputes the tridiagonal
solve at each trial temperature. The angular iteration updates the stimulated
factor. Storage and work per iteration are linear in the band count. The
thermal source uses the moving isotropic emission moments in M1, M2 and M3.
It approximates the spectrum by the lab-frame group energies and omits
mixed velocity and temperature corrections to the frequency kernel.

For Kompaneets diffusion use `T, s_g ≪ T_*` (about 5.93 × 10⁹ K). The
solver rejects temperatures and representative energies at or above this
scale. This approximation
does not resolve relativistic scattering, anisotropic thermal redistribution
or a condensate at zero frequency. Refine the spectrum around occupied
bands and put the last edge beyond the significant tail. Very wide groups
can underestimate recoil even when photon conservation is exact.

##### Relativistic thermal Comptonization

Use `--radiation.compton=relativistic` for scattering by thermal relativistic
electrons in `radiation_m1`, `radiation_m2` and `radiation_m3`. This example
includes electrons and photons above the electron rest energy.

```sh
./build/octoII --run.problem=radiation_m2 --grid.order=3 \
  --radiation.groupEdges=0.5,1,2,4,8 --radiation.compton=relativistic \
  --radiation.gasTemperature=1e10 --radiation.absorption=0 --radiation.scattering=30
```

The [redistribution kernel](src/klein_nishina.hpp) follows the isotropic
collision equation and thermal detailed balance of
[Sarkar, Chluba & Lee (2019), §2](https://arxiv.org/abs/1905.00868).
It computes transitions from each incident midpoint to **all** outgoing
bins. The input coefficient `radiation.scattering` is the Thomson opacity.
In each electron rest frame the outgoing energy ratio is
`r = 1/(1 + x(1 − z))`, where `x` is incident photon energy in units of
`m_e c²` and `z` is the scattering cosine. The kernel integrates the
Klein–Nishina differential cross section
`(3/8) r² (r + 1/r − 1 + z²) dz` in Thomson units. It transforms the
outgoing energy back and integrates the azimuthal fraction in each band
analytically. Electron directions include the relative flux factor
`1 − β_e μ`.

The quadrature uses 12 Gauss–Legendre points each in incident cosine
and `−log r`. For a Maxwell–Jüttner electron gas it uses two 12-point
panels in `sqrt((γ_e − 1) T_* / T)` over [0,2.5] and [2.5,7].
Each worker caches two matrices bracketing the current temperature at
1/64 octave spacing. After linear interpolation in log temperature, the
code projects each rate pair onto `W_i P_ij = W_j P_ji`, where
`W_i = B_i(T) (1 − exp(−s_i/T)) / s_i`. A common factor on each pair
limits departures to the available scattering rate. Remaining same-bin
events contribute to angular attenuation and are the only events eligible
for the separate low-velocity bulk Doppler shift. The DG face solver uses
one optical depth per band, computed from the spontaneous cross section at
the grid mean gas temperature. The collision terms use local temperatures.

For `N_i = E_i / s_i` at rest and the occupations defined above, the net photon
transfer from i to j per unit path is
`N_i P_ij (1 + n_j) − N_j P_ji (1 + n_i)`. Thus the spectral source
preserves discrete photon number and Bose–Einstein equilibrium. The gas
takes the opposite weighted energy change. Following the matrix approach
of [Acharya et al. (2021), §4.2](https://arxiv.org/pdf/2105.04496#page=7),
a dense implicit solve replaces the tridiagonal diffusion step. G groups
require O(G²) storage per worker and O(G³) work per temperature trial.
Only the two relativistic modes allocate dense scattering matrices.

For moving material the kernel uses the same angular contraction `J_i`
as the isotropic scattering gain in place of `E_i`. The frequency grid
stays fixed in the lab frame. This neglects mixed bulk and thermal
frequency transformations.

The relativistic treatment covers photon recoil and thermal electron
motion. It retains the existing isotropic angular gain, low bulk velocity
expansion, ideal-gas heat relation and common electron/material temperature.
It omits anisotropic Klein–Nishina angular redistribution, polarization,
pair processes and nonthermal electrons. Resolve the redistribution width
and both spectral tails with frequency groups. Narrow scattering kernels
can stay inside a coarse bin. Kompaneets diffusion is useful for small
shifts in its range of validity.

The [source tests](tests/test_multigroup.cpp) check two analytic limits.
For cold electrons and incident `hν = m_e c²`, the total cross section in
Thomson units is `5/3 − (9/8) ln 3` and the fractional energy loss per
Thomson depth is `97/54 − (3/2) ln 3`. For a dilute soft line incident on
thermal electrons, the fractional energy gain per Thomson depth approaches
`4 θ K₃(1/θ) / K₂(1/θ)` with `θ = T/T_*` and modified Bessel functions K.

##### Fully relativistic, angle-dependent Comptonization

Select `radiation.compton=full` in any grouped M1 through M4 exchange
problem. For example, this runs a slab moving at 0.85c along the x axis.

```sh
./build/octoII --run.problem=radiation_m3 --grid.order=3 \
  --radiation.groupEdges=0.5,1,2,4,8 --radiation.compton=full \
  --radiation.gasTemperature=1e10 --radiation.gasBeta=0.85 \
  --radiation.absorption=0 --radiation.scattering=30 --run.finalTime=0.001
```

- `radiation.gasBeta` is the signed initial slab velocity in units of c.
  It defaults to 0.01 and requires `full` and `|β| < 1`. The local solver
  also accepts three-component momenta and general angular moments.
- Both Doppler shifts and aberration are intrinsic to this mode. The
  separate low-speed `radiation.redistribution` term is unused. The input
  Thomson coefficient is per unit **proper** length. Absorption samples
  the comoving opacity at the Doppler-shifted group representative.
- For `radiation::Compton::full`, pass the fixed lab mass density
  `D = W ρ₀` as `rho`, with `W = 1/sqrt(1−β²)`. Gas and CSV values use
  [SRHD](include/srhd_state.hpp) momentum `S = ρ₀ h W² v` and energy
  `τ = ρ₀ h W² c² − p − D c²`. Here `h = 1 + γ p/[(γ−1)ρ₀ c²]` and
  `1 < γ ≤ 2`. Electron temperature follows the proper pressure and density.
  The material is evolved locally during exchange, with no gas advection
  in these periodic radiation drivers. The conserved totals are
  `τ + R Σ E_g` and `S + (R/c) Σ H_g`.

The [angular reconstruction](src/angular_compton.hpp) fits the positive
gray intensity law of [Monreal & Frank](https://arxiv.org/abs/0812.3063)
to all retained moments on the collision quadrature. The
[frame transformations](src/compton_quadrature.hpp) use
[Jiang (2022), §2.1](https://arxiv.org/abs/2209.06240). For each direction
`n`, define `D_n = W(1 − β·n)`. The fluid sees photon energy `D_n s_g`,
solid angle `dΩ/D_n²` and integrated intensity `D_n⁴ I_g` on the shifted
edges. Lab and aberrated fluid quadratures share the integral with
[balance weights](https://graphics.stanford.edu/courses/cs348b-03/papers/veach-chapter9.pdf).
Each sphere uses eight Gauss–Lobatto cosines with azimuthal averaging
in an axial slab. The [3D Lebedev rules](https://people.math.sc.edu/Burkardt/f77_src/sphere_lebedev_rule/sphere_lebedev_rule.html)
use 26 points of degree seven through M3 and 38 points of degree nine for M4.

For the angle-dependent thermal redistribution problem discussed by
[Madej et al. (2017), §2](https://arxiv.org/abs/1602.05088), the code
integrates the unpolarized Klein–Nishina law over Maxwell–Jüttner electrons.
For incoming and outgoing fluid directions a and b, let `q = 1 − a·b`,
`d_i = γ_e − p_e·i` with electron momentum in units of `m_e c`, and
`x = D_a s_g / T_*`. In the electron rest frame,

```text
cos ψ = 1 − q/(d_a d_b)
r = d_b/(d_b + x q)
(dσ/dΩ*) / (σ_T/4π) = (3/4) r² (r + 1/r − sin² ψ)
s_out = D_a s_g d_a / [D_b (d_b + x q)]
```

The relative flux includes `D_a d_a/γ_e`. Changing electron polar cosine
about b to its rest-frame photon cosine absorbs the factor `1/d_b²`.
Linear deposition between fixed lab representatives conserves photon
count and interpolates scattered energy. The outer representatives collect
the two tails. The code enforces detailed balance and includes stimulated
scattering for every directional pair, including pairs in the same group.
It projects the gain onto all retained angular moments before solving the
implicit stage. At fixed angular shapes a dense G-by-G solve updates
`E_g/s_g`. Gas recovery and angular reconstruction iterate together.
With scattering alone, `Σ E_g/s_g` is conserved. The rest-frame equilibrium
checks cover Planck and Bose–Einstein spectra. A boosted band-integrated
Planck function need not lie exactly in the finite angular closure.

The [source checks](tests/test_multigroup.cpp) exercise all three ranks.
In the Thomson limit the gain retains one tenth of the incident traceless
quadrupole and none of the odd moments. At incident energy `m_e c²`,
cold-electron momentum loss along the incident ray is twice the fractional
energy loss in Thomson units. For a dilute soft line isotropic in the lab,
the expected fractional gain per unit proper-density Thomson depth is
`(4/3) W³ β²`, with the longitudinal momentum source related by
`dE = β dH_x`. The additional W relative to the
[power per electron](https://pages.astro.umd.edu/~mcmiller/teaching/astr601f02/lecture14.pdf)
comes from the lab electron density.

For up to 16 groups the slab caches four spontaneous kernels on a grid in
rapidity and log₂ temperature with spacing 1/64. Larger spectra and 3D
stream one ray pair at a time. The worker scratch scales as O(G²), and
the dense elimination costs O(G³). DG face diffusion still uses a single
representative cross section per group at the mean proper temperature.
Resolve both spectral tails and any angular peaks. The quadrature and
finite moment order limit accuracy for narrow beams and strong boosts.
A moment set outside the resolved positive angular cone raises an error.
The model assumes unpolarized radiation, a single gas/electron temperature,
and a thermal scattering bath. Pair reactions can also track nonthermal leptons.

Run `python3 benchmark/multigroup.py ./build/octoII` for the
[profile checks](benchmark/multigroup.py). These compare single-band and
gray solutions, evaluate the M1 backward Euler residual, and check CSV
sums, conservation, independent-band transport and the sign of the
Doppler shift against a scattering-only control. They also compare thermal
and elastic spectra at fixed initial temperature for all three closures.
A boosted slab at 0.8c checks the photon sum against transparent transport
and the total four-momentum against the initial SRHD values.

#### Electron–positron production and annihilation

Set `radiation.pairs=true` in any grouped M1 through M4 exchange run.
This activates `radiation.compton=full` unless explicitly set. Other
Compton selectors are incompatible. The initial abundance
`radiation.pairFraction` defaults to zero. For example, the following
boosted M4 slab starts with one positron per 500 net electrons.

```sh
./build/octoII --run.problem=radiation_m4 --grid.order=2 \
  --radiation.groupEdges=0.5,1,2,4,8 --radiation.pairs=true \
  --radiation.pairFraction=0.002 --radiation.gasTemperature=5e9 \
  --radiation.gasBeta=0.6 --radiation.absorption=0 --radiation.scattering=30 \
  --radiation.clightRsla=2 --run.finalTime=0.0005
```

The CSV field `pair_fraction` is the cell average of
`z = n₊/(n₋ − n₊)`. Charge neutrality fixes one net electron per singly
charged background ion. As elsewhere in the slab, μ specifies the initial
pair-free gas particle mass in atomic mass units. The proper net electron
density is `n₀ = D/(2 μ mᵤ W)`. Thus `n₊ = z n₀` and `n₋ = (1+z) n₀`.
All three reactions use the same scattering scale `χ = σ_T n₀`, the
input Thomson opacity per proper length. Compton scattering sees
`χ (1+2z)`. The slab lets χ set the optical length independently of D.

By default the [pair kernel](src/photon_pairs.hpp) treats two-photon reactions.

- **Creation** uses the unpolarized Breit–Wheeler cross section at the
  lab representatives `ε = hν/(mₑ c²)`. A photon moving along **a** sees
  a partner along **b** with relative flux factor `q = 1 − a·b`. The
  threshold is `s = ε₁ ε₂ q/2 > 1`. In a slab the code integrates the
  allowed relative azimuth, including collisions within a single ring and
  group. See [Poutanen & Svensson (1996), Appendix A.5](https://arxiv.org/abs/astro-ph/9605073).
- **Annihilation** uses the inverse cross section in the thermal line
  integral of [Svensson, Larsson & Poutanen (1996), Eq. 1](https://arxiv.org/abs/astro-ph/9607069).
  With fluid photon energy x and `θ = k_B T/(mₑ c²)`, the substitutions
  `s = 1 + x θ u²` and `t = (x−1)/√(x θ)` resolve the threshold and
  the cold 511 keV line without exponentially small normalizations.
  Emission is isotropic in the fluid frame. The solver boosts each ray
  and integrates its photon count with linear weights between lab
  representatives. The cold event rate tends to `(3/8) σ_T c n₊ n₋`.

For direct use, pass a pointer to z after the slab argument to
`MultigroupExchange::solve` or `stageRate`. The former returns the updated
abundance, the latter its stage derivative. A null pointer disables pairs.
Let `b = mₑ/(2 μ mᵤ)`. At fixed collision partners, one additional unknown
`2 b z` couples to all photon counts in the implicit solve. Gas momentum
and energy absorb the opposite radiation four-momentum. The conserved
gas energy still subtracts only `D c²`, so it includes pair rest energy.
[SRHD recovery](include/compton_gas.hpp) uses total lab rest density
`D (1+2 b z)` and a common ideal-gas pressure for `2 n₀ (1+z)` particles.
The DG scheme carries z through the same implicit stages and step retries.
With true absorption off, the following additional sum is conserved locally
by exchange and globally by periodic transport.

```text
2 b z + R Σ_g E_g / (D c² ε_g)
```

The default pair model assumes a single temperature, constant γ and
instantaneous thermalization. The inverse line assumes nondegenerate leptons and
spontaneous emission. It omits induced annihilation, pair production on ions
or leptons, and by default three-photon channels. The continuum line and discrete
absorption kernel do not impose exact finite-grid thermal equilibrium.
Resolve the threshold and the Doppler-broadened line. The two outer
representatives collect out-of-range photons, which can bias heat exchange
even when discrete counts and energy are conserved. An entirely
subthreshold spectrum cannot create pairs.

[Source tests](tests/test_pairs.cpp) cover the beam threshold, absolute
rates, cold line, boosts, four-momentum, counts, invalid material states
and all retained angular components. The [profile script](benchmark/multigroup.py)
checks a pair-free start and a seeded plasma against transparent transport
for every rank.

##### Nonthermal pair spectra

Supply `radiation.pairGammas` to evolve a spectrum in the fluid frame.
Both this option and `radiation.threePhoton=true` enable pairs and full
Comptonization. Either option works separately. This example uses both,
starting with all excess electrons and positrons at Lorentz factor 2.

```sh
./build/octoII --run.problem=radiation_m4 --grid.order=1 \
  --radiation.groupEdges=0.5,1.5,3 --radiation.gasTemperature=5e9 \
  --radiation.pairGammas=1,1.5,2,4,8 --radiation.pairFraction=0.02 \
  --radiation.pairWeights=0,0,1,0,0 --radiation.threePhoton=true \
  --radiation.threePhotonCutoff=0.01 --radiation.gasBeta=0.3 \
  --radiation.absorption=0 --radiation.clightRsla=2 --run.finalTime=0.0001
```

The strictly increasing Lorentz factors start at 1 and contain at least two
nodes. Initial relative weights are normalized to `pairFraction`. Omitting
the weights puts the seed in the first bin. With zero seed the radiation
can populate any kinematically accessible bin. CSV columns `pair_z0`,
`pair_z1`, … sum to `pair_fraction`. In C++, pass a `radiation::PairModel`
as the fourth exchange constructor argument and a writable span of bin
abundances as the final argument to `solve` or `stageRate`.

The [two-body kernel](src/kinetic_angles.hpp) uses the unpolarized invariant
matrix element in [Vurm & Poutanen (2009), §2.5](https://arxiv.org/pdf/0807.2540#page=6).
For each collision of photon rays, transform their energies to the fluid
frame, integrate the outgoing center-of-momentum (COM) polar angle and
azimuth, then split the lepton energies between adjacent nodes. The inverse
reaction samples both the Maxwell–Jüttner background and all populated
excess-electron bins. For lepton Lorentz factors a and b and relative
angle ψ, `s = (1 + ab − p_a p_b cos ψ)/2` in electron units. The
two-photon annihilation cross section times Møller speed in Thomson units
is `s σ_BW/(σ_T ab √(1−1/s))`. An event removes one positron and produces
two photons with mean fluid energy `(a+b)/2` before projection.

This model isotropizes the created leptons and evolves a common energy
distribution for positrons and excess electrons. When a positron annihilates
on a background electron, an excess electron replenishes the thermal bath.
The background receives the energy difference. The pressure and energy
carried by the kinetic population, per unit proper background rest energy,
are `2 b Σ z_i (γ_i − 1/γ_i)/3` and `2 b Σ z_i γ_i`, respectively, with b
the electron mass fraction defined above. The solver subtracts the kinetic
pressure before inferring the gas temperature. By default only the thermal
bath scatters photons. Kinetic Compton scattering is available below.
There is no separate lepton transport or Coulomb energy diffusion.
Resolve the upper end of the lepton grid. Excess energy
above the last node enters the thermal balance.

##### Resolved three-photon annihilation

`radiation.threePhoton=true` adds direct free-pair annihilation into three
photons to either pair model. The cutoff is the smallest permitted photon
energy divided by the energy of **one** incident lepton in the pair COM.
It defaults to 0.01 and must lie in `[1e-6, 2/3)`. At finite relative speed
the resolved rate depends logarithmically on the soft cutoff
([Lee 2020, Eqs. 1 and 8](https://arxiv.org/abs/2006.11082)). At threshold
as the cutoff tends to zero, the three- to two-photon event ratio tends
to `4 α (π²−9)/(3π)`.

The [three-body kernel](src/three_photon.hpp) crosses the double-Compton
matrix element of [Ravenni & Chluba, Appendix A](https://arxiv.org/pdf/2005.06941#page=29)
as in [Prakapenia et al., Eqs. 8–9](https://arxiv.org/pdf/2010.14348#page=3).
It integrates ordered photon triples and averages over the incident axis.
The per-solver cache stores the resulting COM spectrum at 32 fractional
energies and eight samples per octave in s. For the boost to the fluid
frame it uses an isotropic COM marginal, neglecting correlations of
emission angle with the pair boost. The fluid-to-lab projection uses
the full bulk velocity and retains moments through the selected rank.
Virtual radiative corrections to two-photon annihilation are omitted.

The implicit count solve adds one row per lepton bin. For three-photon
events it includes the extra photon in the outer nonlinear iteration.
With true absorption off, the count sum above now increases by one
photon per such event. Gas plus radiation four-momentum remains conserved.

##### Positronium, inverse absorption and kinetic Compton scattering

These channels are opt-in. For example, enable the original three
in a boosted slab with free leptons at Lorentz factor 1.25 and both spin
populations initially present. The same settings work with `radiation_m1`,
`radiation_m2` and `radiation_m3`.

```sh
./build/octoII --run.problem=radiation_m4 --grid.order=1 \
  --radiation.groupEdges=0.5,1.5 --radiation.gasTemperature=5e9 \
  --radiation.pairGammas=1,1.25,2.5 --radiation.pairWeights=0,1,0 \
  --radiation.pairFraction=.02 --radiation.nonthermalCompton=true \
  --radiation.positronium=true --radiation.paraFraction=.002 \
  --radiation.orthoFraction=.003 --radiation.inverseThreePhoton=true \
  --radiation.absorption=0 --radiation.gasBeta=-.35 \
  --radiation.clightRsla=2 --run.finalTime=.0001
```

This small grid exercises the coupling. To measure a spectrum, resolve
the capture photons near 6.8 eV, the annihilation feature near 511 keV,
the three-photon continuum and the upscattered tail. Projecting photons
outside the representative range to an endpoint transfers the energy
mismatch to the thermal gas.

**Bound pairs.** `radiation.positronium=true` enables pairs and tracks the
singlet (para) and triplet (ortho) ground states separately. Their
initial abundances per net electron default to zero. The columns
`ps_para` and `ps_ortho` are additional to the free positron abundance
`pair_fraction`. In C++ set `PairModel::positronium` and append the para,
then ortho, populations to the free abundance span passed to `solve`
or `stageRate`. For a thermal model with only ground states the span has three entries.

The [capture kernel](src/positronium.hpp) follows the reduced-mass
prescription for free positrons and electrons in
[Gould (1989)](https://ntrs.nasa.gov/citations/19890064603).
For unpolarized incident particles the singlet and triplet probabilities
are 1/4 and 3/4 in the dipole limit. By default we use the ground-state Coulomb dipole rate
([von Harling & Petraki, Eqs. 2.4–2.5](https://arxiv.org/pdf/1407.7874#page=4))
for relative COM momenta up to `q = 0.1 mₑ c`. The default model omits capture
above that nonrelativistic range, charge exchange with neutral atoms and
screening. Two kinetic particles
assigned exactly to rest use the thermal velocity dispersion to regularize
the divergent zero-speed capture rate.

Each capture emits one photon with two-body recoil and Doppler broadening.
The atom joins the fluid at rest in its local frame and transfers its
remaining kinetic energy to the gas. Its default ground-state mass is `(2 − α²/4) mₑ`.
The [vacuum lifetimes](https://arxiv.org/pdf/1503.05755#page=2) of 125 ps
and 142.05 ns run in proper time even with zero scattering opacity. The
singlet emits two line photons. The triplet emits three photons with the
Ore–Powell spectrum, independently of the free-pair soft cutoff.

**Excited states and photoionization.** The following switches imply
`radiation.positronium=true`. They can be used separately or together.

* `--radiation.excitedPositronium=true` adds four populations, in order
  `ps_2s_para`, `ps_2s_ortho`, `ps_2p_para`, `ps_2p_ortho`. Set their
  initial counts per net electron with
  `--radiation.excitedFractions=1e-7,1e-7,1e-7,1e-7` (defaults to zero).
  In C++ enable `PairModel::excitedPositronium` with `positronium` and
  append the four abundances in that order. The 2S and 2P levels bind
  at about 1.70 eV and contribute their actual masses to the gas.
  Dipole capture populates each orbital with a 1:3 spin ratio.
  The default 2S annihilation lifetimes are eight times the 1S lifetimes.
  Each 2P atom cascades to the same-spin 1S state in 3.19 ns on average
  and emits one photon near 5.10 eV, including recoil.
  See [Cassidy, Table 2](https://link.springer.com/content/pdf/10.1140/epjd/e2018-80721-y.pdf#page=7).
  The model neglects weak 2P annihilation and 2S fluorescence, fine
  structure, shells above n=3, resonant pumping and collisional mixing.
* `--radiation.higherPositronium=true` includes n=2 and adds the n=3
  manifold, bound by about 0.756 eV. Seed the six populations with
  `--radiation.thirdFractions=1e-7,1e-7,1e-7,1e-7,1e-7,1e-7` or leave
  them at zero. The CSV and C++ order is `ps_3s_para`, `ps_3s_ortho`,
  `ps_3p_para`, `ps_3p_ortho`, `ps_3d_para`, `ps_3d_ortho`. In C++
  set `higherPositronium`, `excitedPositronium` and `positronium`.
  The hydrogenic electric dipole cascades conserve spin. Both 3S and
  3D feed 2P. The 3P state decays to 1S or to 2S, with an 11.83%
  branch to 2S ([AEgIS](https://arxiv.org/pdf/1802.07012#page=3)).
  By default, 3S annihilation competes with the cascade at 1/27 of the
  corresponding ground-state rate. We neglect P and D annihilation.
* `--radiation.photoionization=true` (C++ `PairModel::photoionization`
  with `positronium`) ionizes any tracked level. One lab photon is lost
  from its incoming direction, and both free charges return to the bath
  or kinetic bins. The threshold in the atom frame is
  `(4 − M²)/(2M)` for atomic mass M in electron units. The photon
  energy is Doppler shifted for each ray. The DG face extinction uses
  mean level abundances at the group representatives. Resolve the enabled
  ionization edges with the frequency grid. The first two bands in
  `--radiation.gasTemperature=40000 --radiation.groupEdges=1.5` have
  representatives near 2.59 and 7.76 eV, respectively.

By default, capture and ionization use the Coulomb radial integrals in
[Biondini et al., Appendices A and B](https://arxiv.org/pdf/2304.00113#page=49)
with reduced mass mₑ/2. Capture sums over magnetic substates, while
ionization averages over them. The angular dependence uses the
[Cooper–Zare dipole asymmetry](https://zarelab.com/wp-content/uploads/2020/06/27.pdf).
Stimulated recombination is omitted.

**Relativistic continuum and bound-state projection.** Use `--radiation.relativisticPositronium=true`
for capture at all relative momenta. This implies bound pairs. Add
`--radiation.photoionization=true` for its inverse. In C++ set the matching
`PairModel` flags with `positronium`. The [spin-dependent kernel](src/ps_continuum.hpp)
uses the leading-order relativistic nS cross sections of
[Colpani Serri et al., Eqs. 7.7–7.8](https://arxiv.org/pdf/2510.26773#page=45).
The polar distribution resolves the spin-projected tree diagrams
([Martynenko & Saleev, Fig. 1](https://arxiv.org/pdf/hep-ph/9811511#page=2))
and is normalized to the integrated rate. The continuum leptons have
relativistic kinematics. The [bound-state projector](src/ps_projection.hpp)
uses the finite mass and the full relative momentum dependence of the spinors
and propagators.

The [radial solver](src/ps_radial.hpp) uses an equal-mass relativistic
vector Coulomb equation for 1S, 2S, 2P, 3S, 3P and 3D. Its bound and
scattering wavefunctions set the threshold rates and angular distributions.
The same masses enter recoil, energy recovery, ionization edges and
radiative cascades. Excited S lifetimes use relative contact probabilities.
Both spin channels use the central potential. Triplet tensor forces and
hyperfine splittings are omitted.

The [matching prescription](docs/positronium.md#matching-and-inverse-reaction)
combines the dipole and hard differential rates as the COM photon energy
rises from one to four times the binding momentum in electron units.
The hard contribution includes the leading Coulomb correction.
For 2P, 3P and 3D, independent spin-projected tree amplitudes determine
the integrated rates and photon directions. In the zero-binding limit,
the P rates agree with
[Maxia et al., Eqs. 6.3–6.6](https://arxiv.org/pdf/2607.26739#page=43).
D uses the trace-free quadratic angular projection of the same amplitude.
Its zero-binding limit is the trace-free second derivative. See the [projection and normalization](docs/positronium.md).
The interpolation between the Coulomb and hard limits is approximate.
With COM photon energy k, r = √(1+q²) and v_M = 2q/r, detailed balance
gives `σ_ion,i = r q v_M σ_cap,i / [g_i (2ℓ+1) k²]`.
Each spin's capture cross section here includes its initial spin weight.

**Three-photon absorption.** `radiation.inverseThreePhoton=true` enables
the forward free channel with the same cutoff. In C++ set
`PairModel::inverseThreePhoton` and a positive `cutoff`.
The [inverse kernel](src/inverse_three.hpp) integrates three real photons
into a free electron and positron using the reciprocal spin-averaged
matrix element. For ordered triples of fluid-frame photon groups with
energies a, b, c in electron units and physical number densities N,
the event rate per proper volume is

```text
c_light σ_T (ℏ / (mₑ c_light))³ (πα/32) Σ N_a N_b N_c ⟨v X / (a b c)⟩ .
```

Here v is the COM lepton speed in light-speed units, and X is the
angular average used in the forward channel. The factor includes 1/3!
for identical incident photons. The integration enforces the invariant
pair threshold and the cutoff on all three COM energies. The fluid-frame
group counts come from Doppler shifting the reconstructed lab rays.
Directions in the triple integral are independent and isotropic in the
fluid frame. This approximation can overestimate absorption for
collimated photons. Emitted leptons use an isotropic COM marginal.
Both inverse models neglect quantum blocking and stimulated three-body emission.
The isotropic model caches rates and lepton distributions for unordered group triples
up to 4 MiB per solver, then streams the quadrature for larger tables.

**Anisotropic three-photon absorption.** Set
`--radiation.anisotropicThreePhoton=true` to enable the inverse and
forward channels and retain the reconstructed angular distribution
of each incident group. In C++ set `PairModel::anisotropicThreePhoton`,
`inverseThreePhoton` and a positive `cutoff`. The solver sums unordered
triples of lab rays with the appropriate multiplicities. A slab ray is
a ring, so the integral includes two relative azimuths with 12 periodic
samples each. For null photon four-vectors define
`q_ij = E_i E_j |n_i − n_j|²/2` and `Q = q_12 + q_13 + q_23`.
The squared COM energy is `2 Q`. The solver rejects `Q ≤ 2` and
applies the soft cutoff to `(q_ij + q_ik)/Q` on each leg. Parallel
pencils cannot create a pair. Each accepted event removes a photon
from each participating ray, including repeated legs. Lab number
density divided by lab energy is invariant for each ray. The pair
energy uses the sum of the three Doppler-shifted energies, with an
isotropic outgoing COM marginal by default.

The [directional kernel](src/inverse_three.hpp) interpolates the
orientation-averaged matrix element after removing its soft pole.
It uses 16 samples per octave in squared COM energy and softest photon
fraction, and 12 intervals in the remaining shape coordinate.
The first energy cell is subdivided eightfold to resolve the onset of
the soft contribution at threshold. The solver caches up to 4 MiB.
Collinear endpoints and out-of-table energies use the matrix directly. The threshold, cutoff
and number losses use the actual incident kinematics. Cost grows
cubically with the number of occupied angular and energy nodes.

**Outgoing lepton angles.** Set `--radiation.anisotropicLeptons=true`
with `--radiation.pairGammas=1,1.25,2.5` or a finer grid. This implies
directional three-photon absorption. In C++ enable `anisotropicLeptons`
with the directional flags and kinetic bins. The [differential kernel](src/photon_pairs.hpp)
weights each possible outgoing pair axis by the crossed double Compton
matrix element ([Ravenni & Chluba, Eq. A.1](https://arxiv.org/pdf/2005.06941#page=29),
[Prakapenia et al., Eq. 9](https://arxiv.org/pdf/2010.14348#page=3)).
The C++ routine `three_detail::AxisRule::directions` streams the full
COM velocity vectors and quadrature weights with photon one on +x
and photon two in the xy plane at nonnegative y. Divide the weights
by the returned integral to obtain the single-charge distribution.
It restores both signs of the component perpendicular to the photon
plane and both charges, then boosts each lepton into the fluid frame.
The resulting energy distribution is projected onto the kinetic bins.
By default the injected leptons isotropize locally. Extend the kinetic
grid over the full Doppler interval to preserve its mean. Without lepton
transport the solver skips angular quadrature when one linear interval
contains the entire spectrum.

**Anisotropic lepton transport.** For M1 through M4 add
`--radiation.leptonTransport=true` with `--radiation.pairGammas`.
Each kinetic shell evolves lab-frame number and all independent angular
moments through the selected radiation rank. Both charges share a distribution. Set `--radiation.leptonFlux=-.6`
for an initial x dipole of −0.6 times each moving shell's abundance.
The allowed range is [−1,1]. A nonnegative `--radiation.leptonScattering`
sets the pitch-angle opacity in inverse code lengths. Both default to zero.
For example, a periodic slab with a moving lepton population can be run with

```sh
./build/octoII --run.problem=radiation_m4 --grid.order=1 \
  --radiation.groupEdges=0.5,1.5,3 --radiation.gasTemperature=5e9 \
  --radiation.pairGammas=1,2,4,8 --radiation.pairWeights=0,1,0,0 \
  --radiation.pairFraction=.02 --radiation.leptonTransport=true \
  --radiation.leptonFlux=-.6 --radiation.leptonScattering=.5 \
  --radiation.absorption=0 --radiation.scattering=1 --radiation.gasBeta=0 \
  --radiation.clightRsla=2 --run.finalTime=.0001
```

CSV columns `pair_hxK`, `pair_hyK`, `pair_hzK` give the lab number dipole
of bin K in the same units as `pair_zK`. Multiply by the lepton speed for
the number flux. M2 also writes `pair_pxxK`, M3 adds `pair_qxxxK`, and M4
adds `pair_rxxxxK`. These are the raw number moments in slab symmetry.
The rest bin stays stationary. Two-photon production,
photoionization and optional three-photon absorption inject directional
moments. With transport the last channel automatically selects differential
absorption. Its angular integration can be expensive for broad spectra.
The [transport scheme](docs/positronium.md#transported-leptons) uses the
same M1, M2, M3 or M4 closure as the photons. On the periodic grid,
`--grid.order=1` uses second-order MUSCL reconstruction and orders 2–4
evolve all DG modes. Streaming uses SSPRK3 at the physical shell speed
with realizability limiting and a conservative first-order fallback.
Source and transport updates remain sequential.
Capture, annihilation and scattering use angle-averaged collision kernels.

**Nonthermal Compton cooling.** With `radiation.pairGammas` set,
`radiation.nonthermalCompton=true` (C++ `PairModel::cooling`) enables the
[kinetic scattering operator](src/kinetic_compton.hpp). Each free shell
contributes both charges to the directional Klein–Nishina integral
([Poutanen & Vurm](https://arxiv.org/abs/1006.2397)). The outgoing photon
and the change in lepton Lorentz factor use the same scattering sample.
The latter is the incident minus outgoing photon energy in the fluid
frame (lab frame with lepton transport) in units of `mₑ c²`. Both cooling and recoil heating are allowed.
Scattering on these shells is spontaneous. The thermal bath retains its
induced terms. The DG face opacity uses the cell-averaged shell abundances.

The implicit solve couples photon groups, free bins and all enabled bound states.
Count two constituents per atom as well as per free pair. Capture and
three-photon decay add one photon to this count per event. Three-photon
absorption removes one. Each E1 transition adds one photon, and photoionization
removes one. Two-photon decay and scattering preserve this count.
[Tests](tests/test_pairs.cpp) include the cold capture rate, branch ratio,
vacuum lifetimes, cubic inverse density scaling, threshold, soft-photon
cooling and hard-photon recoil. The [profile checks](benchmark/multigroup.py)
verify the gas and radiation four-momentum with all channels active.

#### Streaming and Marshak waves

The streaming front evolves the original slab with the M1 closure and
no source terms. Inside `1/4 < x < 3/4`, `E = aR (5000 K)^4` and
`F = 0.9 E` in units with c = 1. Outside, the energy is 1000 times smaller
and the flux vanishes.

The Marshak wave uses [stationary material with equal radiation and material heat capacities](https://www.octotiger.org/campaigns/local-20261011/runs/l2/marshak/euler/marshak.html).
Initially `E = e = 10^-12` and `F = 0`. The left boundary receives a
half-isotropic bath of energy 4 (unit incident flux), and the right
boundary receives the cold background. The outgoing hemisphere uses
the interior M1 intensity, following [Kanno et al. §2.4](https://doi.org/10.1093/pasj/65.4.72).
First-order HLL transport is followed by a local backward Euler update
for `R E_t = 100(e - E)`, `e_t = -R E_t` and `R F_t = -100 F`. The run checks
the change in total energy against the time integral of the net boundary flux.

All four Gaussian cases start from `E = 10^-4 + exp(-(x-0.5)^2/(2 × 0.05^2))`
and zero flux with pure scattering χ = 5. The [P1 equations](https://www.fernuni-hagen.de/analysis/docs/bachelorarbeit_liemert.pdf#page=22)
use `Pxx = E/3`, giving `E_tt + χ E_t = E_xx/3`. For a cosine mode of
wavenumber k centered on the pulse, let `a = χ/2` and `ω² = k²/3 - a²`.
The initial mode amplitude multiplies
`exp(-at) [cos(ωt) + a sin(ωt)/ω]` for energy and
`exp(-at) k sin(ωt)/(3ω)` for the corresponding sine mode of flux.
The mean energy is constant. The [reference](src/gaussian_pulse.cpp)
averages each mode over the cell with a sinc factor. The printed norms are
absolute L2 differences of cell averages at radiation time t/R. For M1 through M4 these differences
also include the effect of changing closure. The M1 pulse uses the
[whole-cell M1 limiter](#whole-cell-m1-realizability). The linear P1
reference retains its original transport scheme.

## General relativistic radiation

Use `--run.problem=grrad` for the periodic curved-space pulse. The default
is M1. For example, `--run.mode=m3 --grid.cellsPerAxis=32` runs the
higher-moment gas and radiation update. With output enabled the final
profile is in `grrad.csv`. The [GR radiation guide](docs/GRRAD.md) covers the
standalone `grrad` target, angular and frequency groups, implicit diffusion,
Monte Carlo, DG, and the Valencia and FO-CCZ4 coupling interfaces.

## Isotropic M0 and P0 radiation

```sh
./build/octoII --run.problem=radiation_m0 --radiation.clightRsla=2
./build/octoII --run.problem=gaussian_pulse_p0 --grid.order=4
./build/octoII --run.problem=gaussian_pulse_3d_m0 --grid.cellsPerAxis=16
./build/octoII --run.problem=radiation_3d_p0 --grid.cellsPerAxis=8
```

Use either `_m0` or `_p0` on these four problems. Keeping only the constant
angular basis function in the [entropy closure](https://arxiv.org/pdf/1208.0772#page=5)
or the [Legendre expansion](https://arxiv.org/pdf/0902.0076#page=3) gives
$I=cE/(4\pi)$, $\mathbf F=0$ and $P_{ij}=E\delta_{ij}/3$.
Both selectors use one scalar radiation field. Pure scattering leaves each
initial value unchanged, even across a discontinuity. There is no spatial
flux or diffusion term. The slab CSV reports the reconstructed `F` and
`Pxx`. The telegraph columns are the P1 solution for comparison.

`radiation_m0` and `radiation_p0` use the same cosine perturbation and
opacities as the higher moments. The gas stays at rest. At each node the
[implicit source](src/pn_exchange.cpp) solves

$$
\partial_t E = (c/R)\kappa(a_R T^4-E),\qquad
\partial_t E_g = -R\,\partial_t E,\qquad R=c/\hat c.
$$

The update conserves $E_g+R E$ locally and leaves gas momentum zero.
The slab accepts `grid.order` 1 through 4. Both Cartesian cases use order 1
and store one representative line along $x$ until writing the full cube.

## Linear PN radiation

Select angular degree at runtime. For example, the following runs use third-order
DG with four Legendre moments, fourth-order DG with six moments, and first-order
finite volumes with 25 spherical harmonics, respectively.

```sh
./build/octoII --run.problem=gaussian_pulse_p3 --grid.order=3 --grid.cellsPerAxis=128
./build/octoII --run.problem=radiation_p5 --grid.order=4 --radiation.clightRsla=2
./build/octoII --run.problem=gaussian_pulse_3d_p4 --grid.cellsPerAxis=16
```

The [slab kernel](include/pn_slab.hpp) stores integrals $u_l$ against Legendre
polynomials, with $u_0=E$ and $u_1=F_x/c$. It closes the system with $u_{N+1}=0$.
In light-speed units the flux is
$[l u_{l-1}+(l+1)u_{l+1}]/(2l+1)$, omitting the first term at $l=0$.
This gives a tridiagonal volume flux and exact characteristic upwinding
at the roots of the Legendre polynomial of degree $N+1$.
See [Seibold and Frank, Eq. 4](https://arxiv.org/pdf/1211.2205#page=3)
and [Hauck and McClarren, p. 7](https://www.math.umd.edu/~tadmor/ki_net/pubs/files/FRG-2009-Hauck-Cory.ppn2.pdf#page=7).
An even $N$ gives one zero-speed characteristic, which contributes zero flux.
The interface implementation stores only the positive half of the angular rule.
The linear expansion can produce negative intensities. No clipping or positivity
filter is applied.

On the [periodic slab grid](include/pn_dg.hpp), `grid.order` sets both the DG
and IMEX Runge–Kutta orders from 1 through 4. The angular degree $N$ is
independent of that choice. The pulse uses the
same stationary scattering, reduced light speed and telegraph comparison as
the Gaussian runs above. Only P1 solves the telegraph equation exactly.
The [gray material update](src/pn_exchange.cpp) projects the moving gray
collision operator of [Jiang, Eqs. 2–8](https://arxiv.org/pdf/2102.02212#page=3)
onto the same Legendre basis. At fixed velocity a tridiagonal factorization
serves two right-hand sides. The scalar thermal solve and an iteration on
gas velocity close the local implicit stage. For $R=c/\hat c$ the gas
increments are $-R$ times the radiation energy exchange and $-R/c$ times
the exchange of $u_1$. This radiation subcycle uses a Newtonian ideal gas,
longitudinal flow, one gray group and fixed density, with no gas transport.
The slab CSV reports raw axial moments as in the M series, followed by
`moment5`, `moment6`, etc. when present, and the reference or gas fields.

The [Cartesian kernel](include/pn_cartesian.hpp) stores all $(N+1)^2$ real
harmonics, using sparse multiplication by each direction cosine as in
[Seibold and Frank, Section 3](https://arxiv.org/pdf/1211.2205#page=4).
For $N\ge 1$ it uses periodic Rusanov fluxes and implicit stationary
isotropic scattering. At $N=0$ the wave speed vanishes, so there is no
Rusanov penalty.
The cube uses the plane-parallel Gaussian initial cell averages from the
Cartesian M series. Output is `x,y,z,E,Fx,Fy,Fz` followed by normalized
real harmonic coefficients `Y4`, `Y5`, etc. ordered by $l(l+1)+m$.
Here positive $m$ is cosine, negative $m$ is sine, and the angular
measure is $d\Omega/(4\pi)$. The CPU kernel accepts arbitrary rectangular
shapes. The example driver uses a cube up to 128 cells across.

In the [MrCharlie slab refinement](benchmark/results/pn_fourier_mrcharlie.txt),
the fourth-order runs measured 4.057, 3.930, 4.070 and 3.933 for P1 through P4
and 3.931 for P7. These rates use all retained Legendre moments against an
independent matrix-exponential reference on 32 and 64 cells. A separate
[endpoint ADER study](benchmark/implicit_ader/README.md) uses the same angular
kernel to test stiff time integration.

The solver accepts any nonnegative angular degree that fits in memory and
for which the angular quadrature converges. These are CPU solvers for
periodic grids. For $N\ge 1$ the Cartesian solver supports stationary
scattering and the slab also supports moving gray material exchange.

With `BUILD_TESTING=ON`, run the angular flux, Fourier refinement, directional
source, reduced-light-speed profile and endpoint predictor checks with

```sh
cmake --build build --target octoII pn_slab_tests pn_exchange_tests pn_cartesian_tests implicit_ader_study
ctest --test-dir build --output-on-failure -R '^(Pn\.|Ader\.ImplicitEndpoint|AmrDistributed\.HpxOnly|Problems\.(List$|GaussianP|RadiationP|CartesianP|CartesianM0|CartesianExchange|InvalidPn|InvalidM0|Profiles$|GaussianM|RadiationM))'
```

## Patch-based AMR

Use `--amr.levels=N` for up to N factor-of-two refinements. The patch
solver supports periodic Newtonian ideal gas hydrodynamics on the unit
square (Sod, Sedov, Kelvin–Helmholtz and Gresho) and the unit cube
(`sod_3d`, `sedov_3d`). The 3D problems always use patches. In 2D, the
default `--amr.levels=0 --amr.layout=patch` retains the uniform driver.

Periodic relativistic hydro supports both layouts and Runge–Kutta
stepping with HLLC (default) or HLL on the square and cube for the problems
above. The Sod example uses a 32² base mesh
with one 2:1 refinement, so the smallest cell width is 1/64.

```sh
./build/octoII --run.problem=sod --run.mode=srhd --grid.cellsPerAxis=32 \
  --amr.levels=1 --amr.layout=patch --run.finalTime=0.125 --output.enabled=false
```

The relativistic tagger uses the jumps in D and E − D and groups them in
two-cell tiles so the initial buffer leaves coarse cells on this small mesh.
See the [patch AMR Sod comparison](benchmark/srhd_sod/AMR.md) for the exact
solution, repeated timings and matched-error and matched-time plots.

These examples advance the same 3D Sedov explosion with clustered patches
and with octree blocks. Both project unit explosion energy onto the eight
central base cells. With a 20³ base mesh and one refinement the smallest
cell width is 1/40. To save solutions, omit `--output.enabled=false` and run
each configuration in a separate directory.

```sh
./build/octoII --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=sedov_3d --grid.cellsPerAxis=20 --amr.levels=1 \
  --amr.layout=patch --amr.subcycle=true --run.finalTime=0.00001 --output.enabled=false

./build/octoII --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=sedov_3d --grid.cellsPerAxis=20 --amr.levels=1 \
  --amr.layout=octree --amr.blockSize=4 --amr.subcycle=true \
  --run.finalTime=0.00001 --output.enabled=false
```

The example runs above each take one coarse and two fine steps. These
counts give a quick check of refinement and the work done by subcycling.

| Layout | Leaf patches | Active cells | Cell updates | Total mass | Total energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Clustered patches | 7 | 20,096 | 33,920 | 1 | 1.00015 |
| Octree blocks | 132 | 8,448 | 8,960 | 1 | 1.00015 |

Clustered refinement adds a tile buffer around the center. Octree refinement
splits only the tagged central block in this example. A cell update counts
one local timestep, including all its stages.

- The default `patch` layout requires a base width divisible by four.
  Relativistic Sod uses two-cell tiles, as does the 3D Alfvén wave for
  base widths below 16.
  `octree` requires an even block size of at least two cells (default four)
  that divides the base width. Use `--amr.blockSize` only in octree mode.
  Sod requires a multiple of four in either layout to align the two
  discontinuities with cell boundaries. The finest width must be at most
  32768. The padded patch volume must fit in a signed 32-bit index.
- By default the initial solution is projected on the base grid and then refined. This
  preserves the deposited Sedov energy and its original physical footprint.
- At each cell interface, take the larger of the relative density and total
  energy jumps, with each jump divided by the larger adjacent mean.
  A jump at least `--amr.threshold` (default 0.08) tags both sides. A jump
  at least half this value retains existing refinement.
- Set [`--amr.shadow=true`](docs/amr_shadow.md) to replace jump tagging for
  periodic modal Euler runs. Start on the base mesh and compare the evolved
  density and energy with a coarsened solution at each regrid. Set
  `--amr.threshold` for this relative discrepancy.
- The [default regrid schedule](#temporal-subcycling) targets four fine
  steps between checks and always uses whole synchronized cycles. An explicit
  `--amr.regridInterval` counts synchronized cycles. Zero freezes the
  initial layout. The runtime reports the final number of patches, active
  cells, finest occupied level and number of layout changes during the run.

### Patch execution and physics

Independent patches advance concurrently on HPX workers by default.
Set `--amr.parallel=false` for serial patch loops or use
`--hpx:threads=4` for four workers. The mesh stays on one locality unless
`--amr.distributed=true` is selected. See the [matched HPX benchmark](benchmark/hpx_patches.md)
and [distributed AMR guide](benchmark/amr_distributed.md) for launch
commands, work distribution and traffic counters.

Distributed gas-only runs keep the mesh on the patch owners from
initialization through regridding and restart, with or without self-gravity.
Locality zero tracks the layout and combines diagnostics in patch order.
Checkpoint and snapshot I/O stage one patch at a time. The
`console_gas_io_peak` counter reports the largest patch staged in cells.

| Physics | Patch support | Time integration |
| --- | --- | --- |
| Newtonian ideal gas | Periodic 2D and 3D, including rotating and expanding 3D meshes | RK or ADER |
| Relativistic fluid | Periodic 2D and 3D with HLL or HLLC | RK |
| Helmholtz EOS | Periodic Newtonian square or cube, build with `OCTOII_HELMHOLTZ=ON` | RK |
| [Ideal MHD](benchmark/amr_mhd_ader.md) | Periodic CT or GLM problems | RK or ADER |
| [Self-gravity](benchmark/amr_gravity.md) | Stationary periodic 3D Euler with an auxiliary Poisson grid | RK or ADER with split gravity |
| [Radiation](benchmark/amr_radiation.md) | 1D front and periodic 3D M1 through M4 transport tests | Finite volume |

Each row supports multiple HPX localities with synchronized or subcycled
steps. Hydro and radiation advance on the patch owners. The periodic
Poisson solver distributes the V-cycle independently of patch ownership,
so a locality with no hydro patches can still own Poisson cells.
[Distributed MHD](benchmark/amr_mhd_distributed.md) sends patch interiors
to the owners each stage and synchronizes shared interfaces on locality zero.

[Coupled Euler and M1](benchmark/amr_radiation_hydro.md) can also advance
on independent gas and radiation meshes. Add `--amr.distributed=true` to
use resident patches on one or more HPX localities and enable checkpoint
restart. The default driver uses one locality. For example,
`--run.problem=radiation_hydro_3d --amr.levels=1 --amr.radiationLevels=0`
refines the gas while keeping radiation uniform. The gray source uses
volume quadrature on the finer cell at every overlap. Physical boundary
examples, multigroup problems and MMS keep their existing solvers.

[Dust](docs/DUST.md) advances a runtime list of grain sizes on one periodic
finite-volume grid. All sizes exchange momentum with the gas in a single
implicit Epstein solve. Drag heats the gas. Run `dust_hydro 4 8 0.001 2 0.05 8`
for eight sizes, or pass the existing Euler and M1 driver to
`dust::Hydro::advanceWith` for three independent meshes.

### Rigid rotation of the 3D mesh

Set any combination of `grid.omega.x`, `grid.omega.y` and `grid.omega.z` for
`sod_3d` or `sedov_3d`. The signed components give a constant angular velocity
in radians per unit of the selected clock. All default to zero.
The vector points along the right-handed axis through the unit cube center
`(0.5, 0.5, 0.5)`. Its magnitude gives the rotation rate. For example,
this run rotates at 3 radians per unit time about the direction (1, −2, 2).

```sh
./build/octoII --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=sedov_3d --grid.cellsPerAxis=12 --amr.levels=1 \
  --amr.layout=octree --amr.subcycle=true --hydro.integrator=ader \
  --grid.omega.x=1 --grid.omega.y=-2 --grid.omega.z=2 \
  --run.finalTime=0.00001 --output.enabled=false
```

Both layouts and both time integrators use the same motion on every level.
The grid axes coincide with the inertial axes at time zero. Rotation moves
the mesh without adding spin to the initial gas. In mesh coordinates $q$,
the grid velocity is $w = \Omega \times (q-c)$ about the center $c$.
The solver stores inertial momentum $m$ in the rotating basis and evolves
inertial total energy. As in [Octo-Tiger, Eqs. (2) and (5)](https://arxiv.org/pdf/2101.08226#page=2),
the momentum source is $-\Omega \times m$. The driver checks conservation of
mass, energy and the momentum component parallel to the rotation axis.

The moving-face flux in direction $d$ is $F_d(U) - w_d U$, following
[Springel, Eq. (42)](https://arxiv.org/pdf/0901.4107#page=18). The HLLC waves
and CFL bound use the relative normal velocity $u_d - w_d$, while the
energy flux retains the inertial pressure work $p u_d$. Each fine subface
shares one flux with its coarse neighbor. Opposite periodic faces have
equal normal grid speeds because $w_d$ is independent of $q_d$.

### Uniform time-dependent scale of the 3D mesh

For `sod_3d` and `sedov_3d` one dimensionless scale factor applies to every
leaf at a given physical time. The unit cube expands about its center $c$.
With rotation matrix $R(t)$ a comoving point $q$ has physical position
$x=c+a(t)R(t)(q-c)$ and mesh velocity
$H(t)(x-c)+\Omega_t\times(x-c)$. The physical cell width on level $l$ is
$a(t)/(N 2^l)$. The default $a=1$ preserves the original box size.

With `grid.scale.hubbleConstant=0` (default), set `grid.scale.initial` and
`grid.scale.rate` to prescribe $a(t)=a_i+\dot a_i t$. The defaults are 1
and 0. The scale must stay positive. A positive Hubble constant selects
Friedmann evolution and requires zero linear rate. For example, start a
matter plus vacuum universe at $a_i=0.5$ (redshift 1) with $H_0=1$ in
inverse code time units.

```sh
./build/octoII --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=sod_3d --grid.cellsPerAxis=8 --amr.levels=1 \
  --grid.scale.initial=0.5 --grid.scale.hubbleConstant=1 \
  --grid.scale.omegaMatter=0.3 --grid.scale.omegaLambda=0.7 \
  --amr.subcycle=true --run.finalTime=0.001 --output.enabled=false
```

The four present-day `grid.scale` parameters `omegaRadiation`, `omegaMatter`,
`omegaCurvature` and `omegaLambda` default to 0, 0.3, 0 and 0.7. They must
sum to one, with nonnegative matter and radiation. Following CosmicTiger's
`src/cosmology/friedmann.cpp`, the [background solver](src/cosmology.cpp)
uses the signed variable $u=a\dot a/H_0$ and the
[Friedmann equation, Eq. (1.66)](https://www.damtp.cam.ac.uk/user/tong/cosmo/cosmohtml/S1.html).

$$
u^2=\Omega_r+\Omega_m a+\Omega_k a^2+\Omega_\Lambda a^4,
\qquad \dot u=H_0\left(\frac{\Omega_m}{2a}+\Omega_k+2\Omega_\Lambda a^2\right).
$$

Set `grid.scale.contracting=true` for an initially negative derivative.
The adaptive Dormand–Prince integrator can follow a turnaround. The
[API](include/cosmology.hpp) exposes $a$, $\dot a$, $H=\dot a/a$,
$\ddot a$, and intervals in physical, conformal ($d\eta=dt/a$) and
supercomoving ($ds=dt/a^2$) time. Run endpoints and checkpoints use physical
time elapsed since $a_i$, which can be set to $1/(1+z_i)$.

Use `grid.omega.clock` to choose which angular velocity stays constant as
the box expands or contracts. Both choices coincide at unit scale.

| `grid.omega.clock` | Physical angular velocity $\Omega_t$ | Angular velocity in the Euler solver $\Omega_s$ | Angle since time zero |
| --- | --- | --- | --- |
| `physical` (default) | $\Omega$ | $a^2\Omega$ | $\lVert\Omega\rVert t$ |
| `supercomoving` | $\Omega/a^2$ | $\Omega$ | $\lVert\Omega\rVert \int_0^t dt'/a(t')^2$ |

For example, this grid starts at half size and spins at two radians per
unit of supercomoving time. Its initial physical angular velocity is eight
radians per unit of physical time.

```sh
./build/octoII --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=sedov_3d --grid.cellsPerAxis=8 --amr.levels=1 \
  --grid.scale.initial=0.5 --grid.scale.hubbleConstant=1 \
  --grid.omega.y=2 --grid.omega.clock=supercomoving \
  --hydro.integrator=ader --amr.subcycle=true \
  --run.finalTime=0.00001 --output.enabled=false
```

The moving-face velocity and the rotating-basis momentum source both use
$\Omega_s$. Each level uses its own RK stages or ADER time nodes. For
constant physical spin the endpoint rates are exact, and the interior
weights reproduce the physical angle swept during the step. This keeps a
coarse step and its fine steps consistent at their shared face. The ADER
corrector averages the product of the rate and momentum. The [CUDA
backend](docs/CUDA.md) uses the same coefficients for both rotation clocks.

The initial state callback receives comoving coordinates and returns physical
density, peculiar momentum and energy excluding the Hubble flow. The prescribed
homogeneous background supplies the expansion. There is no perturbation gravity
in this driver. For a monatomic gas ($\gamma=5/3$), the
[supercomoving transformation of Martel and Shapiro](https://academic.oup.com/mnras/article/297/2/467/988380)
used in [RAMSES](https://www.aanda.org/articles/aa/pdf/2002/13/aa1593.pdf#page=8)
leaves the periodic Euler equations unchanged. The stored fields and conserved
totals use $a^3\rho$, $a^4 m$, $a^5 E$ and $a^3\tau$ for the entropy tracer
$\tau=e_{\rm int}^{1/\gamma}$. Both RK and ADER apply the CFL bound, retries
and $r{:}1$ subcycling in $s$. Every level reaches the same physical synchronization
time. A uniform expanding gas cools as $p\propto a^{-5}$.

Silo writes physical coordinates and physical peculiar fields in inertial
axes. Version 5 HDF5 checkpoints preserve the supercomoving modes, expansion
law, scale and signed derivative. Simultaneous rotation and scaling use
version 7, which also records the angular velocity and clock. Repeat the
same scale and rotation settings when restarting.

### Refinement layouts

Set `--amr.ratio=r` to an integer at least two (default 2). Both patch
layouts use the same factor along every axis and across every level.
With a base width of $N$, level $l$ has spacing $1/(N r^l)$ on a unit
domain. Set `--amr.levels` separately to limit the depth. The finest
width $N r^{\mathrm{levels}}$ must fit the 32768-cell limit, and the
child count and padded patch volume must fit signed integer indices.

For example, this Sod run has one refinement and three fine steps per
coarse step. Change `--amr.ratio` to 2 or 4 to select a different factor.

```sh
./build/octoII --run.problem=sod --grid.cellsPerAxis=16 --amr.levels=1 \
  --amr.layout=octree --amr.blockSize=2 --amr.ratio=3 --run.finalTime=0.00001 --output.enabled=false
```

Restarts require the original ratio. Checkpoints without a ratio use 2.
Patch evolution falls back to the CPU for ratios other than two
when a CUDA kernel requires dyadic patches. MCFLD uses a separate packet
octree and requires 2:1.

The [patch layout](include/amr_layout.hpp) groups tags into 4×4 or 4×4×4
cell tiles, expands by one tile in each direction with periodic wrap, and uses
[Berger–Rigoutsos clustering](https://amrex-codes.github.io/amrex/docs_html/GridCreation.html)
with a 70% target fill. Each coarser level includes the entire finer footprint
and a buffer. Subtracting covered boxes leaves disjoint rectangular patches
with a level difference of at most one across faces, edges and corners. Only active cells store conserved
variables and either Runge–Kutta stages or the ADER predictor. A fine box
can cross coarse patch boundaries.

The `octree` layout uses the same patch hierarchy, with fixed-size cubic
leaves. Each tagged block splits into $r^D$ children in $D$ dimensions.
At the default ratio, a 3D block has eight children and a 2D block has
four. Untagged siblings can coarsen together.
Following the [forest of octrees model](https://doi.org/10.1137/100791634),
neighboring leaves differ by at most one level, including at periodic edges
and corners. Choosing a block size equal to the base width gives a single
root. Smaller blocks form a forest. Both layouts use the same spatial
index, ghost exchange, DG update, regridding, output and restart code.

[Modal transfers](include/amr_transfer.hpp) evaluate the parent Legendre
polynomial on child coordinates and use its mass-weighted adjoint for
conservative restriction, following
[Schaal et al. §§4.2–4.4](https://arxiv.org/pdf/1506.06140#page=8).
The [exchange plan](include/amr_exchange.hpp) maps limiter neighbors onto
equal cell volumes and includes edge and corner donors for the dual-energy
maximum. In 3D a coarse ghost volume has $r^3$ fine donors, while $r^2$ fine
faces cover a coarse face.
At each stage the solver limits the participating patches from the same snapshot.
Each fine subface gets one HLLC flux per quadrature point. The two cells
apply opposite lifts of that flux with the coarse subface area included in
the projection, following the [DG mortar construction, Fig. 1](https://arxiv.org/pdf/2008.10593#page=6).
Both sides use the same flux integral to conserve the interface update.

### Temporal subcycling

Refined hydro, self-gravity, MHD, radiation transport and coupled gas–M1
default to $r$ fine steps per parent step. [MCFLD](docs/MCFLD.md#time-subcycling)
uses two. Implicit [FLD](docs/FLD.md) always advances all leaves together.
Use `--amr.subcycle=false` for a
common CFL step. Unrefined runs keep their synchronized stepping. MCFLD
counts from the root level. Other solvers count only occupied levels.
For example, at 2:1 levels 0, 1 and 2 take 1, 2 and 4 steps per cycle. If just
level 2 remains, it takes one step per cycle in the patch solvers and
four steps in MCFLD. The CFL calculation samples the wave speeds at
the start of a cycle and scales each local time bound to the cycle
duration. The final cycle is shortened
to reach the requested end time. A failed positivity check retries the entire
cycle at half the step size, including the fine steps already taken.

Regridding, output and checkpoints occur at synchronized cycle boundaries.
The default regrid schedule follows the active mesh, even after a restart.
If a cycle spans $s$ fine steps, the interval in cycles is
$\max(1, \lfloor 4/s \rfloor)$. With two occupied levels this gives
two cycles at 2:1 and one cycle at 3:1 or 4:1. With three or more
occupied levels, check tags at every synchronization. Coupled gas and M1 runs
use the shorter of the two regrid intervals at shared endpoints.
Radiation can advance several times within a gas cycle.

An explicit `--amr.regridInterval` still counts cycles, with zero freezing
the initial layout. Output and checkpoint intervals also count cycles.
The reported `steps` includes the checkpoint cycle.
`fine_steps` and `cell_updates` count accepted work since this invocation.

For local CPU modal ADER hydro, add `--amr.patchTime=true` to choose
a timestep per patch. This is optional and keeps `--amr.subcycle=true`.
It requires a dyadic mesh and periodic ideal Euler flow without species,
gravity, expansion, rotation or shadow tagging. For example,

```bash
./build/octoII --run.problem=sod --hydro.integrator=ader --amr.levels=1 \
  --amr.layout=octree --amr.blockSize=4 --amr.patchTime=true \
  --run.finalTime=0.02 --output.enabled=false
```

The local CFL bounds are sampled at synchronization. Each patch takes 1, 2,
4 or 8 equal steps per cycle. Touching patches differ by at most a factor
of two in time, even across periodic edges and corners. This mode checks
tags after every cycle by default. An explicit `--amr.regridInterval`
still counts cycles. Restart with the same time policy. See the
[algorithm, validation and timings](benchmark/ader_patch_time/README.md).

For [patch MHD](benchmark/mhd.md#time-subcycling), the fine stages advance
the shared magnetic potential on each coarse–fine face and edge. Both
levels use the fine time integral of the fluid flux. With two occupied
levels at 2:1, compare against synchronized stepping using half the regrid
interval in the subcycled run, or freeze both layouts with
`--amr.regridInterval=0`. CT and GLM support both stepping modes.

For SSPRK(3,3), [Hoang et al., Eq. (3.3)](https://arxiv.org/pdf/1905.09705#page=8)
predict the coarse state for each fine stage from the first two coarse
increments. OctoII uses those weights for the limiter and the Riemann
traces, and inverse stage scaling for the fine data needed by the coarse
predictor. It limits predicted traces for positivity. Each mixed subface
accumulates all modal fluxes from the $r$ fine steps with the RK weights.
The coarse update replaces its provisional contributions with this integral
before applying the final limiter. RK needs an extra rollback snapshot
only for patches taking multiple steps.

ADER follows the [space-time AMR approach of Zanotti, Fambri and Dumbser](https://arxiv.org/abs/1504.07458).
A parent keeps its local prediction until all $r$ child steps finish.
For synchronized stepping the [face projection](include/amr_transfer.hpp)
splits each tangential axis into $r$ parts. Subcycling also divides time into $r$ parts.
At each space-time mortar the solver projects one HLLC flux, retains the
time-average modes and adds the two opposite lifts to the pending solutions
with the fine step duration. This sums every fine contribution on the coarse
side. The limiter and entropy update evaluate the waiting parent's
polynomial at the current fine endpoint. ADER retains one original solution per patch
for retry and reuses its prediction buffers after synchronization.

The following commands compare the same spatial refinement settings.
Both check tags every four fine steps while all three levels are active.

```sh
./build/octoII --run.problem=sod --hydro.integrator=ader --grid.cellsPerAxis=64 --amr.levels=2 \
  --amr.subcycle=false --amr.regridInterval=4 --run.finalTime=0.024 --output.enabled=false
./build/octoII --run.problem=sod --hydro.integrator=ader --grid.cellsPerAxis=64 --amr.levels=2 \
  --amr.subcycle=true --amr.regridInterval=1 --run.finalTime=0.024 --output.enabled=false
```

## ADER-DG for Euler hydrodynamics

The periodic ideal gas hydro drivers and the manufactured solution study accept
`--hydro.integrator=ader`. The default is `--hydro.integrator=rk`. ADER selects hydro
when the study mode is omitted and rejects radiation and coupled modes.

```sh
APEX_DISABLE=1 ./build/octoII --hydro.integrator=ader --hpx:use-process-mask
APEX_DISABLE=1 ./build/mms_convergence --integrator=ader --mode=hydro --fields --check --hpx:use-process-mask > ader.csv
```

Use `Ader` as the integrator type of `HyperSubgrid` and call
`grid.aderStep(dt)` once per step. For order `N`, `grid.beginStep()` returns
a reference timestep of `dx / ((2N - 1) sum_d max |lambda_d|)` for ADER.
Choose a [CFL factor](benchmark/hydro_comparison.md#timestep-selection)
appropriate to the flow. Call `grid.applyLimiter()` after projection.
The hydro study defaults to a factor of 0.8 and clips the last step to
the time remaining.

### Local space-time prediction

[The predictor](include/ader.hpp) stores Legendre modes. Quadrature values
are temporary and local to a SIMD pack. For 3D hydro the generated 4D
kernels use coordinates `(time, x, y, z)` on the reference cube. At order
four the default total-degree basis holds 35 space-time modes per field,
evaluated at 625 Gauss–Lobatto points. Each space-time face has 20 modes
and 125 such points. The 2D Sod run uses three axes including time.
Both integrators initialize spatial modes by Gauss–Legendre projection.
They use Gauss–Lobatto for evolution, including time in the ADER predictor.

Let $\Pi$ denote quadrature projection onto the chosen space-time basis
and $J$ the time integral from $-1$ to $\tau$ with the upwind DG initial
condition. For homogeneous flow, start with $q^0=U^n$ and
take $N-1$ Picard sweeps for degree $N-1$. With a prescribed source $S$,
the initial guess also includes the projected source integral. Each sweep computes

$$
q^{k+1}=U^n+J\left[
  \frac{\Delta t}{2}\Pi S
  -\frac{\Delta t}{\Delta x}\sum_d
    \partial_{\xi_d}\Pi F_d(q^k)
\right].
$$

Each cell evaluates Euler fluxes at quadrature points, projects them,
then differentiates the flux modes directly. No neighbor data enter this
solve. For $j>0$, $J P_j=(P_{j+1}-P_{j-1})/(2j+1)$, and $J P_0=P_0+P_1$.
When the next time mode is outside the space, replacing $P_{j+1}$ by
$P_j$ preserves the endpoint at $+1$ and all moments through degree $j-1$.
This implements the weak time equation without a dense matrix solve.
The sweep count targets the discretization order and does not impose a
nonlinear residual tolerance.

### Conservative correction

[The corrector](include/hyper_subgrid.hpp) combines the weak volume
derivative with a single numerical flux per periodic interface. It
evaluates both traces at the same space-time face nodes, solves the
Riemann problem at each node, and projects the resulting flux. Keeping
time degree zero integrates the flux over the step after multiplication
by $\Delta t$. Both cells use that same flux with opposite signs. The
limiter reuses the space-time storage after all faces have been updated.

A bound using $|P_j|\leq 1$ first checks predicted density, total energy
and entropy tracer. If inconclusive, the solver checks the space-time
Bernstein coefficients. This covers intermediate nodes on the fine side
of an AMR interface. It scales troubled predictions toward the original
cell mean before evaluating fluxes. The spatial limiter then acts on
the corrected modes.

The method follows the local Picard predictor and one-step corrector in
[Dumbser et al., equations 5 and 11](https://www.mdpi.com/2075-1680/7/3/63).
The predictor check adapts the quadrature-based scaling in
[Felton et al., Algorithm 1](https://arxiv.org/pdf/1806.06756#page=17) to
the dual-energy positivity conditions.

RK and ADER use the same [Newtonian moment limiter](#hydrodynamics).
The smooth hydro MMS study runs without spatial limiting for both integrators.
Standalone `mms_convergence` uses `--integrator=ader` for ADER, supports
widths through 64 and requires distinct minimum and maximum widths for `--check`.
See the [hydro benchmarks](benchmark/hydro_comparison.md) for the historical
integrator comparison and its original run settings.

## Linearized gravity in harmonic coordinates

```sh
cmake --build build --target linear_gr_tests octoII
ctest --test-dir build -R '^(LinearGr\.|Problems.LinearGr_)' --output-on-failure
./build/octoII --run.problem=linear_gr_wave --grid.order=4 --grid.cellsPerAxis=32
./build/octoII --run.problem=linear_gr_source --run.finalTime=0.375 --output.enabled=false
```

The [standard harmonic 1PM system](include/linear_gr.hpp) uses flat Cartesian
coordinates, signature $(-+++)$ and $G=c=1$. Each node stores the ten covariant
components of $\bar h_{\mu\nu}=h_{\mu\nu}-\eta_{\mu\nu}h/2$ in `State::h`,
their positive time derivatives $\Pi$ and three spatial derivatives $\Phi_i$.
All tensors use the order `tt tx ty tz xx xy xz yy yz zz`. Apply `reverseTrace`
to recover the physical perturbation. The 50 equations are
$\dot{\bar h}=\Pi$, $\dot\Pi=\partial_i\Phi_i+16\pi T$ and
$\dot\Phi_i=\partial_i\Pi$, with $T$ denoting the full stress-energy tensor
[as in Flanagan & Hughes, Eqs. (2.10) and (2.15)](https://arxiv.org/pdf/gr-qc/0501041#page=6).

[linear_gr::Dg<D,N>](include/linear_gr_dg.hpp) evolves a uniform periodic box
in one to three dimensions. Order 1 uses finite volumes. Orders 2–4 use
Lobatto nodes and an element-local Taylor predictor following
[Käser & Dumbser (2006)](https://doi.org/10.1111/j.1365-246X.2006.03051.x).
The upwind solve uses the time-averaged characteristics $\Pi\mp\Phi_n$
with speeds $\pm1$. The metric and tangential derivatives have zero normal
speed. The predictor processes one tensor component at a time.

Call `initialize(initial)` with a function returning a state at a position,
then `step(dt)` for vacuum or `step(dt, time, stress)` with a prescribed
covariant source at each position and time. The latter uses Gauss quadrature
for the source moments. `stressEnergy` converts undensitized flat-background
energy (including rest mass), momentum and spatial stress to this convention,
including $T_{0i}=-S_i$. The caller must supply a conserved source to 1PM
accuracy and compatible initial data. This prescribed-source driver is independent of the
Newtonian and FO-CCZ4 solvers. For dynamical matter use the coupled grid below.

The two examples run on a periodic unit interval with amplitude $10^{-6}$.
`linear_gr_wave` propagates the plus polarization $\bar h_{yy}=-\bar h_{zz}$
at light speed. `linear_gr_source` uses a signed zero-mean manufactured
mode $\bar h_{\mu\nu}=10^{-6}w_\mu w_\nu\cos(2\pi(x-vt))$ with
$w=(-1,v,0,0)$, $v=1/2$ and $16\pi T_{\mu\nu}=4\pi^2(1-v^2)\bar h_{\mu\nu}$.
Both print quadrature-weighted L2 errors for the metric perturbation and
full packed state, and norms of the harmonic constraint
$C_\nu=\partial^\mu\bar h_{\mu\nu}$, its time derivative and
$\Phi_i-\partial_i\bar h$. The last two diagnostics use element-interior
gradients (centered differences for order 1). Output writes the final
`yy` or `tt` component respectively, its exact solution, source and the
four gauge residuals to `<problem>.csv`.

### Two-way harmonic gravity and Valencia GRHD

```sh
cmake --build build --target linear_gr_valencia_tests octoII
ctest --test-dir build -R '^(LinearGrValencia\.|Problems.GrhdLinearGr$)' --output-on-failure
./build/octoII --run.problem=grhd_linear_gr --grid.order=3 --grid.cellsPerAxis=32
```

[linear_gr::hydro::Dg<D,N>](include/linear_gr_valencia.hpp) evolves the 50
harmonic fields and five Valencia conserved densities per node. Use
`hydro::fromPrimitive` to initialize a metric and gas, then call
`grid.step(grid.stableStep(0.4))` with the step clipped at the requested end
time. Here `hydro` abbreviates `linear_gr::hydro`. The grid supports one to
three dimensions and orders 1–4. It shares Valencia's Picard ADER predictor,
HLL fluid flux, shock limiter and atmosphere controls. Gravity uses the exact
$\pm 1$ wave fluctuations. The CFL bound includes both those speeds and
the local fluid light cone. Set `Parameters::fixedMetric` for a stationary
background comparison. The uniform grid runs on one locality.

At each volume evaluation, trace reversal gives $g=\eta+h$ and its first
derivatives. Compute $\gamma_{ij}=g_{ij}$, $\beta_i=g_{0i}$,
$\alpha^2=\beta^i\beta_i-g_{00}$ and
$2\alpha K_{ij}=(\mathcal L_\beta\gamma)_{ij}-\partial_t\gamma_{ij}$.
Valencia uses these fields in its primitive recovery, fluxes and geometric
sources [as in Radice et al., Eqs. (23)–(27)](https://arxiv.org/pdf/1312.5004#page=5).
The temporary slice uses unit conformal factor and stores no extra fields on
the mesh. The same recovery supplies undensitized Eulerian energy $E$,
momentum $S_i$ and pressure $p$. The wave source uses covariant components

$$
T_{ij}=\frac{S_i S_j}{E+p}+p\gamma_{ij},\qquad
T_{0i}=-\alpha S_i+\beta^jT_{ij},\qquad
T_{00}=\alpha^2E-2\alpha\beta^i S_i+\beta^i\beta^jT_{ij}.
$$

Vacuum contributes zero stress. The metric operator remains linear.
The algebraic split and fluid response retain products of perturbations,
but the wave equations omit gravitational self-interaction at second and
higher post-Minkowskian orders. A covariantly conserved fluid stress can
therefore drive a higher-order harmonic residual even at high resolution.
Use weak fields and monitor the constraints. For comparison,
[Dumbser et al.](https://arxiv.org/abs/2307.06629) evolve a fully nonlinear
coupled Z4 Einstein–Euler system with ADER-DG.

`grhd_linear_gr` starts a gas at rest in a periodic unit interval with
$\rho_0=10^{-3}$, thermal energy density $e_0=0.05\rho_0$ and uniform
$p_0=(\Gamma-1)e_0$. A positive mean energy cannot source a periodic static
potential. This example subtracts a fixed reference
$T^\mathrm{ref}=\mathrm{diag}(\rho_0+e_0,p_0,p_0,p_0)$ from the wave source
only. The general `Parameters::background` defaults to zero. Initially
$\delta T_{00}=0.1\rho_0\cos(2\pi x)$,
$\bar h_{00}=16\pi\delta T_{00}/(2\pi)^2$ and
$\rho=(\rho_0+e_0+\delta T_{00})/\alpha^2-e_0$.
The initial harmonic constraint and its time derivative vanish analytically.
Infall generates momentum and then $\bar h_{0x}$. The driver prints constraint
norms and the change in integrated baryon mass corrected for atmosphere resets.
`grhd_linear_gr.csv` contains the final gas, metric, source and gauge profiles.

## Two scalar potentials with Valencia GRHD

```sh
./build/octoII --run.problem=grhd_poisson --grid.order=3 --grid.cellsPerAxis=32
./build/octoII --run.problem=grhd_poisson_2d
./build/octoII --run.problem=grhd_poisson_3d
```

Use `grhd_poisson` for plane symmetry. The 2D and 3D cases are available
when CMake finds local FFTW3. All three use a uniform periodic unit box
on one locality, ideal-gas Valencia hydrodynamics and `--grid.order` 1–4.
The gravitational state consists of $\Phi$ and $\Psi$ per node, alongside
five densitized fluid variables. The solver keeps derivative and transform
buffers separately. This weak-field scalar approximation omits frame
dragging, free gravitational waves and gravitational self-interaction.
Use `grhd_linear_gr` for the harmonic wave system.

We set $G=c=1$ and reverse the signs of both potentials relative to
[Hwang & Noh, Eqs. (7), (10), (11)](https://arxiv.org/pdf/1610.05662#page=3).
The zero-shear metric and scalar constraints are

$$
ds^2 = -(1+2\Phi)\,dt^2 + (1-2\Psi)\,\delta_{ij}\,dx^i dx^j,
$$

$$
\Delta\Psi = 4\pi E,\qquad
\Delta\Phi = 4\pi\left(E+S^i{}_i-3\Delta^{-1}\partial_i\partial_j S^i{}_j\right).
$$

The solver removes the spatial mean of every gravitational source and
solution. It divides the conserved variables by $\sqrt{\gamma}$ to obtain
the Eulerian energy density $E=D+\tau$ (including rest mass) and momentum
density $J_i$. The stress is
$S^i{}_j=v^iJ_j+p\delta^i_j$. Isotropic pressure cancels in the projection,
so a gas at rest gives $\Phi=\Psi$. In plane symmetry the correction to
$E$ is $-2v^xJ_x+v^yJ_y+v^zJ_z$. The scalar momentum constraint
$\Delta\dot\Psi=-4\pi\partial_i J_i$ supplies
$K=3\dot\Psi/[\sqrt{1+2\Phi}(1-2\Psi)]$ without a third evolved field.

`linear_gr::poisson::Dg<D,N>` solves the constraints at initialization
and after each SSPRK3 stage, iterating the volume factor at fixed conserved
fluid state. Valencia uses the resulting lapse, spatial metric, gradients
and extrinsic curvature for recovery, fluxes and sources. This algebraic
metric conversion retains higher-order products. Use $|\Phi|,|\Psi|\ll1$
where gravity can be treated as instantaneous.
The 1D solver integrates each DG source polynomial directly and enforces
periodicity. In 2D and 3D the solver transforms uniform subcell averages,
projects the stress in Fourier space and maps back to the DG nodes.

The examples start at rest with $\rho=10^{-3}+10^{-4}\cos(2\pi\sum_i x^i)$
and uniform $p=(\Gamma-1)\,5\times10^{-5}$. The final `<problem>.csv`
includes the fluid, potentials, gradients, $\dot\Psi$ and $K$. The summary
reports peak speed along $x$, potential amplitudes, $\max|\Phi-\Psi|$ and
the relative baryon mass change corrected for atmosphere resets.

## Scalar-vector-tensor gravity with Valencia GRHD

```sh
./build/octoII --run.problem=grhd_svt --grid.order=3 --grid.cellsPerAxis=32
./build/octoII --run.problem=grhd_svt_2d
./build/octoII --run.problem=grhd_svt_3d
```

These periodic, single-locality problems require local FFTW3 in every
dimension. They add frame dragging and gravitational radiation to the scalar
Poisson gauge above. The harmonic 1PM and scalar-only options remain available.
The linearized metric with $G=c=1$ is

$$
ds^2=-(1+2\Phi)dt^2+2b_i\,dx^i dt+
[(1-2\Psi)\delta_{ij}+h^{TT}_{ij}]\,dx^i dx^j .
$$

Following [Flanagan & Hughes, Eqs. (2.62)–(2.65)](https://arxiv.org/pdf/gr-qc/0501041#page=11),
set $\Theta=-2\Psi$, $\Xi_i=b_i$ and $T_{0i}=-J_i$. The two scalar
constraints are unchanged. For each nonzero spatial wave vector, define
$P_{ij}=\delta_{ij}-k_i k_j/k^2$. The other sectors satisfy

$$
\Delta b_i=16\pi P_{ij}J_j,\qquad
(\partial_t^2-\Delta)h^{TT}_{ij}=16\pi\left(P_{im}P_{jn}
-\tfrac12 P_{ij}P_{mn}\right) S_{mn}.
$$

The transverse plane is two-dimensional even in a 1D run. The projection
uses the symmetric kinetic stress $(v^i J_j+v^j J_i)/2$. Isotropic pressure
drops out of both the scalar slip and the tensor source. Like
[gevolution](https://arxiv.org/pdf/1604.06065#page=13), the solver separates
the sectors in Fourier space. Here the background is flat and the transverse
shift is constrained by momentum at every stage. The periodic solve excludes
homogeneous modes. Vector and tensor projections also exclude Nyquist planes,
where the signed direction of a sampled mode is ambiguous.

[linear_gr::svt::Dg<D,N>](include/linear_gr_svt.hpp) supports orders 1–4.
Supply densitized Valencia variables and optionally initial `geometry.h` and
`geometry.dt` in the order `xx, xy, xz, yy, yz, zz`. Initialization projects
both tensors. SSPRK3 advances two polarization amplitudes and their time
derivatives in Fourier space with the gas. Each stage rebuilds the scalar
potentials and shift from the updated matter, using the tensor in the spatial
volume factor. The ADM split includes spatial derivatives of the shift and
tensor, and $\dot h^{TT}$ in the extrinsic curvature. The algebraic split
retains higher-order products while the field equations are linear. Use
weak perturbations. This uniform box excludes expansion and backreaction
of gravitational field energy.

The example adds a transverse sinusoidal shear to the density mode above.
The initial free wave data vanish. Motion sources the shift at the fundamental
frequency and a tensor response at twice that frequency. The summary adds
`peak_shift` and `peak_h_tt`, the largest absolute Cartesian components.
In `<problem>.csv`, `beta_x` through `beta_z` are the covariant $b_i$.
The six `h_*` and six `dt_h_*` columns give the reconstructed TT tensors.

## Vacuum spacetime evolution with FO-CCZ4

`gauge_wave` evolves a periodic wave of amplitude 0.1 on a unit interval. It uses
harmonic slicing, zero shift and no damping, as in
[Dumbser et al. (2018), Sec. IV B](https://arxiv.org/pdf/1707.09910#page=14).
The exact solution has squared lapse and physical longitudinal metric
$\alpha^2=\gamma_{xx}=1-0.1\sin(2\pi(x-t))$. The default end time is one period.

```sh
cmake --build build --target octoII fo_ccz4_tests
ctest --test-dir build -R '^(FoCcz4|Problems.GaugeWave)' --output-on-failure
./build/octoII --run.problem=gauge_wave --grid.cellsPerAxis=32 --grid.order=3
```

Each cell has `grid.order` Lobatto points (2, 3 or 4). This problem always
uses ADER-DG. It prints quadrature-weighted L2 errors for the lapse and the
combined 58 fields, and L2 norms of the Hamiltonian and momentum constraints
from element-interior derivatives. Unless `--output.enabled=false`, it writes
the final nodal solution and exact reference values to `gauge_wave.csv`.
Each intercell endpoint appears twice, once for each DG trace.

The `fo_ccz4` library implements the vacuum system in
[Eqs. (12a–m) and (13–28)](https://arxiv.org/pdf/1707.09910#page=4) in geometric
units. `include/fo_ccz4.hpp` defines the packed symmetric tensors, logarithmic
lapse and conformal factor, auxiliary fields, local right-hand side and
constraint diagnostics. A gradient has the physical derivative direction
first. `fromAdm` converts a physical spatial metric and extrinsic curvature,
lapse, shift and spatial derivatives of the metric, lapse and shift into
all 58 fields with zero Z4 vector and zero initial shift driver. The supplied
ADM data must already satisfy the Einstein constraints.
`rhs` returns the source minus the nonconservative product.
`normalProduct` returns the positive principal matrix applied to a jump.

`fo_ccz4::Dg<dimensions, order>` in `include/fo_ccz4_dg.hpp` advances all
three-dimensional tensor components on a uniform grid with one, two or
three varying coordinates. The default box is periodic with unit length. Provide initial data, including the
first spatial derivatives of the metric and gauge, through `initialize`.
The local space-time predictor uses Gauss time nodes. Interface fluctuations
use midpoint quadrature on a straight state path and the symmetric-speed
HLLEM viscosity of Eqs. (35–40). By default the 11 local fields receive no
numerical viscosity. The solver enforces unit conformal determinant and removes the
traces of the conformal extrinsic curvature and each metric derivative at
initialization and after each complete step. It streams face histories and
stores a single spatial solution.

`Parameters` defaults to harmonic slicing and a constant frozen shift
(initialize B and the shift driver to zero). Set `harmonic=false` and
`frozenShift=false` for 1+log slicing and the advective Gamma driver. The
default driver parameter is 1 to avoid the flat-space degeneracy at 3/4
described in Appendix A. The reference K is constant and the paper's
parameter c is fixed at 1. Validate custom parameters once before calling
the pointwise kernels directly. The DG constructor does this automatically.
`stableStep` bounds the hyperbolic CFL step. Strong damping can require
a smaller step. The vacuum driver targets smooth data. Puncture limiting,
AMR and nonperiodic boundaries are outside this solver.

The one-period gauge wave gave these combined field errors on MrCharlie
(Release, amplitude 0.1, CFL 0.5). Columns are the number of nodes per cell.

| Cells | 2 | 3 | 4 |
| ---: | ---: | ---: | ---: |
| 8 | 2.0630e-1 | 5.8162e-3 | 3.2236e-4 |
| 16 | 6.4288e-2 | 7.0512e-4 | 1.8859e-5 |
| 32 | 1.7224e-2 | 8.6879e-5 | 1.1512e-6 |
| 64 | 4.3769e-3 | 1.0826e-5 | 7.1476e-8 |

## Stationary Schwarzschild and Kerr tests

```sh
cmake --build build --target fo_ccz4_tests octoII
ctest --test-dir build -R '^(KerrSchild|Problems.KerrSchild_)' --output-on-failure
./build/octoII --run.problem=schwarzschild --output.interval=4
./build/octoII --run.problem=kerr --output.interval=4
```

These vacuum tests follow [Dumbser et al., Sec. IV.D, Eqs. (55)–(56)](https://arxiv.org/pdf/1707.09910#page=18).
Both use ingoing Cartesian Kerr–Schild coordinates, $G=c=M=1$. The spin
$J/M^2$ is zero for `schwarzschild` and $+0.9$ about the $z$ axis for
`kerr`. The default patch $[1,5]^3$ excludes the singularity. Changing
`--grid.boxLength` moves the upper faces and keeps the lower faces at 1.
This is a convergence test on part of the black hole spacetime, with
analytic data supplied on all six outer faces. It does not require a
puncture treatment or solve for the location of the horizon.

For $a=J/M^2$, let $r$ be the positive Kerr radial coordinate and
$H=r/(r^2+a^2z^2/r^2)$. The spatial metric is
$\gamma_{ij}=\delta_{ij}+2H l_i l_j$, with lapse
$\alpha=(1+2H)^{-1/2}$ and shift $\beta^i=2H\alpha^2 l^i$ using the
Euclidean spatial components of the ingoing null vector. Stationarity
gives $K_{ij}=\mathcal{L}_{\beta}\gamma_{ij}/(2\alpha)$. The generator
differentiates the metric, lapse and shift analytically before calling
`fo_ccz4::fromAdm`. The library function `fo_ccz4::kerr_schild::sample`
accepts either spin sign with $|a|<1$.

All 58 fields evolve. Advective $1+\log$ slicing uses
$K_0=K-\beta^i\partial_i\log\alpha/2$ evaluated on the initial data.
The solver retains only $K_0$ and its three analytic spatial derivatives
as prescribed sources. The simplified Gamma driver evolves
$\partial_t\beta^i=0.75 b^i$ and
$\partial_t b^i=\partial_t\hat\Gamma^i$. The constraint cleaning
speed is $e=2$ and damping is off. These two tests use the
path-conservative Rusanov flux of Eq. (37) on all 58 fields. The analytic
exterior trace at each boundary enters the same flux as interior faces.
No interior state is reset.

The default short run uses $6^3$ elements, three Lobatto nodes per axis
and element, CFL 0.25 and final time $0.25M$. Use `--grid.cellsPerAxis`,
`--grid.order` (2, 3 or 4) and `--run.finalTime` for refinement studies.
`schwarzschild.csv` and `kerr.csv` report the initial and final diagnostics.
A positive `--output.interval` adds samples at that step interval.
The errors in lapse, shift, conformal factor, trace of extrinsic curvature
and the full state are coordinate-volume $L^2$ norms relative to the
stationary solution. The Hamiltonian and momentum columns give $L^2$
norms of the vacuum constraint residuals. Vector norms sum the squared
component errors before integration.

## Single Schwarzschild moving puncture

```sh
ctest --test-dir build -R '^(Puncture|Problems.Puncture)' --output-on-failure
./build/octoII --run.problem=schwarzschild_puncture --grid.order=4 --output.interval=2
```

This 3D vacuum test starts from a centered, unboosted hole, with
$G=c=M=1$, $\psi=1+1/(2r)$, $\gamma_{ij}=\psi^4\delta_{ij}$,
$K_{ij}=0$, zero shift and driver, and $\alpha=\phi=\psi^{-2}$.
See [Baumgarte et al., Eqs. 37–38](https://arxiv.org/pdf/1211.6632#page=10).
The fields evolve under
advective 1+log slicing and the live Gamma-driver with $f=3/4$,
$\eta=0$, $K_0=0$, $\kappa=(0.1,0,0.5)$, $\mu=0.2$ and $e=1$.
There is no inner boundary or lapse floor.

At every SSPRK3 stage a translating grid follows the puncture with
$\dot X^i=-\beta^i(X)$, interpolating the shift from the eight nearest
subcell centers. The evolved fields retain their inertial components.
Advection and numerical wave speeds use $\beta^i+\dot X^i$. The grid
origin, the analytic profile and the diagnostic mask move together.
The run reports the largest displacement of the origin as
`max_displacement`. The CLI evolves the full grid. See
[Scheel et al., §II](https://arxiv.org/pdf/gr-qc/0607056#page=3) for
the two coordinate frames and
[Gold and Brügmann, §II.A](https://arxiv.org/pdf/1209.4085#page=3)
for the puncture velocity.

The analysis box defaults to $[-6,6]^3$ with four elements per axis
and a final time of $0.25M$. Choose `--grid.boxLength` $L>1M$ and
`--grid.cellsPerAxis` $N$ divisible by four. For each axis let $q$
run uniformly in element coordinates from $-1$ to $1$. The map
$x = (L/2) q (1+3q^2)/4$ reduces the central spacing by a factor of four. A further $N/4$ elements at each end
extend this map to $|q|=3/2$, placing the fixed boundary at
$|x|=17.4375M$ for $L=12M$. See
[Eq. 72 of the first-order BSSNOK study](https://arxiv.org/pdf/2406.12055#page=9)
for related cubic stretching. Both spatial operators differentiate in
the logical coordinate, applying the inverse map derivative at each
point. The CFL bound uses the smallest map derivative.
The outer DG elements use four Lobatto points per axis (P3) with
path-conservative Rusanov fluctuations and
fixed initial exterior traces in grid coordinates. As in
[Dumbser et al., §IV.E](https://arxiv.org/pdf/1707.09910#page=20), the
region $|q|<1/2$ on each axis defines a permanently limited cube. Each of its
elements stores seven **point-centered finite-difference subcells** per
axis. One-sided WENO3 derivatives supply a local Lax–Friedrichs update.
Cubic interpolation in logical coordinates exchanges two ghost layers
and one exterior trace at every SSPRK3 stage. The singular point is never sampled.

The solver stores departures from the analytic initial values of
$\log\alpha$, $\log\phi$, $A_i$ and $P_i$. It differentiates those
departures numerically and restores the initial gradients and Hessian
analytically before evaluating the full FO-CCZ4 right-hand side. This
keeps numerical viscosity from acting directly on the initial $1/r$
profiles. The wormhole is time dependent in this gauge, so its initial
curvature rates must be retained. See
[Gaburro et al.](https://arxiv.org/abs/2108.02960) for a related
background split applied to stationary solutions.

Interface and subcell dissipation act on all 58 fields, including the
11 local fields whose gradients define the auxiliary variables. At each
stage the solver adds $(\partial_i u - q_i)/M$ to the evolution of
each auxiliary $q_i$ for $u=\log\alpha,\log\phi,\beta^j$ or
$\tilde\gamma_{jk}/2$. These terms vanish when the reduction constraints
hold. On DG faces the derivative in this source includes a central
trace correction in addition to the element derivative, as in the
[BR1 gradient](https://arxiv.org/abs/1704.03646). The solver evolves the
auxiliaries throughout the run. See
[Dumbser et al., §II](https://arxiv.org/pdf/1707.09910#page=7) for the
first-order constraints and [Brown et al.](https://arxiv.org/abs/1202.1038)
for damping in first-order BSSN.

`schwarzschild_puncture.csv` records global extrema and coordinate-volume
RMS Hamiltonian, momentum and first-order reduction residuals in the
analysis box for $r\ge 0.5$. Quadrature includes the spatial Jacobian.
The last combines $A_i-\partial_i\log\alpha$ and
$P_i-\partial_i\log\phi$. The diagnostic operator differentiates
the full physical fields independently, using the bounded products
$\alpha A_i$ and $\phi P_i$ on subcells. The mask only affects diagnostics.
It stays at the initial throat radius and does not track the horizon.
The CLI stages the history in `schwarzschild_puncture.csv.tmp` and
replaces the previous CSV only after a successful run.

For a refinement test use separate output directories for
`--grid.cellsPerAxis=4`, `8` and `12` with
`--run.finalTime=100 --grid.boxLength=12 --output.interval=20`.
The CLI uses CFL 0.25. For a centered run the library also offers
`fo_ccz4::puncture::Symmetry::cubic` as the last argument to `evolve`.
It advances the same 3D operators on $x\ge y\ge z\ge 0$, filling
neighbor values by signed axis permutations at each stage. Norms use
orbit multiplicities and node counts refer to the full grid, including
the exterior buffer. This option fixes the origin by symmetry and
rejects an asymmetric seed.

On MrCharlie, the symmetry-reduced runs with $L=12M$ and CFL 0.85 gave
these coordinate-volume RMS residuals at $t=100M$. The library call was
`evolve(N, 100., 12., 0.85, &history, stride, 0., Symmetry::cubic)` with
output strides 12, 20 and 32 for the time averages.

| $N$ | Hamiltonian | Momentum | Lapse and conformal gradients |
| ---: | ---: | ---: | ---: |
| 4 | 0.009225 | 0.011246 | 0.002888 |
| 8 | 0.006668 | 0.008517 | 0.000927 |
| 12 | 0.004570 | 0.004687 | 0.000489 |

All three time-averaged norms also decreased on $25M$–$100M$. The
Hamiltonian means were 0.009240, 0.006342 and 0.005653. Halving the
step on the two coarser meshes changed the final norms by less than
0.002%. On the coarsest mesh the unrestricted run agreed within
$3\times10^{-8}$ relative at $100M$. These results apply to the stated
window and mask. The fine-grid Hamiltonian exceeded the middle-grid
value during part of the evolution. The global maximum of $|\Theta|$
at $100M$ grew with refinement (0.117, 0.325, 0.416). Incoming boundary
errors are still possible, and these three grids give only empirical
orders.

## Valencia GRHD coupled to FO-CCZ4

`grhd_flrw` evolves a homogeneous expanding ideal gas. `grhd_wave` adds a
periodic density and pressure perturbation. Both use harmonic slicing, zero
shift and units $G=c=1$. The geometry and the fluid evolve together.

```sh
cmake --build build --target octoII fo_ccz4_tests
ctest --test-dir build -R '^(Valencia|FoCcz4|Problems.Grhd)' --output-on-failure
./build/octoII --run.problem=grhd_flrw --hydro.gamma=2
./build/octoII --run.problem=grhd_wave --grid.cellsPerAxis=32 --grid.order=3
```

Each run reports the fractional change in integrated baryon mass and the
L2 norms of the matter-corrected Hamiltonian and momentum constraints.
The final nodal profiles go to `grhd_flrw.csv` or `grhd_wave.csv` unless
`--output.enabled=false`. The velocity columns contain Eulerian $v^i$.
Constraint diagnostics use periodic centered differences of cell averages
at order 1 and element-interior spatial derivatives at orders 2–4.

The initial slice has $K=-0.6$, $K_{ij}=K\gamma_{ij}/3$, $v^i=0$ and
$\gamma_{ij}=\psi^4\delta_{ij}$. The wave uses
$\psi=1+10^{-4}\sin(2\pi x)$, while the homogeneous problem uses $\psi=1$.
The Hamiltonian constraint fixes $16\pi E=-8\psi^{-5}\Delta\psi+2K^2/3$.
Rest mass accounts for three quarters of this initial energy. The
homogeneous test at $\Gamma=2$ compares with the analytic Friedmann
solution in harmonic time, $\alpha=a^3$, $\rho=\rho_0/a^3$, $p=p_0/a^6$.
For the use of homogeneous and perturbed cosmologies as numerical
relativity tests see [Macpherson et al.](https://arxiv.org/abs/1611.05447).

On MrCharlie, the order-4 homogeneous run with 12 cells and $\Gamma=2$ at
$t=0.5$ gave relative errors below $5\times10^{-13}$ in lapse, conformal
factor, density, pressure and $K$. With the order-3 wave at $t=0.25$ and
$\Gamma=5/3$, doubling the grid from 8 to 16, 32 and 64 cells reduced the
combined L2 constraint residual by a factor of about four per refinement.
The largest relative baryon mass change across those runs was
$4.85\times10^{-16}$.

### Variables and coupling

`valencia::Dg<dimensions, order>` in `include/valencia_coupled.hpp` evolves
58 spacetime fields and five conservative fluid fields per node. Initialize
`valencia::State` with FO-CCZ4 data and `valencia::fromPrimitive` on that
same geometry. The [Valencia formulation](https://doi.org/10.1086/303604)
uses $W=(1-\gamma_{ij}v^iv^j)^{-1/2}$, $D=\rho W$,
$E=\rho h W^2-p$ and $S_i=(E+p)v_i$. The stored order is
$\sqrt{\det\gamma}\,(S_x,S_y,S_z,D,E-D)$. Primitive recovery uses the
SRHD pressure solve with $|S|^2=\gamma^{ij}S_iS_j$. The ideal-gas index
`hydro.gamma` defaults to 5/3 and must satisfy $1<\Gamma\le 2$.
Exact vacuum is represented by five zeros. Other states require positive
rest density and pressure and a subluminal velocity.

At each predictor and corrector evaluation, the fluid sources use the
lapse, shift, spatial metric, their first derivatives and the extrinsic
curvature. The Einstein sources use the undensitized total energy,
momentum and stress following
[Dumbser et al., Eq. (34)](https://arxiv.org/pdf/1909.03455#page=7).
The Hamiltonian and momentum residuals include $-16\pi E$ and $-8\pi S_i$.
Setting `valencia::Parameters::fixedMetric` to true in the library holds a
stationary background fixed for test-fluid runs.

The default CPU grid is a periodic unit box in one to three dimensions. Order 1
uses a first-order finite-volume update for discontinuities. Orders 2–4
use ADER-DG in smooth cells and local subcell limiting near shocks. The
fluid update differentiates the conservative fluxes and uses one HLL flux
per face with the curved-space acoustic speeds. The spacetime update retains
the FO-CCZ4 path fluctuations.
Both Valencia solvers support the optional atmosphere described below.
These uniform grids have no AMR or checkpoint support.

## Ideal Valencia GRMHD coupled to FO-CCZ4

```sh
cmake --build build --target octoII fo_ccz4_tests
ctest --test-dir build -R '^(Grmhd|Valencia|FoCcz4|Problems.Grmhd)' --output-on-failure
./build/octoII --run.problem=grmhd_wave --grid.cellsPerAxis=32 --grid.order=3
./build/octoII --run.problem=grmhd_alfven --hydro.gamma=1.3333333333333333
```

`grmhd_wave` evolves the spacetime and gas together. It starts with the
perturbed expanding geometry of `grhd_wave`, a constant densitized normal
field and a sinusoidal transverse field. The initial magnetic energy
$B^2/2$ comes out of the initial energy budget so the same Hamiltonian
constraint holds. Magnetic pressure and tension contribute to the Einstein
sources and both constraint residuals throughout the evolution.

`grmhd_alfven` isolates the fluid update on a fixed Minkowski metric. The
right-moving circularly polarized wave has one wavelength across the box and
uses [Del Zanna et al., Eqs. (82)–(85)](https://arxiv.org/pdf/0704.3206#page=9).
It reports the magnetic-field L2 error against the exact solution. Both
runs report baryon mass drift and the L2 norm of the spatial divergence
$\partial_i(\sqrt{\gamma}B^i)/\sqrt{\gamma}$, using the same derivative
convention as the GRHD diagnostics. The CSV columns `B_x,B_y,B_z` hold
Eulerian contravariant components. `cleaning` is the undensitized scalar.

`grmhd::Dg<dimensions, order>` in `include/grmhd_coupled.hpp` uses the same
periodic grid, time integrator and equation of state as the GRHD solver.
The nine densitized fields are $(S_i,D,E-D,B^i,\Phi)$ times
$\sqrt{\gamma}$. The magnetic field absorbs $1/\sqrt{4\pi}$.
The [ValenciaDivClean flux and source split](https://spectre-code.org/structgrmhd_1_1ValenciaDivClean_1_1System.html)
propagates divergence errors at light speed. HLL uses the enclosing
coordinate light speeds. `grmhd::Parameters::damping` sets the proper-time
decay rate of $\Phi$ and defaults to 1. The auxiliary scalar carries no
stress-energy. Cleaning controls divergence errors without enforcing a
discrete zero-divergence constraint.

Recovery brackets $\rho hW^2-D$ and uses safeguarded Newton steps with a
bisection fallback. It combines the energy variable of
[Mignone and McKinney, Appendix A](https://doi.org/10.1111/j.1365-2966.2007.11849.x)
with the thermal-energy identity of [Kastaun et al.](https://arxiv.org/abs/2005.01821).
Zero field uses the GRHD pressure solver. A nonzero magnetic field requires
positive gas density and pressure. The GRHD limits on mesh, shock treatment
and restart support apply here as well.

With third-order DG, CFL 0.4 and $\Gamma=5/3$, the MrCharlie CPU runs
gave the following L2 norms. The Alfvén wave ended at $t=0.5$ and the
coupled problem at $t=0.25$. In curved spacetime the lapse terms in the
cleaning flux and source cancel to discretization accuracy. The flat
Alfvén wave had zero measured magnetic divergence at all four resolutions.

| Cells | Alfvén field error | Coupled Hamiltonian | Coupled momentum | Coupled magnetic divergence |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 1.1544e-2 | 6.2326e-4 | 3.1920e-4 | 9.7241e-8 |
| 16 | 1.8109e-3 | 1.6005e-4 | 8.1510e-5 | 9.5219e-8 |
| 32 | 2.5329e-4 | 3.8997e-5 | 2.0177e-5 | 3.4760e-8 |
| 64 | 3.2499e-5 | 9.5235e-6 | 5.0108e-6 | 9.9369e-9 |

## Shock limiting and atmosphere for both Valencia solvers

```sh
ctest --test-dir build -R '^(Valencia|Grmhd|FoCcz4|Problems.Gr(hd|mhd))' --output-on-failure
./build/octoII --run.problem=grhd_shock --grid.order=3
./build/octoII --run.problem=grmhd_shock --grid.order=4
./build/octoII --run.problem=grmhd_wave --hydro.atmosphereDensity=1e-6 \
  --hydro.atmospherePressure=1e-8 --hydro.maxMagnetization=100
```

The shock tubes run on fixed Minkowski space to $t=0.1$ by default. They
require a multiple of four cells. Initially the central half of the domain
has $(\rho,p)=(1,1)$ and the outer quarters have $(0.125,0.1)$. The gas
is at rest. The two jumps are mirror images so the boundaries can remain
periodic. The relativistic Sod tube defaults to $\Gamma=1.4$. The Balsara 1
tube uses $\Gamma=2$ and $B=(0.5,\pm1,0)$ with positive transverse field
in the middle. Both accept `--hydro.gamma` and write final nodal CSV files.

Orders 2–4 use local subcell limiting by default. The shock sensor compares
relative jumps in pressure, densitized mass and energy above rest mass, plus
energy-scaled momentum and magnetic jumps. `--hydro.shockThreshold` defaults
to 0.2 and accepts values in $(0,1]$. Smaller values trigger more limiting.
For a gamma-law gas the sensor checks adjacent nodes and faces, then includes
one layer of face neighbors. For BSk24 it compares the two traces across
each face and flags only the two adjoining elements. This keeps steep,
continuous hydrostatic gradients out of the shock sensor.

Both GRHD and GRMHD check each space-time prediction before applying floors.
When primitive recovery fails but the predicted nodal masses are positive,
the limiter contracts all conserved fields by one factor toward the
Lobatto-weighted element mean. It checks each candidate in the local metric
and rechecks all nodes at the final factor. This adapts the
[DG pointwise scaling idea](https://arxiv.org/html/2410.05000v1#S3.SS3.SSS2)
to recovery with the selected EOS. The contraction preserves the quadrature
mean. Atmosphere and cold-curve corrections are separate operations.

If a prediction fails this check, only that element retries from its original
state with first-order HLL subcells, before any face flux has been applied.
This follows the local correction principle of
[AthenaK](https://arxiv.org/html/2409.10384v1#S3).
As in [Fambri et al.](https://arxiv.org/abs/1801.02839), smooth elements
retain DG. Shock and fallback elements use [Lobatto subcells](https://arxiv.org/abs/2008.12044)
of widths $h w_i/2$ and share a single exterior HLL flux with their neighbors.
Completed steps also undergo conservative rescaling if necessary. A repaired
element uses subcells on the next step. An unrecoverable interior or nonpositive
mean mass can still require a smaller timestep. `--hydro.valenciaLimiter=false`
disables these safeguards for comparison. Order 1 always uses finite volumes.

The optional static atmosphere is available at every order, including on
dynamical spacetime. Like [Fields et al.](https://arxiv.org/pdf/2409.10384#page=4),
we set sufficiently dilute gas at rest and allow magnetic support for the
density floor. Supply positive proper density and pressure floors together
in code units. Outside the TOV tests both default to zero, preserving exact
vacuum. For GRMHD, a positive `--hydro.maxMagnetization` raises the local density floor to at
least $\gamma_{ij}B^i B^j/\text{maxMagnetization}$. Its default is zero.
At or below `--hydro.atmosphereCutoff` times the local floor (default 1.01,
minimum 1), the gas resets to that density and the floor pressure at zero
Eulerian velocity. Above this threshold a pressure floor preserves density
and velocity. Both operations preserve the stored magnetic and cleaning
fields. A failed recovery at high conserved density still raises an error
if conservative limiting cannot repair it.

`grid.statistics()` and the run summary count limited cell updates, rescaled
cells and atmosphere changes. `atmosphere_mass_change` and
`atmosphere_energy_change` are signed integrals of the changes to densitized
$D$ and $\tau$ from initialization and completed steps. Temporary predictor
corrections are excluded. `corrected_relative_mass_change` measures the drift
since initialization after subtracting subsequent floor corrections.

On MrCharlie with 64 cells, orders 2, 3 and 4, CFL 0.4 and the default
threshold, the two tubes reached $t=0.1$ with absolute relative baryon mass
drift below $5\times10^{-15}$. The limiter selected 10.9–20.0% of the
cell updates. No rescaling or atmosphere was needed. The order-3 coupled
magnetized wave and Alfvén wave above triggered no limiting at any of the
four resolutions.

## TOV stars with dynamical FO-CCZ4

See [uniformly rotating stars](docs/rotating_star.md) for the axisymmetric
`grhd_rotating_star` solver, spin parameter and frame dragging.

```sh
cmake --build build --target octoII fo_ccz4_tests
ctest --test-dir build -R '^(Tov|FoCcz4Box|Problems.Tov_)' --output-on-failure
./build/octoII --run.problem=grhd_tov --output.interval=1 --hydro.shockThreshold=0.95
./build/octoII --run.problem=grmhd_tov --output.interval=1 --hydro.shockThreshold=0.95
```

Both tests evolve the matter and all 58 FO-CCZ4 fields on a 3D Cartesian
grid with harmonic slicing and zero shift. The initial data use the
[Einstein Toolkit TOVSolver model](https://einsteintoolkit.org/thornguide/EinsteinInitialData/TOVSolver/documentation.html)
in units $G=c=M_\odot=1$. The cold star has $p=100\rho^2$, total fluid
energy density $e=\rho+p$, and $\rho_c=1.28\times10^{-3}$. The evolution
uses the gamma-law gas with $\Gamma=2$. The radial solver integrates
$R^2$, $m/R$, and $\log(r/R)$ using the log-enthalpy formulation of
[SpECTRE's TovSolution](https://spectre-code.org/classRelativisticEuler_1_1Solutions_1_1TovSolution.html).
It locates the surface at $h=1$ and matches to isotropic Schwarzschild there.
The lapse satisfies $\alpha h=\alpha_s$ inside the star. The spatial
metric is conformally flat, $\phi=r/R$, with zero extrinsic curvature and
analytic first derivatives of the lapse and conformal factor. The integrated
star has gravitational mass 1.40016, areal radius 9.58562 and isotropic
radius 8.12514.

`grmhd_tov` adds a weak poloidal field to this spherical solution. Following
[GRaM-X](https://doi.org/10.1088/1361-6382/acf2d9) and
[Deppe et al.](https://arxiv.org/abs/2109.12033), we confine the seed
vector potential to the high-pressure interior. Write $a=0.04p_c$,
$q=p-a$ and $s=q/a$. We use $A_i=C(-y,x,0)q^2 w(s)$ with $C$ chosen for
an orthonormal central field of $10^{-4}$. The rising half of a
[Planck taper](https://arxiv.org/abs/1003.2939) gives

$$
w(s)=\begin{cases}
0 & s\le 0,\\
[1+\exp(1/s-1/(1-s))]^{-1} & 0<s<1,\\
1 & s\ge 1.
\end{cases}
$$

The taper joins both constant branches with all derivatives zero.
We differentiate the tapered potential, including the term from $w'$.
This removes the derivative jump in the magnetic field at $p=0.04p_c$
and preserves the previous analytic field for $p\ge0.08p_c$. Following
[SpECTRE's poloidal prescription](https://spectre-code.org/classgrmhd_1_1AnalyticData_1_1InitialMagneticFields_1_1Poloidal.html),
we evaluate $B^i=(\nabla\times A)^i/\sqrt{\gamma}$ analytically using
$\partial_i p=-(e+p)\partial_i\log\alpha$ from the spherical TOV profile.
Here $e$ includes the rest mass. Each position has the same field on every
mesh, with no grid-dependent normalization.

The continuum field is solenoidal. The DG divergence of its nodal
interpolant has truncation error. The previous cellwise numerical curl
gave roundoff-level discrete divergence at initialization, but changed
the field itself with resolution. The magnetic energy perturbs the
initial Hamiltonian constraint. The star responds dynamically because the
underlying TOV model has no magnetic support.

The default is a short evolution to $t=0.25$ in a cube of side 32, with
12 cells per axis, order 3 and CFL 0.25. Use an even cell count of at least
four and order 2, 3 or 4. The outer faces copy the interior trace, so
choose `--grid.boxLength` large enough to keep boundary effects away from
the star for the duration of interest. The numerical atmosphere starts at
$\rho=10^{-10}$, $p=10^{-18}$. Override both floors together using the
Valencia controls above.

Both TOV drivers use a well-balanced update by default. Following
[Dumbser et al.](https://arxiv.org/abs/2307.06629) and
[Gaburro et al.](https://arxiv.org/abs/2108.02960), we prescribe a
stationary state $U_*$ and evolve with the difference of discrete residuals
$L_h(U)-L_h(U_*)$. Here $U_*$ is the spherical star with the same
atmosphere and projection as at initialization, with zero velocity and
magnetic field. The poloidal seed and its gravitational effects evolve
freely. Use `tov::Balance::standard` in `tov::evolve` for the original
operator. Other problems retain the standard update unless they explicitly
supply a continuous stationary reference to `Dg::stepBalanced`.

The ADER predictor and corrector subtract the residual of the densitized
flux divergence, gravitational sources and matter-coupled FO-CCZ4 evolution.
The reference traces coincide on shared Lobatto faces, so the strong-form
interface fluctuations already vanish there. A troubled cell subtracts
the residual of the same first-order HLL subcells used for its update,
including on a failed predictor retry. Each face still has one shared
numerical flux. We resample the radial profile per element and reuse one
element of residual storage throughout the sweep.

Preserving the exact equilibrium cannot measure the order of accuracy.
`ValenciaShock.BalancedMappedEntropyWavesConvergeAtThirdOrder` advects
a smooth entropy wave on a fixed metric in the coordinate
$X=x+0.1\sin(2\pi x)/(2\pi)$. The nonuniform Jacobian produces a
momentum source. The analytic density is
$1+0.04\sin(2\pi(X-0.3t))$ with constant pressure and physical velocity,
and a longitudinal magnetic field for GRMHD. With order 3 at $t=0.125$,
the proper-volume $L^1$ density error gave orders 2.96 and 2.99 for GRHD
and 2.72 and 2.92 for GRMHD on 32, 64 and 128 elements. Both used DG
throughout. This checks smooth perturbations separately from stellar
surface effects and the response to the magnetic seed.

The following gamma-law results used the earlier **standard** operator
and the grid-dependent numerical curl for GRMHD.
The commands above raise the limiter threshold to 0.95. On the default
order-3, 12³ grid at $t=0.25$ this kept the relative
central density changes to +0.0096% (GRHD) and +0.0107% (GRMHD) and
retained 96.7% of the electromagnetic energy. The final magnetic divergence
RMS increased from $3.89\times10^{-8}$ at the usual Valencia threshold
of 0.2 to $4.45\times10^{-8}$ at 0.95. Both runs kept the same
atmosphere and continued to use subcells near the surface. The threshold
comparison is specific to this star, mesh and duration.

`grhd_tov.csv` and `grmhd_tov.csv` contain initial and final diagnostics.
A positive `--output.interval` adds samples every specified number of steps.
The central density and lapse average the eight traces at the origin.
The cumulative counts track subcell updates (`limited_cells`), completed
element rescalings (`rescaled_cells`), individual predictor slice rescalings
(`predictor_rescales`, including discarded attempts) and retries from the
original state (`predictor_fallbacks`, included in `limited_cells`).
The reported mass and radii describe the original spherical solution.
`baryon_mass` is the evolving volume integral of densitized $D$.
The corrected mass change subtracts atmosphere corrections after
initialization and includes any net flux through the open faces.
Constraint and magnetic divergence norms are coordinate-volume RMS values.
`em_energy` integrates Eulerian electromagnetic energy over proper volume.
These tests track numerical drift and field retention over a short interval.

At $t=0.25$ on MrCharlie, the same operator and numerical curl with
`--hydro.shockThreshold=0.2` gave the following central density decreases. The last column gives the
fraction of initial electromagnetic energy remaining in the magnetized run.

| Order | GRHD 8³ | GRHD 12³ | GRMHD 8³ | GRMHD 12³ | EM energy retained, 12³ |
|---|---:|---:|---:|---:|---:|
| 2 | 2.29% | 1.94% | 5.92% | 4.57% | 80.7% |
| 3 | 2.39% | 1.72% | 5.48% | 3.82% | 81.6% |
| 4 | 1.64% | 1.14% | 3.62% | 2.48% | 86.8% |

Across these twelve runs the absolute corrected relative baryon mass drift
was below $1.4\times10^{-12}$. The initial magnetic divergence RMS was
below $5\times10^{-22}$. These coarse grids resolve the magnetic seed
differently, especially at order 2. The evolution is dissipative and the
short runs do not establish long-term stability.

### BSk24 neutron stars

Both TOV problems accept a cold [BSk24 crust and core](docs/BSK24.md)
with a gamma-law thermal extension. The original polytrope remains the
default. For the hybrid EOS, `hydro.gamma` sets $1<\Gamma_{\rm th}\le2$
and defaults to 1.75. For example,

```sh
./build/octoII --run.problem=grhd_tov --hydro.eos=bsk24
./build/octoII --run.problem=grmhd_tov --hydro.eos=bsk24 --hydro.gamma=1.75
ctest --test-dir build -R '^(BSk24|Tov|Problems.Tov_)' --output-on-failure
```

The radial integration uses the cold pressure and total energy density
$e_c=\rho(1+\epsilon_c)$. It analytically inverts $\log h_c$ on each
segment. The equilibrium is independent of the thermal index. The default
central density $0.00109478934$ gives $1.4\,M_\odot$ and an areal radius
of 12.575 km. To generate a sequence in C++, construct `tov::Profile(eos, rhoC)` with
`valencia::Eos const eos{1.75, true};` and central rest density in code units.

For a comparison with [CompOSE table 253](https://compose.obspm.fr/eos/253),
we solved for the central density at each of the 110 masses in the supplied
`eos.mr` file between 0.8 and 2.2 solar masses. The areal radii differed by
12.0 m RMS and at most 19.1 m. The regression test samples four masses from
that sequence with a 50 m tolerance.

The evolution uses $P=P_c+P_{\rm th}$ with

$$
P_{\rm th}=(\Gamma_{\rm th}-1)\rho(\epsilon-\epsilon_c),\qquad
c_s^2=\frac{\rho P_c'+\Gamma_{\rm th}P_{\rm th}}{\rho(1+\epsilon)+P}.
$$

Both solvers recover the primitives with a safeguarded scalar solve for
$\rho h W^2-D$ in the Eulerian frame, following
[Mignone & McKinney (2007), Appendix A](https://arxiv.org/abs/0704.1679).
When the thermal energy undershoots zero, the atmosphere pass can raise
the energy to the cold curve at fixed rest mass, momentum and magnetic
field, following the physical bounds in
[Kastaun et al. (2021)](https://arxiv.org/abs/2005.01821).
This change contributes to the atmosphere energy diagnostic. A low-density
reset uses the greater of the configured pressure floor and the local cold
pressure. States above the causal table limit are rejected.

The order-3 BSk24 runs to $t=2$ used a box of side 32, CFL 0.25 and
$\Gamma_{\rm th}=1.75$. To reproduce the tapered seed results, run
`grmhd_tov` above with `--grid.cellsPerAxis=N --grid.order=3 --run.finalTime=2`
and `--hydro.shockThreshold=0.2`. Use `--output.interval=1` to record
every step. The GRMHD runs measure the signed central density change
$10^6[\rho_c(t)/\rho_c(0)-1]$ in parts per million (ppm) with the
well-balanced update. The two earlier baselines below used a quadratic
cutoff without the taper. The divergence RMS and energy retention in this
table refer to the untapered analytic curl.

| Elements per axis | Steps | Numerical curl (ppm) | Analytic curl (ppm) | Initial divergence RMS | EM energy retained |
|---:|---:|---:|---:|---:|---:|
| 8 | 28 | −2.23832 | −1.87851 | 5.614e−7 | 86.35% |
| 12 | 41 | −4.83424 | −3.60935 | 2.675e−7 | 95.93% |
| 16 | 55 | −5.46072 | −4.05360 | 1.956e−7 | 98.20% |
| 20 | 68 | −5.41294 | −4.01541 | 1.370e−7 | 99.65% |
| 24 | 82 | −5.20325 | −3.90311 | 1.020e−7 | 99.96% |
| 32 | 109 | −4.76205 | −3.75671 | 7.338e−8 | 99.98% |

All six analytic runs on Sagan started with the same peak field of
$10^{-4}$ to roundoff. At 24 and 32 elements per axis the numerical curl
had overshot this target by 9.19% and 5.60%, respectively. Across the six
analytic runs the peak absolute relative baryon mass change was below
$1.2\times10^{-13}$ after subtracting atmosphere corrections.

In the earlier unmagnetized GRHD runs on MrCharlie at 8, 12, 16 and 20
elements per axis, the central density, lapse and baryon mass stayed
unchanged at every step. The discrete Hamiltonian constraint retained its
initial truncation error. The independent zero-field GRMHD regression also
checks all fluid and spacetime components against the stationary state.

For the seeded star the continuum response can be nonzero. To estimate
self-convergence, let $d_N$ be the signed density change on an $N^3$ grid.
Solve for $p$ from

$$
\frac{d_a-d_b}{d_b-d_c} =
\frac{a^{-p}-b^{-p}}{b^{-p}-c^{-p}}.
$$

For the history comparison, replace each difference on the left by its
time RMS, integrating the squared difference of piecewise linear histories
on the union of both sets of time steps. For the untapered curl on 8, 12
and 16 elements per axis the endpoint ratio was 3.896 ($p=2.86$) and the
history ratio was 3.973 ($p=2.91$). A third-order error predicts 4.108.
The endpoint differences reverse sign in the 12, 16, 20 triplet. From
16 to 20 to 24, the absolute endpoint differences grow from 0.0382 to
0.1123 ppm. The corresponding history differences grow from 0.0217 to
0.0577 ppm RMS.

At 20, 24 and 32 elements per axis, third order predicts a ratio of
1.259. The measured endpoint ratio is 0.767 ($p=0.82$) and the history
ratio is 0.723 ($p=0.56$). Using only the 15 shared output times, including
both endpoints, also gives $p=0.56$ for the history. On the wider 16, 24,
32 triplet the ratios are 1.028 and 0.993 against a prediction of 4.108.
These grids show no consistent third-order self-convergence in central
density. The untapered field has a derivative jump at the pressure
cutoff. Subcell updates also vary across the three finest grids (4304, 96
and 224), with no predictor retries. This study cannot isolate which
effects control the rate.

With the smooth taper on MrCharlie, the same six GRMHD runs reached
$t=2$ with initial peak field $10^{-4}$ to roundoff. The untapered
$8^3$ control reproduced the previous central density and diagnostics
byte for byte. All six tapered runs had zero predictor fallbacks and a
peak absolute relative baryon mass change below $1.2\times10^{-13}$
after atmosphere corrections.

| Elements per axis | Steps | Tapered curl (ppm) | Initial divergence RMS | Final divergence RMS | EM energy retained | Subcell updates |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 28 | −1.878492 | 5.607e−7 | 4.617e−7 | 86.35% | 1424 |
| 12 | 41 | −3.609395 | 2.780e−7 | 2.298e−7 | 95.54% | 2976 |
| 16 | 55 | −4.053604 | 2.037e−7 | 1.796e−7 | 98.15% | 4880 |
| 20 | 68 | −4.015405 | 1.473e−7 | 1.180e−7 | 99.66% | 3920 |
| 24 | 82 | −3.903109 | 1.222e−7 | 8.481e−8 | 99.95% | 160 |
| 32 | 109 | −3.756712 | 1.142e−7 | 5.536e−8 | 99.98% | 192 |

Smoothing the cutoff did not restore third-order self-convergence.
The 8, 12, 16 triplet still gives $p=2.86$ at the endpoint and $2.91$
over the history. The endpoint differences change sign around 16.
On 20, 24, 32 the taper changed each endpoint by less than $10^{-6}$ ppm.
The successive absolute differences are 0.11230 and 0.14640 ppm, giving
a ratio of 0.767 ($p=0.82$). The history differences are 0.05774 and
0.07989 ppm RMS, giving 0.723 ($p=0.56$). Using just the 15 common times
also gives $p=0.56$. Both ratios fall short of the third-order prediction
of 1.259. These measurements do not identify the remaining source of error.

The remaining BSk24 comparisons below used the earlier numerical curl
in GRMHD. With `--hydro.shockThreshold=1` and positivity checks still active,
GRHD again showed zero drift at 8, 12 and 16 elements per axis.
The seeded changes were $-2.24754$, $-4.83305$ and $-5.46072$ ppm.
This gives $p=3.01$ at the endpoint and $p=2.96$ for the histories.
Only the default threshold was run at 20 elements per axis.

The earlier **standard** operator gave the following signed changes in
**percent**.

| Elements per axis | Steps | GRHD | GRMHD |
|---:|---:|---:|---:|
| 8 | 28 | −11.5534% | −20.1308% |
| 12 | 41 | −3.4018% | −10.9583% |
| 16 | 55 | +0.3047% | +0.9000% |
| 20 | 68 | +0.1366% | +0.1349% |

The magnitude decreases but the sign changes between 12 and 16 elements
per axis. For a leading error proportional to $N^{-3}$, the ratio of the 8-to-12
difference to the 12-to-16 difference should approach 4.108. At $t=2$
it is 2.199 for GRHD and 0.774 for GRMHD. From 16 to 20 elements per axis the
apparent orders based on absolute drift are 3.60 and 8.51, respectively.
These grids do not establish third-order convergence. The magnetic seed
also perturbs the equilibrium, so the GRMHD drift can include physical
evolution. The largest absolute relative baryon mass change after
subtracting atmosphere corrections was $3.36\times10^{-9}$.

Raising only `--hydro.shockThreshold` to 1 kept the positivity checks active.
For 8, 12 and 16 elements per axis, respectively, the central density changes
were +0.2275%, +0.3587%, +0.2191% for GRHD and −0.0720%, +0.4086%, +0.2601%
for GRMHD. These endpoint errors are nonmonotonic. The time RMS of the
relative changes, integrated using piecewise linear interpolation between
successive steps, fell from 0.1626% to 0.1011% for GRHD and from 0.1828%
to 0.1180% for GRMHD over the last refinement. The corresponding orders
are 1.65 and 1.52.

This closure adds approximate shock heating to a cold beta-equilibrium curve.
It does not return a temperature or evolve the electron fraction.

## Visualization and restart

The Newtonian Sod driver writes `X.<cycle>.silo` initially and after each
completed step.
Open `X.visit` in VisIt to follow the series. Each uniform snapshot contains one
rectilinear mesh, the cycle and double-precision simulation time, and one
zone-centered scalar per DG mode. For example, `rho_0` is the cell mean and
`rho_1` is the next density coefficient. Higher modes are coefficients of the
local polynomial. The viewer displays each coefficient separately.

With output enabled, checkpoint-capable hydro and MHD drivers normally
write `<prefix>.<cycle>.chk.h5` every 100 steps and at completion.
The uniform Shu–Osher benchmark, finite-volume MHD reference cases
and GRHD and GRMHD examples do not write these checkpoints. A nonzero
interval other than the default is rejected on unsupported paths.
Leaving it at 100 does not indicate restart support. Newtonian runs
use `X` for Sod and the problem name otherwise.

For fixed Newtonian ideal-gas problems omit `--hydro.gamma` or specify
the problem's value. Sod uses 5/3 (`--hydro.gamma=1.6666666666666667`),
while implosion and the advected square use 1.4.

New Euler checkpoints record `hydro.fuShuThreshold` when applicable.
Moving-gas FLD also checks mesh, regrid and dual-energy settings. Repeat
the original settings on restart. Readers accept older files without
these extra attributes but cannot verify omitted values.

If a writer stops unexpectedly, OctoII can reclaim a temporary output
with a matching ownership record after the writer releases its lock.
If recovery is refused, check for a live writer first. Once all writers
have stopped, move any unrecognized temporary file and its lock aside
before retrying. Keep the last complete checkpoint.

SRHD uses `srhd_<problem>` for snapshots and checkpoints. The conserved
fields are `S_x`, `S_y`, `D` and `E_minus_D`. Resume with the same
`--run.mode=srhd` and `--hydro.gamma`. The reader checks the stored gamma
(`fluid_gamma` for uniform grids or `gamma` for patches) and validates the
relativistic state before accepting the restart. Patch restarts also
require the same base width, level limit and refinement parameters.
HLL and HLLC share a checkpoint format. Restarts also default to HLLC.
Set `--hydro.srhdSolver=hll` on restart to continue an HLL run with HLL.
Use `--checkpoint.interval=0` to disable checkpoint writes. For example,
run the following commands in a directory reserved for this simulation.

```sh
APEX_DISABLE=1 ./build/octoII --checkpoint.interval=25 --hpx:bind=none
APEX_DISABLE=1 ./build/octoII --checkpoint.restart=X.25.chk.h5 --hpx:bind=none
```

For other hydro runs, repeat the original problem selection alongside the
checkpoint path, for example `--run.problem=sedov --checkpoint.restart=sedov.100.chk.h5`.
The file records the grid and fields but does not identify the initial condition.
Restart resumes at the saved cycle and time without reinitializing
the solution. It rewrites the snapshot at that cycle and replaces later entries
in the corresponding `.visit` file. A fresh run starts a new series. Replaying
a run can overwrite files with the same cycle numbers, so use a separate output
directory to keep both runs.

Patch snapshots expose a Silo multimesh with one block per active leaf
and a multivariable for each field and mode. Fixed blocks are rectilinear.
Rotating blocks use curvilinear coordinates and inertial Cartesian momentum
components at the snapshot time. The modal basis follows the mesh.

Patch checkpoints store the level and the lower and exclusive upper indices
of each patch in `patches`. The shape of each field is `[mode, concatenated cell]` with
the final spatial coordinate varying fastest within each patch. Version 2
records dimensionality, layout and block size for fixed meshes. Rotating
unit-scale runs write version 3 with the angular velocity and momentum modes in the
rotating basis. Restart requires the same `grid.omega` components. The reader
also accepts version 1 files from 2D patch runs. To resume, repeat the original mesh,
refinement and gas settings and use `--checkpoint.restart=<file>`.
Checkpoints contain synchronized states, so either integrator or time
stepping mode can continue a saved state.

The uniform HDF5 checkpoint stores a dataset per conserved field with shape
`[mode, x, y, ...]`. Every mode uses the solver's native precision and cell
order. Root attributes record the format version, field count, cell width,
order, degree convention, quadrature rule, cycle and time. Restart requires
matching metadata, field names, data types and dataset dimensions. The reader
rejects nonfinite coefficients in any mode before replacing the current state.
Uniform Euler checkpoints now use version 2 and require the same adiabatic
index and both dual-energy switches. Version 1 files with `tau` remain readable,
but they lack the metadata needed to check those settings.
Euler checkpoints from before the addition of `tau` lack this field and cannot
be restarted with the dual-energy solver. Checkpoints made with Gauss–Legendre
transport also fail the quadrature check. The next step recomputes the CFL
timestep and Runge–Kutta work arrays.

## Time-dependent manufactured solution

For [composable physics tests](tests/mms/README.md), build `mms_physics` with
`-DOCTOII_BUILD_PHYSICS_MMS=ON` and the recursive hpxfft submodule.
Run `--physics=single --check` first, then `--physics=coupled --check` or
select a combination such as `--physics=hydro+gravity`. These tests use a
second-order harness. The DG refinement study below has its own driver.

The recorded refinement and diffusion results used Gauss–Legendre transport.
The solver now uses Gauss–Lobatto points for transport, manufactured forcing
and nodal gas–radiation exchange. Initial projection uses interior
Gauss–Legendre points.

The [refinement results](benchmark/results/mms_convergence.csv) use the same
periodic Fourier profile on 8³, 16³ and 32³ cells of the unit cube. FFTW3
generates the space-time coefficients once from seed 519. The forcing uses
analytic derivatives evaluated at each Runge–Kutta stage. The smooth problem
uses total-degree DG, matching time order, CFL factor 0.8 and no shock limiter.

```sh
APEX_DISABLE=1 ./build/mms_convergence --fields --check --hpx:bind=none > mms.csv
```

For `mms_convergence`, use `--mode=hydro`, `--mode=radiation` or `--mode=coupled` and `--order=1`
through `--order=4` to select cases. Hydro and radiation share a single
timestep set by the tighter CFL bound. With reduced light speed, the MMS
driver keeps the full-speed radiation timestep bound because the prescribed
time dependence of the forcing is unchanged. Transport and exchange still
use the requested reduction factor. The coupled study uses explicit
transport and manufactured forcing, with implicit mixed-frame exchange.
Order one uses [ARS(1,1,1), equation 2.3](https://arxiv.org/pdf/1210.4761#page=4).
It advances transport and forcing from the old state, then applies
`solveImplicitRadiation` to the updated cell means for the full timestep.
Orders 2–4 solve each nonzero diagonal stage at the Lobatto points with
step `a_ii dt` and project the resulting exchange rate onto the DG modes.
The fixed means are `kappa = 0.2` and `chi = 0.4`, with the molecular
weight chosen to give equilibrium energy `(e/rho)^4` in code units.

Order two uses
[Giraldo, Kelly and Constantinescu's ARK2, equation 3.10](https://web.cels.anl.gov/~emconsta/Repository/Papers/Giraldo_et_al_SISC_2013_Final.pdf#page=5).
Orders three and four use [Kennedy and Carpenter's ARK3 and ARK4](https://ntrs.nasa.gov/citations/20010075154).
The four pairs require 1, 2, 3 and 5 local solves per point per timestep.
The [previous explicit results](benchmark/results/mms_coupled_explicit.csv)
use the same profile and grids. The explicit fourth-order method has a
larger stability coefficient and took 9 steps on the finest grid, compared
with 53 for ARK4. Cell optical depth is at most 0.05 in this study, so it
does not establish accuracy in the optically thick diffusion limit.

Errors compare the reconstructed polynomial with the exact solution at
five independent Gauss–Legendre points per axis after evolution. The aggregate relative L2 norm
divides the Euclidean norm of all field errors by that of the exact fields,
with both squared norms integrated over the cube. The table gives
`log2(error16 / error32)` at time 0.05. The optional `--check` flag requires
each aggregate L2 rate to reach at least the requested order minus 0.5.
Checking a rate requires at least two grids, so use `--max-width=16` or
`--max-width=32` with `--check`. A single 8³ run can report errors only.

| Order | Hydro | Radiation | Coupled |
| ---: | ---: | ---: | ---: |
| 1 | 0.987 | 0.986 | 0.986 |
| 2 | 1.887 | 1.950 | 1.913 |
| 3 | 2.887 | 2.999 | 2.938 |
| 4 | 3.883 | 4.013 | 3.944 |

## M1 interface flux

Choose the solver at compile time with `RadiationState<T, dimensions, solver>`.
The default is `RiemannSolver::hll`. As with Euler, pass the corresponding
state template to `HyperSubgrid` to select a solver for all its faces.

| State template | Solver |
| --- | --- |
| `RadiationStateLLF` | Local Lax–Friedrichs using the largest absolute M1 speed on either side |
| `RadiationStateHLL` | HLL using the outer M1 waves |
| `RadiationStateHLLC` | HLLC with a middle wave carrying transverse radiation flux |

The HLLC flux follows [Melon Fuksman & Mignone (2019), §3.3, equations 43–55](https://arxiv.org/pdf/1903.10456#page=7).
It matches radiation pressure and normal radiation velocity across the contact.
The solver uses HLL for separating free-streaming beams, an indeterminate
or out-of-bounds contact speed, or cell optical depth `tau > 1`. Each SIMD
lane makes this choice independently.

## Gray M2 transport

[`radiation::M2`](include/m2_closure.hpp) stores nine independent components
`(E, Hx, Hy, Hz, Pxx, Pxy, Pxz, Pyy, Pyz)` with `Pzz = E - Pxx - Pyy`.
The unit-speed flux along axis d consists of `H[d]`, `P[:,d]` and the five
independent components of `Q[:,:,d]`. Use `closeM2(u)` once and reuse
`m2Flux(u, q, d)` in all directions. This is a three-dimensional angular
closure even in a slab.

Following [Monreal & Frank, equations 14–15](https://arxiv.org/pdf/0812.3063#page=5),
the angular energy is proportional to a positive quadratic raised to power
−4. For the basis `m = (1,x,y,z,xx,xy,xz,yy,yz)` on the unit sphere, the
[solver](src/m2_closure.cpp) matches the normalized moments by damped Newton
iteration on the convex dual. It uses the same positive quadrature weights
for the moments, the Hessian with weights `4w/(m·α)^5`, and Q. By symmetry
and `Q_ijj = H_i` only seven third moments need angular integration.
Antipodal pairs share work. The angular tables use linear storage in the
latitude count, with no angular arrays per cell.

The default rule has 64 Gauss–Legendre latitudes and 128 azimuths.
`-DOCTOII_M2_LATITUDES=N` selects an even N with 2N azimuths for a
whole build. A coarser rule reduces cost and can exclude more narrow beams.
Vacuum and one or two exact beams have analytic closures. In the two-beam
case the rank-one angular covariance fixes the chord supporting both rays.
Other moments outside the finite angular grid's coverage or unresolved
by Newton raise `std::domain_error`. There is no fallback to M1.

### DG discretization

The two DG drivers use [`M2State`](include/gray_state.hpp) in the same
[`HyperSubgrid`](include/hyper_subgrid.hpp) as M1. The total-degree
polynomial has degree `grid.order - 1`. A single closure at each Lobatto
node supplies the weak volume derivatives and the endpoint fluxes.
The face strips hold the two contributions to a Lax–Friedrichs flux
with unit wave speed in radiation time. Each projected face flux is
shared by its two neighbors. The x-polar slab rule uses three multipliers
for axisymmetric states and the full nine for transverse structure,
following [Monreal & Frank, §3.3](https://arxiv.org/pdf/0812.3063#page=7).

For positive energy the [M2 realizability condition](https://www.cmapx.polytechnique.fr/~teddy.pichard/pdfs/M2.pdf#page=7)
requires the angular covariance `P/E − (H/E)(H/E)ᵀ` to be positive
semidefinite. At vacuum all nine components vanish. Following
[Alldredge & Schneider](https://arxiv.org/abs/1501.03660), the limiter
scales nonconstant modes toward the mean. Here a single factor for all
fields enforces this condition at matched Bernstein controls throughout
the cell. An invalid mean triggers a smaller step. The continuous
covariance test alone cannot guarantee that the angular quadrature
resolves a state. Closure failures are reported separately.

[`Scattering<order,D,true>`](include/scattering.hpp) damps H and
`P − E I/3` implicitly in each mode. At optical depth τ > 1 the DG
face penalty on E and the corresponding isotropic pressure is reduced
by 1/τ². The other jumps retain their full weights.
[`M2Exchange`](include/gray_exchange.hpp) solves the moving-material
source at each Lobatto node of each implicit stage, projects its rate
and uses those same modal increments with opposite signs and the RSLA
weights for gas energy and momentum. Only an accepted step updates the gas.

The [DG tests](tests/test_dg_m2.cpp) measure the full polynomial against
an advected beam on a separate five-point Gauss rule and check diffusion
at τ = 10⁴. The [material tests](tests/test_m2_exchange.cpp) compare the
implicit stages with exact quadrupole decay and check all four conserved
energy and momentum sums.

### First-order reference

[`transportM2`](include/m2_transport.hpp) advances disjoint input and output
arrays on a periodic Cartesian grid with x contiguous. Pass the shape,
uniform spacing and physical timestep. The unsplit first-order
Lax–Friedrichs update combines nonnegative angular factors `1 ± n[d]`
when `D ĉ dt/dx ≤ 1`, where D counts nonsingleton axes. Supplying χ applies
backward Euler scattering to H and `P − E I/3` for fixed scatterers.
For moving material leave this χ at zero and use `solveImplicitM2` below.
This standalone reference retains the full Lax–Friedrichs penalty.

## Gray M3 transport

[`radiation::M3`](include/m3_closure.hpp) appends seven components to M2,
`Qxxx, Qxxy, Qxxz, Qxyy, Qxyz, Qyyy, Qyyz`. The three traces `Qijj = Hi`
supply the rest. The P flux uses this evolved Q. The Q flux uses the
fourth moment R, with `Rijkk = Pij`. Call `closeM3(u)` once and pass the
result to `m3Flux(u, r, d)` for each direction.

The [M3 solver](src/m3_closure.cpp) extends the same gray entropy law to
a cubic denominator, following [Monreal & Frank, equations 14–15](https://arxiv.org/pdf/0812.3063#page=5).
It matches all sixteen moments with positive weights and a denominator
positive at every ordinate. The Hessian uses the same ordinates with
weights `4w/(m·α)^5`. Tracing the 49 quintic and sextic sums supplies
all lower powers. The flux cache stores nine independent R components
in multiple dimensions and seven in a slab. Set
`-DOCTOII_M3_LATITUDES=N` for an even N ≥ 4 (default 64, 2N azimuths).

The [slab solver](src/m3_slab.cpp) uses four multipliers for axial data.
It checks the two Hankel matrices for the weights `1 ± μ` following
[Schneider, Lemma 3.4](https://arxiv.org/pdf/1602.02590#page=4) and checks
the facets of the discrete moment cone. At a continuous bound it uses
the analytic ring or endpoint solution. Transverse data keep the full
angular solve in x-polar coordinates. In 3D a directional test alone can
accept impossible joint moments. A positive P3 reconstruction certifies
near-isotropic controls. Otherwise the limiter requires a positive joint
fit or a verified vacuum, one-ray or two-ray limit. Bisection targets
the grid interior because a valid analytic limit can be separated from
the grid by unresolved states. As in M2, narrow angular distributions can
fall outside the finite grid or defeat the Newton solve. A closure failure
raises `std::domain_error`. In particular, weak scattering of an exact
beam can move it into the gap between the grid and the analytic boundary.
An unresolved axial mean is reported directly since decreasing the time
step in this case moves the mean farther from the grid.

[`M3State`](include/gray_state.hpp) and [`M3Exchange`](include/gray_exchange.hpp)
share M2's modal DG operators, Bernstein rescaling, IMEX stages and RSLA
weights. A stage with negative predicted gas heat retries with a smaller
step before committing gas increments. Stationary scattering also damps
all seven Q components.
[`transportM3`](include/m3_transport.hpp) supplies the same first-order
periodic reference interface as M2. The [closure tests](tests/test_m3_closure.cpp)
include states with zero H and nonzero Q. The [DG tests](tests/test_dg_m3.cpp)
compare both counterstreaming beams with their exact translations and
integrate the squared error of all sixteen reconstructed fields using
five Gauss points per cell.

## Gray M4 transport

[`radiation::M4`](include/m4_closure.hpp) evolves 25 independent moments.
The first 16 match M3. The remaining nine are
`Rxxxx, Rxxxy, Rxxxz, Rxxyy, Rxxyz, Rxyyy, Rxyyz, Ryyyy, Ryyyz`.
The Q flux uses the evolved R, and the R flux uses the fifth moment S.
The identities `Rijkk = Pij` and `Sijkll = Qijk` recover all components
with two or more z indices. Call `closeM4(u)` once per state and pass
the result to `m4Flux(u, s, d)` in each direction.

The [entropy solver](src/gray_entropy.hpp) follows
[Monreal and Frank, equations 14–15](https://arxiv.org/pdf/0812.3063#page=6).
It fits the frequency-integrated intensity proportional to
`(α·m)⁻⁴`, with a quartic angular polynomial positive at every ordinate.
The Newton matrix uses the same polar and azimuthal rule as the moments.
Tracing the 36 degree-seven and 45 degree-eight sums supplies all lower
powers. Set `-DOCTOII_M4_LATITUDES=N` for even N ≥ 6, default 64
with 2N azimuths. Vacuum and consistent one- and two-beam states have
analytic fluxes. A finite grid can miss narrow distributions, in which
case the solver reports a domain error.

The [axial solver](src/m4_slab.cpp) fits five multipliers to
`u = (E, Hx, Pxx, Qxxx, Rxxxx)`. For continuous support on [−1,1],
[Schneider, Lemma 3.4](https://arxiv.org/pdf/1602.02590#page=4)
requires both matrices below to be positive semidefinite, with indices
starting at zero.

```text
Aij = u[i+j]                  0 ≤ i,j ≤ 2
Bij = u[i+j] − u[i+j+2]      0 ≤ i,j ≤ 1
```

Singular limits give one or two rings, or a ring and the two poles.
Interior states also need support on the discrete polar grid, tested
using the adjacent-node facets of
[Alldredge and Schneider, Appendix A](https://arxiv.org/pdf/1501.03660#page=24).
Transverse slab data use all 25 constraints in x-polar coordinates.
For nonaxial controls, a strictly positive P4 reconstruction certifies
near-isotropic states using the [spherical harmonic addition theorem](https://mathworld.wolfram.com/SphericalHarmonicAdditionTheorem.html).
Otherwise the limiter checks joint realizability with a positive fit
or an analytic beam solution.

[`M4State`](include/m4_state.hpp) stores nine independent S components
for the slab DG flux and eleven in multiple dimensions.
[`M4Exchange`](include/m4_exchange.hpp) uses the same IMEX stages and
reduced-speed conservation weights as M3. Stationary scattering relaxes
Rxxxx and Ryyyy to E/5 and Rxxyy to E/15. The remaining independent R
components decay to zero. [Periodic finite-volume transport](include/m4_transport.hpp)
uses the same isotropic target.

The CPU drivers `gaussian_pulse_m4` and `radiation_m4` support orders
1–4. The profiles include Rxxxx. First-order cases include `marshak_m4`,
`crossing_beams_m4`, `single_shadow_m4`, `double_shadow_m4` and
`line_source_m4`. The periodic cases `streaming_front_m4`,
`streaming_wave_m4` and `gaussian_diffusion_m4` also support patch AMR.
The [closure tests](tests/test_m4_closure.cpp) compare all three fluxes
against independently integrated quartic photon intensities. The
[DG tests](tests/test_dg_m4.cpp) measure convergence of all 25 fields
for counterstreaming beams.

## Optically thick radiation diffusion

For cell optical depth `tau = chi * dx`, the M1 HLL and LLF solvers multiply the
radiation energy jump by `1 / tau^2` when `tau > 1`. The DG pressure traces,
signal speeds and jumps in the three flux components are unchanged. Pass
the uniform depth to `grid.stageDerivative(dt, stage, tau)` or
`grid.subStep(dt, stage, tau)`. Omitting it uses the selected solver with
`tau = 0`.

```sh
APEX_DISABLE=1 ./build/radiation_diffusion --hpx:bind=none > diffusion.csv
```

The [diffusion study](benchmark/results/radiation_diffusion.csv) evolves
`E = 1 + 0.1 cos(2 pi (x+y+z))` on a periodic unit cube with initial
`F = -grad(E)/(3 chi)`. It uses the same total-degree DG transport and
IMEX tables as the coupled MMS. Stationary scatterers give an exact modal
implicit solve, `F /= 1 + a_ii chi dt`. The timestep stays fixed as optical
depth increases at each order and resolution. Gas motion and absorption
are absent.

The table gives the measured decay rate of the cell-average energy mode
over steps 5–8 divided by the diffusion prediction `(2 pi)^2 / chi`. All
runs use 16³ cells except the last column. The HLL control retains the
full energy jump at the same scattering rate.

| Order | HLL at 10⁴ | Attenuated at 10² | Attenuated at 10⁴ | Attenuated at 10⁵ | Attenuated at 10⁴ on 32³ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 8822.002 | 0.957928 | 0.949724 | 0.949649 | 0.987300 |
| 2 | 206.585 | 0.988809 | 0.987873 | 0.987865 | 0.996835 |
| 3 | 1.266125 | 1.000217 | 1.000303 | 1.000304 | 1.000019 |
| 4 | 0.822029 | 1.000049 | 1.000040 | 1.000041 | 1.000003 |

`--quick` checks the first-step decay, the decay over steps 5–8 and the
stored flux amplitude against the diffusion law on 16³ cells at depths
10² through 10⁵. The first-order flux update divides the transported
flux by `1 + chi dt`. At depth 10⁴ the first-step ratio is 0.974584 and
the stored flux ratio is 0.974489. Both approach the centered difference
factor `sin(q)/q` for `q = 2 pi / 16`. The later decay ratio approaches
its square, 0.949641, because both the gradient and divergence use that
difference.

## Dual energy

Following [Marcello et al. (2021), equations 9–13](https://arxiv.org/pdf/2101.08226#page=3),
Euler states store the entropy tracer `tau = e^(1/gamma)` after total gas
energy `eg`. Here `e` is thermal energy per unit volume and the Euler solver
uses `gamma = 5/3`. Initialize the tracer from the known thermal energy
before adding kinetic energy, especially in cold, fast flows.

```cpp
state.setTau(state.entropyTracer(e));
state.setEnergy(e + kinetic);
```

At a contact with uniform pressure and velocity, `e` and `tau` are constant
even if the density jumps. A volume average across that contact therefore
recovers the same pressure from `tau` on either side and in the mixed cell.

The fluxes are `tau * v` and `(eg + p) * v`. Write `r = eg - |m|²/(2 rho)`.
The two existing switches control separate decisions.

* `--hydro.dualEnergy.pressureSwitch=0.001` selects `p = (gamma - 1) tau^gamma`
  when `r <= hydro.dualEnergy.pressureSwitch * eg`. Otherwise the pressure is
  `(gamma - 1) r`. Fluxes and signal speeds use
  this same choice independently at each state.
* `--hydro.dualEnergy.updateSwitch=0.1` replaces the advected tracer with
  `r^(1/gamma)` where `r > hydro.dualEnergy.updateSwitch * Emax` at the end of
  the full Runge–Kutta step. The DG solver uses the maximum of the local
  nodal energy and the cell means in the `3^D` neighborhood, including
  the center, edges and corners. Only periodic axes wrap. It projects the
  resulting nodal tracer onto the DG basis. This step leaves all gas energy modes intact.

### Whole-cell hydro positivity

The hydro limiter requires positive cell averages of density, total gas energy
and the entropy tracer. These three conditions also suffice for positive
recovered pressure at a point. The energy branch uses a positive residual
and the tracer branch uses the positive quantity `tau^gamma`. Requiring
`r > 0` everywhere would interfere with the tracer in cold, fast flow.

After the spatial limiter, compute the [minimum Bernstein coefficient](#minimum-only-bernstein-kernels)
of each of these three scalar polynomials. For DG order `N` the
Bernstein degree is `N-1` per axis, giving `N^D` controls in
`D` dimensions. The basis is nonnegative and sums to one, so each polynomial
is bounded below throughout the closed cell by its smallest coefficient
([Titi & Garloff, §3.1, Eq. 5](https://www-home.htwg-konstanz.de/~garloff/reliable-computing-25-pp-024-037.pdf#page=3)).
The bound is sufficient and can limit a polynomial that is already positive.

For each field with mean `q0`, minimum control `b` and margin
`delta = sqrt(machine epsilon) * q0`, use `theta = 1` when `b >= delta`
and `theta = (q0 - delta) / (q0 - b)` otherwise. Multiply all nonconstant
Legendre modes of every hydro field, including momentum, by the smallest
of the three factors. This preserves the averages and moves each control
toward its field mean by the same fraction
([Zhang & Shu, §2](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf#page=12)).
After entropy synchronization, apply the Bernstein bound to the projected
tracer alone, using its new mean. The hydro limiter computes these
minima directly without storing a Bernstein control net. Output includes
`tau_0`, `tau_1`, etc.

On fixed and rotating 3D Euler patches, the spatial limiter uses
`delta = 0.1 * q0` for density. A small positive density with finite
momentum at a corner can otherwise dominate the CFL speed through
`|m| / rho`. The relative bound follows the idea of
[Rueda-Ramírez & Gassner, Eq. 9 and §5](https://arxiv.org/pdf/2102.06017#page=3).
They use a finite-volume reference state for density and pressure.
Here the reference is the cell mean and only density gets the larger margin.
The same scaling applies after coarsening and to interpolated RK traces
during subcycling. If a density control falls below the original roundoff
margin, the Newtonian DG limiter keeps only the cell means.

The hydro driver calls `applyLimiter()` after initialization and
`advanceHydro(time, finalTime)` for each step. The latter returns the
accepted step size. An invalid initial mean is an error. If an RK stage
or the final combination produces a nonpositive mean, restart from the
saved state with half the time step. This also covers order 1. The smooth
manufactured solution bypasses spatial limiting and keeps the M1 checks.

### Whole-cell M1 realizability

In code units the M1 constraints are `E > 0` and `||F||₂ ≤ E`. For each
Bernstein index, the limiter checks the vector made from the energy and
all flux components **at that same index**. The [convex hull property,
Eq. (3)](https://arxiv.org/pdf/1909.03328#page=3) then covers the entire
element in exact arithmetic. In a slab this also bounds `E ± F`. Using
control values can reduce a smooth extremum more than an exact quadratic
minimum would.

For each inadmissible control `U`, the limiter follows
`mean + theta (U - mean)` to the positive sheet of the cone. It solves
the [quadratic intersection, Eqs. (4.2)–(4.4)](https://arxiv.org/pdf/1706.10174#page=11),
using `theta` as the fraction of the deviation retained. It backs off the
intersection by a factor of `1 - cbrt(machine epsilon)`. The smallest factor
in a cell scales all nonconstant energy and flux modes together. A valid
streaming beam may attain equality. Near the boundary the limiter also
checks the reconstructed Lobatto states and falls back to the cell mean
if roundoff leaves an invalid state. SIMD lanes are independent.

The [M1 reduction](#minimum-theta-kernels-for-m1) streams each matched
control directly into the test. After rescaling, it uses the same sweep to
check the scaled controls without repeating the quadratic solve.

The checks run after projection of initial data or checkpoint loading,
before each transport derivative and on completed updates. Coupled IMEX
stages also check the inputs to local exchange. An invalid initial mean
is an error. A failed DG M1 mean during an update restores the saved
state, including the coupled gas when present, and halves the step.
Scattering substeps cover the originally requested time interval.
The separate first-order Marshak driver checks each cell after material
exchange and reports invalid moments immediately.

## Implicit gas–radiation exchange

`solveImplicitRadiation` takes `uR = (F/c, Er)` and `uG = (rho v, Eg)`.
It advances one backward Euler step with frozen opacity means. The
[OctoTiger M1 solver](https://github.com/STEllAR-GROUP/octotiger/blob/5a919c966e6a9e9f2bb7fa12b9386045d795858a/octotiger/radiation/source_solve.hpp)
iterates momentum at each trial radiation energy and safeguards Newton
steps with a bracket. The source limits the absorbing part of the flux
mean for streaming radiation and retries with common absorption if needed.

With `B = aR T^4`, `g = β·H`, absorption κ and extinction χ, the M1
gas energy source divided by c through second order is

```text
κ(E − B)(1 + β²/2) + (χ − 2κ)g + (κ − χ)(β² E + β·P·β).
```

The [factored four-force](include/radiation_exchange.hpp) agrees with
[He et al., equations 3–4](https://arxiv.org/pdf/2404.08247#page=2)
through that order. The last term participates in the leading balance in
dynamic diffusion even when the material is nonrelativistic. With
`P = (h − E) I + H Hᵀ/h`, the implementation groups the work with the
drag so both vanish at `H = h β`. A boosted isotropic blackbody then
has `E/B = (1 + β²/3)/(1 − β²)`. Tests cover that equilibrium and
relaxation toward it with unequal means at full and reduced light speed.

For M2 the [material solver](src/m2_transport.cpp) takes the first three
angular moments of [Jiang's gray collision operator, equations 2–8](https://arxiv.org/pdf/2102.02212#page=3).
With Lorentz factor L, `J = L²(E − 2g + β·P·β)`, `A = κB + (χ − κ)J`,
and `D = ⟨nnᵀ/[L(1 − n·β)]³⟩/L` (uniform angular average), the radiation
rates divided by 𝑐̂ are

```text
E    L [A   − χ(E − g)]
H    L [A β − χ(H − P β)]
P    L [A D − χ(P − Q·β)].
```

The cell iteration solves a monotone quartic for the heat, updates the
five independent pressure entries and reevaluates Q. It uses momentum
and energy conservation to eliminate the gas variables. For unequal
means the contraction `ΔE − β·ΔH = 𝑐̂ dt κ(B − J)/L` avoids cancellation
of stiff scattering terms. A failed closure or nonlinear solve leaves the
input cell unchanged. The material uses a Newtonian kinetic energy and
an ideal-gas temperature.

For M3 the same [material solver](src/m2_transport.cpp) evolves Q and
reevaluates R. Taking one further moment of
[Jiang's gray collision operator](https://arxiv.org/pdf/2102.02212#page=3)
gives the additional rate divided by 𝑐̂,

```text
Q    L [A T − χ(Q − R·β)]
Tijk = (1 − a)(βi δjk + βj δik + βk δij) + [(5a − 4)/β²] βi βj βk
```

Here `D = I/3 + a(ββᵀ − β² I/3)` and `Tijj = βi`. For small speeds the
coefficients use a series with limits `a → 4/5` and `(5a − 4)/β² → 4/7`.
The [exchange tests](tests/test_m3_exchange.cpp) compare all sixteen
rates against direct angular integration, check boosted blackbody
equilibrium and verify conservation with reduced light speed.

For M4 the [fourth-moment rate](src/moment_exchange.hpp) follows by
integrating the same collision operator against four direction cosines.
With `t = β²` and `b = (5a − 4)/t`, the rate divided by 𝑐̂ is

```text
R    L [A U − χ(R − S·β)]
U = c₄ ββββ + d sym(ββδ) + e sym(δδ)
c₄ = (7b − 5a)/(2t),    d = (a − t c₄)/7,    e = ((1 − t a)/3 − t d)/5
```

Here `sym` sums the six and three distinct permutations respectively.
The small-speed series gives `c₄ → 8/21`. Tracing U recovers D.
The [M4 exchange tests](tests/test_m4_exchange.cpp) check all 25 rates
against angular integration, moving equilibrium and the implicit stage
equations with gas energy and momentum conservation.

Pass `kappa, chi` directly for fixed coefficients, or use the
[opacity models](include/opacities.hpp) adapted from
[OctoTiger](https://github.com/STEllAR-GROUP/octotiger/blob/5a919c966e6a9e9f2bb7fa12b9386045d795858a/octotiger/radiation/opacities.hpp).

```cpp
auto const opacity = opacities(rho, e, mu, gamma, X, Z);
solveImplicitRadiation(uR, uG, rho, mu, opacity, gamma, dt);
```

Here `e` is gas thermal energy density, `mu` is the molecular weight in
atomic mass units, and `X` and `Z` are hydrogen and metal mass fractions.
The stellar fit combines free-free and bound-free absorption with electron
scattering. The returned Planck absorption, Rosseland extinction and
scattering coefficient are inverse code lengths. The other choices are
`shockOpacities(rho)`, `sphereOpacities(rho, absorptionFraction)`,
`kGaussianOpacities` and `kMarshakOpacities`. The Marshak benchmark
prescribes stationary matter and linear emission.

For [OPAL and TOPS stellar opacities](docs/OPAL.md), use
`opalOpacities(rho, e, mu, gamma, X, Z)` or pass an EOS temperature in K
to `opalOpacities(rho, temperatureK, X, Z)`. OPAL supplies total Rosseland
extinction and LANL TOPS supplies Planck absorption for the same 126
compositions. Electron scattering uses TOPS free-electron counts with
Klein–Nishina and degeneracy corrections and is capped at the OPAL total.
Both grids must cover the requested state or the lookup raises
`std::out_of_range`. For individual mass coefficients in cm²/g use
`opalRosseland`, `topsPlanck` or `topsScattering` with `(rhoCgs, temperatureK, X, Z)`.
The standalone scattering lookup returns the estimate before the cap.

Pass `&tau` after `dt` for dual-energy exchange. As in OctoTiger's radiation
step, the input uses `tau^gamma` when the thermal residual is below
`hydro.dualEnergy.updateSwitch * eg`. On return, the tracer is reset from the
updated thermal residual, using the solver's separately evolved heat when
the residual falls below `hydro.dualEnergy.pressureSwitch * eg`.
A nonpositive residual always uses the input tracer or the evolved heat,
even with both switches set to zero. This preserves thermal energy when
the stored total energy rounds to the kinetic energy.

The exchange holds density fixed. The implicit solve tracks thermal energy
using `Δe = -R ΔEr - ΔK`, where `K` is the gas kinetic energy density. This
keeps momentum transfer from counting as heat. Higher-order IMEX stages
evaluate `d(tau)/dt = e^(1/gamma - 1) * (S_E - v · S_m) / gamma` at the
solved state, where `S_E` and `S_m` are the gas energy and momentum sources.
The manufactured solution includes tracer forcing and exchange while
retaining the original nine physical fields in its error norms.

## Euler interface flux

The Newtonian Sod driver and subgrid benchmark use `EulerStateHLLC` with the
[Einfeldt bounds (equations 24–25)](https://www.clawpack.org/riemann_book/html/Euler_approximate.html#HLLE-Solver).
For the normal velocity `u` and sound speed `a`, the bounds are
`min(uL - aL, uRoe - aRoe)` and `max(uR + aR, uRoe + aRoe)`.
The Roe sound speed includes the velocity jump in every direction.

If both waves move to the same side, the solver returns the upwind physical
flux. Otherwise, it uses HLLE with those same bounds when the contact is
degenerate, lies outside the open wave interval, or has a nonpositive or
nonfinite HLLC pressure estimate. This estimate is the auxiliary pressure
in the flux. It can be negative even when the conserved state has positive
internal energy. Each SIMD lane makes its own choice. The fallback assumes
physical input states and the DG positivity limiter still applies.

### Carbuncle control

For multidimensional Euler HLLC, the **normal** and **transverse** tests
both require `uL - uR > 0.06 max(aL,aR)` along the direction being checked.
Here `a` is the local sound speed computed with the same dual-energy pressure
as the flux. Write `Q = max(pL,pR)/min(pL,pR)`. The acoustic threshold keeps
roundoff in equal normal velocities from triggering shock diffusion across
steep pressure gradients in rigid rotation. The gas and its perturbations
continue to evolve at every amplitude.

The [rotating-star and shock comparisons](benchmark/nodal_hllc_balance.md)
give the rationale and limits of the acoustic threshold.

* For each compressive pair of **face states**, retain the usual flux up to
  `Q = 1.98`. At `Q >= 2.02`, widen the Einfeldt bounds to include `uR - aR`
  on the left and `uL + aL` on the right. Use the two-wave flux between
  these bounds. This adds diffusion across a stationary grid-aligned shock
  where a Roe speed can vanish.
* Between these ratios, linearly blend the two complete numerical fluxes
  with weight `(Q - 1.98)/0.04` on the widened flux. The same weight applies
  to every component, including the entropy tracer. Each lane keeps its
  own transverse flag for both evaluations. Only SIMD packs or scalar
  faces in the transition band need a second flux evaluation.
* Along the shock front, even a pressure-balanced interface can carry
  growing density and shear errors. Check the four transverse neighbor
  pairs touching the face in 2D, or eight in 3D. If any compressive pair of
  **element means** has `Q > √2`, use HLLE on that face too. A pressure
  increase by more than a factor of two over two successive interfaces
  implies at least one ratio above √2. The test uses only the local pair
  and keeps the original Einfeldt bounds for a transverse trigger alone.

On a planar finite-volume face that also meets the normal compression
criterion, the normal pressure blend takes precedence. This keeps the
transverse stencil from forcing the whole flux to HLLE where a curved
front crosses both coordinate directions. A pressure-balanced contact
with equal normal velocities along the front still gets transverse
damping. The standalone and AMR solvers apply this rule to the same
oriented face states, including each coarse–fine subface.

On fixed-width uniform grids, modal DG, WENO and SIMD nodal Euler
use one transverse decision per element face. They rebuild the flags
at each Runge–Kutta stage or once per ADER step. Uniform ADER reads
the old means before the predictor and shares the flag across all time
and space samples on the face, on both CPU and CUDA. The normal weight
uses each Riemann pair separately. When the SIMD nodal solver uses HLLC
inside an element, the low-order predictor and flux correction both use
that element's transverse flags for internal faces.

On runtime-width AMR grids, the Newtonian modal and WENO solvers
compare means across each touching subface, including periodic seams.
A patch edge never wraps to the other side of the same patch unless the
mesh actually connects them. Owners send directional flags with the
limited RK traces or ADER predictors. A waiting level retains its flags
while the active child compares against the coarse predictor. Both
sides of a mortar use the same union of transverse directions.

Adaptive nodal HLLC uses element means, including for its internal HLLC
subcell fluxes. Cartesian finite-volume solvers use the cell means before
reconstruction. Only neighbors connected by the mesh participate in the
sensor. A standalone two-state Riemann call has no transverse stencil
and still requires the caller to supply the flag.

The 1D solver is unchanged. Away from shocks HLLC still resolves
stationary contacts and shear.

This hybrid draws on [Kim et al.](https://www.sciencedirect.com/science/article/abs/pii/S0021999109003842)
for switching the transverse flux, [Simon and Mandal, Fig. 12 and Eqs. 49–50](https://arxiv.org/pdf/1803.04954#page=21)
for the pressure stencil and [work on signal speeds and shock structure](https://www.sciencedirect.com/science/article/pii/S0021999120304022)
for the normal bounds. The normal transition band comes from the
[61³ sphere replays](benchmark/bow_shock_61.md). It is an empirical choice.
The optional 2D HLLC-ADC path retains its component-selective weighting.
Its widened variant blends the ADC fluxes with and without the enlarged
acoustic bounds. The [four-mesh P1 DG comparison](benchmark/bow_shock_acoustic.md)
tracks symmetry and shock width with and without the acoustic compression
threshold and with original HLLC. The [earlier pressure-switch comparison](benchmark/bow_shock_continuous.md)
also follows the 61³ case through 32 flow times.

`Subgrid.HllcDampsPerturbationsAlongStrongShocks` and its ADER
[counterpart](tests/test_subgrid.cpp) evolve a stationary
Mach 7 or 20 shock with a density perturbation of ±10⁻⁷ in alternating
rows of the first downstream column. The 12 × 12 first-order test holds
the two end columns fixed, wraps transversely and checks both orientations
after 1,200 steps at Δt/Δx = 0.2.

The [third-order ADER tests](tests/test_ader.cpp) put a pressure-balanced
contact across a periodic seam in 2D and 3D. A compressive pressure
ratio of 1.6 crosses the transverse threshold while staying below the
normal transition. For DG and WENO, the tests check the Einfeldt mass flux
on interior and periodic faces on both sides of the shock, preservation
of the distant contact and conservation. DG has constant traces. WENO
reconstructs both jumps where they intersect, so its mass transfer there
is checked within 2% of the constant-trace loss. Repeating at the same
timestep with zero compression checks that the cached CUDA batch clears
the previous flags.

A separate moving-shock check used the [Athena++ Quirk initial states and entropy diagnostic](https://github.com/PrincetonUniversity/athena/blob/5756e631ad52016aa6b8a27995c7cd955963a145/src/pgen/quirk.cpp).
The OctoII run used 128 × 128 piecewise-constant cells, forward Euler,
0.4 times the multidimensional CFL step, outflow end columns and periodic
transverse boundaries. At t = 0.4 the absolute difference in `p/ρ^γ` between
the first two rows at the original shock column was 7.63 × 10⁻⁷ with
the hard pressure switch. Adding the normal pressure blend raised it to
8.19 × 10⁻⁷. Lowering only the transverse pressure threshold reduced it to
4.72 × 10⁻⁸ on either axis. The [moving Quirk study](benchmark/moving_quirk.md)
also checks the full grid, rotating polytropes and the 61³ bow shock.

## Box traversal

`box.hpp` adapts [astrolib's Box](https://github.com/dmarce1/astrolib/blob/83ba31c46c63c754df45bac99ab05184bcbbadcc/math/Box.hpp)
for row-major storage. For `Box<D, T>`, the coordinate
type defaults to `std::ptrdiff_t`. Each axis includes `lowerBound(d)` and
excludes `upperBound(d)`. Use `span(d)` for one extent, `span()` for all extents,
`volume()` for the product and `contains(point)` for membership. A zero or
negative extent gives an empty box. A zero-dimensional box contains one point.

```cpp
constexpr Box<2> kCells{{-1, 3}, {2, 18}};
static_assert(kCells.volume() == 45);
static_assert(kCells.strides() == Box<2>::Point{15, 1});

std::array<double, kCells.volume()> data{};
forEach(kCells, [&](auto const& i) { data[kCells.flatten(i)] = 1.0; });
forEachSimd<double>(kCells, [&]<typename V>(auto const& i) {
    auto* p = data.data() + kCells.flatten(i);
    if constexpr (std::is_same_v<V, double>) {
        *p *= 2.0;
    } else {
        constexpr auto kAlignment = std::experimental::element_aligned;
        V const x(p, kAlignment);
        (x * 2.0).copy_to(p, kAlignment);
    }
});
```

To visit a sub-box using its parent’s strides, call `forEach(inner, ...)`
and use `outer.flatten(i)` inside the callback.
`box.copyWithReversedAxes(first, last, output)` copies the row-major input to a
separate buffer with the first axis varying fastest.
Silo snapshots use `DB_COLMAJOR` to describe the solver's last-axis-fastest
order. Neither visualization nor restart needs an axis reversal.

`forEach` varies the last axis fastest. `revForEach` visits the points in reverse.
`forEach(a, b, body)` pairs corresponding points of equal-shaped boxes.
`forEachSimd<8>` calls `body.template operator()<width>(i)` with the first
coordinate of each pack. Each 15-cell row above uses widths 8, 4, 2 and 1.
With `<experimental/simd>`, `forEachSimd<double>` visits complete native packs
and uses `double` for each remaining cell in the row.

For fixed-size arrays, [`cell_simd::forEachPack<T, count>`](include/simd.hpp)
uses the widest whole packs that fit, then narrower packs and a scalar
remainder. On an eight-lane target, a nine-node face uses eight lanes
and one scalar, while a four-node face uses four lanes. Loads and stores
require only element alignment.

* Adaptive Euler, SRHD and MHD pack adjacent face quadrature points.
  MHD also packs volume fluxes, induction, wave speeds and CT potential stages.
  Positivity checks use packs except during 2D slope limiting, where scalar
  checks restrict bisection to troubled nodes. The final physical check stays
  packed. The compiler chooses the vector width for ordinary Runge–Kutta
  stages and dual-energy neighborhood maxima. Coarse and fine cells still
  share one interface flux.
* Periodic M1 transport batches independent Riemann solves. It applies the
  two contributions in face order to handle shared cells and periodic seams.
  M2 and M3 pack the fields of one cell. Extreme beams use the overflow-safe
  scaling rule from `std::midpoint` before adding or subtracting.
* Gray and multigroup material exchange pack the fields within each band
  for unit conversions, convergence checks and rate updates. With AVX-512VL,
  GCC checks the four M1 fields in a single 256-bit pack and can broadcast
  the energy during the tolerance multiply. The portable field loop lets
  the compiler vectorize across bands. In x86-64 GCC Release and
  RelWithDebInfo builds, CMake sets `-falign-loops=16` on
  [multigroup.cpp](src/multigroup.cpp). This keeps the short M1 check's
  loop branch clear of 32-byte boundaries on MrCharlie. Since the check
  is inline, use the same option on the caller in standalone benchmarks.
  M2 normalization and stiff rates use ordinary loops so the compiler
  can choose the division width.
  When GCC knows the mode at compile time, masked M2 updates use
  native packs (eight fields and a scalar tail on MrCharlie). When the
  mode is chosen at runtime, two four-field blocks and a scalar tail keep
  GCC from hoisting a 512-bit broadcast into the stiff-rate loop. Both
  paths preserve the original bits of stationary fields. Energy and
  momentum sums keep their original frequency order.
* Gray M2 through M4 closures pack azimuths or polar nodes. The pack width
  divides the quadrature row length, including for custom angular orders.
  Multidimensional M3 also checks the sufficient positivity bound for
  near-isotropic states across cells, with individual checks for other states.
  The Newton solve and line search stay scalar. Horizontal sums can differ
  from left-to-right sums by roundoff.

The cell and angular loops follow the strategies in
[deal.II step 37](https://dealii.org/9.1.1/doxygen/deal.II/step_37.html)
and [Deakin et al. on SNAP](https://research-information.bris.ac.uk/ws/files/80164849/early_snap.pdf#page=8).
Run the focused comparisons with
`ctest --test-dir build -R 'AmrSimd|GraySimd|TransportSimd|DgM3[.]Packed|Gravity[.](Simd|PackedSource)'`.

Build `box_benchmark` with `cmake --build build --target box_benchmark` and run
`./build/box_benchmark` in Release mode. It checks the output of each kernel
and reports median time per cell over seven samples. The compiler can
auto-vectorize both the scalar loop and the scalar cleanup in the comparison.

## DG operators

Include [`dg/dg_transforms.hpp`](include/dg/dg_transforms.hpp) for modal
transforms and [`dg/dg_nodal.hpp`](include/dg/dg_nodal.hpp) for collocated
nodal operators. Order `N` means polynomial degree `N-1`. The test range is
`D = 1…4` dimensions and `N = 1…4`. All axes use the same reference
interval `[-1,1]`. The Euler solver supports up to three spatial dimensions.

Inputs and outputs use `std::array`. The scalar types are `float` and
`double`. With `stdx::native_simd<float>` or `stdx::native_simd<double>`,
each lane holds one cell. Here `stdx` aliases `std::experimental`.
An AVX2 build processes eight floats or four doubles per pack.

### Modal operators

Analysis, synthesis and weak derivatives take `<T,D,N,rule,degree>`.
Traces, lifts and `DgModeTable` take `<T,D,N,degree>`. The defaults are
`Quadrature::gaussLegendre` and `Degree::total`. The same modal operators
also accept `Quadrature::gaussLobatto` where a quadrature rule is needed.

| Degree | Retained powers | Storage order | Volume modes | Weak derivative entries per axis |
| --- | --- | --- | ---: | ---: |
| `Degree::total` | Sum of powers below `N` | Increasing total degree, then lexicographic | `binom(N+D-1,D)` | `binom(N+D-2,D)` |
| `Degree::tensor` | Each power below `N` | Lexicographic, last axis fastest | `N^D` | `(N-1) N^(D-1)` |

For example, the order-2 tensor modes in 2D are `[1, y, x, xy]`.
The total-degree space at that order contains `[1, y, x]`.

The default calls below use total degree and Gauss–Legendre nodes.

| Call | Input | Output |
| --- | --- | --- |
| `dgAnalyze<T,D,N>(values)` | Gauss–Legendre nodal values | Mass-normalized modal projection |
| `dgSynthesize<T,D,N>(modes)` | Volume modes | Values at the Gauss–Legendre nodes |
| `dgAnalyzeDerivative<T,D,N>(axis, values)` | Nodal values | Mass-normalized weak derivative terms |
| `dgTrace<T,D,N>(face, modes)` | Volume modes | Face modes |
| `dgLift<T,D,N>(face, modes)` | Face modes | Volume lift, the mass-weighted adjoint of the trace |

Use `kNodeSize<D,N,rule>` for nodes, `kModeSize<D,N,degree>` for
volume modes, and `kModeSize<D-1,N,degree>` for face modes. Analysis and
synthesis accept `D = 0` as an identity for a point face.

`dg::Axis` and `dg::Face` alias `std::int_fast8_t` and range from zero through
`D-1` and `2*D-1`, respectively. `dg::Sign` aliases `std::int8_t`. The sign
is −1 on face `2*axis` and +1 on face `2*axis+1`, matching the grid's
`Face<D>` encoding.

```cpp
constexpr dg::Face face = dg::toFace(2, -1);
static_assert(face == 4);
static_assert(dg::face2axis(face) == 2);
static_assert(dg::face2sign(face) == -1);
```

The weak derivative acts on the test function. Its compact result has
`kDerivativeSize<D,N,degree>` entries and is empty at order 1. The tensor
result has extent `N-1` on the differentiated axis and `N` on every other
axis. With `Table = DgModeTable<T,D,N,degree>`, entry `j` corresponds to
the lower powers `p` at volume index `Table::lowIndex(axis,j)`.
`Table::pairs[axis][j]` gives the volume index `high` of `p + e_axis` and
the limiter factor `slopeFactor = 1 / (2 * p[axis] + 1)`.
`Table::directionCount[high]` counts nonzero powers for the limiter average.

The free functions return a new array by default. For volume transforms
and basis changes, the last template argument selects
`Placement::outOfPlace` (default) or `Placement::inPlace`.
The `InPlace` calls take a mutable `std::array` and return a reference to
that same array. Bind the result with `auto&` or `auto const&` to avoid copying
the whole array. The compact representation starts at index zero and uses
the same ordering as the value-returning calls.

| Call | Array length | Result |
| --- | --- | --- |
| `dgAnalyzeInPlace<T,D,N,rule,degree>(data)` | `kNodeSize<D,N,rule>` | First `kModeSize<D,N,degree>` volume modes |
| `dgAnalyzeDerivativeInPlace<T,D,N,rule,degree>(axis, data)` | `kNodeSize<D,N,rule>` | First `kDerivativeSize<D,N,degree>` entries |
| `dgSynthesizeInPlace<T,D,N,rule,degree>(data)` | `kNodeSize<D,N,rule>` | All entries become nodal values |
| `dgTraceInPlace<T,D,N,degree>(face, data)` | `kModeSize<D,N,degree>` | First `kModeSize<D-1,N,degree>` face modes |
| `dgLiftInPlace<T,D,N,degree>(face, data)` | `kModeSize<D,N,degree>` | All entries become volume modes |

After a contraction only the indicated prefix contains results. The array
size stays the same. Before expansion only the input prefix needs initialization.
For example, this projects the nodal data onto the total-degree basis and
evaluates the projection on the original grid.

```cpp
std::array<double, kSquareSize<3, 4>> data{};
data[0] = 1.0;
auto const& modes = dgAnalyzeInPlace<double, 3, 4>(data);  // First 20 of 64 entries
double const mean = modes[0];
dgSynthesizeInPlace<double, 3, 4>(data);  // Overwrites the modes
```

The lower-level `DgKernels` and `DgModalKernels` interfaces accept separate
input and output buffers. For volume and basis transforms, pass
`Placement::inPlace` as the final function argument when the buffers start
at the same address. Trace and lift accept a shared prefix directly.
Offset overlaps are unsupported. The names `dgTraceInverse` and
`dgTraceInverseInPlace` forward to the lift functions.

### Basis changes

| Call | Input | Output |
| --- | --- | --- |
| `dgLegendre2Bernstein<T,D,N>(modes)` | Volume modes | Tensor Bernstein control net |
| `dgBernsteinMinimum<T,D,N>(modes)` | Volume modes | One minimum per cell |
| `dgBernstein2Legendre<T,D,N>(net)` | Tensor Bernstein control net | Volume modes |
| `dgLegendre2Taylor<T,D,N>(modes)` | Volume modes | Taylor coefficients |
| `dgTaylor2Legendre<T,D,N>(coefficients)` | Taylor coefficients | Volume modes |

For conversions involving Legendre modes, the template parameters are
`<T,D,N,degree,placement>`. Append `InPlace` to the function name or
select `Placement::inPlace` to reuse the input. In-place Bernstein
conversions use `kSquareSize<D,N> = N^D` slots. The Legendre coefficients
occupy the first `kModeSize<D,N,degree>` slots. Taylor uses
`kModeSize<D,N,degree>` slots in both directions.

Bernstein uses the reference interval `[-1,1]` in each coordinate.
For degree `n = N-1`, the basis is
`B_i(x) = binom(n,i) ((1+x)/2)^i ((1-x)/2)^(n-i)`.
Control points run in tensor order, last axis fastest. With `Degree::tensor`
the [Legendre–Bernstein transforms](https://www.sciencedirect.com/science/article/pii/S0377042700003769)
are square and an arbitrary net round-trips up to roundoff. With
`Degree::total`, the inverse returns the L² projection onto total degree
less than `N`. In 3D at order 4 this retains 20 of the 64 tensor modes.

Taylor uses powers of `t = (x+1)/2` on `[0,1]` in each coordinate, with the
same modal ordering as Legendre. For a polynomial `p(x)`, the coefficient
of `t^α` is `2^|α| (∂^α p)(−1,…,−1) / α!`. At order 2 in 1D, the linear
mode `x` has Bernstein coefficients `[-1, 1]` and Taylor coefficients
`[-1, 2]`.

### Piecewise constant subcells

A subcell array holds the **averages** on `N` equal intervals per axis,
last axis fastest. The array has `N^D` entries, even for total degree.
For example, in 1D at order 3, `x²` has subcell averages
`[13/27, 1/27, 13/27]`. Its value at the middle subcell center is zero.

| Call | Input | Output |
| --- | --- | --- |
| `dgLegendre2Subcell<T,D,N,degree,placement>(modes)` | Legendre modes | Subcell averages |
| `dgSubcell2Legendre<T,D,N,degree,placement>(means)` | Subcell averages | Legendre modes |
| `dgBernstein2Subcell<T,D,N,placement>(net)` | Tensor Bernstein controls | Subcell averages |
| `dgSubcell2Bernstein<T,D,N,placement>(means)` | Subcell averages | Tensor Bernstein controls |

Each conversion also has an `InPlace` suffix form using `N^D` slots.
For in-place total degree, only the Legendre prefix contains modes.
Bernstein and subcell arrays always use the full tensor grid, so the
direct conversions between them omit the degree argument.

For a 1D basis function `φ_j`, the averaging matrix is
`A[i,j] = (N/2) ∫[x_i,x_(i+1)] φ_j(x) dx`, with `x_i = −1 + 2i/N`.
Reconstruction applies the inverse in each direction, as in
[Markert, Gassner & Walch (2023), Eqs. 25–28](https://link.springer.com/article/10.1007/s42967-021-00120-x).
The reconstructed tensor polynomial matches every supplied average.
Use `Degree::tensor` for a round trip from arbitrary subcell data.
The default `Degree::total` keeps only modes whose powers sum to less
than `N`. This preserves the cell mean but can discard mixed modes.

```cpp
std::array<double, 4> means{1.0, 2.0, 3.0, 5.0};
auto const modes = dgSubcell2Legendre<double, 2, 2, Degree::tensor>(means);
auto const recovered = dgLegendre2Subcell<double, 2, 2, Degree::tensor>(modes);
dgSubcell2BernsteinInPlace<double, 2, 2>(means);
dgBernstein2SubcellInPlace<double, 2, 2>(means);
```

### Minimum-only Bernstein kernels

`dgBernsteinMinimum<T,D,N,degree>` reduces the tensor controls
to one minimum per cell without storing the full net. Order 1 returns the
mean. For total degree at order 2 the minimum equals the mean minus
the sum of the absolute values of the linear coefficients. The [hydro limiter](#whole-cell-hydro-positivity)
uses a separate reduction for each constrained scalar.

### Minimum theta kernels for M1

After validating the mean, call `dgM1MinimumTheta<T,D,N,degree>(read)`
with a field and mode accessor. The result contains one retained fraction
per cell and an interior flag for the whole SIMD pack. The flag is true
when all controls pass with the energy margin `sqrt(epsilon) * mean(E)`.
Order 1 has only the validated mean and skips the transform.

At higher orders the reduction streams each matched energy and flux vector
directly into the [cone test](#whole-cell-m1-realizability). All `N^D`
controls contribute without storing a `(D+1) * N^D` output array. Separate
scalar minima could combine components from different control points.

### Gauss–Lobatto volume and faces

Pass `Quadrature::gaussLobatto` as a fourth template argument to
`dgAnalyze`, `dgSynthesize`, `dgAnalyzeDerivative`, their in-place forms,
or `getQuadraturePoint`. These functions default to `Quadrature::gaussLegendre`.
For either rule, `kNodeSize<D,N,rule>` gives the nodal buffer length.
Gauss–Legendre has `N` nodes per axis. Gauss–Lobatto has `N+1`, including
both endpoints, giving the same [degree of exactness](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Schaal_et_al_2015.pdf#page=21)
of `2*N-1`. The modal and weak derivative prefixes keep their original sizes.

One synthesis fills the cell and all faces. Use
`dgLobattoFaceIndex<D,N>(face, j)` to read the `j`th tangential point directly
in that array. Tangential axes keep their original order. Edges and corners
share storage across faces. For 3D order 4, the 125 volume entries already
include all six sets of 25 face values. In 4D at the same order, the 625
volume entries include all eight faces of 125 points each. Faces 6 and 7
are the negative and positive sides of axis 3.

```cpp
constexpr auto kRule = Quadrature::gaussLobatto;
std::array<double, kNodeSize<3, 4, kRule>> data{};
data[0] = 1.0;  // Set the constant Legendre coefficient.
auto const& nodes = dgSynthesizeInPlace<double, 3, 4, kRule>(data);
double const plusX = nodes[dgLobattoFaceIndex<3, 4>(1, 12)];
```

Read face values before reusing the array for analysis. Modal trace and
lift are independent of quadrature.

### Collocated nodal operators

`DgNodal<T,D,N,rule>` represents a tensor polynomial by its values at
`N` nodes per axis, last axis fastest. The default is
`Quadrature::gaussLegendre`. The collocated `Quadrature::gaussLobatto`
rule also uses **N nodes**, including both endpoints for `N ≥ 2`.
The modal Lobatto transforms above use **N+1 nodes**. At order 1 both
collocated rules use the midpoint.
The static `constexpr` arrays `nodes` and `weights` hold the 1D rule on
`[-1,1]`.

Let `D` denote the 1D nodal differentiation matrix in the following table,
`W` the diagonal matrix of quadrature weights and `b` the vector of
Lagrange polynomials evaluated at the specified endpoint. The
[diagonal Lobatto mass](https://www.sciencedirect.com/science/article/abs/pii/S0021999114008201)
uses quadrature, so it can differ from the exactly integrated mass matrix.

| Static method | Result |
| --- | --- |
| `strongDerivative(axis, data)` | Values of the derivative, `D u` |
| `weakDerivative(axis, data)` | Weak volume contribution, `W⁻¹ Dᵀ W u` |
| `trace(face, data)` | Face nodal values, `bᵀ u` along the normal |
| `lift(face, faceData)` | Unsigned lift, `W⁻¹ b` times the face data |
| `mean(data)` | Tensor quadrature integral divided by the reference volume |
| `mass(data)`, `inverseMass(data)` | Multiply or divide by the product of the quadrature weights |
| `toLegendre(data)`, `fromLegendre(data)` | Convert between nodal values and tensor Legendre modes |
| `toBernstein(data)`, `fromBernstein(data)` | Convert between nodal values and tensor Bernstein controls |
| `toSubcell(data)`, `fromSubcell(data)` | Convert between nodal values and uniform subcell averages |

Square transforms accept `<Placement::inPlace>` and return the same array
by reference. For example, this reconstructs a linear polynomial from
four uniform averages and differentiates it in place.

```cpp
#include <array>

#include "dg/dg_nodal.hpp"

double exampleSlope() {
    using Nodal = DgNodal<double, 1, 4>;
    std::array<double, 4> data{-0.75, -0.25, 0.25, 0.75};
    Nodal::fromSubcell<Placement::inPlace>(data);
    auto const& slope = Nodal::strongDerivative<Placement::inPlace>(0, data);
    return slope[0];  // 1 up to roundoff
}
```

### DG and finite-volume blending

The following `DgNodal` methods supply the spatial operators for
[Markert, Gassner & Walch, §§2.5–2.8 and Appendix A.3](https://link.springer.com/article/10.1007/s42967-021-00120-x).
The paper uses Gauss–Legendre collocation. At order 4 the same averages
support a cubic tensor polynomial on the element, linear tensor
polynomials on its `2^D` children and piecewise constants on its `4^D`
subcells. The paper’s order-8 example lies outside the tested range.

| Static method | Result |
| --- | --- |
| `subcellTraces(axis, data)` | Values at all `N+1` normal interfaces averaged over each tangential subcell patch |
| `projectedDerivative(axis, nodalFlux)` | Uniform subcell averages of the weak volume term |
| `projectedLift(face, faceAverages)` | Uniform subcell averages of the unsigned lift reconstructed from face averages |
| `fluxDifference(axis, interfaces)` | Raw high-face minus low-face flux for each subcell |
| `variation(axis, data)` | Reference-cell quadrature of the absolute value of the directional derivative |
| `rescale(data, mean, beta)` | In-place update `(1 - beta) * mean + beta * data` |

Face arrays have `N^(D-1)` entries. The interface arrays returned by
`subcellTraces` and consumed by `fluxDifference` have `(N+1) N^(D-1)`
entries. The solver computes the numerical flux from the interface states.

For a cell of physical width `h` along one axis, the DG contribution to
the time derivative is `(2/h) * (projectedDerivative + lowLift - highLift)`.
The finite-volume contribution is `-(N/h) * fluxDifference`. Both use
**one shared numerical flux** at each common interface. The solver blends
the two residuals in subcell averages at each Runge–Kutta stage
(Eqs. 38–42).

For the smoothness sensor, compare the variation of each unlimited
primitive variable with the combined variation on the next finer level
in the same coordinates (Eqs. 49–50). The solver chooses the blending
weights and the admissible rescaling factor (Eqs. 30–34). The existing
total-degree transport solver does not yet perform this blending.

## Characteristic jumps

For Euler and M1 radiation, build the eigensystem once from the cell mean
for each axis. Both maps operate on jumps and reuse the coefficients held
by the returned object. The limiter applies the maps to each mode in turn.

```cpp
auto const system = mean.eigenSystem(axis);
auto waves = system.con2char(jump);
auto const reconstructed = system.char2con(waves);
```

`system.speeds[i]` and `mean.eigenvalues(axis)[i]` give the speed of
`waves[i]` in nondecreasing order. Euler starts with the minus acoustic
wave, followed by the `D-1` shear waves, the contact wave, an extra
advected wave and the plus acoustic wave. All interior waves share the
normal velocity, so only three speeds are stored. The extra wave carries
the independent tracer jump when pressure comes from total energy and
the independent energy jump when pressure comes from the tracer. The direct projection
uses the [ideal-gas jump decomposition in Gkeyll, equation 4](https://gkeyll.readthedocs.io/en/latest/dev/euler-eigensystem.html)
with OctoII's momentum-first ordering.

M1 stores the minus, transverse and plus speeds, omitting the transverse
speed in 1D. The transverse modes share a speed. At exact free streaming
the [M1 speeds coincide](https://www.math.sciences.univ-nantes.fr/~berthon/etudiants/these_dubois.pdf#page=26)
and there is no invertible characteristic basis. Both maps pass conserved
jumps through unchanged for those lanes. Other lanes in the same pack
still use the characteristic transforms. In both systems, `lower()` and
`upper()` give the two bounding speeds directly.

## Quadrature and SIMD in the transport solver

`HyperSubgrid` defaults to total-degree modes and uses Gauss–Lobatto quadrature for
both hydrodynamics and radiation. Initial conditions are projected at
interior Gauss–Legendre points so that sampling a
discontinuity on a cell face cannot bias the average. The scalar callback
receives one position at a time.

With Lobatto quadrature, each derivative evaluation synthesizes the state
once per cell. The CFL and positivity checks also include the endpoints.
The Riemann solver reads the two [endpoint traces](https://www.sciencedirect.com/science/article/pii/S0021999120307270)
from the neighboring volume grids using `dgLobattoFaceIndex`. It solves
each periodic interface once per tangential point. Analysis projects the
numerical flux into face modes and the two lifts apply it with opposite
signs. Order one uses the cell means directly.

The solver [interleaves cell and face work](https://arxiv.org/abs/1711.03590).
Along the contiguous axis it keeps one row of face values. On each slower
axis it retains the previous positive face for the next neighbor and the
first negative face for periodic closure. In 3D, each orientation needs
one plane and one row for the two slower axes. Volume nodes stay local
to a SIMD pack. Each field and mode has a contiguous array of cells.
`forEachSimd` restarts at native width on each row, with scalar cells
for any remainder.

The limiter packs the lower modes for each axis in derivative order before
exchanging ghost layers. A Runge–Kutta increment buffer holds directional
limiter sums until the flux update overwrites them. HLLC uses the same
sign-bit decisions for scalars and packs, including a contact speed of
negative zero.

## Full-step benchmark

```sh
cmake --build build --target subgrid_benchmark
APEX_DISABLE=1 ./build/subgrid_benchmark --hpx:threads=1 --dump=step.bin
```

Use a Release build. The benchmark resets a periodic 64×64, order-3 HLLC Sod
problem before each sample. It reports the median of seven timed steps after
one warmup. Each step includes the CFL reduction, all three Runge–Kutta
stages, boundary exchanges and limiting. Initialization, the initial limiter
and file output are outside the timer. The optional `--dump` writes the final
interior state as native doubles in field, mode, cell order (5 × 6 × 4096).

On MrCharlie (Xeon Gold 5118, GCC 13.3, Release), the median step times
were 9.48 ms for the original Gauss–Legendre solver, 8.25 ms for Lobatto
with separate face transforms, and 7.27 ms for Lobatto with face reuse.
Each figure is the median of 12 runs of the benchmark above on CPU 21.
Each of the six possible execution orders ran twice. All three used the
same interior initialization. The largest absolute difference between
the two Lobatto results was 2.56e-17 over 98,304 coefficients. These
measurements apply to this periodic 2D problem on the four-field Euler
solver at base commit `980dccf`.

## DG benchmark

```sh
cmake --build build --target dg_benchmark
./build/dg_benchmark                    # 2D, order 3, all four types
./build/dg_benchmark 3 4 double         # one cell per call
./build/dg_benchmark 3 4 simd_float     # one native SIMD pack per call
./build/dg_benchmark 3 4 simd_double in_place
./build/dg_benchmark 4 4 simd_double in_place new
./build/dg_benchmark 4 4 simd_double in_place new tensor
```

Use a Release build. The arguments are dimension, order and type. The type
can be `float`, `double`, `simd_float`, `simd_double`, or `all` (default).
The benchmark initializes inputs once, doubles the iteration count until a
warmup takes at least 5 ms, then reports the median of seven samples in CSV.
The `lanes` column gives the number of cells per call. Timings cover the DG
kernel and its result, excluding subgrid packing. The index column gives
the axis or face, or `-1` when neither applies. Order 1 skips the empty derivative.

Append `in_place` to time the reference-returning operators. The benchmark
refills eight independent arrays outside each timed batch. The reported
time includes one pair of clock reads per eight calls, which can be
significant for small orders. The default measures value-returning operators
with a single input reused across calls.

Append `new` to time basis changes, subcell averages and Gauss–Lobatto
quadrature. With `new tensor`, the benchmark also times both collocation
rules, including the projected weak derivative on each axis.
The final optional argument selects `total` (default) or `tensor`.

### Rechecking six DG slowdowns on MrCharlie, 2026-12-27

We kept the existing kernels. They beat the generated implementation in
**200/200** comparisons, including all 96 face operations, and retained
the degree 3 tensor lift improvement on face 2. The trial added
`[[gnu::always_inline]] inline` to the existing `dgTraceInPlace` function
template in `include/dg/dg_transforms.hpp`. It changed no arithmetic,
reduction order or degree handling. The trial also won 200/200, but lost
that tensor lift on every paired pass.

| Degree | Separate wins, both builds | In-place wins, both builds | Retained time reduction | Trial time reduction |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 37.87% | 38.36% |
| 1 | 27/27 | 26/26 | 44.78% | 43.21% |
| 2 | 27/27 | 26/26 | 42.73% | 43.19% |
| 3 | 27/27 | 26/26 | 50.34% | 49.89% |
| All | 102/102 | 98/98 | 44.84% | 44.58% |

Time reductions are unweighted medians of `1 − template time / generated time`
over cases with generated equivalents. The closest retained win was degree 1
in-place Legendre to Bernstein at 0.9755 versus 1.0115 ns/cell (3.56% less).
Of the 200 cases, the trial improved 73 relative to the retained templates,
tied 50 and slowed 77. Six improved by more than 5% and 17 slowed by more
than 5%. The largest relative losses were all six degree 0 separate lifts,
from 0.0430 to 0.0870–0.0875 ns/cell.

#### Targeted repeats

These [six-pass repeats](benchmark/results/dg_six_targets_mrcharlie.csv)
compare the earlier templates with the retained kernels and the inline trial.
The first six rows revisit the slowdowns from the previous study. The last
two have no generated counterpart. Times are ns/cell. The last column counts
passes where the trial took less time than the retained kernel.

| Layout and output | Degree | Operation | Earlier | Retained | Trial | Trial change | Trial faster |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Total, separate | 1 | Lift, face 0 | 0.2170 | 0.2600 | 0.2170 | −16.54% | 6/6 |
| Total, separate | 1 | Lift, face 3 | 0.2170 | 0.2600 | 0.2170 | −16.54% | 5/6 |
| Total, separate | 1 | Gauss synthesis | 0.6500 | 0.7085 | 0.6395 | −9.74% | 6/6 |
| Total, separate | 3 | Trace, face 5 | 0.6790 | 0.7800 | 0.6730 | −13.72% | 6/6 |
| Total, in-place | 1 | Trace, face 3 | 0.3945 | 0.3910 | 0.3945 | +0.90% | 1/6 |
| Total, in-place | 2 | Trace, face 0 | 0.5775 | 0.7115 | 0.5765 | −18.97% | 6/6 |
| Tensor, separate | 3 | Lift, face 2 | 4.0310 | 2.7855 | 4.1180 | +47.84% | 0/6 |
| Tensor, separate | 2 | Trace, face 5 | 1.0835 | 0.7800 | 0.7800 | 0.00% | 0/6 |

The retained degree 1 in-place trace did not reproduce its earlier slowdown.
The other five improved under the trial. The retained tensor lift took
30.90% less time than the earlier build and the tensor trace took 28.01%
less. Both passes of the [408-case tensor sweep](benchmark/results/dg_six_tensor_mrcharlie.csv)
also favored the retained lift. The trial's tensor trace measured 1.260
and 0.780 in that sweep, versus 0.780 throughout the targeted repeats.
Treat the two-pass sweep as exploratory. Changes to timings of kernels
whose source was untouched do not identify the cause of the change.

#### How to read the measurements

Sagan compiled the objects with GCC 13.4, C++23, `-O3 -DNDEBUG`,
`-march=skylake-avx512` and `-ffp-contract=off`. MrCharlie linked and ran
the binaries on CPU 17 with its sibling reserved (0.0564% busy across
164 blocks, none rejected). Each invocation reported a median of seven
samples on eight-lane SIMD doubles in 3D. Polynomial degree is `order - 1`.

For each [separate](benchmark/results/dg_six_separate_mrcharlie.csv) and
[in-place](benchmark/results/dg_six_in_place_mrcharlie.csv) total-degree
configuration we used all six permutations of generated, retained and trial.
The targeted runs substituted the earlier binary for generated. The tensor
sweep used both execution orders of retained and trial. The
[624 medians](benchmark/results/dg_six_medians_mrcharlie.csv) exclude the
targeted repeats and the [preliminary screen](benchmark/results/dg_six_screen_mrcharlie.csv).
The screen tested three other total-degree trace dispatch orders. Axis
first, face 0 first and side first each missed at least one historical
generated time, so none entered the full comparison.

The [binary manifest](benchmark/results/dg_six_manifest_mrcharlie.csv)
identifies the builds. In the raw files `original` is the retained build
(`previous` in the medians) and `tuned` is the rejected trial (`revised`).
The retained benchmark and DG headers match `5451060` through `fbe3608`.
The trial passed all 691 checks twice. With fast math and contraction
disabled, random SIMD float and double checks matched the retained outputs
byte for byte across both layouts, dimensions 1–4 and degrees 0–3, with
separate and in-place results checked for equality.

### Separate-output tensor lift and trace on MrCharlie, 2026-12-27

The existing face dispatch on the updated headers won **200/200** comparisons
with the generated kernels. It also recovered both tensor timings that had
regressed in the [previous study](benchmark/results/dg_face_lift_medians_mrcharlie.csv).
We kept that dispatch. Switching tensor lift to select the normal axis
before the side helped the earlier build but slowed the updated build.

| Tensor operation | Earlier ns/cell | Retained ns/cell | Change | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| Degree 3 lift, face 2 | 4.0305 | 2.7865 | −30.86% | 6/6 |
| Degree 2 trace, face 5 | 1.0835 | 0.7800 | −28.01% | 6/6 |

These are medians of six measurements per binary, with separate output.
The [earlier build](benchmark/results/dg_tensor_faces_frozen_targets_mrcharlie.csv)
used `ebdbb6d`. Its executable was byte-identical to the previous study's
revised binary. The [retained build](benchmark/results/dg_tensor_faces_targets_mrcharlie.csv)
used `5451060`. The DG benchmark and its headers still matched at `090c2c3`.
The only change to these inputs between the builds was `a7ff5f1`, which
updated nodal arithmetic and the graded index. The modal trace and lift
source was unchanged. Neither tensor operation has a generated equivalent.

#### Why we kept the existing dispatch

The trial selected a compile-time axis with `dg_detail::withIndex<D>`
and then selected the side using `dg::face2sign`. It left the arithmetic,
traversal, storage and all degree handling alone. The retained code tests
the upper face of the last axis first and uses binary dispatch for the
remaining faces.

| Header set | Operation | Existing ns/cell | Trial ns/cell | Trial change | Trial faster |
| --- | --- | ---: | ---: | ---: | ---: |
| Earlier | Degree 3 lift, face 2 | 4.0305 | 2.7805 | −31.01% | 6/6 |
| Earlier | Degree 2 trace, face 5 | 1.0835 | 0.7800 | −28.01% | 6/6 |
| Updated | Degree 3 lift, face 2 | 2.7865 | 4.0740 | +46.20% | 0/6 |
| Updated | Degree 2 trace, face 5 | 0.7800 | 1.0830 | +38.85% | 0/6 |

The [two-pass tensor sweep](benchmark/results/dg_tensor_faces_tensor_mrcharlie.csv)
also favored the existing dispatch on both targets. Changes in code layout
can affect these very short kernels. For example, the separate degree-two
trace measurement function moved in the compiled object when we changed
only lift. These measurements do not isolate a cause or establish a
portable speedup.

#### Generated comparison

The [direct comparison](benchmark/results/dg_tensor_faces_comparison_mrcharlie.csv)
includes all 216 total-degree cases. For the 200 with generated equivalents,
all four template builds beat the generated medians, including all 96
trace and lift cases. The closest retained result was degree-one in-place
Legendre to Bernstein at 0.9770 versus 1.0140 ns/cell, 3.65% faster.
The retained medians also beat every generated median in the three earlier
[fixed-stride](benchmark/results/dg_lift_stride_medians_mrcharlie.csv),
[upper trace](benchmark/results/dg_upper_trace_medians_mrcharlie.csv) and
[upper lift](benchmark/results/dg_face_lift_medians_mrcharlie.csv) comparisons.

| Degree | Separate wins | In-place wins | Faster vs earlier templates | Tied | Slower |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 8 | 19 | 14 |
| 1 | 27/27 | 26/26 | 19 | 15 | 19 |
| 2 | 27/27 | 26/26 | 24 | 9 | 20 |
| 3 | 27/27 | 26/26 | 17 | 7 | 29 |
| All | 102/102 | 98/98 | 68 | 50 | 82 |

Six of these 200 cases took more than 5% longer on the updated build
than on the earlier templates. Times are ns/cell.

| Output | Degree | Operator | Generated | Earlier | Retained | Increase |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 1 | Lift, face 0 | 0.3680 | 0.2170 | 0.2600 | 19.82% |
| Separate | 1 | Lift, face 3 | 0.3680 | 0.2170 | 0.2600 | 19.82% |
| Separate | 1 | Gauss synthesis | 3.7630 | 0.6500 | 0.7120 | 9.54% |
| Separate | 3 | Trace, face 5 | 0.8730 | 0.6730 | 0.7800 | 15.90% |
| In-place | 1 | Trace, face 3 | 0.6370 | 0.3920 | 0.4160 | 6.12% |
| In-place | 2 | Trace, face 0 | 0.7890 | 0.5760 | 0.7100 | 23.26% |

#### Measurement and verification

Sagan compiled the objects with GCC 13.4, C++23, `-O3 -DNDEBUG`,
`-march=skylake-avx512` and `-ffp-contract=off`. MrCharlie linked and
measured 3D orders 1–4 in eight-lane SIMD double on CPU 17. The sibling
CPU 41 was reserved and recorded 0.029% activity. No blocks were retried.
Each benchmark invocation returned the median of seven samples.

For each total-degree configuration the generated binary from `dcbde74`
and the four template binaries each ran in every position once over five
passes. Both sets of records share the same generated samples. The
[binary manifest](benchmark/results/dg_tensor_faces_manifest_mrcharlie.csv)
records each executable and its SHA-256 digest. The
six target pairs reversed the header order and the within-pair order on
alternate passes. The broader tensor sweep covered 408 cases, once in
each execution order. The preliminary screening runs were excluded.

| Header set | Medians | Separate output | In-place |
| --- | --- | --- | --- |
| Earlier | [216 cases](benchmark/results/dg_tensor_faces_frozen_medians_mrcharlie.csv) | [Raw](benchmark/results/dg_tensor_faces_frozen_separate_mrcharlie.csv) | [Raw](benchmark/results/dg_tensor_faces_frozen_in_place_mrcharlie.csv) |
| Updated | [624 cases](benchmark/results/dg_tensor_faces_medians_mrcharlie.csv) | [Raw](benchmark/results/dg_tensor_faces_separate_mrcharlie.csv) | [Raw](benchmark/results/dg_tensor_faces_in_place_mrcharlie.csv) |

In the raw data, `original` means existing dispatch and `tuned` means
the rejected axis-first trial. Their medians appear under `previous`
and `revised` respectively. The direct comparison uses existing dispatch
on both header sets.

The integrated trial passed 691 DG and AMR checks on MrCharlie under
strict floating-point flags. The retained code passed all 691 twice on
Sagan, including explicit scalar and SIMD in-place checks for cancellation
during fused synthesis. The two dispatches matched byte for byte on
992,952 float and double SIMD values with the updated headers on Sagan.
With the earlier headers, 1,985,904 values matched on MrCharlie and the
randomized face checks passed under ASan and UBSan.

### Modal lift on the upper face of the last axis, 2026-12-26

In the total-degree layout, separate-output lift on face 5 at degree one
fell from **0.3030 to 0.1730 ns/cell** on MrCharlie, a 42.90% reduction.
It improved in all 12 paired runs. The old median tied the
[earlier GCC 13.3 generated result](benchmark/results/dg_lift_stride_medians_mrcharlie.csv).
The revised median is below it.

| Face | Previous ns/cell | Revised ns/cell | Change | Faster pairs |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.2600 | 0.2170 | −16.54% | 12/12 |
| 1 | 0.3030 | 0.2170 | −28.38% | 10/12 |
| 2 | 0.2170 | 0.1730 | −20.28% | 11/12 |
| 3 | 0.1730 | 0.2170 | +25.43% | 0/12 |
| 4 | 0.2600 | 0.2170 | −16.54% | 9/12 |
| 5 | 0.3030 | 0.1730 | −42.90% | 12/12 |

Lift now checks `face == 2 * D - 1` before dispatching the other
faces. In 3D this reduces the number of source-level comparisons for
face 5 from three to one. Faces 0 and 4 take one extra comparison each,
and face 3 takes two extra comparisons.
Both layouts and all polynomial degrees share one calculation. The
factor for each normal mode, the reverse traversal of face entries and
the copy before the first store are unchanged. No buffer was added.

This follows the direction-based face operations in
[Kronbichler and Kormann](https://arxiv.org/abs/1711.03590)
and the runtime-to-compile-time dispatch pattern in
[Boost.Mp11](https://www.boost.org/doc/libs/latest/libs/mp11/doc/html/mp11.html#mp_with_index).
We selected the comparison order by measuring six alternatives on MrCharlie.

#### Comparison with the generated kernels

The new lift retained **200/200** wins, including all 96 trace and lift
cases. The closest was degree-one in-place Legendre to Bernstein,
0.9765 vs 1.0115 ns/cell (3.46% faster). The closest separate result
was degree-one trace on face 2, 0.2845 vs 0.3240 ns/cell (12.19% faster).

| Degree | [Separate wins](benchmark/results/dg_face_lift_separate_mrcharlie.csv) | [In-place wins](benchmark/results/dg_face_lift_in_place_mrcharlie.csv) | Total |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

The revised medians also beat **all 200** stored generated medians
from each of the two earlier studies, the
[upper tensor trace comparison](benchmark/results/dg_upper_trace_medians_mrcharlie.csv)
and the [fixed-stride lift comparison](benchmark/results/dg_lift_stride_medians_mrcharlie.csv).
These historical checks used the stored values. The fresh comparison
above measured all three executables together.

The face 5 results below use the full sweep. Only total-degree operators
have generated equivalents. All timings are ns/cell with separate output.

| Degree | Total lift generated | Total lift previous | Total lift revised | Change vs previous | Tensor trace previous | Tensor trace revised | Change vs previous |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.2030 | 0.1010 | 0.0880 | −12.87% | 0.0410 | 0.0410 | 0.00% |
| 1 | 0.3540 | 0.3030 | 0.1730 | −42.90% | 0.2470 | 0.2600 | +5.26% |
| 2 | 0.7510 | 0.6140 | 0.6500 | +5.86% | 0.7800 | 1.0850 | +39.10% |
| 3 | 1.4205 | 0.8670 | 1.1700 | +34.95% | 2.0800 | 2.0800 | 0.00% |

#### Changes from the previous templates

The [624 medians](benchmark/results/dg_face_lift_medians_mrcharlie.csv)
include timing shifts in kernels whose source did not change, including
trace. Small changes in either direction can reflect binary layout or
measurement variability. The counts use strict comparisons of the
recorded medians.

| Cases | Faster | Tied | Slower | Slower by over 5% |
| --- | ---: | ---: | ---: | ---: |
| 200 with generated equivalents | 71 | 30 | 99 | 12 |
| 16 additional total-degree cases | 8 | 2 | 6 | 0 |
| 408 tensor cases | 167 | 63 | 178 | 31 |

The following 12 cases with generated equivalents slowed by more than
5% relative to the previous templates. Times are ns/cell.

| Output | Degree | Operator | Generated | Previous | Revised | Increase |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 0 | Lift, face 1 | 0.2030 | 0.0810 | 0.0880 | 8.64% |
| Separate | 0 | Lift, face 2 | 0.2030 | 0.0810 | 0.0875 | 8.02% |
| In-place | 1 | Lift, face 1 | 0.7425 | 0.4660 | 0.4905 | 5.26% |
| Separate | 1 | Lift, face 3 | 0.3685 | 0.1730 | 0.2170 | 25.43% |
| Separate | 1 | Gauss synthesis | 3.7670 | 0.6155 | 0.6505 | 5.69% |
| Separate | 1 | Taylor to Legendre | 1.7310 | 0.3470 | 0.3900 | 12.39% |
| Separate | 2 | Lift, face 5 | 0.7510 | 0.6140 | 0.6500 | 5.86% |
| Separate | 2 | Trace, face 0 | 0.5815 | 0.3590 | 0.3900 | 8.64% |
| Separate | 2 | Trace, face 3 | 0.6120 | 0.3900 | 0.4330 | 11.03% |
| Separate | 2 | Trace, face 4 | 0.6155 | 0.3900 | 0.4330 | 11.03% |
| Separate | 3 | Lift, face 4 | 1.4280 | 0.8670 | 1.1720 | 35.18% |
| Separate | 3 | Lift, face 5 | 1.4205 | 0.8670 | 1.1700 | 34.95% |

Among tensor cases, degree-three separate lift on face 2 had the largest
absolute increase, from 2.7875 to 4.0310 ns/cell (+44.61%). The largest
percentage increase was the degree-zero projected Lobatto derivative
with separate output on each axis, from 0.0430 to 0.1220 (+183.72%).

#### Measurement and checks

We compiled the benchmark objects on Sagan with GCC 13.4, C++23 and
`-O3 -DNDEBUG -march=skylake-avx512`. The kernels used `-ffp-contract=off`.
MrCharlie linked the binaries and ran all measurements on CPU 17 with
its sibling reserved idle. The reference binaries were the generated
library from `dcbde74` and the previous templates from `917b3a5`. We
reused the executables from the preceding comparison and checked their
SHA-256 digests. The benchmark used 3D, eight-lane SIMD double and
orders 1–4. Each pass reported the median of seven samples in ns/cell.

The [12 independent pairs](benchmark/results/dg_face_lift_targets_mrcharlie.csv)
alternated which template ran first. For total degree we ran all six
orders of the three implementations once each. The
[four tensor passes](benchmark/results/dg_face_lift_tensor_mrcharlie.csv)
used both execution orders twice. We compared medians of the recorded
decimal values. The initial screen was excluded from these results.

The monitor recorded no retries during the comparison. Sibling CPU 41
was active for 0.065% of the monitored time. Each of the six candidates
matched the preceding implementation byte for byte on randomized double
SIMD trace and lift checks for both layouts and placements.

MrCharlie passed all 688 Release tests from the eight DG and AMR
transfer test files. All 1,985,904 SIMD float and double values matched
the previous templates byte for byte across dimensions and orders 1–4,
both layouts and both placements. Randomized trace and lift checks
passed under ASan and UBSan for both precisions. We compared all 25
project inputs of those test files with `de832a8` plus the lift edit
and reran the Release and byte comparisons on MrCharlie.

### Upper tensor trace on MrCharlie, 2026-12-26

The degree-one tensor trace on face 5 fell from **0.3470 to 0.2470 ns/cell**
with separate output, a 28.82% reduction. It improved in every one of
the [12 alternating pairs](benchmark/results/dg_upper_trace_targets_mrcharlie.csv).

For tensor layouts, trace checks the upper face of the last axis
(`2 * D - 1`) first. Its normal modes are contiguous, and the Legendre
endpoint values are all +1. In 3D the source now takes one comparison
to select face 5 instead of three. Faces 0 and 4 take one extra comparison
each, and face 3 takes two extra comparisons. All faces except face 5
use binary dispatch over the smaller range. Total-degree dispatch, the accumulation order,
forward traversal for shared storage and lift are unchanged. One trace
body handles every polynomial degree.

Related designs include the compile-time normal direction in
[deal.II's face contraction](https://dealii.org/9.3.3/doxygen/deal.II/structinternal_1_1EvaluatorTensorProduct_3_01evaluate__general_00_01dim_00_01n__rows_00_01n__colc1f9f6fc409053d6ee6425bb379be4d8.html)
and runtime index conversion in
[Boost.Mp11](https://www.boost.org/doc/libs/latest/libs/mp11/doc/html/mp11.html#mp_with_index).

The [native confirmation](benchmark/results/dg_upper_trace_native_mrcharlie.csv)
reused the previous executable from the fixed-stride lift study. The
revised trace was faster in all 12 pairs again. The paired results
below use matching compilers within each row.

| Build | Previous ns/cell | Revised ns/cell | Change |
| --- | ---: | ---: | ---: |
| Sagan GCC 13.4, Skylake AVX-512 | 0.3470 | 0.2470 | −28.82% |
| MrCharlie GCC 13.3, native | 0.3030 | 0.2470 | −18.48% |

#### Generated and previous kernels

All 200 total-degree medians beat the generated implementation compiled
with the same toolchain, including all 96 trace and lift cases.
The closest was degree-one in-place Legendre to Bernstein, at 0.9770
vs 1.0130 ns/cell (3.55% faster). The generated code has no tensor layout.

| Degree | [Separate wins](benchmark/results/dg_upper_trace_separate_mrcharlie.csv) | [In-place wins](benchmark/results/dg_upper_trace_in_place_mrcharlie.csv) | Total |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

For comparison, against the [earlier GCC 13.3 generated medians](benchmark/results/dg_lift_stride_medians_mrcharlie.csv)
the GCC 13.4 revision won 199 and tied one. Degree-one separate lift
on face 5 tied at 0.3030 ns/cell. Comparing different compiler builds
can change these small timings even for unchanged code.

The [624 medians](benchmark/results/dg_upper_trace_medians_mrcharlie.csv)
also compare the revision with the **previous templates** compiled using
the same flags. Of the 200 cases that have generated equivalents, 90
improved, 40 tied and 70 took longer. This includes timing changes in
untouched kernels such as lift. The other 424 cases have no generated
equivalent.

| Cases vs previous templates | Faster | Tied | Slower | Slower by over 5% |
| --- | ---: | ---: | ---: | ---: |
| 200 with generated equivalents | 90 | 40 | 70 | 20 |
| 16 additional total-degree cases | 5 | 4 | 7 | 2 |
| [408 tensor cases](benchmark/results/dg_upper_trace_tensor_mrcharlie.csv) | 169 | 23 | 216 | 46 |

In the independent four-pass tensor sweep, separate-output trace on
face 5 improved at degrees 0–2 and tied at degree 3. Times are ns/cell.

| Degree | Previous | Revised | Change |
| ---: | ---: | ---: | ---: |
| 0 | 0.0810 | 0.0410 | −49.38% |
| 1 | 0.3470 | 0.2465 | −28.96% |
| 2 | 0.9540 | 0.7800 | −18.24% |
| 3 | 2.0800 | 2.0800 | 0.00% |

The largest percentage increase among tensor cases was degree-zero
separate lift on face 1, from 0.0815 to 0.2030 ns/cell (+149.08%).
The largest absolute increase was degree-three separate Lobatto
analysis, from 60.3615 to 61.5410 ns/cell (+1.95%). In the paired
degree-one tensor runs, all six trace medians fell with both compilers,
while separate lift on face 0 rose from 0.3900 to 0.4330 ns/cell on
GCC 13.4 and from 0.3470 to 0.4330 on GCC 13.3.

For total degree, these are all 20 increases over 5% among the 200
cases with generated equivalents. Each time column is in ns/cell.

| Output | Degree | Operator | Generated | Previous | Revised | Change vs previous |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 0 | Lift, face 3 | 0.2030 | 0.1220 | 0.1535 | +25.82% |
| Separate | 0 | Trace, each face 0–5 | 0.2030 | 0.0410 | 0.0810 | +97.56% |
| Separate | 1 | Legendre to Taylor | 0.7850 | 0.3470 | 0.3900 | +12.39% |
| Separate | 1 | Lift, face 5 | 0.3540 | 0.2600 | 0.3030 | +16.54% |
| Separate | 1 | Trace, face 0 | 0.3240 | 0.1460 | 0.2260 | +54.79% |
| Separate | 1 | Trace, face 1 | 0.3650 | 0.1620 | 0.2430 | +50.00% |
| Separate | 1 | Trace, face 2 | 0.3240 | 0.1460 | 0.2840 | +94.52% |
| Separate | 1 | Trace, face 3 | 0.3240 | 0.1620 | 0.2230 | +37.65% |
| Separate | 1 | Trace, face 4 | 0.3650 | 0.1620 | 0.2030 | +25.31% |
| Separate | 2 | Legendre to Bernstein | 8.1270 | 3.2500 | 3.5205 | +8.32% |
| In-place | 2 | Legendre to Bernstein | 5.3820 | 3.5970 | 3.9420 | +9.59% |
| Separate | 2 | Gauss synthesis | 12.8490 | 3.2875 | 3.5605 | +8.30% |
| In-place | 2 | Gauss synthesis | 10.2330 | 3.5965 | 3.8790 | +7.85% |
| Separate | 3 | Lift, face 2 | 1.4215 | 0.8670 | 1.2130 | +39.91% |
| Separate | 3 | Lift, face 3 | 1.4000 | 0.8670 | 1.2140 | +40.02% |

#### Measurement and verification

The unmodified 3D benchmark used eight-lane SIMD double on MrCharlie
CPU 17 with sibling 41 reserved idle. Sagan compiled the primary builds
with GCC 13.4, C++23 and `-O3 -DNDEBUG -march=skylake-avx512`. MrCharlie
linked and ran the objects. The template baseline was `20530de` and
the revision changed only trace. The generated implementation came
from `dcbde74`. The kernels used `-ffp-contract=off` and the generated
library retained its project compile and link options.

Each pass reported the median of seven samples. For total degree we
used 12 passes, twice in each of the six possible execution orders.
An unrelated build interrupted the ninth in-place pass. We discarded
that entire partial pass and resumed at pass nine in a quiet window.
Tensor cases used four passes, twice in each order. The separate
12-pair trace runs measured the target independently of the tensor sweep.
During the final tensor pass the monitor rejected two attempts that
overlapped other activity. We reran the affected block once the host
was quiet. Only accepted measurements enter the medians.

On MrCharlie all 688 Release tests passed. All 1,985,904 SIMD float
and double values matched the preceding templates byte for byte across
dimensions and orders 1–4 in both layouts and both placements. Randomized
face checks compared separate and in-place trace and lift under ASan and
UBSan for both precisions.

After updating to `62444e1` with the revised header, we checked all 25
project dependencies of the eight test files against the tested sources
and repeated the Release and byte comparisons on MrCharlie.
The subsequent merge at `72c144b` left all those inputs unchanged.

### Fixed-stride DG lift on MrCharlie, 2026-12-26

In [12 paired runs](benchmark/results/dg_lift_stride_targets_mrcharlie.csv),
degree-three tensor lift on face 2 improved in every pair. The degree-one
tensor trace on face 5 took longer in every pair. The other seven target
medians tied. All nine were below the [December 24 measurements](benchmark/results/dg_face_index_medians_mrcharlie.csv).

| Layout | Degree | Separate output | Dec 24 | Fresh baseline | Revised | Change vs fresh |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Total | 0 | Trace, each face 0–5 | 0.0810 | 0.0410 | 0.0410 | 0.00% |
| Tensor | 1 | Trace, face 5 | 0.4460 | 0.2500 | 0.3030 | +21.20% |
| Tensor | 2 | Trace, face 5 | 0.9540 | 0.7800 | 0.7800 | 0.00% |
| Tensor | 3 | Lift, face 2 | 5.2435 | 5.2440 | 4.3340 | −17.35% |

Times are median ns/cell. The December 24 column uses the full sweep
(four passes for tensor layouts). The paired runs alternate execution
order. The fresh build already recovered the trace timings. Trace source
is unchanged in this revision. These short timings depend on the compiled
layout, so the paired columns give the comparison for this change.

For each full line, lift computes the address of the first volume mode
once. Successive normal powers are a fixed stride apart, as in the
tensor indexing in [Kronbichler and Kormann, §3.3](https://arxiv.org/pdf/1711.03590).
Compact lines still use the graded index map. Both layouts read the
input backward and copy each value before writing, preserving in-place
operation without extra buffers or degree-specific code.

#### Generated and starting kernels

The revision beat the generated kernels at `dcbde74` in all 200 common
cases, including all 96 trace and lift cases. The closest result was
degree-one separate-output Gauss derivative analysis along axis 2 at
0.4770 vs 0.4990 ns/cell (4.41% faster).

| Degree | [Separate wins](benchmark/results/dg_lift_stride_separate_mrcharlie.csv) | [In-place wins](benchmark/results/dg_lift_stride_in_place_mrcharlie.csv) | Total |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

Against the fresh templates, 80 of those 200 medians improved, 45 tied
and 75 took longer. All 16 increases above 5% used separate output.
The table groups them by degree and operator. Times are ns/cell.

| Degree | Operator | Fresh | Revised | Increase |
| ---: | --- | ---: | ---: | ---: |
| 0 | Gauss analysis and synthesis, Bernstein and Taylor transforms in both directions | 0.2030 | 0.2430 | 19.70% |
| 0 | Lift, face 0 | 0.1220 | 0.1620 | 32.79% |
| 1 | Legendre to Taylor | 0.3030 | 0.3900 | 28.71% |
| 1 | Taylor to Legendre | 0.3030 | 0.3470 | 14.52% |
| 1 | Lift, faces 0 and 4 | 0.2600 | 0.3030 | 16.54% |
| 1 | Lift, face 2 | 0.2600 | 0.3035 | 16.73% |
| 1 | Lift, face 3 | 0.1730 | 0.3030 | 75.14% |
| 1 | Trace, face 4 | 0.1620 | 0.2030 | 25.31% |
| 2 | Trace, face 1 | 0.3590 | 0.4330 | 20.61% |
| 2 | Trace, face 2 | 0.3580 | 0.4500 | 25.70% |

The [624 medians](benchmark/results/dg_lift_stride_medians_mrcharlie.csv)
also cover 16 total-degree subcell cases and
[408 tensor cases](benchmark/results/dg_lift_stride_tensor_mrcharlie.csv)
without a generated equivalent. Two subcell and 43 tensor medians rose
by more than 5%. All six degree-zero **tensor** traces with separate
output rose from 0.0410 to 0.0810 ns/cell. Degree-three tensor trace
on face 5 had the largest absolute increase, from 2.0800 to 3.0785.

#### Method and verification

Both template builds use `3369ed7` with only the lift change in the
revised build. The unmodified 3D benchmark ran on MrCharlie CPU 17
with its sibling idle, GCC 13.3, Release, `-march=native -ffp-contract=off`
and eight-lane SIMD double. Each pass reported the median of seven
samples. The total-degree sweep ran 12 passes per build, twice in
each of the six execution orders. The tensor sweep ran four passes,
twice in each order. Comparisons use the recorded decimal medians.

The [64 × 64 order-3 Sod step](benchmark/results/dg_lift_stride_step_mrcharlie.csv)
ran 60 times per build with one HPX worker. The revised median was
10.0277 ms, 0.69% slower than the starting 9.9589 ms and 4.28% faster
than the generated 10.4760 ms. All 122,880 coefficients matched the
starting templates byte for byte. The maximum absolute difference
from generated code was 2.27e-16. All 1,392 coefficient checksums
agreed between template builds.

On MrCharlie the timing monitor saw no concurrent builds and no
rounds needed a retry. The revised DG header was also tested on top
of `210d90c`. All 525 DG, basis and Lobatto tests passed under ASan
and UBSan. All 1,985,904 SIMD float and double values matched the
starting build byte for byte across dimensions and orders 1–4,
both layouts and both placements.
All 688 Release tests passed. The integrated build reproduced the
122,880 coefficients from the revised Sod run byte for byte.

### Direct mode indexing for DG faces on MrCharlie, 2026-12-24

All six degree-zero tensor traces and both degree-one targets took less
time in each of the 12 [paired runs](benchmark/results/dg_face_index_targets_mrcharlie.csv).
The table gives median ns per cell with separate output. Percentages
compare the revised templates to the preceding trace dispatch build.

| Layout | Degree | Operator | Earlier | Starting | Revised | Change |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Tensor | 0 | Trace, each face 0–5 | 0.0840–0.0870 | 0.1220 | 0.0410 | −66.39% |
| Total | 1 | Trace, face 5 | 0.1460 | 0.2570 | 0.1460 | −43.19% |
| Tensor | 1 | Lift, face 5 | 0.3470 | 0.4330 | 0.3470 | −19.86% |

The paired runs used `575cfe1` (`before_regression`), the trace dispatch
version described below (`original`) and the revised kernels (`tuned`).
Each of the six execution orders ran twice. All six degree-one tensor
lifts improved, reaching 0.3470 ns per cell on every face. Degree-one
total trace on face 4 also improved, from 0.2570 to 0.1620.

Some earlier trace gains reversed in the same paired measurements.

| Layout | Degree | Trace face | Starting | Revised | Change |
| --- | ---: | --- | ---: | ---: | ---: |
| Total | 0 | Each of 0–5 | 0.0410 | 0.0810 | +97.56% |
| Tensor | 1 | 5 | 0.2490 | 0.4460 | +79.12% |
| Tensor | 2 | 5 | 0.7800 | 0.9530 | +22.18% |

Both templates dispatch directly on the original face number and call
`ModeLines::index<axis>(j, k)` to map face entry `j` and normal power `k`
to a volume mode. This removes the separate first-mode calculation and
pointer arithmetic. Trace reads forward and lift reads backward, preserving
in-place operation. The change adds no buffers or degree specializations.

The normal-direction evaluation follows
[Kronbichler and Kormann, Eq. 7 and §3.3](https://arxiv.org/pdf/1711.03590).
At degree zero, the timed tensor trace loop in both executables still
contains one SIMD load, one SIMD store and loop control. The loop addresses
differ. These short timings can depend on [code alignment](https://devblogs.microsoft.com/dotnet/loop-alignment-in-net-6/)
and may change with the compiler or surrounding code.

#### Generated and previous kernels

The revised templates beat the generated kernels at `dcbde74` in all
200 comparable cases, including all 96 trace and lift faces. Degree-three
in-place lift on face 5 had the smallest lead at 3.84% (1.2260 vs
1.2750 ns per cell).

| Degree | [Separate wins](benchmark/results/dg_face_index_separate_mrcharlie.csv) | [In-place wins](benchmark/results/dg_face_index_in_place_mrcharlie.csv) | Total |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

Compared with the starting templates, 70 of those 200 medians improved,
52 tied and 78 took longer. The 15 increases above 5% are grouped below.
Timings are in ns per cell.

| Placement | Degree | Operator | Generated | Starting | Revised | Change |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 0 | Gauss analysis and synthesis | 0.4050–0.4460 | 0.2030 | 0.2430 | +19.70% |
| Separate | 0 | Legendre ↔ Bernstein, Legendre ↔ Taylor | 0.4050–0.4460 | 0.2030 | 0.2430 | +19.70% |
| Separate | 0 | Trace, each face 0–5 | 0.2430 | 0.0410 | 0.0810 | +97.56% |
| Separate | 1 | Trace, face 3 | 0.3240 | 0.1460 | 0.1625 | +11.30% |
| Separate | 3 | Trace, face 5 | 0.8730 | 0.6740 | 0.7800 | +15.73% |
| In place | 2 | Trace, face 0 | 0.7625 | 0.5735 | 0.7105 | +23.89% |

The [624 medians](benchmark/results/dg_face_index_medians_mrcharlie.csv)
also cover 16 total-degree subcell cases and
[408 tensor cases](benchmark/results/dg_face_index_tensor_mrcharlie.csv)
without generated counterparts. Of the tensor medians, 185 improved,
35 tied and 188 took longer, with 38 increases above 5%. The largest
absolute increase was degree-three separate lift on face 2, from
2.7760 to 5.2435 ns per cell (+88.89%). Each of its four runs was
slower. The largest percentage increase was degree-zero separate Gauss
weak differentiation on all three axes, from 0.0430 to 0.1220 ns per
cell (+183.72%). The tensor sweep measured degree-one lift on face 5
at 0.3475 ns per cell, within 0.0005 of the 12-run paired result.

#### Verification

The unmodified 3D benchmark ran on CPU 17 of MrCharlie's Xeon Gold 5118
with GCC 13.3, Release, `-march=native -ffp-contract=off` and eight-lane
SIMD double. Each pass reported the median of seven samples. Total-degree
cases ran 12 times per build, twice in each of six execution orders.
The tensor sweep ran both templates four times, twice in each order.
Computation of medians and ties used the recorded decimal values.
The timing monitor detected no overlapping builds. All three reference
executables matched their previous checksums, and rebuilding the final
benchmark reproduced the screened executable byte for byte.

Both Sagan and MrCharlie passed 828 Release tests and 525 DG, basis
and Lobatto tests under ASan and UBSan. On MrCharlie all 1,985,904
SIMD float and double values matched the starting build byte for byte
across dimensions and orders 1–4, both layouts and both placements.
All 1,392 coefficient checksums agreed.

The [64 × 64 order-3 Sod step](benchmark/results/dg_face_index_step_mrcharlie.csv)
ran 60 times per build with one HPX worker. Medians were 10.5115 ms
generated, 9.3711 ms starting and 9.4038 ms revised. This was 0.35%
slower than the starting templates and 10.54% faster than generated
code. All 122,880 coefficients matched the starting templates byte for
byte. The largest absolute difference from generated code was 2.27e-16.

### Face trace dispatch on MrCharlie, 2026-12-24

The separate-output total-degree trace at degree zero and the
degree-one tensor trace on face 5 regained their earlier medians.
All seven comparisons improved in every one of the 12 paired runs.
The additional degree-zero tensor check showed a slowdown on all six
faces.

| Layout | Degree | Trace face | Earlier | Starting | Revised | Change vs starting |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Total | 0 | Each of 0–5 | 0.0410 | 0.0810 | 0.0410 | −49.38% |
| Tensor | 1 | 5 | 0.2490 | 0.4460 | 0.2490 | −44.17% |
| Tensor | 0 | 0, 1, 4 | 0.0410 | 0.0840 | 0.1220 | +45.24% |
| Tensor | 0 | 3 | 0.0410 | 0.0845 | 0.1220 | +44.38% |
| Tensor | 0 | 2, 5 | 0.0410 | 0.0850 | 0.1220 | +43.53% |

Times are medians in ns per cell. The
[paired runs](benchmark/results/dg_trace_dispatch_targets_mrcharlie.csv)
use `ca3af4c` as the earlier build (`before_regression`), `575cfe1` as
the starting build (`original`) and the revised templates (`tuned`).
Each build ran twice in each of the six execution orders.

The trace kernel now dispatches faces in descending order. It maps the
selected index back to the original face at compile time, keeping the
axis and sign unchanged. Trace and lift share `firstMode<axis>`, which
computes the start of a full line by stride and looks up the first
compact mode in the graded table. Mode traversal, accumulation order
and in-place storage are unchanged. All degrees use the same templates.

The line evaluation follows the normal-direction interpolation in
[Kronbichler and Kormann, Eq. 7](https://arxiv.org/pdf/1711.03590#page=5).
The dispatch order is an empirical choice for this executable. At degree
zero, GCC emits a vector load and store in the measured trace loop for
both the starting and revised total-degree kernels. The code layout
differs. [Loop alignment](https://devblogs.microsoft.com/dotnet/loop-alignment-in-net-6/)
can affect these short timings, so the measured gains may change with a
different compiler or surrounding code.

#### Generated and previous kernels

All 200 medians were faster than generated code at `dcbde74`, including
all 96 individual trace and lift faces. The smallest lead was 3.11%
for degree-two in-place trace on face 4 (0.7170 vs 0.7400 ns per cell).

| Degree | [Separate wins](benchmark/results/dg_trace_dispatch_separate_mrcharlie.csv) | [In-place wins](benchmark/results/dg_trace_dispatch_in_place_mrcharlie.csv) | Total |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

Of the same 200 comparisons against the starting templates, 69
improved, 41 tied and 90 took longer. The ten increases
above 5% are shown below, with timings in ns per cell.

| Placement | Degree | Operator | Generated | Starting | Revised | Change |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 0 | Lift, each of faces 1 and 2 | 0.2030 | 0.0810 | 0.0860 | +6.17% |
| Separate | 1 | Trace, face 4 | 0.3240 | 0.1620 | 0.2570 | +58.64% |
| Separate | 1 | Trace, face 5 | 0.3240 | 0.1460 | 0.2570 | +76.03% |
| Separate | 1 | Gauss synthesis | 3.5890 | 0.6520 | 0.7490 | +14.88% |
| Separate | 1 | Bernstein to Legendre | 1.5600 | 1.2580 | 1.3765 | +9.42% |
| Separate | 2 | Trace, face 4 | 0.6150 | 0.3610 | 0.3900 | +8.03% |
| In place | 2 | Trace, face 3 | 0.7680 | 0.5905 | 0.6360 | +7.71% |
| In place | 2 | Trace, face 4 | 0.7400 | 0.5845 | 0.7170 | +22.67% |
| In place | 2 | Trace, face 5 | 0.6990 | 0.5790 | 0.6660 | +15.03% |

The [624 medians](benchmark/results/dg_trace_dispatch_medians_mrcharlie.csv)
also cover 16 total-degree subcell cases and
[408 tensor cases](benchmark/results/dg_trace_dispatch_tensor_mrcharlie.csv)
without generated counterparts. In the tensor sweep, 206 improved, 19
tied and 183 took longer than the starting templates. Degree-one tensor
trace on face 5 decreased from 0.4465 to 0.2495 ns per cell in that
independent four-pass comparison.

The previous pass improved three faces. In the 12-run paired check,
degree-one total trace on face 0 held at 0.1460 ns per cell and degree-two
tensor trace on face 5 held at 0.7800. Degree-one tensor lift on face 5
rose from 0.3470 to 0.4330 (+24.78%), still below 0.6500 in the earlier
build. The largest absolute increase in the tensor sweep was degree-three
separate-face Lobatto synthesis, from 125.2035 to 128.0660 (+2.29%).

#### Verification

The unchanged 3D benchmark ran on CPU 17 of MrCharlie's Xeon Gold 5118
using GCC 13.3, Release, `-march=native -ffp-contract=off` and native
eight-lane SIMD double. Each pass reported the median of seven samples.
Every total-degree case ran 12 times per build. The four tensor passes
ran the two templates twice in each ordering. The generated, starting
and earlier DG executables matched their previous checksums.
An unrelated build overlapped five groups in the first tensor pass.
The timing script discarded and repeated each affected group in full.

Both machines passed 828 Release tests and 525 DG, basis and Lobatto
tests under ASan and UBSan. On MrCharlie, 1,985,904 SIMD float and
double values matched the starting build byte for byte across dimensions
and orders 1–4, both layouts and both placements. All 1,392 coefficient
checksums agreed.

The [64 × 64 order-3 Sod step](benchmark/results/dg_trace_dispatch_step_mrcharlie.csv)
ran 60 times per build using one HPX worker. Medians were 10.5281 ms
generated, 9.4058 ms starting and 9.3872 ms revised (−0.20% vs starting).
All 122,880 coefficients matched the starting templates byte for byte.
The maximum absolute difference from the generated results was
approximately 2.27e-16.

### Three face kernels on MrCharlie, 2026-12-24

All three separate-output targets took less time in every one of 12
paired runs. The [paired measurements](benchmark/results/dg_three_faces_targets_mrcharlie.csv)
use three builds, twice in each execution order. Times are medians in
ns per cell. Changes are relative to the starting templates at `ca3af4c`.

| Layout | Degree | Operator | Earlier | Starting | Revised | Change | Faster runs |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Total | 1 | Trace, face 0 | 0.1460 | 0.2030 | 0.1460 | −28.08% | 12/12 |
| Tensor | 1 | Lift, face 5 | 0.3475 | 0.6500 | 0.3470 | −46.62% | 12/12 |
| Tensor | 2 | Trace, face 5 | 0.7800 | 0.8670 | 0.7805 | −9.98% | 12/12 |

The earlier reference (`before_regression`) is the build before the
fixed-stride trace change below for the two degree-one cases. For
degree two it is the build before the separate-face Lobatto change.
The starting and revised builds are labeled `original` and `tuned`.
The degree-two tensor trace median was 0.0005 ns per cell above the
earlier reference. The separate four-pass tensor comparison measured
0.7800 ns per cell for the revised build.

Trace and lift both walk lines normal to the face, following
[Kronbichler and Kormann, p. 5](https://arxiv.org/pdf/1711.03590#page=5).
For a full line with stride `s = N^(D - 1 - axis)`, each complete
block of `s` face entries skips another `N - 1` blocks in the volume.
This gives the starting index `j + floor(j / s) * (N - 1) * s`.
Mode `k` is `k * s` entries farther along. Compact lines still use the
graded index table. Trace reads forward and lift reads backward to keep
shared storage safe. There are no new buffers or degree specializations.

#### Comparison with generated and previous kernels

The [624 medians](benchmark/results/dg_three_faces_medians_mrcharlie.csv)
cover the same cases as the preceding study. All 200 total-degree
comparisons with generated code at `dcbde74` remained faster, including
all 96 individual trace and lift comparisons. The smallest lead was
4.41% for degree-one separate Gauss derivative analysis on axis 2
(0.4770 vs 0.4990 ns per cell).

| Degree | [Separate wins](benchmark/results/dg_three_faces_separate_mrcharlie.csv) | [In-place wins](benchmark/results/dg_three_faces_in_place_mrcharlie.csv) | Total |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

Relative to the starting templates, 80 of the 200 cases improved, 41
tied and 79 took longer. The 13 increases above 5% are listed below.
Timing changes in unchanged operators reflect the sensitivity of these
short loops to the surrounding compiled code.

| Placement | Degree | Operator | Generated | Starting | Revised | Change |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 0 | Trace, each of six faces | 0.2430 | 0.0410 | 0.0810 | +97.56% |
| Separate | 0 | Lift, face 3 | 0.2030 | 0.1010 | 0.1220 | +20.79% |
| Separate | 1 | Legendre to Taylor | 0.7850 | 0.3030 | 0.3950 | +30.36% |
| Separate | 1 | Taylor to Legendre | 1.7290 | 0.3030 | 0.3470 | +14.52% |
| Separate | 2 | Lift, face 1 | 0.7910 | 0.6565 | 0.6905 | +5.18% |
| In place | 1 | Trace, face 2 | 0.6140 | 0.3940 | 0.4200 | +6.60% |
| In place | 1 | Trace, face 3 | 0.6185 | 0.4025 | 0.4250 | +5.59% |
| In place | 1 | Lift, face 2 | 0.6490 | 0.4655 | 0.4890 | +5.05% |

The 16 additional total-degree subcell cases and the
[408 tensor cases](benchmark/results/dg_three_faces_tensor_mrcharlie.csv)
have no generated counterparts. Of the tensor cases, 168 improved,
28 tied and 212 took longer. At degree one, separate tensor trace on
face 5 increased from 0.2490 to 0.4460 ns per cell (+79.12%). The
largest absolute increase was in-place degree-one tensor Gauss to
subcell conversion, from 3.9685 to 5.3105 ns per cell (+33.82%).

#### Verification

The unchanged benchmark ran on CPU 17 of MrCharlie's Xeon Gold 5118
with GCC 13.3, Release, `-march=native -ffp-contract=off`, 3D native
eight-lane SIMD double and seven samples per pass. The total-degree
comparison used six passes in balanced order with a second cycle for
degree-one separate output, degree-two separate basic kernels and
degree-three basic kernels in both placements. Each tensor build ran
twice in each ordering. No compiler overlap was detected during the
final measurements.

Before integration, both machines passed 823 Release tests and 525 DG,
basis and Lobatto tests under ASan and UBSan. On MrCharlie, 1,985,904
SIMD float and double values matched the starting templates byte for
byte across dimensions and orders 1–4, both layouts and both placements.
All 1,392 coefficient checksums matched.

The [64 × 64 order-3 Sod step](benchmark/results/dg_three_faces_step_mrcharlie.csv)
ran 60 times per build on one HPX worker. Medians were 10.4813 ms
generated, 9.3637 ms starting and 9.3765 ms revised (+0.14% vs starting).
All 122,880 coefficients matched the starting templates byte for byte.
The maximum absolute difference from generated code was 2.28e-16 or less.

### Face trace and lift on MrCharlie, 2026-12-24

The trace loop computes the first volume index once per line. A full
line reads subsequent modes at the compile-time stride
`order^(dimensions - 1 - axis)`. Compact lines use the existing graded
index table. The loop still reads in forward order for shared storage
and accumulates modes in the same order. No new buffers are needed.
All polynomial degrees use the same template.

This follows the normal-direction evaluation of tensor-product faces
described by [Kronbichler and Kormann, p. 5](https://arxiv.org/pdf/1711.03590#page=5).
The lift kernel is unchanged. Its timing in this executable is sensitive
to compilation of surrounding code. The degree-zero trace also reduces
to a load and a store. These short-loop timings are specific to this
build and machine.

The [paired measurements](benchmark/results/dg_trace_lift_targets_mrcharlie.csv)
compare the build before the separate-face Lobatto update below
(`before_regression`), the starting templates including that update
(`original`) and the fixed-stride trace (`tuned`). Each implementation ran
12 times in 3D, twice in each of the six execution orders. Times are
medians in ns per cell for separate output. Negative changes indicate
less time. The six degree-zero faces were measured individually.

| Layout | Degree | Operator | Earlier | Starting | Revised | vs starting | vs earlier | Wins vs starting |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Total | 0 | Trace, each of six faces | 0.0410 | 0.0810 | 0.0410 | -49.38% | 0.00% | 72/72 |
| Total | 3 | Lift, face 2 | 0.8670 | 1.2130 | 0.8670 | -28.52% | 0.00% | 12/12 |
| Tensor | 1 | Trace, face 5 | 0.3470 | 0.4460 | 0.2490 | -44.17% | -28.24% | 12/12 |
| Tensor | 2 | Trace, face 5 | 0.7800 | 0.9530 | 0.8670 | -9.02% | +11.15% | 12/12 |
| Tensor | 3 | Trace, face 5 | 2.0805 | 2.9900 | 2.0800 | -30.43% | -0.02% | 12/12 |

All ten cases improved in every paired run. Nine matched or beat the
earlier median. Degree-two tensor trace on face 5 recovered 0.0860 of
the 0.1730 ns per cell lost in the previous change.

The same paired runs include the other faces. At degree one, all six
tensor trace medians improved. Some tensor lifts became slower. Face 5
rose from 0.3470 to 0.6500 ns per cell at degree one (+87.32%) and
from 1.1700 to 1.6040 at degree two (+37.09%). Degree-three tensor lift
on face 3 rose from 3.7550 to 5.2005 (+38.50%). Degree-three tensor
traces on faces 2 and 3 took 18.76% and 17.58% longer.

#### Comparison with generated code

The [separate-output](benchmark/results/dg_trace_lift_separate_mrcharlie.csv)
and [in-place](benchmark/results/dg_trace_lift_in_place_mrcharlie.csv)
measurements use the same 200 total-degree comparisons with generated
kernels at `dcbde74`, counting each axis and face separately. Generated,
starting and revised builds ran once in every order. A second cycle
covered degree-one separate output, degree-two separate basic kernels
and degree-three basic kernels in both placements. The basic group
covers Gauss analysis, synthesis, derivative analysis, trace and lift.

| Degree | Separate wins | In-place wins | Total wins |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

All 200 medians beat generated code. The smallest lead was 4.41% for
degree-one separate Gauss derivative analysis on axis 2 (0.4770 vs
0.4990 ns per cell). All 96 trace and lift faces remained faster than
generated. Degree-one separate trace on faces 2 and 5 stayed at 0.1460
ns per cell. Lobatto synthesis with separate faces at degrees one through
three stayed within 0.5% of the starting templates.

Among the same 200 cases, 75 were faster than the starting templates,
49 tied and 76 were slower. These 12 took over 5% longer. Each entry
is a median in ns per cell, with changes relative to the starting build.

| Placement | Degree | Operator | Generated | Starting | Revised | Change |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 1 | Gauss synthesis | 3.7610 | 0.6500 | 0.7995 | +23.00% |
| Separate | 1 | Trace, face 0 | 0.3650 | 0.1460 | 0.2030 | +39.04% |
| Separate | 1 | Trace, each of faces 3 and 4 | 0.3240 | 0.1620 | 0.2030 | +25.31% |
| Separate | 2 | Trace, face 1 | 0.6080 | 0.3590 | 0.4330 | +20.61% |
| Separate | 2 | Trace, face 2 | 0.6120 | 0.3580 | 0.4495 | +25.56% |
| Separate | 2 | Lift, face 1 | 0.7910 | 0.5995 | 0.6570 | +9.59% |
| Separate | 2 | Lift, face 2 | 0.7760 | 0.6060 | 0.6940 | +14.52% |
| Separate | 2 | Lift, face 3 | 0.7760 | 0.6065 | 0.6930 | +14.26% |
| In place | 1 | Trace, face 4 | 0.6105 | 0.4165 | 0.4675 | +12.24% |
| In place | 2 | Trace, face 2 | 0.7630 | 0.5825 | 0.6280 | +7.81% |
| In place | 3 | Trace, face 0 | 0.9735 | 0.8110 | 0.9295 | +14.61% |

The [624 medians](benchmark/results/dg_trace_lift_medians_mrcharlie.csv)
also include 16 total-degree subcell cases and 408
[tensor cases](benchmark/results/dg_trace_lift_tensor_mrcharlie.csv)
without generated counterparts. A build overlapped the first tensor
comparison. The complete four-pass tensor comparison was repeated with
no detected build overlap. The tables and CSV use that repeat. Each
template build ran twice in each ordering. The three tensor face 5 trace
medians agreed with the independent 12-pass comparison above.

Across all 408 tensor cases, 174 medians improved, 41 tied and 193 took
longer. Degree-two separate Lobatto volume synthesis rose from 14.8050 to
17.3880 ns per cell (+17.45%). The largest percentage increase was
degree-one tensor lift on face 5 (+87.32%).

#### Checks and reproducibility

The local build used GCC 15.2. On MrCharlie, GCC 13.3 built the Release
benchmarks with `-march=native -ffp-contract=off`. Timings used native
eight-lane SIMD double on CPU 17 of a Xeon Gold 5118. Each pass reports
the median of seven samples. In-place timings include two clock reads
per eight calls and exclude the refill. The benchmark source is unchanged
and all three reference executables matched their previous hashes.

Both machines passed 778 Release tests and 525 DG, basis and Lobatto
tests under ASan and UBSan before integration. A separate check on
MrCharlie compared 1,985,904 SIMD float and double values for dimensions
and orders 1–4, both layouts and quadratures, every axis and every face.
Separate and in-place results agreed. The output matched the starting
templates byte for byte.
All 1,392 coefficient checksums agreed.

The [64 × 64 order-3 Sod step](benchmark/results/dg_trace_lift_step_mrcharlie.csv)
ran 60 times per build, ten in each ordering, with one HPX worker on CPU 17.
Medians were 10.4803 ms generated, 9.3737 ms starting and 9.3579 ms revised.
The starting and revised step executables were byte-identical, so the
0.17% difference reflects timing variation. All 122,880 final coefficients
matched the starting templates byte for byte.

### Trace and Lobatto synthesis with separate faces on MrCharlie, 2026-12-23

All four targets were faster in **12 of 12 runs** against the starting
templates. Trace matched the earlier median at the recorded precision.
Lobatto synthesis with separate faces recovered its earlier speed at
all three degrees. The benchmark still evaluates the volume and each
of the six faces separately, including a trace and 2D synthesis per face.

The [paired runs](benchmark/results/dg_lobatto_faces_targets_mrcharlie.csv)
compare three 3D total-degree builds. The earlier build (`before_regression`)
predates the tensor Gauss update below. The starting build (`original`)
includes that update. The revised build (`tuned`) changes the trace loop
bound and how synthesis returns its result. Each of the six execution
orders ran twice. Times are medians in ns per cell, with negative changes
indicating less time.

| Degree | Separate output | Earlier | Starting | Revised | vs starting | vs earlier |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Trace, face 5 | 0.1460 | 0.2030 | 0.1460 | -28.08% | 0.00% |
| 1 | Lobatto with faces | 15.7845 | 21.6920 | 15.7165 | -27.55% | -0.43% |
| 2 | Lobatto with faces | 37.6775 | 47.1040 | 37.0070 | -21.44% | -1.78% |
| 3 | Lobatto with faces | 84.9250 | 105.9950 | 78.0325 | -26.38% | -8.12% |

Trace now iterates directly to the length of each modal line. This keeps
the forward traversal needed by the in-place operator. In GCC 13.3's
degree-one trace loop, face 5 reaches the addition with one fewer taken
branch. Face 2 also retained its 0.1460 ns per cell median.

The public synthesis template now inlines into the caller and uses
the existing `dg_detail::makeResult` helper for separate output. This
gives the compiler one named result for return value optimization.
In the SIMD double benchmark GCC emitted one fewer full-array copy
per face. That eliminates 3,456, 6,144 and 9,600 bytes of copying per
eight-cell call at degrees one, two and three, respectively. The DG
benchmark text section shrank from 6,858,189 to 6,701,161 bytes (2.29%).
The API, arithmetic order, benchmark source and output sizes are unchanged.
All degrees use the same templates.

#### Comparison with generated kernels

The [separate-output](benchmark/results/dg_lobatto_faces_separate_mrcharlie.csv)
and [in-place](benchmark/results/dg_lobatto_faces_in_place_mrcharlie.csv)
runs compare the same 200 total-degree cases against generated code
at `dcbde74`. Each axis and face counts separately. All six orderings of
generated, starting and revised binaries ran once. A second cycle covers
degree-one separate output, degree-two separate basic kernels and
degree-three basic kernels in both placements. The basic kernels are
Gauss analysis, synthesis, derivative analysis, trace and lift.

| Degree | Separate wins | In-place wins | Total wins |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

All 200 revised medians beat generated, including all 96 individual
trace and lift faces. The smallest lead was 4.41% for degree-one Gauss
derivative analysis on axis 2 with separate output (0.4770 vs 0.4990
ns per cell).

Against the starting templates, 75 of those medians were faster, 34 tied
and 91 were slower. Of those 91, 22 took over 5% longer. The largest
increase in ns per cell was degree-three separate lift on face 2. The
largest percentage increase was degree-zero separate trace on all faces.

| Selected cases | Degree | Face | Generated | Starting | Revised | vs starting |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Separate trace | 0 | All six | 0.2430 | 0.0410 | 0.0810 | +97.56% |
| Separate trace | 1 | 3 | 0.3240 | 0.1460 | 0.1620 | +10.96% |
| Separate lift | 3 | 2 | 1.3860 | 0.8670 | 1.2130 | +39.91% |
| Separate trace | 3 | 5 | 0.8730 | 0.6735 | 0.7800 | +15.81% |
| In-place trace | 2 | 0 | 0.7625 | 0.5750 | 0.6925 | +20.43% |
| In-place lift | 1 | 5 | 0.5945 | 0.4620 | 0.4615 | -0.11% |

The [624 medians](benchmark/results/dg_lobatto_faces_medians_mrcharlie.csv)
include the 200 matched cases, 16 additional total-degree subcell cases
and 408 [tensor cases](benchmark/results/dg_lobatto_faces_tensor_mrcharlie.csv).
The tensor runs compare the two template builds four times each, twice in
each order. The table shows starting and revised medians in ns per cell.

| Degree | Tensor Gauss synthesis | Tensor Lobatto synthesis | Tensor Lobatto with faces |
| ---: | ---: | ---: | ---: |
| 0 | 0.2030 → 0.2030 | 0.3650 → 0.3240 | 3.4855 → 3.0805 |
| 1 | 1.0400 → 1.0405 | 6.4675 → 7.3440 | 27.6325 → 18.8660 |
| 2 | 9.7170 → 7.2315 | 19.2430 → 14.8950 | 64.6665 → 48.1605 |
| 3 | 30.7740 → 24.9960 | 51.7770 → 42.3120 | 172.5770 → 124.9420 |

All entries above use separate output. Of the 408 tensor medians, 209
were faster, 47 tied and 152 were slower. The largest absolute increase
was degree-three Lobatto analysis (60.0090 to 78.5985 ns per cell).
The revised measurements ranged from 60.107 to 84.513 ns per cell.

To check the variability, [12 additional paired runs](benchmark/results/dg_lobatto_faces_tensor_repeat_mrcharlie.csv)
covered the separate-output tensor basic kernels at degrees one and three
and the extended kernels at degree three. The table above and the 624
medians retain the original four tensor runs. Pooling all 16 runs reduced
the Lobatto analysis difference to 60.0075 vs 60.0955 ns per cell (+0.15%).
Degree-three Lobatto synthesis with separate faces was faster in all
16 runs (172.3190 to 125.1440 ns per cell, −27.38%).

Separate tensor trace on face 5 was slower in every run. The table
uses all available pairs at each degree.

| Degree | Pairs | Starting | Revised | vs starting |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 16 | 0.3470 | 0.4460 | +28.53% |
| 2 | 4 | 0.7800 | 0.9530 | +22.18% |
| 3 | 16 | 2.0800 | 2.9900 | +43.75% |

#### Checks and reproducibility

The local Release build used GCC 15.2. MrCharlie ran GCC 13.3 Release
with `-march=native -ffp-contract=off` on a Xeon Gold 5118. The kernel
benchmarks used native eight-lane SIMD double on CPU 17. Each pass
reports a median of seven samples. The in-place measurements include
one pair of clock reads per eight calls and exclude refilling the inputs.
The three reference executables matched their previous hashes.

Both machines passed 778 Release tests and 525 DG, basis and Lobatto
tests under ASan and UBSan. On MrCharlie, 1,985,904 mixed-magnitude
SIMD float and double results matched the starting templates byte for
byte. The check compared both placements for dimensions and orders
1–4, both layouts, both quadrature rules and every axis and face.
All 1,392 coefficient checksums agreed.

The [64 × 64 order-3 Sod step](benchmark/results/dg_lobatto_faces_step_mrcharlie.csv)
ran 60 times per build in balanced order with one HPX worker verified
on CPU 17. Medians were 10.4930 ms generated, 9.3674 ms starting and
9.3923 ms revised. The two template executables for this step were
byte-identical, so the 0.27% difference reflects timing variation.
All 122,880 final coefficients matched the starting templates byte for byte.

### Tensor Gauss synthesis on MrCharlie, 2026-12-23

Separate-output tensor Gauss synthesis recovered its earlier speed
at degrees zero and one. Both degrees took less time in all 12 paired
runs against the starting templates. All 200 total-degree medians still
beat the generated kernels at `dcbde74`, including all 96 individual
trace and lift faces.

#### Separate-output synthesis

The [paired measurements](benchmark/results/dg_tensor_gauss_targets_mrcharlie.csv)
compare three 3D tensor builds. The earlier build (`before_regression`)
predates the face dispatch update below. The starting build (`original`)
includes it. The revised build (`tuned`) updates the tensor sweep, synthesis and
trace. Timings are medians in ns per cell. Each build ran
12 times per degree, covering all six execution orders twice. Each run
reports the median of seven samples. Negative changes mean less time.

| Degree | Earlier | Starting | Revised | vs starting | vs earlier | Wins vs starting |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.2030 | 0.7700 | 0.2030 | -73.64% | 0.00% | 12/12 |
| 1 | 1.0400 | 2.0750 | 1.0400 | -49.88% | 0.00% | 12/12 |
| 2 | 9.7140 | 11.0365 | 9.7095 | -12.02% | -0.05% | 12/12 |
| 3 | 30.7710 | 31.3015 | 30.7665 | -1.71% | -0.01% | 12/12 |

At the recorded precision, the degree-zero and degree-one
medians matched the earlier build. Degrees two and three also recovered
their earlier times to within 0.05%.

The tensor expansion uses a forward loop over dimensions. The first
sweep reads the input, and all later sweeps read the output buffer.
GCC unrolls the dimension loop and inlines the synthesis wrapper.
The unroll hint concerns spatial axes. Every polynomial degree uses the
same template. The arithmetic order and buffer sizes are unchanged.

Trace uses the same bound as lift. The loop stops at the length of each
line, with the order as a compile-time upper bound. This keeps the
shorter total-degree lines and preserves forward traversal for in-place
evaluation. An [earlier candidate](benchmark/results/dg_tensor_gauss_intermediate_mrcharlie.csv)
used a fold over axes with the original trace loop. Its degree-three
in-place trace on face 0 split 36 runs evenly with generated code.
In the final comparison that face took 0.8050 ns per cell vs 0.9730
generated, a 17.27% lead with 12 wins in 12 runs.

The file also records the two measurements of degree-zero Lobatto
analysis for that candidate. The first overlapped a build, so the
entire in-place suite was repeated. The final comparison below uses
fresh measurements of the chosen implementation. The monitor detected
no concurrent builds during the final measurements.

In 3D SIMD double Gauss synthesis, GCC replaced three degree-zero sweep
calls with a single vector load. At degree one all 24 packed fused multiply-adds
are in the synthesis function. The previous version left one sweep out of
line. The DG benchmark text section grew from 6,781,265 to 6,858,189 bytes
(+1.13%).

#### Full kernel comparison

The [separate-output](benchmark/results/dg_tensor_gauss_separate_mrcharlie.csv)
and [in-place](benchmark/results/dg_tensor_gauss_in_place_mrcharlie.csv)
comparisons cover the same 200 total-degree cases, with every axis and
face counted separately. Each ordering of generated, starting and revised
builds ran once. A second cycle covers degree-one separate output,
degree-two separate basic operators and degree-three basic operators in
both placements. The basic group comprises Gauss analysis, synthesis,
derivative analysis, trace and lift.

| Degree | Separate wins vs generated | In-place wins vs generated | Total wins |
| ---: | ---: | ---: | ---: |
| 0 | 21/21 | 20/20 | 41/41 |
| 1 | 27/27 | 26/26 | 53/53 |
| 2 | 27/27 | 26/26 | 53/53 |
| 3 | 27/27 | 26/26 | 53/53 |

The smallest lead was 4.41% for degree-one Gauss derivative analysis
on axis 2 with separate output (0.4770 vs 0.4990 ns per cell). Against
the starting templates, 88 cases were faster, 39 tied and 73 were slower.
Seventeen took over 5% longer. Degree-one separate trace on face 2 held
at 0.1460 ns per cell. Degree-one in-place lift on face 5 went from
0.4655 to 0.4680.

Degree-one separate trace on face 5 rose from 0.1460 to 0.2030
(+39.04%). The largest increases in ns per cell were for Lobatto synthesis with
separate faces. This benchmark computes the volume and all six faces.

| Degree | Starting (ns/cell) | Revised (ns/cell) | Change |
| ---: | ---: | ---: | ---: |
| 1 | 15.7990 | 21.6670 | +37.14% |
| 2 | 37.6755 | 47.0985 | +25.01% |
| 3 | 84.0030 | 106.6035 | +26.90% |

The [624 medians](benchmark/results/dg_tensor_gauss_medians_mrcharlie.csv)
also cover 16 total-degree subcell cases and 408
[tensor cases](benchmark/results/dg_tensor_gauss_tensor_mrcharlie.csv)
with no generated counterpart. The independent tensor comparison ran
the two template builds four times each, twice in each order.

In the tensor comparison, 193 cases became faster, 31 tied and 184
became slower. In-place tensor Gauss synthesis improved at all four
degrees. The table shows starting and revised medians in ns per cell.

| Degree | Gauss in place | Lobatto separate output | In-place Legendre to Bernstein |
| ---: | ---: | ---: | ---: |
| 0 | 1.0835 → 0.5120 | 1.2795 → 0.3650 | 0.7140 → 0.5130 |
| 1 | 1.9970 → 1.3810 | 5.5895 → 6.4535 | 1.3810 → 1.3820 |
| 2 | 8.4100 → 7.6135 | 19.7520 → 19.2645 | 7.5125 → 7.5750 |
| 3 | 25.9335 → 25.6395 | 52.9970 → 51.5545 | 25.9815 → 25.5870 |

The largest absolute increase in tensor time was degree-three Lobatto
synthesis with separate faces, from 153.0580 to 171.8900 ns per cell.
The largest percentage increase was the degree-zero projected Lobatto
derivative on axes 0 and 1, from 0.0430 to 0.0880 ns per cell.

#### Checks and reproducibility

The local GCC 15.2 Release build passed. MrCharlie ran the native
eight-lane SIMD double benchmarks on CPU 17 of a Xeon Gold 5118 with
GCC 13.3 Release, `-march=native -ffp-contract=off`. The three reference
benchmark executables matched their previously recorded hashes.
The benchmark source was unchanged. In-place timings include a pair
of clock reads per eight calls and exclude the buffer refill.

Both machines passed all 778 Release tests and 525 DG, basis and
Lobatto tests under ASan and UBSan. A mixed-magnitude comparison checked
1,985,904 SIMD float and double values across dimensions and orders 1–4,
both layouts, both quadrature rules and every axis and face. In-place
and separate outputs agreed. The results matched the starting templates
byte for byte. All 1,392 coefficient checksums matched.

The [64 × 64 order-3 Sod step](benchmark/results/dg_tensor_gauss_step_mrcharlie.csv)
ran 60 times per implementation, ten times in each ordering, with one
HPX worker verified on CPU 17. Median times were 10.4968 ms generated,
9.3652 ms starting and 9.3910 ms revised. The +0.28% difference between
identical template binaries reflects timing variation. The 122,880 final
coefficients matched the starting templates byte for byte.

### Face dispatch on MrCharlie, 2026-12-23

All **200 of 200** 3D total-degree medians were faster than the
generated kernels at `dcbde74`, including all 96 trace and lift faces.
The smallest lead was 4.41% for degree-one Gauss derivative analysis on
axis 2 with separate output (0.4770 vs 0.4990 ns per cell).

`dg_detail::withIndex<2 * D>` chooses a face once per call. The compiler
then knows the normal axis and sign throughout the trace or lift loop.
For example, face 5 always uses axis 2 and the positive sign. This is
the runtime-to-compile-time index conversion used by
[Boost.Mp11's `mp_with_index`](https://www.boost.org/doc/libs/1_67_0/libs/mp11/doc/html/mp11.html).
Our helper splits the index range in half and has no Boost dependency.
Gauss derivative analysis reuses it for axes. Tensor expansion iterates
over a compile-time sequence of axes, keeping the line strides constant.
These changes preserve the arithmetic order, the reverse traversal for
in-place lift and the public API. All degrees use the same source.

#### Degree-one face measurements

Each entry is a median in ns per cell, with change relative to the
starting templates. The earlier build predates the in-place tensor
Bernstein and lift changes below. The starting build includes them.
The [paired runs](benchmark/results/dg_face_pair_targets_mrcharlie.csv)
use each ordering of the three builds twice on CPU 17. The CSV labels
are `before_regression`, `original` and `tuned`, respectively.
The lift medians pool the first 12 runs with
[36 more runs](benchmark/results/dg_face_pair_lift_repeat_mrcharlie.csv)
in the same balanced order. Each pass reports the median of seven samples.

| Total-degree kernel | Earlier | Starting | Revised | Change | Wins vs starting |
| --- | ---: | ---: | ---: | ---: | ---: |
| In-place lift, face 5 | 0.4840 | 0.5145 | 0.4730 | -8.07% | 41/48 |
| Separate trace, face 2 | 0.1820 | 0.2840 | 0.1460 | -48.59% | 12/12 |
| In-place lift, face 0 | 0.4950 | 0.4670 | 0.4900 | +4.93% | 11/48 |
| In-place lift, face 2 | 0.4830 | 0.4675 | 0.4905 | +4.92% | 19/48 |

Lift face 5 beat the earlier build in 36 of 48 runs and trace face 2
in 10 of 12. In-place lift faces 0 and 2 lost some ground against the
starting templates. Both faces remained faster than generated in the
independent comparison below.

#### Comparison with the generated kernels

The independent [separate-output](benchmark/results/dg_face_pair_separate_mrcharlie.csv)
and [in-place](benchmark/results/dg_face_pair_in_place_mrcharlie.csv)
runs cover the same 200 cases as the previous pass. They use 3D,
eight-lane SIMD doubles and a Xeon Gold 5118 with GCC 13.3 Release,
`-march=native -ffp-contract=off`. All six orders of generated, starting
and revised builds ran once. A second cycle covers degree-one separate
output, degree-two separate basic operators and degree-three basic
operators in both placements. Basic operators comprise Gauss analysis,
synthesis, derivative analysis, trace and lift. In-place timings include
two clock reads per eight calls and exclude the buffer refill.

| Degree | Lift face 5 in place, starting | Revised | Change | Trace face 2 separate, starting | Revised | Change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.3550 | 0.3570 | +0.56% | 0.0410 | 0.0810 | +97.56% |
| 1 | 0.5175 | 0.4910 | -5.12% | 0.2840 | 0.1460 | -48.59% |
| 2 | 0.7690 | 0.7590 | -1.30% | 0.3590 | 0.3580 | -0.28% |
| 3 | 1.2010 | 1.2055 | +0.37% | 0.6730 | 0.6730 | 0.00% |

| Comparison | Faster | Tied | Slower |
| --- | ---: | ---: | ---: |
| Separate output vs generated | 102 | 0 | 0 |
| In place vs generated | 98 | 0 | 0 |
| Same 200 cases vs starting templates | 69 | 30 | 101 |
| Tensor vs starting templates | 188 | 25 | 195 |

The [624 medians](benchmark/results/dg_face_pair_medians_mrcharlie.csv)
list every face and axis separately. The 16 extra total-degree subcell
cases and 408 [tensor cases](benchmark/results/dg_face_pair_tensor_mrcharlie.csv)
have no generated counterparts. Each template build runs first
twice in the four tensor comparisons.

Of the 200 cases, 30 took over 5% more time than the starting templates.
Degree-zero separate trace rose from 0.0410 to 0.0810 ns per cell.
Degree-two separate lift on face 3 rose from 0.4840 to 0.6930.
Degree-one in-place tensor Legendre to Bernstein held at 1.3810 vs
1.3820 ns per cell.

Separate-output tensor Gauss synthesis slowed. The first four runs
varied substantially at degree three. The table below pools these with
[12 additional runs](benchmark/results/dg_face_pair_tensor_repeat_mrcharlie.csv)
of the basic separate-output tensor kernels. This follow-up is reported
separately from the 624 medians.

| Degree | Starting (ns/cell) | Revised (ns/cell) | Change | Slower runs |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.2030 | 0.7690 | +278.82% | 16/16 |
| 1 | 1.0580 | 2.0690 | +95.56% | 16/16 |
| 2 | 9.6940 | 10.9770 | +13.23% | 16/16 |
| 3 | 30.7765 | 31.3095 | +1.73% | 12/16 |

#### Validation and solver timing

The local GCC 15.2 Release build succeeded. On MrCharlie, 778 Release
tests and 525 DG, basis and Lobatto tests under ASan and UBSan passed.
A mixed-magnitude check covered 1,985,904 SIMD float and double values
across dimensions and orders 1–4, both layouts and both quadratures.
Both output placements agreed for every face and derivative axis. Outputs
matched the starting templates byte for byte. All 1,392 coefficient
checksums matched. The DG benchmark text size fell from 6,838,537 to
6,781,265 bytes.

The [64 × 64 order-3 Sod step](benchmark/results/dg_face_pair_step_mrcharlie.csv)
ran 60 times per build, ten times in each order, with a single HPX
worker verified on CPU 17. Median times were 10.5013 ms generated, 9.3778 ms
starting and 9.3893 ms revised (−10.59% and +0.12%, respectively).
The 122,880 final coefficients matched the starting templates byte for byte. The largest absolute
difference from generated code was 2.28 × 10⁻¹⁶ or less.

### In-place tensor Bernstein and face lift on MrCharlie

All 200 directly comparable 3D total-degree medians beat the generated
kernels at `dcbde74`, including all 96 individual trace and lift faces.
The smallest lead was 3.73% for degree-two in-place trace on face 2
(0.7365 vs 0.7650 ns per cell). The table below compares three template
builds on the same machine. The earlier build predates the separate-output
Bernstein change. The starting build includes that change. All three
reference benchmark binaries, including generated code, matched their
previous hashes.

#### Degree-one targets

Medians in ns per cell. The change is relative to the starting templates.
The lift rows use total degree.

| In-place kernel | Earlier | Starting | Revised | Change | Wins vs starting |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tensor Legendre to Bernstein | 3.3970 | 4.1235 | 1.3820 | −66.48% | 12/12 |
| Lift, face 0 | 0.4800 | 0.4985 | 0.4780 | −4.11% | 39/48 |
| Lift, face 1 | 0.5000 | 0.4970 | 0.4815 | −3.12% | 34/48 |
| Lift, face 2 | 0.4820 | 0.4865 | 0.4670 | −4.01% | 39/48 |
| Lift, face 3 | 0.4830 | 0.4855 | 0.4740 | −2.37% | 34/48 |
| Lift, face 4 | 0.4810 | 0.4885 | 0.4730 | −3.17% | 37/48 |
| Lift, face 5 | 0.4815 | 0.4925 | 0.5145 | +4.47% | 18/48 |

The [12 targeted passes](benchmark/results/dg_in_place_pair_targets_mrcharlie.csv)
used all six execution orders twice. Face 0 varied enough to warrant
[36 additional passes](benchmark/results/dg_in_place_pair_lift_repeat_mrcharlie.csv)
in the same balanced order. Its starting and revised medians were
0.4955 and 0.4950 initially, then 0.4990 and 0.4755 in the follow-up.
The table pools the individual observations. The revised kernel beat
the earlier build in 27 of 48 passes, consistent with recovery to
roughly the earlier speed.

#### Full comparison by degree

These independent measurements use the same 3D benchmark with native
eight-lane SIMD doubles on CPU 17 of a Xeon Gold 5118. GCC 13.3 compiled
the Release binaries with `-march=native -ffp-contract=off`. Each pass
reports the median of seven samples. In-place timings include two clock
reads per eight calls and exclude buffer refill.

| Degree | Tensor Bernstein, starting | Revised | Change | Total lift face 0, starting | Revised | Change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.5120 | 0.5150 | +0.59% | 0.3550 | 0.3550 | 0.00% |
| 1 | 4.1190 | 1.3835 | -66.41% | 0.4925 | 0.4715 | -4.26% |
| 2 | 9.9810 | 7.6015 | -23.84% | 0.7840 | 0.7830 | -0.13% |
| 3 | 26.1840 | 25.5905 | -2.27% | 1.2115 | 1.2005 | -0.91% |

The [separate-output](benchmark/results/dg_in_place_pair_separate_mrcharlie.csv)
and [in-place](benchmark/results/dg_in_place_pair_in_place_mrcharlie.csv)
total-degree runs cover each ordering of generated, starting and revised
binaries once. A second set of six passes covers degree-one separate
output, degree-two separate basic operators, and degree-three basic
operators in both placements. The basic group includes Gauss analysis,
synthesis, derivative analysis, trace and lift.
The [tensor comparison](benchmark/results/dg_in_place_pair_tensor_mrcharlie.csv)
runs the two template builds four times each with balanced execution
order. The CSV labels `before_regression`, `original` and `tuned` refer
to the earlier, starting and revised templates respectively.

| Comparison | Faster | Tied | Slower |
| --- | ---: | ---: | ---: |
| Separate output vs generated | 102 | 0 | 0 |
| In place vs generated | 98 | 0 | 0 |
| Same 200 cases vs starting templates | 92 | 49 | 59 |
| Tensor vs starting templates | 197 | 39 | 172 |

The [624 individual medians](benchmark/results/dg_in_place_pair_medians_mrcharlie.csv)
include all axes and faces. The generated columns are blank for the
16 extra total-degree subcell cases and all tensor cases. Negative
percentage changes indicate less time per cell. Some operations slowed
relative to the starting templates. Degree-one separate trace on face 2
rose from 0.1820 to 0.2840 ns per cell, and degree-zero separate lift
rose from 0.0430 to 0.0880. Among tensor operations, degree-one
in-place subcell to Bernstein rose from 3.9400 to 5.2695. The benchmark
links the operators into one binary, so instruction placement can change
even for unchanged routines.

#### Implementation and checks

The tensor expansion computes the stride from the dimension index and
unrolls the dimension loop. In the degree-one tensor transform GCC
eliminated all loop branches. Lift dispatches on axis and sign before
the arithmetic and still processes face modes backwards to protect
the shared input. Both changes apply to all polynomial degrees and
require no extra work arrays. The DG benchmark text section decreased
from 6,854,317 to 6,838,537 bytes.

The local GCC 15.2 Release build succeeded. MrCharlie passed all 778
Release tests and 525 DG, basis and Lobatto tests under ASan and UBSan.
The two placements agreed in a comparison of 1,985,904 SIMD float and
double lane values covering dimensions and orders 1–4, both layouts,
both quadrature rules, and all axes and faces. Results matched the
starting templates byte for byte, as did the final Sod state. All
1,392 coefficient benchmark checksums agreed.

A [64 × 64 order-3 Sod step](benchmark/results/dg_in_place_pair_step_mrcharlie.csv)
took 10.4781 ms generated, 9.4299 ms starting and 9.3730 ms revised
(−10.55% and −0.60% respectively). Each implementation ran 60 times,
with each of the six orderings used ten times. The single HPX worker
was verified on CPU 17. The largest absolute difference from generated
code across the 122,880 final coefficients was 2.28 × 10⁻¹⁶ or less.

### Legendre to Bernstein with separate output on MrCharlie

All **200 of 200** directly comparable 3D total-degree medians beat the
generated implementation at `dcbde74`. This includes 102 separate-output
and 98 in-place measurements, counting each face and axis individually.
The narrowest lead was 4.31% for degree-one Gauss derivative analysis on
axis 2 with separate output (0.4770 vs 0.4985 ns per cell).

The degree-one separate-output transform beat both baselines in all 12
passes. Its previous median tied generated code at 1.257 ns per cell.
The new median is 0.613 ns per cell, a 2.05× speedup. On GCC 13.3, a
helper with a single named return lets the expansion write directly to the
caller’s array. The old wrapper copied eight 64-byte SIMD vectors from
the stack to the result. The new wrapper shrank from 338 to 24 bytes.
It uses the same expansion and evaluation order for every degree. The
in-place code is unchanged. The DG benchmark text section fell from
6,863,397 to 6,854,317 bytes.

The [median timings and percentage changes](benchmark/results/dg_bernstein_output_medians_mrcharlie.csv)
cover all 624 measurements. Negative changes mean faster execution.
The generated columns are blank for 16 total-degree subcell cases and
408 tensor cases that have no generated equivalent.

#### Total degree

Each entry gives **generated / previous templates / revised templates**
in ns per cell for Legendre to Bernstein. The previous templates include
the face changes below.

| Degree | Separate output | vs generated | vs previous | In place | vs generated | vs previous |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.4460 / 0.2430 / 0.2430 | -45.52% | 0.00% | 0.7075 / 0.5125 / 0.5120 | -27.63% | -0.10% |
| 1 | 1.2570 / 1.2570 / 0.6130 | -51.23% | -51.23% | 1.0385 / 0.9755 / 0.9760 | -6.02% | +0.05% |
| 2 | 7.9540 / 5.7620 / 3.2500 | -59.14% | -43.60% | 5.3805 / 3.6035 / 3.5955 | -33.18% | -0.22% |
| 3 | 40.3825 / 20.9855 / 14.6650 | -63.68% | -30.12% | 34.6145 / 16.6825 / 16.7590 | -51.58% | +0.46% |

The [separate-output](benchmark/results/dg_bernstein_output_separate_mrcharlie.csv)
and [in-place](benchmark/results/dg_bernstein_output_in_place_mrcharlie.csv)
CSVs label the three versions `generated`, `original` and `tuned`, respectively.
Both baseline binaries matched their hashes from the face measurements.
The Release build used GCC 13.3 with `-march=native -ffp-contract=off`
on a Xeon Gold 5118. Each call handled eight SIMD double lanes on CPU 17.
Each pass reports a median of seven samples. Six passes covered every
ordering of the three implementations. A second set of six covered all
degree-one separate-output operators, degree-two separate-output basic
operators, and degree-three basic operators in both placements. Basic
operators include Gauss analysis, synthesis, derivative analysis, trace
and lift.

Relative to the previous templates, 67 of the 200 medians fell, 78 tied
at the recorded precision and 55 rose. The largest increases were
degree-one in-place lift on face 0 (+2.29%), degree-two separate lift on
face 0 (+1.89%) and degree-three separate Lobatto derivative analysis
on axis 0 (+1.62%).

A [12-pass follow-up](benchmark/results/dg_bernstein_output_repeat_mrcharlie.csv)
balanced the order of the two template versions. The increase on
degree-one in-place lift, face 0, persisted (0.4790 to 0.4935 ns per
cell, +3.03%). The other two changes narrowed to +0.25% and −0.05%.
These follow-up passes are separate from the main comparison.

#### Tensor degree

There is no generated tensor baseline. The [tensor measurements](benchmark/results/dg_bernstein_output_tensor_mrcharlie.csv)
compare **previous / revised** in ns per cell over four passes with the
execution order balanced. They include the basis changes and nodal
operators. The table shows Legendre to Bernstein.

| Degree | Tensor, separate output | Tensor, in place |
| ---: | ---: | ---: |
| 0 | 0.2030 / 0.2030 | 0.5125 / 0.5120 |
| 1 | 3.2500 / 2.7955 | 3.3950 / 4.1280 |
| 2 | 11.1070 / 9.4915 | 8.8260 / 8.8690 |
| 3 | 31.1385 / 25.1635 | 26.2130 / 26.1870 |

Separate-output tensor Legendre to Bernstein was 14.0%, 14.5% and 19.2%
faster at degrees one through three. Across all 408 tensor measurements,
172 medians fell, 50 tied and 186 rose. Of those increases, 36 exceeded
5%. Examples include degree-zero separate trace (0.041 to 0.081 ns per
cell on all six faces) and degree-one in-place Bernstein to subcell
(4.1105 to 5.2730, +28.3%).

The degree-one in-place tensor Legendre to Bernstein slowdown (+21.6%)
also appeared in a [12-pass follow-up](benchmark/results/dg_bernstein_output_tensor_repeat_mrcharlie.csv)
(3.3965 to 4.1280 ns per cell, slower in all 12 passes). In both benchmark
executables this kernel had the same 78 instructions after normalizing
addresses. Its start moved from offset 0 to offset 32 within a 64-byte
cache line. These timings include code layout effects and cannot isolate
the cause of the slowdown.

An experiment unrolling the dimension loop reduced that tensor cost
but caused degree-two separate lift on face 3 to take 0.780 ns per cell
against 0.775 generated and 0.603 previous. The retained implementation
leaves the dimension loops unchanged.

#### Validation

The local GCC 15.2 Release build succeeded. MrCharlie passed all 778
Release tests and 426 DG and basis tests with ASan and UBSan. Across
1,985,904 native SIMD float and double lane values, the new results
matched the previous templates byte for byte. In-place and separate
results agreed. The comparison included dimensions and orders 1–4,
both layouts, both Bernstein directions, Gauss and Lobatto synthesis
and derivative analysis, and all trace and lift faces.

The [64 × 64 order-3 Sod benchmark](benchmark/results/dg_bernstein_output_step_mrcharlie.csv)
took 10.476 / 9.429 / 9.474 ms per step (60 runs each, all six orderings
repeated ten times, single HPX worker verified on CPU 17). The previous
and revised Sod executables were byte-identical. Their 0.48% timing
difference illustrates run-to-run variation. All 122,880 final coefficients
matched the previous templates byte for byte and differed from generated
code by at most 2.28 × 10⁻¹⁶ in absolute value. All 1,392 coefficient
benchmark checksums matched the previous templates.

### Trace and lift by face on MrCharlie

These are ns per cell for 3D total degree on a Xeon Gold 5118, CPU 17,
with GCC 13.3 in Release mode. Each call uses eight SIMD double lanes.
The generated and previous benchmark binaries matched the hashes
from the previous pass.
The generated baseline is `dcbde74`. The previous templates include the
Gauss derivative and Lobatto changes below.

#### Separate-output faces

| Kernel | Degree | Face | Generated | Previous | Tuned | vs generated | vs previous |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Trace | 1 | 2 | 0.3240 | 0.3650 | 0.1820 | -43.83% | -50.14% |
| Trace | 3 | 5 | 0.8730 | 0.9530 | 0.6730 | -22.91% | -29.38% |
| Lift | 3 | 4 | 1.3895 | 1.7100 | 0.8670 | -37.60% | -49.30% |
| Lift | 3 | 5 | 1.3860 | 1.6050 | 0.8670 | -37.45% | -45.98% |

All four targets beat generated code in each of the 12 passes.
All 48 separate face medians were faster than generated. Across the
50 operator and degree medians with separate output, 49 were faster
and degree-one Legendre to Bernstein tied at 1.257 ns per cell.

Relative to the starting templates, 29 separate face medians improved,
14 tied and five rose. The slower cases were degree-one lift on face 2
(0.206 to 0.217) and degree-two trace on faces 0, 2, 4 and 5 (0.331–0.332
to 0.359). For every degree, the sum of the six face medians for each
operator improved or stayed constant. Summing all 48 with equal weight
gives 21.1135 ns per cell before and 18.0155 after (−14.7%). This sum
uses the individual timings, so it excludes any benefits or overhead
of evaluating multiple faces in a single call.

Some other separate-output kernels slowed relative to the previous
templates. Several degree-zero copies rose from 0.203 to 0.243 ns
per cell. Degree-one Lobatto synthesis went from 1.282 to 1.411
(+10.1%). Lobatto synthesis with six separate faces went from 36.184
to 38.722 at degree two (+7.0%) and 82.991 to 86.415 at degree three
(+4.1%). The benchmark runs all operators in one executable, so
changes to inlining and code layout can affect unchanged operations.

All 46 in-place operator and degree medians and all 48 in-place face
medians beat generated code. Compared with the previous templates,
21 in-place face medians improved, four tied and 23 rose. The largest
increase was degree-two trace on face 0 (0.603 to 0.655, +8.6%). The
sum across the in-place face medians fell from 30.1555 to 30.0170 ns
per cell. Across both placements and all individual axes and faces,
199 of the 200 directly comparable total-degree measurements were
faster than generated and one tied.

#### By degree

Each entry is **generated / previous / tuned**. The tables give
the median across the six individual face medians.

| Degree | Separate trace | Separate lift |
| ---: | ---: | ---: |
| 0 | 0.2430 / 0.0810 / 0.0410 | 0.2030 / 0.0430 / 0.0430 |
| 1 | 0.3240 / 0.2770 / 0.1925 | 0.3595 / 0.2115 / 0.2170 |
| 2 | 0.6100 / 0.3320 / 0.3590 | 0.7840 / 0.6115 / 0.6078 |
| 3 | 0.8980 / 0.7415 / 0.6730 | 1.3855 / 0.8670 / 0.8670 |

| Degree | In-place trace | In-place lift |
| ---: | ---: | ---: |
| 0 | 0.5180 / 0.3197 / 0.3195 | 0.5185 / 0.3550 / 0.3558 |
| 1 | 0.6122 / 0.4095 / 0.3965 | 0.6558 / 0.4852 / 0.4860 |
| 2 | 0.7635 / 0.6150 / 0.6170 | 0.8920 / 0.7758 / 0.7785 |
| 3 | 0.9863 / 0.8340 / 0.8327 | 1.2795 / 1.2090 / 1.2098 |

The [separate-output](benchmark/results/dg_face_dispatch_separate_mrcharlie.csv)
and [in-place](benchmark/results/dg_face_dispatch_in_place_mrcharlie.csv)
measurements cover six passes, one for each ordering of the three
implementations. All degree-one separate kernels and the basic
degree-three kernels in both modes include a second set of six passes.
The degree-two separate basic kernels also ran 12 times. Each
measurement is the median of seven samples. The CSV labels are
`generated`, `original` (previous) and `tuned`. Small differences can
reflect code layout and timing variance.

Trace selects the axis first, then adds or subtracts odd modes according
to the face sign. Lift has the polynomial order as a static loop bound
and stops at the end of each compact line. It still reads lines in reverse
order to protect shared input and output buffers. The axis is a template
parameter of the index lookup so the tensor stride is a compile-time
constant. In one dimension a tensor contraction uses a single sweep,
eliminating the unreachable second sweep that triggered a GCC bounds
warning in an intermediate build. The kernels use the same algorithm
at every degree and require no additional scratch arrays.

The DG benchmark text section grew from 6,264,365 to 6,863,397 bytes
(+9.6%). The Sod benchmark text grew from 188,390 to 188,402 bytes.

The [64 × 64 order-3 Sod step](benchmark/results/dg_face_dispatch_step_mrcharlie.csv)
took 10.499 / 9.455 / 9.426 ms (generated / previous / tuned), a change of
-10.23% against generated and -0.32% against previous. There were 60 runs per
implementation with all six execution orders used ten times each. The
process mask covered CPUs 17–19. Each run verified the single HPX worker
on CPU 17 with `--hpx:print-bind`.

The local Release build succeeded. MrCharlie passed all 778 Release
tests and 395 DG and Lobatto tests with ASan and UBSan. A separate
comparison of 1,755,072 SIMD lane values included float and double,
dimensions and orders 1–4, both degree layouts, both quadrature rules,
every face and all derivative directions. Both output modes agreed
and the results matched the previous templates byte for byte.

The final Sod solution matched the previous templates byte for byte.
The maximum absolute difference from generated code was 2.27 × 10⁻¹⁶
across 122,880 coefficients. All 1,392 coefficient benchmark checksums
matched the starting templates.

#### Tensor degree

The [tensor measurements](benchmark/results/dg_face_dispatch_tensor_mrcharlie.csv)
compare **previous / tuned** on the same machine. There is no generated
tensor baseline. Each entry is the median of six face medians over four
passes. Each implementation ran first twice.

| Degree | Separate trace | Separate lift | In-place trace | In-place lift |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.0410 / 0.0410 | 0.0430 / 0.0430 | 0.3203 / 0.3245 | 0.3550 / 0.3570 |
| 1 | 1.4110 / 0.3965 | 0.4768 / 0.4115 | 0.7705 / 0.5403 | 0.6970 / 0.7147 |
| 2 | 4.7942 / 0.7800 | 1.3893 / 1.1700 | 1.1465 / 1.1433 | 1.5048 / 1.5122 |
| 3 | 2.4835 / 2.0810 | 2.8360 / 2.8152 | 5.6037 / 5.5987 | 7.8617 / 8.1765 |

The separate trace and lift medians improved at degrees one through
three and tied at degree zero. In-place lift took 0.5–4.0% longer.
Outside the face kernels the largest median increase was degree-one
separate Gauss synthesis, from 3.060 to 3.446 ns per cell (+12.6%).

### Earlier Gauss derivative analysis, lift and Lobatto synthesis on MrCharlie

These timings are ns per cell on CPU 17 of a Xeon Gold 5118. The Release
builds used GCC 13.3 and native SIMD doubles with eight cells per call.
The kernels use total degree in three dimensions. Polynomial degree is
one less than the order. The generated baseline is `dcbde74`.
The two earlier template builds reproduced their original benchmark
binaries byte for byte.

#### Degree-one Gauss derivative analysis

Each entry gives **generated / previous / tuned**. Axis 2 is contiguous.

| Axis | In place | Separate output |
| ---: | ---: | ---: |
| 0 | 3.0425 / 1.0665 / 0.8765 | 2.5045 / 0.6500 / 0.5710 |
| 1 | 4.2350 / 1.1540 / 0.9295 | 3.9320 / 0.6070 / 0.5890 |
| 2 | 0.9970 / 1.0790 / 0.8330 | 0.4990 / 0.6070 / 0.4770 |

#### Separate lift and combined Lobatto synthesis

Each entry gives **generated / before regression / previous / tuned**.
The first template predates the preceding synthesis and trace pass.
The second is the starting point for this pass. Lift takes the median
over six face medians. The combined measurement evaluates the volume
and constructs all six face grids separately.

| Degree | Lift | Lobatto synthesis with all faces |
| ---: | ---: | ---: |
| 0 | 0.2030 / 0.0880 / 0.0880 / 0.0430 | 7.9895 / 4.5805 / 4.4500 / 4.4350 |
| 1 | 0.3600 / 0.2115 / 0.2293 / 0.2115 | 24.3420 / 24.4930 / 15.4470 / 15.3860 |
| 2 | 0.7798 / 0.6135 / 0.6073 / 0.6145 | 65.1620 / 54.1705 / 44.4740 / 36.1715 |
| 3 | 1.4140 / 0.9447 / 0.8670 / 0.8735 | 195.0550 / 123.7640 / 142.2425 / 83.0690 |

The [in-place measurements](benchmark/results/dg_derivative_lift_in_place_mrcharlie.csv)
rotate three implementations across three passes. The
[separate-output measurements](benchmark/results/dg_derivative_lift_separate_mrcharlie.csv)
rotate four implementations across four passes. The degree-one basic
kernels in both modes and the separate degree-three extended kernels
have 12 passes each. All implementations occupied each run position
equally often. Each pass reports the median of seven timed samples.
The CSV labels are `generated`, `pre` (before regression), `original`
(previous) and `tuned`.

On axis 2 the degree-one Gauss derivative took 16.4% less time in place
and 4.4% less with separate output than generated code. In each mode
it won 11 of the 12 passes. Against the previous templates the decreases
were 22.8% and 21.4%. Degree-three separate Lobatto synthesis with all
faces took 41.6% less time than the previous templates and 32.9% less
than before the regression.

The degree-one separate lift median fell 7.7%, matching its value before
the regression. Faces 0 and 1 recovered only part of their lost speed.
Giving the six faces equal weight, the arithmetic mean of their medians
was 0.2116 before the regression, 0.2563 previously and 0.2367 now.

All 46 in-place operator and degree medians beat generated code. With
separate output, 49 of 50 were faster and degree-one Legendre to
Bernstein tied. All 48 in-place lift and trace face medians and 44 of
48 separate face medians beat generated code. The four slower faces
all used separate output.

| Operator | Degree | Face | Generated | Previous | Tuned | Change vs generated |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Trace | 1 | 2 | 0.3240 | 0.3240 | 0.3650 | +12.7% |
| Trace | 3 | 5 | 0.8730 | 0.7400 | 0.9530 | +9.2% |
| Lift | 3 | 4 | 1.4185 | 0.8670 | 1.7145 | +20.9% |
| Lift | 3 | 5 | 1.4020 | 0.8670 | 1.6345 | +16.6% |

Compared with the previous templates, the largest separate-output
operator median increase was degree-zero trace, from 0.041 to 0.081
ns per cell (generated 0.243). At degree three the mean across lift
faces increased from 0.8678 to 1.1383 ns per cell (generated 1.4188).

The total-degree Gauss derivative now selects the axis once per call.
As in the Lobatto projection, the innermost sweep applies the factors
of one half for all dimensions. The other sweeps can then replace unit
multipliers with additions. In the degree-one axis-2 in-place loop GCC
emitted four packed multiplies, four fused multiply-adds and three adds.
The previous loop called the contraction helper for each cell pack.

The total-degree expansion requests unrolling of the output loop when
the quadrature has more points than modes per line. This includes
Lobatto synthesis at every degree. The loop still reads the compact
modes before overwriting the shared buffer. No degree has a separate
implementation. The lift source is unchanged. Its timing moved with
the surrounding compiled code. The lift gains may vary with compiler
and code layout.

Early scaling avoided overflow for the large cancelling planes in
`DgQuadrature.LargeFiniteWeakDerivative`. It can lose precision near
underflow. With gradual underflow and a constant degree-one input of
twice the smallest subnormal, axes 0, 1, 2 returned 0, 0, 8 in units of
that subnormal. The previous code returned 6, 6, 6. This occurred with
both float and double. The exact answer is three times the input.

The [64 × 64 order-3 Sod step](benchmark/results/dg_derivative_lift_step_mrcharlie.csv)
took 10.511 / 9.451 / 9.427 ms (generated / previous / tuned).
The tuned time changed by -10.31% against generated code and
-0.25% against the previous template. Each implementation ran
60 times with all six possible orders used ten times each. The process
mask was CPUs 17–19. Every run verified CPU 17 for the single HPX worker
with `--hpx:print-bind`.

All 778 Release tests and all 395 DG and Lobatto tests under ASan and
UBSan passed on MrCharlie. The new large-value test failed on the
previous templates. A separate check compared 1,755,072 SIMD lane
values for float and double, dimensions and orders 1–4, total and
tensor degree, both quadrature rules, all derivative directions and
all faces. For these random inputs, the two output modes agreed and
synthesis, weak derivative analysis, trace and lift matched the
previous templates byte for byte.

The DG benchmark text section grew from 5,738,515 to 6,264,365 bytes
(+9.2%). The Sod benchmark text stayed at 188,390 bytes.

The final Sod step matched the previous templates byte for byte, with
a maximum absolute difference of 2.27 × 10⁻¹⁶ from generated code over
122,880 coefficients. All 1,392 coefficient benchmark checksums matched
the previous templates.

### Earlier separate-output Lobatto synthesis and trace on MrCharlie

These measurements use the 3D total-degree kernels in Release builds
with GCC 13.3 on a Xeon Gold 5118. Each call processes eight cells
using native SIMD doubles. Times are ns per cell on CPU 17.
`generated` is commit `dcbde74`, `original` is the previous template
version from the Lobatto analysis pass below, and `tuned` is the
current version.

#### Separate-output medians

The columns give **generated / previous / tuned**. The first synthesis
column returns the volume grid. The second also constructs the six
face grids. Each axis has degree + 2 Lobatto quadrature points.
For trace, each face is timed separately and the column gives the
median of its six face medians.

| Degree | Lobatto synthesis | Lobatto synthesis with face grids | Trace |
| ---: | ---: | ---: | ---: |
| 0 | 1.0130 / 1.0130 / 0.3650 | 7.9870 / 4.5810 / 4.4480 | 0.2430 / 0.0410 / 0.0410 |
| 1 | 3.8990 / 4.7690 / 1.2730 | 24.3690 / 24.4560 / 15.4460 | 0.3240 / 0.3030 / 0.2635 |
| 2 | 21.3540 / 15.8190 / 15.9830 | 65.0180 / 72.7900 / 44.5340 | 0.6100 / 0.4585 / 0.3325 |
| 3 | 89.7000 / 49.1570 / 35.5090 | 194.9650 / 122.8020 / 143.5800 | 0.8985 / 0.7950 / 0.7440 |

#### Degree-two separate-output trace by face

| Face | Generated | Previous | Tuned | Change vs generated |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.582 | 0.649 | 0.333 | -42.8% |
| 1 | 0.608 | 0.608 | 0.368 | -39.5% |
| 2 | 0.612 | 0.390 | 0.332 | -45.8% |
| 3 | 0.612 | 0.527 | 0.446 | -27.1% |
| 4 | 0.615 | 0.389 | 0.332 | -46.0% |
| 5 | 0.578 | 0.332 | 0.331 | -42.7% |

The [separate-output runs](benchmark/results/dg_synthesis_trace_separate_mrcharlie.csv)
cover three passes for all operators. Twelve more passes cover the
basic kernels at degrees one and two, plus the extended kernels at
degree one. This gives 15 passes for degree-one Lobatto synthesis
and degree-one and degree-two traces.
The [in-place runs](benchmark/results/dg_synthesis_trace_in_place_mrcharlie.csv)
use three passes. Each implementation occupied each run position
equally often. Each pass reports the median of seven timed samples.

Degree-one Lobatto synthesis and degree-two trace on face 0 beat
generated code in all 15 passes. The medians fell by 67.4% and
42.8% respectively. Separate synthesis with all six face grids took
36.6% less time than generated at degree one. Across all four degrees,
47 of the 48 separate lift and trace face medians improved and one
tied (degree-one trace on face 2). Overall, 49 of 50 separate operator
and degree medians improved. Degree-one Legendre to Bernstein tied.

Compared with the previous templates, degree-one separate lift rose
from 0.2135 to 0.2355 ns per cell (+10.3%). Degree-one trace on face 2
rose from 0.303 to 0.324 ns (+6.9%). Degree-three Lobatto synthesis
with the six face grids rose from 122.802 to 143.580 ns (+16.9%).
The three-pass results can be noisy, particularly for larger outputs.

All 46 in-place operator and degree medians beat generated code,
including all 48 lift and trace face medians. Across both output modes,
the only individual direction slower than generated was degree-one
Gauss derivative analysis along axis 2 (+7.0% in place, +21.9% with
separate output). The three-axis median beat generated in both modes.

The template for returning an array now uses `[[gnu::flatten]]`, like
the in-place synthesis wrapper. In the standalone degree-one Lobatto
timing loop GCC wrote directly into the return buffer, eliminating a
1,728-byte copy per call (27 SIMD packs). Trace chooses the face sign
before dispatching the axis. The arithmetic order, mode indices and
shared-prefix traversal remain the same for every degree.

The [64 × 64 order-3 Sod step](benchmark/results/dg_synthesis_trace_step_mrcharlie.csv)
took 10.469 / 9.430 / 9.440 ms (-9.84% vs generated,
+0.10% vs previous). Each implementation ran 60 times, with
the six possible orders used ten times each. The process mask was
CPUs 17–19 and `--hpx:print-bind` confirmed the worker on CPU 17.

The last Sod solution matched the previous templates byte for byte.
The maximum absolute difference from generated was 2.27 × 10⁻¹⁶ over
122,880 coefficients. All 1,392 coefficient benchmark checksums matched
the previous templates. All 777 Release tests and 394 DG
and Lobatto tests under ASan and UBSan passed on MrCharlie. A separate
comparison of 720,576 SIMD lane values for synthesis and trace covered
dimensions and orders 1–4, both layouts, both quadrature rules, all
faces and both float and double. The two output modes agreed and
the new results matched the previous templates byte for byte.

The DG benchmark text size grew from 5,714,644 to 5,738,515 bytes
(+0.4%). The Sod benchmark text size stayed at 188,390 bytes.

### Earlier Lobatto analysis and separate face outputs on MrCharlie

Release builds used GCC 13.3 on a Xeon Gold 5118. The kernel measurements
use 3D total degree, native SIMD doubles (eight cells per call) and CPU 17.
Kernel times are in ns per cell. The generated code is `dcbde74`. The
previous templates include the first face and Taylor tuning pass below.
In the CSV files, `pre` means before that pass, `original` means after
that pass, and `tuned` includes the changes in this section.

#### Lobatto analysis

Each column gives **generated / previous / tuned**. These are medians
of three [in-place passes](benchmark/results/dg_lobatto_face_in_place_mrcharlie.csv)
and four [separate-output passes](benchmark/results/dg_lobatto_face_separate_mrcharlie.csv).
The execution order rotated between passes. The rule uses degree + 2
Lobatto points per axis. Each timing includes call overhead, which
matters for the smallest cases.

| Degree | In place | Separate output |
| ---: | ---: | ---: |
| 0 | 0.944 / 1.197 / 0.829 | 0.5855 / 0.6845 / 0.4770 |
| 1 | 11.487 / 4.410 / 4.193 | 11.1550 / 4.0345 / 3.8560 |
| 2 | 62.687 / 14.731 / 14.762 | 60.8865 / 15.6345 / 16.8460 |
| 3 | 75.256 / 37.523 / 37.416 | 73.6460 / 39.0665 / 36.8340 |

#### Separate-output lift and trace

Each column gives **generated / before face tuning / previous / tuned**.
The extra baseline predates the separate-output regressions. The median
over passes is computed for each face first, followed by the median over
the six faces. Values below the precision of a single timer sample come
from averaging the two middle values.

| Degree | Lift | Trace |
| ---: | ---: | ---: |
| 0 | 0.2030 / 0.0872 / 0.0430 / 0.0880 | 0.2430 / 0.1620 / 0.2030 / 0.0410 |
| 1 | 0.3590 / 0.2115 / 0.3470 / 0.2142 | 0.3243 / 0.3590 / 0.3290 / 0.3030 |
| 2 | 0.7758 / 0.6222 / 0.6145 / 0.6115 | 0.6100 / 0.4660 / 0.3830 / 0.4585 |
| 3 | 1.4192 / 2.4235 / 0.9400 / 0.9472 | 0.9048 / 2.4258 / 0.8290 / 0.7945 |

All 46 in-place operator and degree medians beat generated code.
Degree-zero in-place Lobatto analysis took 12.2% less time than
generated and 30.7% less than the previous template. All 48 individual
in-place lift and trace face medians also improved over generated.
The largest increase among those 46 operator medians relative to the
previous templates was 6.1% for degree-two trace.

All eight separate-output lift and trace medians beat generated.
Across individual faces, 46 improved, one tied and one was slower
(degree-two trace on face 0, +11.7%). Compared with the previous
templates, degree-zero trace took 79.8% less time. Degree-zero lift
grew from 0.043 to 0.088 ns per cell, near its value before face
tuning. Degree-two trace rose from 0.3830 to 0.4585 ns per cell
(+19.7%), still below its 0.4660 ns before face tuning.

Across all 50 separate-output medians in the four passes, 47 improved
over generated and degree-zero Lobatto synthesis tied. Degree-one
Lobatto synthesis took 22.6% longer and the same synthesis including
six separate face grids took 0.3% longer.

#### Additional passes

The tables retain the four-pass comparison. The
[12 extra passes](benchmark/results/dg_lobatto_face_repeats_mrcharlie.csv)
repeat the degree-two extended kernels and the degree-one basic
kernels in the same rotation. Across all 16 passes, separate degree-two
Lobatto analysis took 14.218 ns per cell versus 15.661 previously
(−9.2%). Three tuned runs took 19.47–20.82 ns per cell and the
remaining 13 took 14.21–14.27 ns. Two of the slower runs occurred
in the first four passes.

For degree-one separate lift the 16-pass median was 0.2115 ns per
cell, matching the pre-regression time. The generated code took
0.3590 and the previous templates took 0.35075. Degree-one separate
trace took 0.3030 versus 0.3240 generated, 0.3595 before face tuning
and 0.3285 for the previous templates.

The [64 × 64 order-3 Sod step](benchmark/results/dg_lobatto_face_step_mrcharlie.csv)
took 10.487 / 9.399 / 9.432 ms (generated / previous / tuned).
Each median covers 60 runs. The six execution orders were used ten times
each. All runs used `--hpx:use-process-mask` on CPUs 17–19, with the
single worker verified on CPU 17 by `--hpx:print-bind`.

The tuned Sod median was 10.1% lower than generated and 0.36% higher
than the previous template. Its last solution dump matched the previous
template byte for byte. The maximum absolute difference from generated
was 2.27 × 10⁻¹⁶ across 122,880 coefficients. All 1,392 coefficient
benchmark checksums matched the previous templates. On MrCharlie all
777 Release tests passed, along with 394 DG and Lobatto tests under
ASan and UBSan.

In total-degree Lobatto analysis, the innermost contraction now applies
the factors of 1/2 for all coordinates. This lets the outer contractions
add or subtract terms with unit coefficients. Recursive calls read
their final input lines directly, while a one-dimensional transform
keeps a copy for in-place use. The face operators inline the axis
dispatch, and trace selects the face sign once per call. The loops
are shared by all degrees.

A separate Lobatto check compared 15,488 scalar float and double outputs
across dimensions and orders 1–4. Both placements agreed and the
outputs matched the previous templates byte for byte on the sampled
inputs. The new degree-zero test also checks that averaging the largest
finite values and cancelling opposite signs both stay finite.
Near underflow, scaling sooner can round a product to zero. In a
3D degree-zero check with gradual underflow, a constant field of
`2 * denorm_min()` returned zero in both placements, while
`min() + 2 * denorm_min()` returned `min()` for float and double.

The text size reported by `size` rose from 185,550 to 188,390 bytes
for the Sod benchmark (+1.5%) and from 5,522,196 to 5,714,644 bytes
for the full DG benchmark (+3.5%). The coefficient benchmark grew
from 685,202 to 780,562 bytes (+13.9%).

### Earlier face and Taylor operators on MrCharlie

The times are **generated / previous template / tuned template** in ns per
cell for 3D total degree. The generated baseline is `dcbde74`. The previous
template includes the Bernstein and Lobatto tuning below. All three were
built in Release mode with GCC 13.3 on the Xeon Gold 5118. Each run used
native SIMD doubles (eight cells per pack) on CPU 17. Three passes rotated
the implementations. Entries use the median time across passes. For
lift and trace, the table takes the median of the six face medians. The fourth
decimal place reflects averaging the middle two face times.
At degree zero, trace and Taylor transforms are identities, so timer
overhead matters.

#### [In-place timings](benchmark/results/dg_face_taylor_in_place_mrcharlie.csv)

| Degree | Lift | Trace | Legendre → Taylor | Taylor → Legendre |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.5160 / 0.3560 / 0.3555 | 0.5180 / 0.3210 / 0.3200 | 0.691 / 1.033 / 0.512 | 0.706 / 1.045 / 0.512 |
| 1 | 0.6520 / 0.4805 / 0.4825 | 0.6125 / 0.4750 / 0.4160 | 0.801 / 0.715 / 0.710 | 1.626 / 0.720 / 0.695 |
| 2 | 0.8930 / 0.7750 / 0.7780 | 0.7635 / 0.6205 / 0.5915 | 4.151 / 5.088 / 1.499 | 3.588 / 5.708 / 1.504 |
| 3 | 1.2795 / 4.0660 / 1.2115 | 0.9830 / 2.5315 / 0.8285 | 9.681 / 9.448 / 3.584 | 7.343 / 9.724 / 3.604 |

#### [Separate-output timings](benchmark/results/dg_face_taylor_separate_mrcharlie.csv)

| Degree | Lift | Trace | Legendre → Taylor | Taylor → Legendre |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.2030 / 0.0880 / 0.0430 | 0.2430 / 0.1620 / 0.2030 | 0.405 / 0.774 / 0.203 | 0.405 / 0.766 / 0.203 |
| 1 | 0.3700 / 0.2115 / 0.3495 | 0.3245 / 0.3585 / 0.3285 | 0.787 / 0.347 / 0.391 | 1.730 / 0.391 / 0.347 |
| 2 | 0.7760 / 0.6145 / 0.6150 | 0.6100 / 0.4665 / 0.3830 | 4.868 / 6.352 / 1.171 | 4.618 / 7.415 / 1.171 |
| 3 | 1.4545 / 2.4160 / 0.9375 | 0.8990 / 2.4280 / 0.8300 | 11.970 / 12.320 / 3.254 | 9.624 / 11.393 / 3.256 |

All 16 in-place medians improved relative to generated code. Of 48
individual face medians, 47 improved and one tied. The only slower
separate-output case among these four operators was degree-1 trace
(+1.2%). Relative to the previous templates, in-place lift at degrees
1 and 2 took 0.4% longer. The largest separate-output increases were
degree-1 lift (+65.2%, or 0.138 ns per cell), degree-0 trace (+25.3%)
and degree-1 Legendre → Taylor (+12.7%).

Trace and lift use a short unroll hint on the loop over face modes.
Trace visits them in ascending order and lift in descending order so the
two operators can reuse the input prefix. The Taylor transforms expand
the compact mode indices at compile time. Both directions use only the
upper triangle and visit rows from low to high. After the first sweep,
a one-entry line needs no work. Tensor Taylor sweeps retain a loop over
equal-length lines. All four operators use the same code at every degree.

The [2D Sod step](benchmark/results/dg_face_taylor_step_mrcharlie.csv) took
10.484 / 9.395 / 9.426 ms in the same implementation order. Each value is
the median of 60 runs on the 64 × 64 order-3 problem, with the six run
orders used ten times. The tuned step took 10.1% less time than generated
and 0.33% more than the previous template. The process mask was CPUs
17–19. Each run used `--hpx:use-process-mask` and checked for
CPU 17 with
`--hpx:print-bind`. An earlier trial with `--hpx:bind=none` placed the
worker on CPU 0, where it competed with another job. The table excludes
that trial. The previous measurements below record the requested CPU
mask. Use this comparison for verified worker placement. The last dump
matched the previous template byte for byte. The largest absolute
difference from the generated version was 2.27 × 10⁻¹⁶ across 122,880
coefficients. All 1,392 checksums from the coefficient benchmark matched
the previous template across dimensions 1–4 and both degree layouts.

The Sod benchmark's text section shrank from 185,582 to 185,550 bytes.
The DG benchmark instantiates all four dimensions, orders, data types and
both layouts. Its text section grew from 4,755,300 to 5,522,196 bytes
(+16.1%).

### Earlier Bernstein and Lobatto tuning on MrCharlie

In each column the times are **generated / original template / tuned template**
in ns per cell. The degree is the polynomial degree, one less than the order.
The [kernel results](benchmark/results/dg_template_tuning_mrcharlie.csv) cover
3D total degree with in-place native SIMD doubles (eight cells per pack).
The machine was a Xeon Gold 5118 with GCC 13.3, Release, pinned to CPU 17.
Three passes rotated the order of the implementations. The table gives
the median of the three reported times. At degree zero the Bernstein
transforms are identities and the timer overhead matters.

| Degree | Legendre → Bernstein | Bernstein → Legendre | Lobatto synthesis |
| ---: | ---: | ---: | ---: |
| 0 | 0.708 / 0.944 / 0.511 | 0.697 / 0.730 / 0.512 | 0.750 / 1.222 / 0.650 |
| 1 | 1.040 / 3.780 / 0.975 | 1.910 / 10.209 / 1.626 | 1.693 / 5.834 / 1.588 |
| 2 | 5.382 / 13.489 / 3.597 | 13.709 / 20.362 / 7.559 | 16.182 / 25.329 / 14.125 |
| 3 | 34.601 / 35.799 / 16.856 | 45.282 / 45.336 / 20.792 | 78.109 / 54.905 / 27.331 |

Elapsed time changed by the following percentages relative to the generated
code. **Positive values** mark slower templates. For directional and face
operators, each implementation uses the median over the per-axis or per-face
medians. Degree zero has no derivative. Lobatto synthesis here evaluates
the polynomial at `order + 1` quadrature points per direction.

| In-place operator | Degree 0 | Degree 1 | Degree 2 | Degree 3 |
| --- | ---: | ---: | ---: | ---: |
| Legendre → Bernstein | -27.8% | -6.2% | -33.2% | -51.3% |
| Bernstein → Legendre | -26.5% | -14.9% | -44.9% | -54.1% |
| Lobatto synthesis | -13.3% | -6.2% | -12.7% | -65.0% |
| Lobatto analysis | **+25.0%** | -61.6% | -76.5% | -50.2% |
| Lobatto derivative analysis | — | -80.9% | -80.1% | -56.0% |
| Gauss synthesis | -27.0% | -73.0% | -64.9% | -63.6% |
| Gauss analysis | -27.2% | -55.8% | -75.2% | -57.3% |
| Gauss derivative analysis | — | -62.3% | -75.5% | -56.9% |
| Legendre → Taylor | **+49.4%** | -9.7% | **+21.1%** | -11.8% |
| Taylor → Legendre | **+48.2%** | -57.3% | **+59.0%** | **+29.5%** |
| Lift | -30.7% | -27.3% | -11.4% | **+210.2%** |
| Trace | -37.9% | -23.0% | -15.7% | **+155.5%** |

The three targeted operators beat the generated kernels in each pass at
every degree. Some other operators also changed relative to the original
templates. The largest slowdown was degree-3 lift, from 2.793 to 3.958 ns
per cell (+41.7%). Degree-2 Taylor → Legendre rose from 4.804 to 5.724 ns
per cell (+19.2%). These are timings of the full benchmark binary.

The [2D Sod step](benchmark/results/dg_step_tuning_mrcharlie.csv) took
10.577 / 11.102 / 9.509 ms in the same column order. These are medians
of 12 runs per implementation, with each of the six execution orders
used twice. All used one HPX worker, `--hpx:bind=none` and process affinity
to CPUs 16–19 for runtime helpers. The timestep matched. The largest absolute
coefficient differences in the last tuned dump were 5.42 × 10⁻¹⁹ from
the original template and 2.27 × 10⁻¹⁶ from the generated code across
122,880 coefficients. All 1,392 checksums in the coefficient benchmark
matched the original template.

The generated code is from `dcbde74`. The original template is the local
`dg2` version measured below, before tuning. The tuned kernels expand or
contract a slice one axis at a time, with compile-time mode offsets and line
lengths. The same loop handles all degrees. Expansion skips zeros, replaces
multiplication by ±1 with addition or subtraction, and uses fused
multiply-add for other coefficients. Preserving the order of the terms
keeps Bernstein controls consistent with the streaming limiter.
Inlining the synthesis wrapper removes an extra call on GCC 13.
Compared with the original templates, the text section of the Sod
benchmark grew by 164 bytes (185,418 to 185,582). The DG benchmark,
which instantiates all dimensions, types and layouts, grew from
4,461,951 to 4,755,300 text bytes (6.6%).

### Initial template measurements on MrCharlie

The [3D kernel timings](benchmark/results/dg_templates_mrcharlie.csv) use a
Xeon Gold 5118, GCC 13.3, Release, native SIMD doubles (eight cells per
pack) and in-place buffers. Two passes on CPU 17 reversed the execution
order of `main` (the generated kernels at `dcbde74`) and `dg2` (templates).
Both passes ran the default and `new` groups. Only `dg2` has tensor results.
The table gives nanoseconds per cell for tensor degree, taking the median
of the two runs for each axis and then the median over axes.

| Order | Legendre → averages | Averages → Legendre | Bernstein → averages | Averages → Bernstein | Gauss strong derivative | Lobatto strong derivative |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.51 | 1.09 | 0.51 | 0.51 | 0.34 | 0.35 |
| 2 | 4.28 | 4.43 | 5.52 | 5.10 | 1.08 | 1.09 |
| 3 | 10.91 | 12.04 | 12.42 | 12.83 | 3.59 | 3.61 |
| 4 | 27.60 | 34.62 | 34.71 | 34.77 | 11.37 | 11.11 |

At order 4 with total degree, Lobatto synthesis went from
78.12 to 57.23 ns per cell and Lobatto analysis from
75.18 to 90.61 ns per cell. The [full Sod step](benchmark/results/dg_step_mrcharlie.csv)
went from 10.621 to 11.171 ms (5.2% longer).
This comparison used the 2D order-3 problem above, 12 pairs in alternating
order, one HPX worker, `--hpx:bind=none` and process affinity to CPUs 16–19
to accommodate runtime helper threads. The timestep matched, and the
largest absolute difference in the final pair of dumps was 2.27 × 10⁻¹⁶
across 122,880 coefficients.

The [Bernstein minimum](benchmark/results/dg_minimum_mrcharlie.csv) and
[M1 theta](benchmark/results/dg_m1_theta_mrcharlie.csv) benchmarks compare
streaming against forming all controls within the template implementation.
Both check the results for equality before timing. The separate
[coefficient benchmark](benchmark/results/dg_constants_mrcharlie.csv)
covers 1D through 4D with native SIMD floats and doubles. Its timings
are per pack, and its checksums cover the first output buffer of each batch.

### Historical DG measurements

These CSVs describe earlier implementations. They predate the current
C++23 templates and do not measure their performance.

| Machine | Measurements |
| --- | --- |
| Ryzen 9 3900X | Total degree in [1D–3D](benchmark/results/dg_transforms_3900x.csv) and [4D](benchmark/results/dg_4d_3900x.csv), [tensor degree](benchmark/results/dg_tensor_3900x.csv) |
| Ryzen 9 3900X | Buffer aliasing in [face kernels](benchmark/results/dg_face_restrict_3900x.csv) and [internal sweeps](benchmark/results/dg_internal_restrict_3900x.csv), [coefficient storage](benchmark/results/dg_constants_3900x.csv) |
| Xeon Gold 5118 | [Bernstein minimum](benchmark/results/bernstein_minimum_mrcharlie.csv), [M1 minimum theta](benchmark/results/m1_theta_mrcharlie.csv) |

## Nodal Euler

The Euler driver supports [uniform SIMD](include/nodal_simd.hpp) and
[adaptive](src/nodal_amr.cpp) nodal DG on a periodic unit square. The
adaptive solver runs on one or more HPX localities. Run the axis-aligned
Sod tube with either integrator.

```sh
./build/octoII --run.problem=sod --hydro.reconstruction=nodal --output.enabled=false
./build/octoII --run.problem=sod --hydro.reconstruction=nodal --hydro.integrator=ader
./build/octoII --run.problem=sod --hydro.reconstruction=nodal --amr.levels=1 --output.enabled=false
```

The four supported problems are `sod`, `sedov` (alias `blast`),
`kelvin_helmholtz` and `gresho`. The default mesh has 64² elements.
`--grid.cellsPerAxis` must be at least four, divisible by four for Sod
and even for Sedov. Each element stores a cubic polynomial on 4 × 4
Legendre–Gauss–Lobatto nodes (`--grid.order=4`, selected automatically).
At an aligned jump each element starts with its own one-sided trace.
This path uses a Newtonian ideal gas with γ = 5/3, without species,
reactions or gravity.

Set `--amr.levels` to enable refinement. The default patch layout uses
four-cell tiles. For fixed-size leaves use `--amr.layout=octree` and
an even `--amr.blockSize` that divides the base width. The patch layout
also requires a base width divisible by four. Relative jumps in mean
density or energy of at least `--amr.threshold` trigger refinement.
The grid retains refined cells down to half that threshold. Clustered
patches are split into rectangles up to four tiles across so that a
uniform region can be partitioned among owners.

With refinement, each child level takes `amr.ratio` steps per parent step
by default. Use `--amr.subcycle=false` for synchronized stepping. The
default regrid budget is four finest-level steps, rounded down to a whole
number of coarse cycles with a minimum of one. An explicit
`--amr.regridInterval` counts coarse cycles. Zero freezes the initial mesh.

The [adaptive step](src/nodal_amr_step.hpp) projects each fine HLLC flux
onto the coarse face with its subface area fraction. Subcycled RK uses
the coarse-grid CFL and takes `amr.ratio` fine steps per parent interval.
[Cubic stage predictions](src/nodal_amr_rk.hpp) supply coarse data to
the fine solver. The parent uses the mean fine flux and the first time
moment of its difference from the predicted flux. This gives both
levels the same integrated flux. ADER evaluates the coarse space-time
predictor at the fine Gauss times and delays the coarse
correction until the integrated fine flux is available. Both methods include
the neighboring element's density range in the limiter stencil at a level
boundary. The [convergence study](benchmark/nodal_amr_order.md) measures
global and interface errors on smooth contacts crossing both ways.

A failed positivity
check on any owner rolls back the entire cycle. [Mesh transfer](src/nodal_amr_transfer.hpp)
preserves tensor cubic modes and contracts inadmissible nodal data toward
a conservative mean.

For two HPX localities, use the configured HPX launcher. For example,
with HPX's MPI parcelport enabled, run

```sh
mpiexec -n 2 ./build/octoII --hpx:localities=2 --hpx:ini=hpx.parcel.mpi.enable=1 \
  --run.problem=sod --hydro.reconstruction=nodal --amr.distributed=true \
  --amr.layout=octree --amr.blockSize=2 --amr.levels=1 --grid.cellsPerAxis=28
```

[Patch owners](src/nodal_amr_workers.cpp) retain the nodal state until
a regrid check, output, checkpoint, final time or `--amr.batchCycles`
limit. The console assembles the hierarchy at those events. `bytes` and
`packets` count logical face payloads and nonempty peer buffers, excluding
reductions and HPX overhead. `transfer_bytes` and `transfer_packets` count
the separate owner dispatch and return. `fine_steps` counts accepted steps
on the finest occupied level. `cell_updates` counts active elements stepped,
and `mixed_subfaces` counts coarse–fine subfaces once per fine step, including
`remote_mixed_subfaces` across owners.

HLLC supplies shared element fluxes. The low-order update uses local
Lax–Friedrichs fluxes inside each element. [Cubic density bounds](benchmark/nodal_bounds.md)
limit conservative flux corrections using curvature along each nodal line.
The solver checks positive nodal density, raw thermal pressure and entropy
tracer. Positivity between nodes is not guaranteed. The tracer is advected
conservatively, so the modal tracer reset (`hydro.dualEnergy.updateSwitch`)
does not apply. Leave that setting at its default. The pressure recovery
fraction `hydro.dualEnergy.pressureSwitch` must be in [0,1].
The driver reports the limited and total internal face
counts, positivity rescales, predictor fallbacks, step retries and minima
over accepted stages.

The default `rk` uses SSPRK(10,4) at full-step CFL 3/7 on the first
cycle and 6/7 thereafter. `ader` uses a single full-step correction at
CFL 1/7. Both shorten the last step to the requested end time and retry
inadmissible updates at half the attempted step, up to 12 times.
The [tilted Sod comparison](benchmark/nodal_cubic_ader.md) covers other
CFL schedules and a different orientation of the jumps.

The usual output intervals and filenames apply. Silo variables such as
`rho_0` hold Lobatto-weighted cell means. HDF5 checkpoints retain all
nodes, including both traces, in a dataset named for the problem. Resume
with `--checkpoint.restart=FILE`, the same problem, nodal reconstruction,
width and pressure switch. Adaptive checkpoints include the active patch
table after any scheduled regrid. Resume with the same level cap, ratio,
layout, block size, stepping mode and regrid schedule. The number of HPX
localities may change. Version 1 adaptive checkpoints require explicit
`--amr.subcycle=false` when refined. Uniform nodal, adaptive nodal and
modal checkpoints have distinct formats.

The [standalone Sod comparison](benchmark/nodal_sod.md) remains available
as `nodal_sod`. Build `nodal_tests` for the operator tests. With Python 3,
build `octoII` and `check_nodal_output`, then run
`ctest --test-dir build -R Problems.NodalEuler --output-on-failure`
for the Python driver regression. Configure `OCTOII_AMR_LAUNCHER` with a
two-locality launch prefix to enable `AmrDistributed.NodalEuler`. Optionally
set `OCTOII_AMR_THREE_LAUNCHER` to test restarting on three localities.
