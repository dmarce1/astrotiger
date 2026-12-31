# Nuclear reaction networks

The OctoII adapters supply the same [CGS constants](docs/physical_constants.md)
to the CPU and CUDA paths, including the generated net90 Fortran module and
the Microphysics constants interface. Reaction fits, partition functions,
binding energies and weak-rate tables retain their provider data.

Select one network per build. The default is `off`. A network adds the
`astro_nuclear` library, a `nuclear_burn` problem in the usual driver, and
the `nuclear_tests` target when testing is enabled. Hydro runs keep their
passive transport and checkpoint format unless you enable `--burn.hydro=true`.

| `OCTOII_NUCLEAR_NETWORK` | Evolved nuclei | Reaction model |
| --- | ---: | --- |
| `aprox13` | 13 | Approximate alpha chain from helium to nickel |
| `he-burn-19am` | 19 | Helium burning with a proton-catalyzed carbon bypass |
| `cno_he_burn_34am` | 34 | CNO and helium burning, including beta decays |
| `ase-iron` | 28 | Helium burning with free neutrons and iron-group weak reactions |
| `net90` | 89 | Thermally coupled network with free-nucleon captures and an electron equation |

## One-zone burn

```sh
cmake -S . -B build_19 -DCMAKE_BUILD_TYPE=Release -DOCTOII_NUCLEAR_NETWORK=he-burn-19am
cmake --build build_19 --target octoII nuclear_tests
ctest --test-dir build_19 -R '([.]Nuclear[.]|^Problems[.]Nuclear)' --output-on-failure
./build_19/octoII --run.problem=nuclear_burn --burn.density=1e7 \
    --burn.temperature=1e9 --burn.fuel='{{0.98,He-4},{0.02,C-12}}' --run.finalTime=1e-8
```

The burn holds density fixed and updates temperature using the fully ionized
[Helmholtz EOS](third_party/helmholtz/README.md). With no overrides it
burns pure `He-4` at 10⁷ g/cm³ and 10⁹ K for 10⁻⁸ s. Supply one isotope or a
single chemistry mixture by mass, with explicit mass numbers. Use `H-1` for
free protons and `neutron` for free neutrons where available. The driver
prints the final temperature in K, net specific energy change `delta_e` in
erg/g, electron fraction `Ye` and each final mass fraction `X` by charge
`Z` and mass number `A`.

### Reference output

The example above gave these results on MrCharlie with the pinned sources
in the CPU Release build at `f960629`. All five runs returned Ye = 0.5.
The three helium-based Microphysics networks agreed at the precision shown
for this short burn. The network-specific tests also exercise proton
capture, oxygen-15 decay and nickel-56 electron capture to distinguish them.

| Network | Final He-4 mass fraction | Final C-12 mass fraction | Temperature rise (K) | Net heat (erg/g) |
| --- | ---: | ---: | ---: | ---: |
| `aprox13` | 0.9799867052 | 0.0200132915 | 105339 | 7.77745 × 10¹² |
| `he-burn-19am` | 0.9799867505 | 0.0200132439 | 104987 | 7.75149 × 10¹² |
| `cno_he_burn_34am` | 0.9799867505 | 0.0200132439 | 104987 | 7.75149 × 10¹² |
| `ase-iron` | 0.9799867505 | 0.0200132439 | 104987 | 7.75149 × 10¹² |
| `net90` | 0.9799873054 | 0.0200126927 | 100581 | 7.42611 × 10¹² |

These are regression values for one initial state. The last digit can vary
with the compiler and hardware.

## Burning during hydro steps

Enable both the Helmholtz EOS and one of the five networks. For example,
this short periodic Sod run starts with 98% helium and 2% carbon by mass.

```sh
cmake -S . -B build_burn -DCMAKE_BUILD_TYPE=Release -DOCTOII_HELMHOLTZ=ON \
    -DOCTOII_NUCLEAR_NETWORK=aprox13
cmake --build build_burn --target octoII nuclear_hydro_tests
ctest --test-dir build_burn -R '^(ReactingHydro[.]|Problems[.]NuclearHydro$)' --output-on-failure
./build_burn/octoII --run.problem=sod --amr.layout=octree --grid.cellsPerAxis=4 \
    --burn.hydro=true --burn.fuel='{{0.98,He-4},{0.02,C-12}}' \
    --hydro.densityUnit=2e7 --hydro.velocityUnit=4e8 --burn.timeUnit=1e-6 \
    --run.finalTime=1e-5 --output.enabled=false
```

* `burn.hydro` selects the local, fully ionized Helmholtz EOS. This path
  supports Newtonian Runge–Kutta hydro on a stationary mesh, including AMR.
  Fixed plasma, Saha equilibrium, ADER, rotation and expansion are
  incompatible with this option.
* `burn.fuel` sets the same initial mass fractions in every cell. The default
  is pure He-4. Hydro transports one partial density per evolved isotope.
  To change their order, supply all the pure isotopes exactly once in
  `hydro.composition`. The EOS uses the same integer mass numbers as the network.
* `hydro.densityUnit` is in g/cm³ and `hydro.velocityUnit` is in cm/s.
  `burn.timeUnit` gives seconds per code time unit and defaults to 1. The
  example advances 10⁻¹¹ s. Choose these units consistently with the
  physical box size. The initial pressure and density come from the hydro
  problem. The EOS recovers temperature from the evolving internal energy
  and composition. Only the standalone problem uses `burn.density` and
  `burn.temperature`. All points must stay inside the provider's range,
  especially the capture table for `net90` described below.

Each step uses [Strang splitting as in Castro](https://amrex-astro.github.io/Castro/docs/FlowChart.html).
A half burn changes the composition and energy used by the hydro fluxes.
The remaining half burn follows conservative transport. On subcycled AMR
the two burns bracket one complete synchronization interval, including the
fine steps and reflux. Only owners update leaves. The solve at each DG
quadrature point holds density and momentum fixed. It subtracts kinetic
energy before the EOS inversion and projects the resulting heat increment
and partial densities back into the cell. The driver includes the signed,
volume-integrated `nuclear_heat` in its energy check and prints it in code
units for the current run segment.

The [burn timestep limit](https://amrex-astro.github.io/Castro/docs/timestepping.html)
controls how much the source can change the thermal state between flux
updates. Each half burn may change a point's internal energy by at most
half of `burn.maxEnergyFraction` times its incoming internal energy. The
default is 0.1, so the limit is 5% per half burn. Exceeding it or violating
the CFL condition after the first burn restores the gas and species and
halves the trial step, up to 24 times. Check time convergence for stiff
burning because [split integration can incur significant errors](https://arxiv.org/abs/2103.13193).

Checkpoints contain the evolved species, so restarting does not reapply
the initial fuel. Keep the network, isotope order, EOS, units and burn
limit unchanged. A restart rejects switching between reacting and passive
evolution.

### Burning with 3D self-gravity

Use a stationary, single-locality RK mesh with `sod_3d` or `sedov_3d`.
The gas is periodic. The default potential is periodic too. With FFTW3
and `OCTOII_JAMES=ON`, add `--gravity.isolated=true` to use the
[James isolated Poisson boundary](https://arxiv.org/abs/1902.08369) with
multigrid. The gas still crosses opposite faces. An isolated stellar
calculation must keep the material of interest away from those faces.
Dark matter, particle formation and distributed gravity require ideal gas.

The following short regression uses the alpha chain and a refined Sod
discontinuity. It exercises the coupling without modeling a merger.

```sh
export TMPDIR=/var/tmp
build=/var/tmp/octoII_reactive_example
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DOCTOII_BUILD_MMS=OFF \
    -DOCTOII_HELMHOLTZ=ON -DOCTOII_NUCLEAR_NETWORK=aprox13 -DOCTOII_JAMES=ON
cmake --build "$build" --target octoII nuclear_hydro_tests
ctest --test-dir "$build" -R '^(ReactingHydro[.]Split|Problems[.]NuclearGravity)$' --output-on-failure
"$build/octoII" --hpx:threads=1 --run.problem=sod_3d --gravity.selfGravity=true \
    --amr.layout=octree --grid.cellsPerAxis=4 --amr.levels=1 --amr.threshold=0.01 \
    --burn.hydro=true --burn.fuel='{{0.98,He-4},{0.02,C-12}}' \
    --hydro.densityUnit=2e7 --hydro.velocityUnit=4e8 --burn.timeUnit=1e-6 \
    --run.finalTime=1e-5 --output.enabled=false
```

For a burn, the unit cube has side `hydro.velocityUnit * burn.timeUnit`
in cm, and `G_code = G_cgs * hydro.densityUnit * burn.timeUnit^2`.
Gravity is weak on the short clock above. The two-level test in
[`test_nuclear_hydro.cpp`](tests/test_nuclear_hydro.cpp) uses a larger
dimensionless coupling to resolve the force, subcycles across a coarse–fine
interface, coarsens the mesh and checks a restarted step. With burning off,
Sod and Sedov retain the original dimensionless `G = 1`.

Each accepted step brackets the two burns and conservative hydro transport
with gravity half-kicks. The work uses the same face mass transfers that
transport the isotopes. The printed `total_energy_change` includes both gas
and gravitational binding energy. Subtracting the signed `nuclear_heat`
for the same run segment gives `energy_balance_error`. Checkpoints retain
the gravitational constant and boundary along with the EOS and network.

## CUDA burning

Use a CUDA compiler and host standard library with C++20 support. The
nuclear translation unit uses C++20 for the Microphysics concepts and
`std::span`. The other CUDA kernels keep their own language standard.
For example, set the architecture for the target GPU and select a network.

```sh
cmake -S . -B build_gpu -DCMAKE_BUILD_TYPE=Release -DOCTOII_CUDA=ON \
    -DOCTOII_HELMHOLTZ=ON -DOCTOII_NUCLEAR_NETWORK=net90
cmake --build build_gpu --target octoII nuclear_tests nuclear_hydro_tests
OCTOII_CUDA=1 ./build_gpu/octoII --run.problem=nuclear_burn \
    --burn.density=1e7 --burn.temperature=1e9 --burn.fuel=He-4 --run.finalTime=1e-8
ctest --test-dir build_gpu -R '([.]NuclearCuda[.]|^ReactingHydro[.]Cuda$)' --output-on-failure
```

The runtime variable `OCTOII_CUDA` applies to both the one-zone problem
and the two hydro half burns. Leaving it unset or setting it to `0` selects
the CPU. Set it to `1` to require a GPU, including for a single zone. With
`auto`, a patch with at least 4096 quadrature points uses an available
GPU. Smaller patches and single zones stay on the CPU. A zero-length
one-zone burn returns without launching a kernel. CUDA tests skip when
there is no visible device. Check the run for skips before treating it as
a device validation.

Following the [Castro GPU approach](https://amrex-astro.github.io/Castro/docs/mpi_plus_x.html),
each CUDA thread advances an independent state. The device recovers
temperature with the same Helmholtz table, integrates the coupled system,
and recovers the final temperature from the new composition and energy.
The four Microphysics networks call the device version of the same VODE
burner. For `net90`, the [generator](src/nuclear/prepare_gpu90.py) extracts
the rate coefficients, capture table, reaction terms and Jacobian from
the same pinned sources as the Fortran backend. The CUDA solver stores the
dense border and nonzero band of the Newton matrix. It checks the generated
index pattern at build time.

The host still evaluates the DG polynomials, subtracts kinetic energy,
projects the results, limits the species and controls the timestep and
rollback. It packs complete cells in batches of up to 4096 points. Once
the tables are resident, each batch uses one upload and one download
of two thermodynamic fields and the species planes. Concurrent callers
share a serialized buffer cache per device. The explicit solver workspace
is capped at 64 MiB per device, excluding the tables, batch storage and
CUDA thread-local memory. Checkpoints contain no device pointers or
solver scratch. The choice of CPU or GPU can change across restarts.

## Calling the library

Link `astro_nuclear` and include [nuclear.hpp](include/nuclear.hpp).
`nuclear::isotopes()` returns the provider's evolved nuclei as
`chemistry::Nuclide` values. Intermediate species in effective rates occupy
no slots. `nuclear::fuel(chemistry::Composition::parse("He-4"))` expands a
fuel mixture into that order. An unspecified isotope such as `He`, a
molecule, an ion, or an isotope missing from the network is an error.

Construct a `nuclear::Network` once and reuse it. The default order matches
`isotopes()`. A custom transport order can be passed as a span of nuclides
or a `chemistry::Composition` with exactly one pure isotope per slot and
each network nucleus represented once.

* `burn(rho, T, dt, X)` advances normalized mass fractions in place. Use
  g/cm³, K and seconds. Charge neutrality determines the incoming electron
  fraction from the nuclei. The composition must have positive `Ye`.
* `burnConserved(rho, dt, rhoX, internal, total)` takes partial mass
  densities and two distinct energy densities in erg/cm³. Gather one cell's
  values in transport order before calling it on species-major arrays.
  Internal energy must use the same Helmholtz reference. The solve recovers
  the temperature and adds the same heat per volume to both energies,
  preserving kinetic energy. Density and momentum are unchanged.

Both return the final temperature, net heat per mass and electron fraction.
A zero duration leaves the state untouched. Invalid states and failed solves
throw before committing any of the caller's updates.

## Rates and integration

The four C++ networks use the [Microphysics network implementations](https://github.com/AMReX-Astro/Microphysics/tree/99b9b47cdb6d0d459deefeacdd4d78639bbd5f93/networks)
and the [Strang burn interface](https://amrex-astro.github.io/Microphysics/docs/integrators.html).
VODE integrates the coupled species and energy equations with screening
(`screen5`) and thermal neutrino losses (`sneut5`). The `ase-iron` solve
keeps explicit rates throughout, with no switch to NSE. It uses a VODE
absolute mass-fraction tolerance of 10⁻¹³ on CPU and GPU. The
[upstream default](https://amrex-astro.github.io/Microphysics/docs/changes.html)
of 10⁻⁸ underresolves trace protons in the nickel-56 capture test. The
tighter setting stabilizes the net heat and can require more internal
steps. The other three VODE networks retain the upstream tolerances.
The build generates
the network header and constants from the upstream input files. Only
[AMReX Base headers](https://github.com/AMReX-Codes/amrex/tree/015c14b65715b277fbc54706ebe7455b196d2254/Src/Base)
are used. The local kernels do not start a second parallel runtime.

[net90](https://github.com/rmcabezon/net90/tree/1e5aa0fd64a1210a5d46eff4eb61721affc64012)
follows [García-Senz et al.](https://arxiv.org/abs/2403.03743). Its Fortran
step uses screening, θ = 0.7 and the upstream capture table. The supported
range is 10⁷ ≤ T < 10¹¹ K and 10⁶ ≤ ρ Ye ≤ 10¹¹ g/cm³. A step limits the
temperature change to 1% and the duration to 2 ms, retrying with a smaller
step on nonconvergence. Calls into Fortran are serialized per process because
the solver shares mutable module state.

[The net90 build adapter](src/nuclear/prepare_net90.py) embeds the original
binary table and makes targeted changes to a build-tree copy of the solver.
It returns failures to the caller, initializes Newton work arrays, separates
aliased solver arguments and fixes a skipped elimination row. It includes
both electron and positron captures in the charge equation and Jacobian,
and pairs each neutrino loss with the corresponding nucleon. The bridge
checks the independently evolved electron fraction against nuclear charge.
It computes heat from the binding energy change of the normalized output
and subtracts both escaping neutrino losses.

## Dependencies

Use Python 3.9 or newer for the build scripts and a Fortran compiler for
`net90`. CMake 3.25 or newer builds the same in-tree Helmholtz library
used by hydro, even when `OCTOII_HELMHOLTZ=OFF`.
For offline builds set either
`FETCHCONTENT_SOURCE_DIR_NET90` or both `FETCHCONTENT_SOURCE_DIR_MICROPHYSICS`
and `FETCHCONTENT_SOURCE_DIR_AMREX_HEADERS` to the corresponding pinned source
trees in [the build file](src/nuclear/CMakeLists.txt). No rate downloads or
external data files are needed at runtime.
