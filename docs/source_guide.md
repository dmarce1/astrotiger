# Source and library guide

- [Source file suffixes](#source-file-suffixes)
- [Main build libraries](#main-build-libraries)
- [Benchmark and opt-in libraries](#benchmark-and-opt-in-libraries)
- [Interfaces and aliases](#interfaces-and-aliases)
- [Dependencies and build tools](#dependencies-and-build-tools)

The inventory covers the main build, optional modules and standalone
benchmarks. It includes direct dependencies and omits libraries used
only for tests. The counts cover 1,040 tracked files in `src/` and
`include/`. Generated build files and the separate `data/` tree are outside
those counts.

**No Fortran.** The [project policy](../AGENTS.md) applies to every build,
including tests. The net90 bridge and the Timmes reference appear here
because their source files remain in the tree. Keep the legacy net90
provider and `HELMHOLTZ_FORTRAN_VALIDATION` disabled.

## Source file suffixes

Use `.hpp` for a project header that `g++` can parse with the normal include
paths, definitions and generated inputs. A CUDA runtime call alone does
not require `.cuh`. Reserve that suffix for code that needs the CUDA compiler.
The file that includes a header determines the language used to compile it.

| Suffix | `src/` | `include/` | Purpose and examples |
| --- | ---: | ---: | --- |
| `.cpp` | 221 | 0 | C++ translation units, such as [AMR hydro](../src/amr_hydro.cpp) and the [MCFLD mesh](../src/mcfld/mesh.cpp). |
| `.cu` | 37 | 0 | CUDA translation units, such as the [backend](../src/cuda_backend.cu). |
| `.hpp` | 197 | 477 | C++ headers for use with the configured compiler settings and dependencies. Examples include the [CUDA runtime wrapper](../src/cuda_common.hpp), [physical constants](../include/physical_constants.hpp), and the [Microphysics EOS adapter](../src/nuclear/eos.hpp). |
| `.cuh` | 38 | 1 | CUDA-compiler headers and device-code fragments, such as the [CUDA Bernstein evaluator](../src/cuda_bernstein.cuh), the [hydro advance fragment](../src/cuda_hydro_advance.cuh), and [BFP CUDA operations](../include/bfp/cuda.cuh). |
| `.ipp` | 33 | 12 | C++ definitions, often templates, included after their declarations. Examples include [AMR hydro stepping](../src/amr_hydro_step.ipp) and [subgrid flux](../include/hyper_subgrid/flux.ipp). |
| `.inc` | 2 | 7 | Textual fragments inserted into C++, such as the [linear GR catalog](../src/linear_gr_catalog.inc) and [gravity device dispatch](../include/amr_gravity_device.inc). |
| `.f90` | 1 | 0 | The legacy [Fortran bridge](../src/nuclear/net90_bridge.f90) to the net90 CPU network. |
| `.hpp.in` | 1 | 0 | Compound suffix for the [nuclear configuration template](../src/nuclear/nuclear_config.hpp.in), expanded by CMake to a build-tree header. |
| `.cmake` | 6 | 0 | Included build modules, such as [CUDA targets](../src/cuda.cmake) and [floating-point options](../src/floating_point.cmake). |
| `.txt` | 3 | 0 | The conventional `CMakeLists.txt` entry points for [MCFLD](../src/mcfld/CMakeLists.txt), [nuclear](../src/nuclear/CMakeLists.txt), and [Helmholtz](../src/helmholtz/CMakeLists.txt). |
| `.py` | 3 | 0 | The nuclear source preparation scripts, including the [net90 CUDA generator](../src/nuclear/prepare_gpu90.py). |
| `.md` | 0 | 1 | Provenance for the [vendored mathlib headers](../include/third_party/mathlib/README.md). |
| **Total** | **542** | **498** | |

The checked-in generated table sources are under [data/](../data), outside the
suffix counts. The [OPAL](../tools/opal/generate.py),
[TOPS](../tools/tops/generate.py), and [BSk24](../tools/bsk24/import.py)
regeneration tools live under [tools/](../tools). The nuclear build generates
`nuclear_config.hpp`, Microphysics provider headers (including the
`COPYONLY` outputs `eos.H` and `fundamental_constants.H`), and, for net90,
Fortran sources and optional `gpu90_{tables,rhs}.inc` fragments in the build
tree. `.H` is another C++ header suffix. CMake copies `eos.hpp` to
`eos.H` in the build directory because upstream Microphysics includes
`<eos.H>` by name. See the [nuclear build rules](../src/nuclear/CMakeLists.txt).

## Main build libraries

The [root CMake file](../CMakeLists.txt) and its modules select targets
according to the build options. Entries below are static archives unless
marked otherwise. An object library compiles code for a consumer without
creating a separate archive. A dash indicates no extra dependency.

| Target | Purpose | Direct dependencies and build conditions |
| --- | --- | --- |
| `chemistry` | Primordial chemistry, including Abel reaction, rate, and cooling kernels | mathlib periodic-table headers. |
| `linear_gr` | Linearized GR evolution | `dg_transforms`. |
| `fo_ccz4` | Full spacetime evolution, Valencia GRHD, GRMHD, and relativistic stellar models | `dg_transforms`, `bsk24_data`. |
| `fo_ccz4_inspiral` | Binary-inspiral diagnostics | `fo_ccz4`, OpenMP C++ when found. [Build rules](../cmake/binary_inspiral.cmake) |
| `linear_gr_valencia` | Linearized gravity coupled to Valencia hydro | `linear_gr`, `fo_ccz4`, local FFTW when available for the multidimensional scalar-vector-tensor projection. |
| `gr_radiation` | Local GR radiation physics and transport | `fo_ccz4`. [Build rules](../src/grrad.cmake) |
| `grrad_execution` | GR radiation dispatch, HPX channels and distributed execution | `gr_radiation`, `HPX::hpx`, `grrad_kernels` with `OCTOII_CUDA`. [Build rules](../src/grrad_parallel.cmake) |
| `mcfld` | Monte Carlo / flux-limited diffusion transport | `dg_transforms`, Boost.Units headers, `mcfld_cuda` with `OCTOII_CUDA`. [Build rules](../src/mcfld/CMakeLists.txt) |
| `amr_parallel` | AMR ownership, collectives, and patch Poisson | `dg_transforms`, `HPX::hpx`, `octoII_apex` with APEX, `FFTW3::fftw3_hpx` and `gravity` with distributed gravity, and `astro_cuda` with CUDA. |
| `amr_hydro` | AMR hydrodynamics | `dg_transforms`, `HPX::hpx`, `grid_io`, `amr_parallel`, `cosmology`, `astro_helmholtz` when enabled. |
| `amr_mhd` | AMR MHD and magnetic launch operations | `dg_transforms`, `amr_parallel`, `astro_cuda` with CUDA. |
| `amr_corner`, `amr_noh` | Corner and Noh AMR drivers, including checkpoints | Each links `amr_parallel`, `HDF5::HDF5`. [Corner](../cmake/amr_corner.cmake), [Noh](../cmake/amr_noh.cmake) |
| `amr_physical`, `amr_volume_tube`, `amr_mhd_tube` | Planar and volume hydro and MHD AMR problem libraries | Each links `amr_parallel`. [Physical](../cmake/amr_physical.cmake), [volume tube](../cmake/amr_volume_tube.cmake), [MHD tube](../cmake/amr_mhd_tube.cmake) |
| `relativistic_order_{1,2,3,4}` (object) | Order-specific instantiations for the relativistic AMR driver | `amr_parallel`, `fo_ccz4`. [Build rules](../cmake/relativistic_amr.cmake) |
| `cosmology` | Cosmological expansion, Boltzmann evolution, and recombination | — |
| `gravity` | Gravity, FMM, multipoles, and self-consistent field | Local FFTW when available, `astro_cuda` with CUDA. `OCTOII_JAMES` adds James isolated boundaries. |
| `lpt` | Initial-condition generation | `cosmology`, plus local FFTW and `HPX::hpx` for local 2LPT when FFTW is available, and `FFTW3::fftw3_hpx` with `OCTOII_DISTRIBUTED_2LPT`. |
| `dark_matter` | Particle evolution, halo finding, light cones, and their I/O | `gravity`, `cosmology`, `HDF5::HDF5`, `octoII_apex` with APEX, `astro_cuda` with CUDA and local FFTW. |
| `fld` | Flux-limited diffusion and AMR remapping/reductions | `amr_parallel`, `fld_cuda` with CUDA. |
| `fld_euler` | Coupled FLD and Euler hydrodynamics | `fld`, `amr_hydro`. [Build rules](../cmake/fld_euler.cmake) |
| `dust_thermal` | Dust phase and temperature evolution, including Planck means | `dust`. |
| `curvature_synchrotron` | Pulsar curvature and synchrotron emission | `dg_transforms`. [Build rules](../cmake/curvature_synchrotron.cmake) |
| `octoII_stacktrace` | Crash diagnostics | Non-MSVC builds link `Boost::headers`, `Libbacktrace::libbacktrace`, and the platform dynamic-loading libraries. |
| `octoII_apex` | APEX instrumentation adapter | `HPX::hpx` built with APEX, enabled by `OCTOII_WITH_APEX`. |
| `helmholtz` (bundled, static by default) | Timmes EOS evaluator and inverse temperature solver | `helmholtz_data` and the shared OctoII constants header. Built when `OCTOII_HELMHOLTZ` or a nuclear network is selected. [Build rules](../src/helmholtz/CMakeLists.txt) |
| `bsk24_data` | Generated BSk24 neutron-star EOS segments | Linked by `fo_ccz4` and the standalone stellar movie benchmark. [Build rules](../data/bsk24/CMakeLists.txt) |
| `helmholtz_data` | Embedded Timmes EOS interpolation tables | Linked by `helmholtz`. [Build rules](../data/helmholtz/CMakeLists.txt) |
| `opal_data`, `tops_data` | OPAL radiative opacity and TOPS opacity/scattering tables | Both link into the `octoII` executable. [Build rules](../data/CMakeLists.txt) |
| `astro_helmholtz` | Newtonian Helmholtz EOS and Saha integration | `dg_transforms`, `helmholtz::helmholtz`, `astro_nuclear` when selected. Requires `OCTOII_HELMHOLTZ`. |
| `astro_nuclear` | Nuclear network and optional reacting hydro adapters | `chemistry`, `helmholtz::helmholtz`, `astro_cuda` with CUDA, mathlib headers for the hydro adapter. `OCTOII_NUCLEAR_NETWORK` selects one provider and its generated inputs. [Build rules](../src/nuclear/CMakeLists.txt) |
| `white_dwarf` | White-dwarf stellar models | `gravity`, `astro_helmholtz`. Requires Helmholtz and a nuclear network. |
| `dwd_driver` | Double-white-dwarf binary driver, orbits, and diagnostics | `amr_hydro`, `dark_matter`, `white_dwarf`, and the C++ stacktrace library. Needs James boundaries, Helmholtz, and `aprox13`. |
| `astro_cuda` | CUDA kernels for hydro, MHD, gravity, radiation, particles, and species | `OCTOII_CUDA`. Local FFTW availability enables the P3M sources and the `CUDA::cufft` dependency. [Build rules](../src/cuda.cmake) |
| `fld_cuda`, `mcfld_cuda`, `grrad_kernels` | CUDA kernels for FLD, MCFLD, and GR radiation, respectively | Each uses `OCTOII_CUDA`, the CUDA toolchain and project headers. [FLD](../src/fld_cuda.cmake), [MCFLD](../src/mcfld/cuda.cmake), [GR radiation](../src/grrad_parallel.cmake) |
| `fftw3`, `fftw3_hpx` (bundled subproject) | Local FFTW transforms and HPX threading/distributed transforms | `fftw3` uses the platform math library where needed. `fftw3_hpx` links `fftw3` and `HPX::hpx`. Configured through [hpxfft](../hpxfft) for `OCTOII_BUILD_PHYSICS_MMS`, `OCTOII_DISTRIBUTED_2LPT`, or `OCTOII_DISTRIBUTED_GRAVITY`. |
| `mms_problem`, `mms_order_{1,2,3,4}` (order targets are objects) | Periodic manufactured solution profiles and order-specific solver instantiations | `OCTOII_BUILD_MMS`. The profile library links local FFTW. Order objects link `dg_transforms`, `HPX::hpx`, `grid_io`. |
| `mms_kernels` | Composable manufactured physics and spectral kernels | `OCTOII_BUILD_PHYSICS_MMS`, `FFTW3::fftw3_hpx`, `gravity`, `fo_ccz4`, `chemistry`, the C++ stacktrace library, and `astro_nuclear` when selected. [Build rules](../tests/mms/CMakeLists.txt) |
| `mms_mhd_{1,2,3,4}`, `mms_reacting_{1,2,3,4}` (objects) | MHD and reacting hydro manufactured solutions by DG order | Need both MMS options. Each links `dg_transforms`, `HPX::hpx`, `grid_io`. Reacting targets also need `astro_helmholtz`, `astro_nuclear`, `helmholtz::helmholtz`. [Build rules](../tests/mms/CMakeLists.txt) |

## Benchmark and opt-in libraries

These targets depend on the selected benchmark recipe. Several recipes define
the same local target name in independent CMake projects or workspaces.

| Build recipe | Compiled targets and direct dependencies |
| --- | --- |
| [Root build](../CMakeLists.txt) with James boundaries | `nodal_smoother_gravity` and, on Linux, `nodal_profile_gravity` are gravity variants for smoother timing and sampling. Their gravity helper links local FFTW. |
| [Distributed tracer module](../cmake/distributed_tracers.cmake) | `distributed_tracers`, an opt-in HPX tracer capture library requiring reacting Helmholtz hydro. Links `amr_parallel` and `astro_helmholtz`. |
| [Species-owner pilot](../benchmark/amr_species_owners/pilot.cmake) | `h3_gas`, the gas and launch library for the parcel study. Links `amr_hydro`, `lpt`, `gravity`, `dark_matter`, `amr_parallel`, `astro_nuclear`, and the C++ stacktrace library. Needs Helmholtz and `aprox13`. |
| [CFL probes](../benchmark/castro_amrex/target.cmake) | `cfl_object` (object), the CFL probe implementation. Links `dg_transforms`, `HPX::hpx`, `grid_io`. |
| [HPX MHD study](../benchmark/hpx_mhd/study.cmake) | `mhd_cases` (object) shares drivers and cases through `amr_parallel` and `grid_io`. `mhd_control_kernels` and `mhd_candidate_kernels` (objects) compile the two MHD variants and link `amr_parallel`. |
| [CUDA hydro](../benchmark/cuda_hydro/CMakeLists.txt) | `device` contains CUDA backend and hydro kernels. `host` (object) compiles the comparison driver and AMR code with HPX, HDF5, Silo, the C++ stacktrace library, and `CUDA::cudart`. |
| [CUDA limiter](../benchmark/cuda_limiter/CMakeLists.txt) | `core` (object) is the shared host AMR build with the same packages as the CUDA hydro `host`, plus mathlib headers when chemistry is included. `bench` and `basis` (objects) link `core`. `common_device` (object) provides shared CUDA objects. `device_{serial,warp}` combines these objects with each limiter implementation. `launch_{serial,warp}` (objects) compile each native CUDA launch probe. |
| [CUDA gray radiation](../benchmark/cuda_radiation/gray/focus.cmake) and [launch focus](../benchmark/cuda_radiation/focus.cmake) | `gray_core` shares the host radiation transport and closures. Links `astro_cuda`, `HPX::hpx`, `grid_io`, `dg_transforms`, and the C++ stacktrace library. The recipes' `wrap` (object) contains CUDA instrumentation. |
| [CUDA radiation endpoint](../benchmark/cuda_radiation/endpoint/endpoint.cmake) and [replay](../benchmark/cuda_radiation/replay/replay.cmake) | `endpoint_host` and `replay_host` (objects) link `gray_core`. `wave_original` and `wave_<candidate>` (objects) compile the compared device probes. `replayed` (object) compiles the device replay graph. The endpoint and replay kits require the comparison workspace named in their include. |
| [FMG profile](../benchmark/gravity_compare/qb_fmg_profile/CMakeLists.txt), [FMG comparison](../benchmark/gravity_compare/qb_mg_fmg/CMakeLists.txt), [worker profile](../benchmark/gravity_compare/qb_mg_worker_profile/CMakeLists.txt), [weighted profile](../benchmark/gravity_compare/qb_weighted_profile/CMakeLists.txt), and [multigrid](../benchmark/gravity_compare/qb_multigrid/CMakeLists.txt) | `fields` packages collectives and distributed FFT helpers with HPX and `FFTW3::fftw3_hpx`. `patch_work` links HPX. `slab` links both. The profiling recipes and FMG comparison use `driver` (object) for generated case drivers. The FMG comparison can add an `original` reference Poisson archive linked to `fields` and `patch_work`. The multigrid recipe also declares `serial` (links `fields`) for its gravity checks. |
| [Weighted multigrid](../benchmark/gravity_compare/qb_mg_weighted/CMakeLists.txt) and [halo comparison](../benchmark/gravity_compare/qb_mg_halos/CMakeLists.txt) | Weighted multigrid builds `fields` and the check variant `checked` with HPX and `FFTW3::fftw3_hpx`, plus `driver` (object) linked to `fields`. Halo comparison builds `common` for shared collectives and multipoles with HPX. |
| [SRHD Sod](../benchmark/srhd_sod/CMakeLists.txt) | `sod_amr` provides the patch AMR comparison with HPX, HDF5 and Silo when `SOD_PATCH_AMR` is enabled. |

## Interfaces and aliases

- `dg_transforms` supplies the OctoII headers, C++23, and native CPU options.
  `grid_io` supplies Silo headers and links HDF5, Silo and `chemistry`,
  plus `octoII_apex` or `astro_cuda` when enabled.
- `dust` supplies the `amr_hydro` interface. [BFP](../cmake/bfp.cmake)
  declares `bfp` as a header-only interface for CPU and CUDA consumers.
- `helmholtz::helmholtz` and `FFTW3::fftw3_hpx` are aliases of the
  corresponding bundled libraries. `Libbacktrace::libbacktrace` is an
  imported target for the system library.

## Dependencies and build tools

| When | Dependency and provider |
| --- | --- |
| Build system | The root build requires CMake 3.18 or newer and a C/C++ toolchain with C++23 support. The Helmholtz subproject requires CMake 3.25. |
| Parallel runtime | HPX provides tasks, collectives and distributed execution. Set `HPX_DIR` to the directory containing `HPXConfig.cmake` if needed. |
| Grid and checkpoint I/O | The root build requires both the C and C++ components of HDF5 (`HDF5::HDF5`). See the [AMR I/O code](../include/amr_io.hpp). |
| Visualization output | The root build requires Silo for [mesh and field output](../include/silo_output.hpp). CMake looks for `silo.h` and a library named `siloh5` or `silo`. The `grid_io` interface passes Silo and HDF5 to its consumers. |
| Physical data and units | Chemistry uses the mathlib periodic-table header from a local installation, a sibling checkout or the [vendored copy](../include/third_party/mathlib/README.md). MCFLD uses Boost.Units headers. |
| Diagnostics | CMake looks for `stdc++exp` or `stdc++_libbacktrace`. On non-MSVC builds the crash handler also uses Boost.Stacktrace and libbacktrace. |
| Default periodic MMS and optional local FFT consumers | `OCTOII_BUILD_MMS` is ON by default. The local provider is `PkgConfig::FFTW3` from the system `fftw3` package, or bundled `fftw3` when the hpxfft subproject is active. `OCTOII_JAMES` defaults to whether pkg-config found FFTW3. A build with no local FFT provider requires both options OFF. |
| Distributed FFT and composable physics MMS | The pinned hpxfft submodule stages its pinned FFTW source and uses the FFTW 3.3.11 archive for codelets, plus Bash and `patch`. OctoII configures static libraries, HPX enabled, and upstream tests and Fortran wrappers off. The default precision yields `fftw3` and `fftw3_hpx`. Upstream precision switches select `fftw3f` or `fftw3l` and a matching HPX variant. The HPX 2 build needs networking and the MPI parcelport, TCP parcelport off, and allocator caching off. Communication goes through HPX. |
| CUDA and profiling | `OCTOII_CUDA` uses a CUDA C++20 toolchain and CUDA runtime, with `CUDAToolkit` and its `CUDA::cufft` target for P3M. `OCTOII_WITH_APEX` uses APEX supplied by the HPX build. |
| Nuclear networks | Python 3.9+ generates the provider inputs. `aprox13`, `he-burn-19am`, `cno_he_burn_34am`, and `ase-iron` use pinned AMReX Base and AMReX-Astro Microphysics sources via FetchContent. `aprox13` also compiles the upstream rates data into `astro_nuclear`. The legacy `net90` path uses a pinned net90 source archive and a Fortran compiler, with additional generated CUDA inputs when CUDA is enabled. |
| Optional tools and tests | CTest uses installed GoogleTest 1.11+ or FetchContent GoogleTest 1.15.2. Python drives optional checks, fixture generation and benchmark scripts. `OCTOII_GRACKLE_TESTS` uses pkg-config Grackle 3.4+. Helmholtz validation uses Threads and Python. The legacy Timmes Fortran reference stays disabled. Binary inspiral uses OpenMP C++ when detected. |
