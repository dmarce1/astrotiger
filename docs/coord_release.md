# Mapped grid release matrix

**Wave 1 baseline** · `ca6d8340f0eec0a1180a62af1326e42de9de320b` · 2026-12-31

**No production solver is qualified for the shared mapped grid interface.**
This includes a new identity-map selection. Existing Cartesian solvers,
rotating or expanding boxes, bespoke coordinate maps, radial models and
nontrivial spacetime metrics have distinct contracts. The
[validation record](coord_release_checks.md) separates source
inspection, standalone checks, matched regressions and production runs.

## Reading a row

Track the geometry and dimension, method and spatial order, time integrator,
physics and coupling, locality count, AMR mode and backend together. Each row
below identifies a family found in the source. Entries separated by commas
describe selections within the family. Only combinations allowed by the named
driver and its build options belong to it. Split out one concrete row per
qualification, including the problem name, active modules, exact options,
backend actually exercised, input and output revisions and linked evidence.

* **Source** means the entry and its restrictions were inspected. **Checked**
  identifies a component test. **Qualified** requires the normal entry point,
  numerical gates, negative dispatch tests and every active coupling on the
  specified build and backend. A component check never promotes a solver.
* **Unsupported** means no such mapped production path at this baseline.
  Report it before stepping. Require a diagnostic if the requested method,
  chart, coupling, AMR, locality or device cannot be used. A successful exit
  with a fallback, a skipped test or prototype measurements earn no credit.
* `L` means one locality, `H` multiple HPX localities. `H` is restricted to the
  indicated routes. `U` means uniform, `F` fixed 2:1, `A` adaptive or configurable
  patch/octree hierarchy. A fixed test with no refined leaves counts as U.
  The order is the spatial `grid.order` when applicable. P2 has order 3,
  Q3 has order 4. Angular degree and moment closure are separate.

## Existing production inventory · Source

Start at [problems.cpp](../src/problems.cpp) (`catalog`, `describe`, `printCatalog`
and `run`), [mesh defaults](../include/problems.hpp), [aliases and modes](../src/problem_catalog.hpp)
and [AMR guards](../src/amr_problem_options.hpp). Capture `octoII --run.catalog`
on each actual build. `available` and the default width/order concern the
uniform driver. `distributed_amr` and its layouts record dispatch options.
They do not certify any numerical result. Disabled builds can retain names.
Expand `_pN` using actual degrees. Check [time options](../src/amr_time_options.hpp)
and the [CUDA work split](../CUDA.md) separately. CUDA below means eligible
kernels only, with host work, restrictions and possible retries.

| Geometry | Problem or module · physics | Method and order | Stepper | Execution and mesh | Backend and source limits |
|---|---|---|---|---|---|
| Cartesian 2D/3D | `sod`, `sedov`, periodic shear and vortex, `sod_3d`, `sedov_3d` · ideal Euler | modal P2 | RK, ADER | L U, L/H A | [Hydro](../src/hydro_run.cpp) CPU, eligible CUDA. Per-patch time stepping requires L CPU modal ADER, 2:1 subcycling and no extra physics |
| Rotating or expanding 3D box | `sod_3d`, `sedov_3d` | P2, moving-face flux | RK, ADER | U/A | [Motion](../README.md#rigid-rotation-of-the-3d-mesh) uses its own frame sources and clock. Check CPU and eligible device kernels separately |
| Cartesian 2D | periodic Newtonian ideal gas, γ = 5/3 | Lobatto Q3 nodal | SSPRK(10,4), ADER | L U, L/H A | [Nodal](../src/nodal_run.cpp) CPU SIMD. H needs refinement or octree. Excludes species, reactions and gravity |
| Cartesian 2D/3D | eligible gas, SRHD, MHD and radiation problems | FV WENO with the parent order, e.g. P2 gas reconstruction | parent RK, ADER or IMEX | L U, L/H A where accepted | [WENO](../WENO.md) CPU, partial CUDA. Distinguish reconstruction from device evolution. Separate FV benchmarks and nodal paths stay separate |
| Cartesian 2D/3D | `sod` with `srhd` and other flagged hydro problems | order 3 HLL/HLLC | RK | L U, stationary periodic A | [SRHD](../src/hydro_run.cpp) CPU, 2D CUDA kernels. Check distributed dispatch per problem |
| Cartesian 1D–3D | acoustic, LeBlanc, Noh, wall, shock and volume benchmarks | uniform orders 1–2, dedicated FV or periodic DG 3 | case-specific RK | L U, selected L/H F or periodic patches | [Boundary and volume routes](../src/amr_problem_options.hpp) CPU. Check physical walls separately from periodic cases |
| Cartesian 2D/3D | `alfven_wave`, `orszag_tang`, `brio_wu`, 3D rotor and tube families · Newtonian MHD | DG 2/3, CT or GLM where allowed, dedicated 3D FV 1 | RK, periodic patch ADER | L U, L/H A or F by problem | [MHD](../src/mhd_run.cpp) CPU, eligible DG CUDA. Uniform FV requires CT |
| Periodic Cartesian 2D/3D | [Ohmic diffusion](resistive_mhd.md) | modal DG CT, HLL or HLLD | explicit RK | L U/A | CPU only, even in CUDA builds. Excludes GLM, WENO and ADER |
| Cartesian 3D | `mms_hydro`, `mms_radiation`, `mms_coupled` | FV 1 or modal DG 2–4 | RK transport, IMEX exchange, uniform hydro ADER | L U, L/H F synchronized | [MMS](../src/optional_problem_drivers.hpp) CPU with `OCTOII_BUILD_MMS`, widths 8/16/32. [Fixed cases](amr_benchmark_routes.md) have their own defaults |
| Cartesian 2D/3D | `gravity`, sphere, prism, binary potential, spheroid | multigrid 2/4, FFT, P³M, FMM by build | static | L U, restricted H U, selected L/H F | [Gravity](../src/gravity_run.cpp) CPU, selected CUDA. H uniform FFT, 3D P³M or isolated 3D multipole multigrid 2. F uses 3D order 2 auxiliary solve |
| Cartesian 3D | Euler–Poisson, Jeans, slab, `cosmology_3d`, optional particles | gas DG 3, gravity solve and kicks | RK or supported ADER | L/H A | [Self gravity](../src/self_gravity_run.cpp) CPU and eligible CUDA. Check 2LPT, scale evolution, species and kick/work budgets separately |
| Cartesian 3D | `dark_matter`, particle gravity | particle mesh, default order 2 | kick–drift–kick | L/H U, L/H F | [Particles](../src/dark_matter_run.cpp) CPU, selected CUDA. [Fixed](amr_benchmark_routes.md) periodic multigrid excludes expansion, 2LPT, light cones and ROCKSTAR |
| Cartesian 3D | `scf` single/binary, rotating equilibria | equilibrium iteration, catalog order 4 | static | L U | [SCF](../src/scf_run.cpp) CPU. Qualify the exported state and its subsequent evolution separately |
| Cartesian 2D/3D | gas with partial densities, Helmholtz EOS, Saha mixture, Abel rates or burning | order 3 gas, local material solve | RK plus selected source | L U, selected L/H A | [Species](../README.md#transported-chemical-species), [Abel](../ABEL.md), [nuclear](../NUCLEAR.md). Check build, composition, units and allowed pairings individually. Helmholtz requires enabled Newtonian nonrotating cases |
| Cell or 1D slab | `nuclear_burn` | order 1 parcels | network integration | L parcel, L/H F slab | [Parcels](amr_benchmark_routes.md) CPU, fixed refinement requires aprox13 |
| Cartesian 3D | [DWD](../DWD_MERGER.md) `dwd_merger` | P2 reacting gas with isolated gravity | RK plus split sources | L/H A binary | Separate configured network, Helmholtz, gravity, CPU and eligible CUDA |
| Slab or Cartesian | `gaussian_pulse`, `radiation_m*`, `radiation_pN`, Marshak and fronts | M0–M4 or Pₙ, FV 1, DG up to 4 on selected slabs | transport with source or IMEX | L U, selected L/H F | [Radiation](../src/radiation_run.cpp), [Pₙ](../src/pn_run.cpp). Selected CUDA kernels. Fixed positive Pₙ only P1 CPU. M0/P0 have separate records |
| Radial, planar or Cartesian 3D | Ensman, dusty shell, blast, beams, shadows, spheres, periodic diffusion/front/wave families | FV 1, or selected 3D M1–M3 P2 | case-specific transport/exchange, P2 SSPRK3 | L U, selected L/H F or periodic A | [Routes](amr_radiation_routes.md) and [launch](../src/amr_radiation_launch.cpp). Fixed CPU FV synchronized. P2 uniform crossing beams and emitting spheres require default mode |
| Cartesian 3D | `radiation_diffusion` · scattering M1 | modal DG 3 | IMEX | L U, L/H F | [Diffusion](../src/amr_diffusion_run.hpp) fixed CPU periodic Morton patches, width 16. Uniform backend separate |
| Cartesian 3D | `radiation_hydro_3d` · ideal Euler and gray M1 | P2 gas or WENO gas, independent FV radiation | RK or ADER gas, light substeps, implicit exchange | L/H independent A | [Coupling](../src/amr_radiation_hydro_run.cpp) CPU unit cube, commensurate levels. Verify gas and light owners, transfer, reduced-speed weights and restart together |
| Cartesian 3D | `radiation_fld` · stationary gray or multigroup | FV 1 | backward Euler | L U, L/H synchronized A | [FLD](../FLD.md) CPU and selected CUDA. Check moving-gas library separately |
| Cartesian 3D | `mcfld` · packets and diffusion | gray IMC and diffusion, adaptive gas FV 1 | packet intervals, diffusion, gas RK2 on A | L U, L/H octree A | [MCFLD](../MCFLD.md) adaptive CPU. Check migration, subcycling, RNG streams and energy accounting |
| Cartesian | `linear_gr_*`, `grhd_linear_gr`, `grhd_poisson*`, `grhd_svt*` | linearized gravity and Valencia, catalog order 3 | harmonic ADER or potential SSPRK3 | L U | [Linear GR](../src/linear_gr_catalog.inc) CPU. Higher-dimensional Poisson and SVT require FFTW support |
| Cartesian | `gauge_wave`, Kerr, Schwarzschild | FO-CCZ4 DG, gauge orders 2–4 | ADER | L U | [Gauge](../src/fo_ccz4_run.cpp), [stationary metrics](../src/kerr_schild_run.cpp) CPU |
| Stretched cube | `schwarzschild_puncture` | P3 and FD, separable map | SSPRK3 | L fixed | [Puncture](../src/schwarzschild_puncture.cpp) CPU with dedicated 1D factors and symmetry |
| Cartesian | `grhd_*` and `grmhd_*` waves, shocks and stars | Valencia plus FO-CCZ4 orders 1–4, stars 2–4 | ADER | L U | [Valencia](../src/valencia_run.cpp), [stars](../src/tov_run.cpp) CPU. Check ideal and BSk24 separately, including atmosphere and primitive recovery |
| Cartesian with ADM fields | `grrad` M0–4, P0–8, groups, FLD, packets and hybrid | catalog order 1, angular/spectral modes separate | mode-specific transport or diffusion | L/H U | [GR radiation](../GRRAD_PARALLEL.md) CPU or CUDA. Distributed slabs use `amr.distributed` without mesh refinement |

### Separate entry points and coupling evidence

| Geometry | Entry and physics | Method and stepper | Execution, AMR and backend | Qualification boundary |
|---|---|---|---|---|
| Cartesian 3D | [relativistic_amr](relativistic_amr.md) gauge, TOV, rotating or magnetized star | cell average 1 or ADER-DG 2–4 | standalone CPU U/F/A synchronized | Distinct executable from the uniform CLI. Measure coordinate-volume baryon mass and atmosphere contributions |
| Cartesian 3D | [dust hydro, pressure and thermal drivers](../DUST.md) | split gas, grain transport, drag and M1 sources | CPU independent meshes, HPX source tests | Require a whole coupled step, conservation and restart for each grain model. Owner source tests alone cover one operation |
| Cartesian 3D | [moving gray FLD](../FLD.md#moving-gray-gas-on-a-common-leaf-mesh) | DG gas and FLD, first-order time split | CPU common leaves, HPX library checks | Separate from stationary FLD, test equal and opposite work |
| Cartesian 3D | [distributed tracers](distributed_tracers.md) and [star formation](star_formation.md) | sampling and particle sources at accepted steps | HPX tracer tests, L/H periodic RK or ADER gas for star formation | Verify each coupling. HPX tracer tests cannot establish distributed production DWD recording |
| Stretched axes | [head-on binary](../src/binary_puncture.cpp) and [inspiral](../src/binary_inspiral.cpp) | FO-CCZ4 fourth-order differences, SSPRK3 | L fixed CPU | Dedicated axisymmetric reduction or 3D symmetry, separate coordinate factors |
| Spherical or fitted exterior | [ffe_pulsar and ffe_oblique](../FFE.md) | force-free fields and RK, axisymmetric or fixed GR background | L fixed CPU | Dedicated angular and radial operations, surface and metric. Qualify the full exterior separately |
| Cartesian 3D | [rotating_grmhd](rotating_grmhd.md) | two Lobatto points per axis, fixed or dynamic metric | L U CPU | Initial data and short diagnostics. Existing long-run instability precludes treating the example as a stable reference |

## Mapped qualification queue

All rows below remain **unsupported for production**. No selection inherits
coverage from a Cartesian case or from another method on the same chart.

| Phase | Geometry | Method, order and stepper | Physics | Execution, AMR, backend | Next evidence |
|---|---|---|---|---|---|
| 01–02 | finite regular charts | analytic maps and common face quadrature | geometry | L CPU, static 1:1 and 2:1, H exchange fixture | **Checked** [absolute integrals and HPX migration](coord_release_checks.md). Qualify each production route separately |
| 03 | identity and curved static forests | [modal DG](coord_modal_hydro.md), SSP RK3 | Euler | L CPU U/F | **Checked** curved and hanging interfaces, vortex, rotation and shocks. ADER remains separate |
| 04 | periodic annuli | [nodal DG](coord_nodal_dg.md), Q2 RK3 and ADER3 | Euler contact | L CPU A | **Checked** four changes of refinement with a moving contact. Check restart and distributed faces |
| 05 | periodic annuli | [finite volume](coord_weno.md), physical quadratic WENO, SSP RK3 | Euler contact | L CPU A | **Checked** six moving masks, rebuilt stencils and rollback. Measure distributed exchange |
| 06 | disk with reversed hanging seam | [linear modal DG](coord_amr.md), SSP RK3 | Euler contact | L CPU A | **Checked** synchronized HDF5 restart and failed regrid recovery. Test subcycling and distributed ownership |
| 07 | finite 3D leaves and annuli | [field quadrature and modal stages](coord_gravity.md) | external gravity and gas | L CPU A | **Checked** prescribed field work through regrids. Self-gravitating evolution and limiting remain open |
| 08 | static mapped leaves | [modal transport](coord_radiation.md), SSP RK3 | gray M1 | L CPU reference | **Checked** thin transport and separate material point budgets. Couple to gas and test thick transport |
| 09 | finite charts and seams | [ballistic drift](coord_particles.md) | particles | L CPU A | **Checked** position, owner routing and in-memory restart. Test HPX migration and deposition |
| 10 | ball, refined ball, annulus | [constrained transport](coord_mhd.md), integrated circulation | magnetic flux | L CPU U/F | **Checked** signed edge incidence and divergence. Obtain EMFs from a fluid update and test regridding, GLM and waves |
| 11 | regular 3D charts | [spatial derivatives and measures](coord_relativity.md) | spacetime and Valencia weights | L CPU static | **Checked** flat and curved controls. Test evolution, source balance, physical constraints and seam transport |
| 12 | [finite stretched shells](coord_outer.md) | modal RK and one-way radial transport | constant gas state and scalar pulse | L CPU F | **Checked** connected shells and outgoing luminosity. Test incoming waves. Singular charts need separate endpoint checks |
| 13 | each qualified CPU tuple | same order and integrator | same active physics | SIMD, CUDA and H separately | [Matched regressions and measurements](coord_release_checks.md) with proof of actual execution |
