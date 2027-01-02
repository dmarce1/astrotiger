# Flux-limited diffusion

Run a 3D Gaussian pulse in static material with either gray or
frequency-dependent opacities. The default periodic cube has side 1, 16 cells per
axis and a final time of 0.05 in code units.

```sh
./build/octoII --run.problem=radiation_fld
./build/octoII --run.problem=radiation_fld --grid.cellsPerAxis=32 \
  --radiation.groupEdges=2,5 --radiation.absorption=1,10,40 \
  --radiation.scattering=30,3,0 --radiation.clightRsla=3
```

`fld` is an alias. Use a power-of-two width of at least 4, `grid.order=1`
(cell averages), and `grid.boxLength` to change the side length. The driver
uses at most half a cell of reduced light travel per step to resolve the
changing limiter. Its final CSV contains cell centers, total radiation energy
density, gas energy density, and each group energy density, with z varying
fastest. Disable the CSV with `--output.enabled=false`.

The Gaussian excess has the same spectrum as the background. The initial gas
has density 1, internal energy density 0.01 and adiabatic index 5/3. Its
temperature satisfies $a_R T_{\rm ref}^4=10^{-4}$. The group boundaries
are fixed photon energies in units of $k_B T_{\rm ref}$, with zero and
infinity implicit. Without internal edges there is one gray band. Absorption
and scattering are inverse lengths, one value for all groups or one per
group. Defaults are 10 and 30, respectively. For pure transport set
`--radiation.absorption=0`.

## Transport

`fld::Solver` in [include/fld.hpp](../include/fld.hpp) advances one or more
group-major energy fields in place. It accepts either a constant extinction
per group or a full spatial field for each group. The argument
`lightTravel` is $\hat c\,\Delta t$. Use periodic or reflecting (zero
normal flux) faces on a uniform cube. Only one band of multigrid storage is
live, regardless of group count. If convergence fails, the current band is
unchanged and previously completed bands remain advanced.

For each group, let $\chi$ be the absorption plus transport scattering
coefficient. With $h$ the cell width, the face flux and cell equation are

$$
R_f=\frac{|\nabla E^n|_f}{\chi_f E^n_f},\quad
\lambda(R)=\frac{2+R}{6+3R+R^2},\quad
D_f=\frac{\hat c\lambda(R_f)}{\chi_f},\quad
F_f=-D_f\frac{E_R^{n+1}-E_L^{n+1}}{h},
$$

$$
E_i^{n+1}+\sum_{j\sim i}\frac{\Delta t\,D_{ij}}{h^2}
  (E_i^{n+1}-E_j^{n+1})=E_i^n.
$$

The limiter uses arithmetic face means, the two-point normal difference and
the average of the two centered transverse gradients. At zero extinction
with a nonzero gradient, $D_f=\hat c E_f/|\nabla E|_f$. A dark face or a
flat vacuum uses a free path of at most $h/2$. A single coefficient per face
makes the fluxes equal and opposite. The lagged coefficient can be too large
when a new gradient appears. If the solved normal flux exceeds
$\hat c(E_L^{n+1}+E_R^{n+1})/2$, that face is reset to $D_f=\hat c h/2$
and the system is solved again. This bound follows from
$|E_R-E_L|\le E_R+E_L$ for nonnegative energies.

On a nearly flat transparent face the unbounded diffusion length can
amplify roundoff in the new gradient enough to prevent convergence.
The solver caps $D_f/\hat c$ at 2048 cell widths by default. For the
driver this gives a maximum stencil weight of 1024, keeping the product
of six weights and double precision roundoff below the default tolerance.
This regularizes weak gradients in very thin material without changing
the physical opacities used for heating. Adjust `Options::maxDiffusionLength`
in cell widths or use positive infinity to disable the cap.
[Dale, section 4.1.2](https://ned.ipac.caltech.edu/level5/Sept15/Dale/Dale4.html)
describes an opacity floor for FLD. The bound here applies directly to the
limited transport coefficient.

The existing CPU multigrid V-cycle and trilinear prolongation are shared
through [src/multigrid.hpp](../src/multigrid.hpp). FLD supplies a separate
red-black smoother and a conservative variable-coefficient operator.
Restriction averages eight residuals. Coarsening face weights takes the
four-face mean and divides by four to account for the doubled cell width.
The coarsest grid corrects the constant mode exactly. Gravity retains its
own scalar and SIMD kernels, storage, boundary conditions and normalization.

After convergence the solver removes negative iterative roundoff and
normalizes each band to its input integral. It checks the face bound and
the relative L2 defect again on this result. The default tolerance is
$10^{-11}$ with a limit of 100 V-cycles per band. The program reports
total cycles, worst relative residual, mean total energy and relative
energy error.

## Adaptive meshes and multiple HPX localities

Use the same problem and band options on a patch mesh or a blocked octree.
For example, these are a gray patch run and a three-band octree run.

```sh
./build/octoII --run.problem=fld --grid.cellsPerAxis=16 --amr.levels=1
./build/octoII --run.problem=fld --grid.cellsPerAxis=8 \
  --amr.layout=octree --amr.blockSize=2 --amr.levels=1 --amr.threshold=.15 \
  --radiation.groupEdges=2,5 --radiation.absorption=1,10,40 \
  --radiation.scattering=30,3,0
```

Adaptive CPU runs with at least two bands accept `--run.mode=periodic`
(the default) or `--run.mode=reflecting`. Reflecting faces have zero normal
flux in every band. This applies to all six sides. The centered pulse is
symmetric, so its two profiles can be very similar. To run the reflecting
case and write a checkpoint after each step, use

```sh
OCTOII_CUDA=0 ./build/octoII --run.problem=fld --run.mode=reflecting \
  --grid.cellsPerAxis=8 --amr.levels=1 --amr.layout=octree --amr.blockSize=2 \
  --amr.threshold=.15 --amr.regridInterval=1 --radiation.groupEdges=2,5 \
  --amr.distributed=true --output.enabled=true --checkpoint.interval=1
```

To distribute either case, start the executable with the site's HPX launcher
on two or more localities and add `--amr.distributed=true`. A uniform
distributed run also works with `--amr.levels=0`. A single cube is divided
into slabs to share the work. All leaves step together at the finest occupied
resolution. FLD rejects `--amr.subcycle=true`. The CSV appends `level,dx`
on the composite path. Each row describes one active leaf cell, so weight
energies by `dx³` when computing integrals.

On each face, any band with $|E_L-E_R|/\max(E_L,E_R)$ at or above
`amr.threshold` tags both cells. Equal pairs, including two dark cells,
have zero jump. Half the threshold retains an existing refinement.
The initial mesh samples the pulse directly. Subsequent regrids copy
parent averages to children and volume-average all descendants on
coarsening, independently for each band and gas. Use `amr.ratio` for the
refinement factor and `amr.regridInterval` for the number of synchronized
steps between regrids. Zero disables regridding after initialization.

[`fld::Composite`](../include/fld_amr.hpp) accepts one extinction per band,
with each owned cell storing the band energies followed by the gas energy.
The transport step leaves gas untouched. The driver then applies the same
material solve as on the uniform grid. The integrated transport equation is

$$
V_i(E_i^{n+1}-E_i^n) +
\sum_{f=ij} \frac{\Delta t\,A_f D_f}{d_f}
    (E_i^{n+1}-E_j^{n+1})=0,\qquad d_f=(h_i+h_j)/2.
$$

Each coarse face uses the sum of the individual fine subface fluxes.
The two-point difference uses the normal center spacing, as in the
[FLASH diffusion discretization, equation 19.17](https://flash.rochester.edu/site/flashcode/user_support/flash_ug_devel/node128.html).
It neglects tangential offsets across a refinement boundary. Transverse
slopes in the limiter use area-weighted averages. The cap and causal
recheck use $d_f$ in place of $h$. The residual is measured in a
volume-weighted relative L2 norm after positivity and normalization.

The integrated matrix is symmetric. Preconditioned conjugate gradients
couple all owners, with a local multigrid V-cycle per owner using the
existing cycle driver. The FLD levels sum integrated residuals, inject a
constant correction per aggregate, sum connecting conductances and use
damped Jacobi. This is a form of [unsmoothed aggregation](https://computationalsciences.org/publications/shao-2022-multigrid/shao-2022-multigrid.pdf#page=5).
Inter-owner conductances remain on the local diagonal. The full operator
uses the neighbor value on every iteration. See also
[Commerçon et al.](https://www.aanda.org/articles/aa/pdf/2011/05/aa15880-10.pdf#page=5)
for implicit AMR FLD and [González et al.](https://arxiv.org/abs/1504.01894)
for multigroup transport.

For adaptive CPU multigroup runs and distributed adaptive CPU gray runs,
the fields stay on their HPX owners between batches. A regrid transfers
only the data needed for tagging and changes in ownership. The console
streams native leaves into the CSV and HDF5 checkpoint together when
both are due. For multiple bands each block holds at most 256 cells and
targets at most 4096 values, with room for at least one complete cell.
This limit applies to field staging, not the mesh description or solver.
Uniform distributed and CUDA runs retain the original batch transfers
through the console.

Enable output and set `--checkpoint.interval=N` to save synchronized steps
and the final state. Resume with the same physics, mesh settings, boundary
and regrid schedule, adding `--checkpoint.restart=radiation_fld.1.chk.h5`
for the first checkpoint in the example. A different final time must
be at or beyond the stored time. To change the number of HPX localities,
keep `--amr.distributed=true` on both runs, even for one locality.
The restart rebuilds the partition and restores gas energy, each band,
the step and regrid phase, and the energy and layout history.

Check for `fld_backend=resident_multigroup` and `fld_boundary` in the
log. `halo_bytes` counts outgoing solver halo values. `transfer_bytes`
includes tagging, migration, metadata and streamed I/O on the resident
path. These logical counts exclude reductions and HPX framing.

### Measured contrast for the CPU multigroup solver

For adaptive CPU multigroup FLD, set `--radiation.fldPointwiseTarget`
to a relative target strictly between zero and one. Both periodic and
reflecting boundaries support this option. For example, this heated
four-band pulse uses a target of $5\times10^{-10}$ per frozen diffusion
solve.

```sh
OCTOII_CUDA=0 ./build/octoII --run.problem=radiation_fld --run.mode=reflecting \
  --grid.cellsPerAxis=8 --amr.levels=1 --amr.layout=patch --amr.threshold=0.15 \
  --amr.regridInterval=2 --run.finalTime=0.19 --radiation.clightRsla=2 \
  --radiation.groupEdges=1,3,6 --radiation.absorption=10,10,0,3 \
  --radiation.scattering=0,5,30,12 --radiation.fldPointwiseTarget=5e-10
```

For multiple HPX sites, add `--amr.distributed=true` to the run and its
restarts. Repeat the exact target on restart, even if the site count
changes. Omit the option throughout to keep the usual global residual
criterion. In C++, the equivalent request is
`fld::GroupAccuracy::measured(5.e-10)` as the last `fld::GroupOwner`
constructor argument. A fixed contrast forecast remains available in C++.

On every step, the owners reduce the smallest and largest input band
energies across all cells and bands, excluding gas heat. This uses the
existing four-double input check. For contrast $C=E_{\max}/E_{\min}$
and target $p$, the residual tolerance is

$$
\min\left(\tau_{\rm configured},\;
\frac{p}{C\sqrt{V_{\rm total}/V_{\min}}}\right).
$$

The mesh factor converts the volume-weighted residual to a bound on
its largest per-volume component. The frozen diffusion matrix has a
positive volume term and nonnegative face conductances, so the discrete
minimum principle bounds the solution below by the minimum input.
See [Barrett et al., §4.2](https://netlib.org/templates/templates.pdf#page=62)
for residual stopping criteria and [Droniou](https://arxiv.org/abs/1407.1567)
for finite-volume diffusion and minimum principles.

The solver still checks the recomputed residual before accepting the step.
The estimate excludes floating-point roundoff, material exchange,
remapping and accumulated time integration error. A zero input band energy
or a required tolerance below double precision epsilon rejects the measured
step and preserves the last accepted state. Checkpoints store the policy
and target. Restart and regridding use fresh extrema on the new mesh.
With the option enabled, the CLI reports `pointwise_target`. If this
invocation advances any steps, it also reports the largest accepted
`pointwise_estimate`, largest `peak_contrast` and smallest
`min_solver_tolerance` across those steps. These extrema can occur on
different steps. A restart begins a new diagnostic interval.

## CUDA

CUDA supports periodic boundaries. Use `OCTOII_CUDA=0` for reflecting walls
and resident restart. Configure with `-DOCTOII_CUDA=ON` and run with
`OCTOII_CUDA=1` in the environment of each HPX locality. For instance,

```sh
OCTOII_CUDA=1 ./build/octoII --run.problem=fld --grid.cellsPerAxis=8 \
  --amr.layout=octree --amr.blockSize=2 --amr.levels=1 --amr.threshold=.15 \
  --radiation.groupEdges=2,5 --radiation.absorption=1,10,40 \
  --radiation.scattering=30,3,0
```

Use the same HPX launcher and `--amr.distributed=true` as for CPU runs.
Select the visible CUDA device per process with the launcher. The console
makes one decision for the entire mesh. `OCTOII_CUDA=0` is the default.
In a CUDA build, `auto` selects a GPU for at least 4096 base cells when
available. A selected GPU must be accessible on every participating site.
A successful GPU run prints `fld_backend=cuda`. For direct calls, pass
`fld::Options{.cuda = true}` to `fld::Solver` or `fld::Composite`.

For distributed CUDA runs the executable can start creating the device
context on each locality while HPX starts. Pass `--run.problem=fld` (or
`radiation_fld`) and `--amr.distributed=true` explicitly on each process.
For `auto`, also pass `--grid.cellsPerAxis` with a width of at least 16.
This hint requires one visible GPU. The usual backend selection and checked
setup still run. Launches without an explicit distributed request remain
lazy. The hint runs before HPX determines the locality count or validates
the command line. Even one locality can start setup early if given the
distributed flags. Measure launch-to-exit time alongside
`OCTOII_TIME_PROBLEM=1` because context setup can overlap work outside the
problem timer.

For a single Linux node, see the
[`--local-gpus` example](cuda_localities.md#single-node-launches-with-dedicated-cpu-masks).
With two GPUs and one HPX worker per locality, allocate four CPUs in total.
On one GPU keep your existing launcher and omit both `--local-gpus` and
`--amr.distributed=true` for an ordinary single-locality run.
A short calculation can spend more time starting and stopping the two
processes than it saves in FLD.
Compare wall times at the intended mesh size and duration.

Uniform and adaptive GPU transport use the same composite operator. Each
owner uploads its local hierarchy and evolves all bands and the material
on one stream for the batch. A single device workspace serves successive
bands. Each face has one weight, and ordered adjacency and child lists
let rows gather fluxes and restrict residuals without floating-point
atomics. The local V-cycle follows the composite CPU sweeps. A fixed
two-pass tree reduces paired scalar products. HPX exchanges packed halo
data through host buffers and combines the local results. Mesh generation,
regridding, redistribution and output remain on the host. For related GPU
multigrid work see [aggregation on GPUs](https://arxiv.org/abs/1403.1649).

The CUDA material kernel specializes the static isotropic equations
to a scalar temperature solve per cell. With $k_g=\hat c\Delta t
\chi_{\mathrm{abs},g}$ and the thermal group energy $B_g(T)$, it uses
$E'_g=(E_g+k_gB_g(T'))/(1+k_g)$. Energy conservation determines $T'$.
Narrow Planck intervals use direct quadrature to avoid subtraction of
nearly equal integrals, as discussed by
[Lewis and McClarren, section 5.3](https://arxiv.org/abs/2503.08892).
An owner rejecting the material update invalidates the batch on all sites.

## Material coupling and scope

After each CPU transport step the driver uses the existing
`radiation::MultigroupExchange<1>` backward-Euler solve with isotropic
moments and a single material temperature shared by all bands. Elastic
scattering contributes only to transport. The closed-box energy budget is
$\sum_i V_i [e_{\rm gas}+(c/\hat c)\sum_g E_g]_i$.
This first-order split update for static material omits gas motion,
radiation forces, frequency advection, Comptonization and pair reactions.

The [FLASH multigroup discretization](https://flash.pas.rochester.edu/site/flashcode/user_support/flash_ug_devel/node154.html)
also freezes coefficients and solves diffusion implicitly by band.
[Zhang et al., section 3.2](https://arxiv.org/abs/1207.3845) describe
backward-Euler diffusion and matter exchange in CASTRO, where the source
and transport equations are solved together. The rational limiter is the
simplified Levermore–Pomraning expression in
[Sandia SAND2004-5799, equation 29](https://www.osti.gov/servlets/purl/920771-2HxplM/#page=23).

Run the operator and driver checks with
`ctest --test-dir build -R '^(Fld(Amr|Cuda)?\.|Problems\.Fld|AmrDistributed\.Fld)' --output-on-failure`.
Configure `OCTOII_AMR_LAUNCHER` with a two-locality HPX launcher to
enable the per-cell serial and distributed comparison. Set
`OCTOII_FLD_THREE_LAUNCHER` for three-locality comparisons and restarts
from two localities with the same band and gas checks.

## Moving gas with gray or multigroup FLD

Use `--run.problem=fld_euler` for periodic 3D gamma-law gas and gray or multigroup FLD
on the unit cube. The executable uses the [coupled stepper](../include/fld_euler.hpp)
even when built with testing disabled. Use `--run.problem=fld` for the
stationary gray and multigroup solvers.

```sh
export OCTOII_CUDA=0
octoII --run.problem=fld_euler --run.mode=pulse --grid.cellsPerAxis=8 \
  --amr.layout=octree --amr.blockSize=2 --amr.levels=1 --amr.threshold=0.14 \
  --amr.regridInterval=2 --checkpoint.interval=1 --run.finalTime=0.16

# Resume an interior step on two HPX localities using the MPI parcelport.
mpiexec -n 2 octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
  --run.problem=fld_euler --grid.cellsPerAxis=8 --amr.layout=octree \
  --amr.blockSize=2 --amr.levels=1 --amr.threshold=0.14 --amr.regridInterval=2 \
  --checkpoint.restart=fld_euler.1.chk.h5 --run.finalTime=0.20
```

Omit `radiation.groupEdges` for gray transport. For three bands, add
the following options to **both** commands and use a separate output
directory for the new run.

```sh
--radiation.groupEdges=2,4 --radiation.absorption=350,400,500 --radiation.scattering=50,30,20
```

Each interior edge is $h\nu/(k_B T_0)$ at the initial gas temperature.
The physical frequencies stay fixed. Supply increasing positive edges
below 800. Each opacity can be a single value or one value per band in
ascending order. Each band needs positive total extinction. The driver
splits the initial pulse or tube by the Planck fractions at $T_0$.
The C++ `GroupInitial` callback can instead supply arbitrary nonnegative
band energies. The callback receives all bands of one cell at a time.

* The default `pulse` starts a localized radiation excess in gas moving
  along x at 0.03 in code units. The `tube` mode starts gas at rest with
  a radiation pressure jump. Both use density 1 and initial internal energy
  density 0.01. The molecular weight sets the equilibrium radiation density
  to 0.0001 at this gas temperature. Scalar `radiation.absorption` and
  `radiation.scattering` default to 10 and 30 per code length.
* The moving driver defaults to `hydro.fuShuThreshold=0.15`, the quadratic
  threshold of [Fu and Shu, Section 3](https://archive.ymsc.tsinghua.edu.cn/pacm_download/113/9050-paper-revsub.pdf#page=8).
  OctoII uses the density and energy indicators to select cells for its
  moment limiter. An explicit zero limits every cell. In that mode,
  repartitioning can change the limiter decisions in smooth regions
  because the diffusion preconditioner depends on the owner cut.
  Keep the same limiter setting when restarting. Fresh moving runs use a
  relative diffusion residual tolerance of `1e-14` to reduce perturbations
  entering the next gas stage. Restarts use the saved tolerance.
* Use third-order modal RK gas with $\gamma=5/3$, full light speed and a
  power-of-two base width of at least four. The run excludes gravity,
  reactions and Compton redistribution. Leave `amr.levels=0` for uniform
  evolution. Both patch and octree layouts support subcycled or synchronous
  gas steps. Each accepted coarse step gets one composite radiation solve.
* The driver initially samples the profile on refined leaves. Later it
  tags relative face jumps in density, gas total energy and each radiation band,
  including off-site and coarse/fine faces. Half the threshold retains
  existing refinement. Owners exchange boundary values and sparse tile
  marks. Mesh changes project gas and radiation together before output.
  A zero regrid interval freezes the initial mesh. The regrid cadence
  uses the absolute accepted step, including after restart.
* A fresh run writes `fld_euler.0.h5`. Later snapshots use
  `fld_euler.N.h5` at `output.interval` and completion. When a checkpoint
  is due, the same data are written once as `fld_euler.N.chk.h5`.
  A positive `checkpoint.interval` also checkpoints the final step.
  `output.enabled=false` suppresses all writes.
* Either HDF5 file can restart the run at a common endpoint. Repeat the
  width, AMR controls and opacities and set a later absolute final time.
  New checkpoints also check the Fu–Shu threshold, both dual-energy
  switches, refinement threshold, regrid interval, layout and block size.
  Repeat these settings manually for older files without the attributes.
  You may change subcycling at a synchronized restart.
  Restoring skips initialization and retagging. The file stores layout
  and all gas modes in patch order. Gray files keep the version 1
  `gas_gray` rows. Version 2 `gas_groups` rows end with one energy per
  band. The `frequency_groups` dataset stores triples of upper edge
  ($h\nu/k_B$, ending at infinity), absorption and scattering. Repeat
  the same spectrum on restart. Mismatches are rejected.
  The owner count may change. A single cube can be split along x to
  share a serial checkpoint across multiple localities.

The model uses the leading, optically thick, nonrelativistic pressure and
enthalpy terms of [Zhang et al. (2011), equations 13–22](https://arxiv.org/pdf/1105.2466).
For radiation energy density $E$, gas velocity $v$, and $P=E/3$,
the additional gas force is $-\nabla P$. Its mechanical work is added to
gas total energy and removed from radiation. Radiation also transports
$(E+P)v$ and diffuses with the existing flux limiter. This is a
first-order split approximation in time. It omits the velocity correction
to thermal exchange and the anisotropic thin-limit force. Use it for thick
gas with small $v/c$ and negligible frame corrections to the source.
[Krumholz et al. (2007), sections 2–3](https://arxiv.org/abs/astro-ph/0611003)
discuss the ordering and where neglected terms can become important.

* Supply constant absorption and scattering `per unit length`, a positive
  molecular weight, the gas initializer and radiation cell averages.
  Use the same AMR ratio, level cap, units and options on every HPX site.
  Radiation follows the gas partition, including owners with no cells.
* Call `advance` once per requested interval and use the returned time
  increment. The gas can subcycle internally. One face update and one
  composite solve cover the accepted gas interval at synchronization.
  The radiation sound speed bounds the proposed step in addition to
  the gas CFL. The optional fixed-material mode holds the gas mechanically
  still, retaining diffusion and the thermal exchange.
* An external stepper can instead advance `candidateGas` once and pass
  its accepted start and duration to `couple`. It owns the gas trial,
  its step bound and its rollback. Never advance the same interval twice.
  The standalone advance saves the owned gas coefficients for rollback.
  A failed interval leaves radiation and its clock at the last acceptance.
* Call `regrid` at synchronization. The gas projection and band remap
  share donor rows. Each unique remote donor contributes its DG modes
  and one double per band to each destination owner. Radiation uses
  constant injection and volume restriction. The old state remains available
  until the owners agree to publish.
* `save` and `restore` use a separate versioned HDF5 checkpoint with
  the mesh, clock, units, medium, solve settings, gas modes and radiation
  averages. Only the console opens the file. At most 512 cell rows per
  block pass through the console. The restart may change the owner count.

Each coarse/fine subface uses one centered normal velocity, upwind
radiation energy and centered pressure. Subtracting the constant cell
pressure on each face makes a uniform field force-free. Opposite sides use
the same area, each divided by its own cell volume. For momentum increment
$\Delta m$, the work density is
$(v+\Delta m/(2\rho))\cdot\Delta m$. The half-kick term accounts for
the kinetic energy gained from rest. The gas polynomial receives a velocity
boost. Cooling blends toward a cold flow at the final mean velocity while
preserving mean momentum and density. The entropy tracer follows the heat
ratio to the power $1/\gamma$.

After the diffusion solve with total extinction, let $E_*$ be its
result, $h$ the initial gas internal energy density and
$q=c\Delta t\,\chi_a$. The positive backward Euler heat root satisfies
$h'+q a_R T(h')^4/(1+q)=h+q E_* /(1+q)$, with
$T(h')=(\gamma-1)\mu m_u h'/(\rho k_B)$. Reconstruct radiation from
$(E_*+q a_R T(h')^4)/(1+q)$ to avoid subtracting nearly equal large
reservoirs. No mechanical or thermal source is applied to the stationary
comparison when fixed material has zero absorption.

For multiple groups the kick uses $P=\sum_g E_g/3$. Each band transports
its own enthalpy and pays its share of the work using the same midpoint
gas velocity. An HPX face exchange sends three velocity components and
the band energies once per boundary cell. Each group uses its own total
extinction on the common composite mesh.

The frequency term follows the isotropic limit of
[Zhang et al. (2013), equation 43](https://ccse.lbl.gov/Publications/wqzhang/castro3.pdf#page=6).
Expansion shifts radiation to lower frequencies and compression to higher
ones. We use a first-order implicit upwind sweep with drift
$-\nabla\cdot v/3$ in log frequency. Each internal edge transfers the
same energy out of one group and into its neighbor. For the edge flux
we assume constant spectral density within each finite band and an
integrable $E_\nu\propto\nu^{-2}$ tail in the open last band. These are
closure assumptions for this solver. There is no boundary flux at zero
or infinity.

All bands exchange heat with one gas reservoir. With $B_g(T)$ the Planck
energy integrated over the fixed band and $w_g=q_g/(1+q_g)$, solve
$h'+\sum_g w_g B_g(T(h'))=h+\sum_g w_g E_{*,g}$ by bracketed Newton
iteration. A scattering-only band contributes no thermal term.

### CUDA for moving gas

Configure with `-DOCTOII_CUDA=ON`. For a single GPU, set `OCTOII_CUDA=1`
before the first example above. For multiple HPX localities, set it on
every rank and assign a distinct GPU to each process with your launcher.
Keep `--amr.distributed=true`. A forced CUDA request fails if any owner
lacks a usable device. The default is CPU. In a CUDA build, `auto` selects
FLD on the GPU from 4096 base cells when a GPU is available. All owners
must agree on the FLD backend. Gas advances use the existing AMR hydro
backend selection.

The device computes radiation advection, pressure recoil, midpoint work
and frequency shifts on the composite face graph. The same CUDA FLD
hierarchy solves diffusion for each band. The material kernel uses the
local gas density to solve for a single final temperature. HPX exchanges
velocity and all band energies together for the moving face update.
The host applies the accepted increments to the gas modes, manages the
mesh and writes checkpoints. Device scratch is rebuilt on a regrid or
restart. A checkpoint can move between CPU and GPU and between different
numbers of HPX localities. Keep the physical inputs and limiter unchanged.

The driver reports `transport=cuda` and a `fld_euler_cuda` row for each
active locality. Device indices are local to the process. Two ranks with
separate visibility masks can both report device zero.

### Moving gas checks

For the executable tests, build `octoII` and `compare_fld_euler`.
`Problems.FldEulerCuda` compares gray and three-band CUDA checkpoints
against CPU fields on both a uniform tube and an evolving octree.
Set `OCTOII_FLD_EULER_CUDA_LAUNCHER` to a two-locality launcher prefix
that assigns a separate GPU per process to enable
`AmrDistributed.FldEulerCuda`. The test includes restarts across owner
counts and device backends.
`Problems.FldEuler` checks the full driver and an interior restart.
`AmrDistributed.FldEulerCli` also compares one and two HPX localities,
including restarts in both directions, when `OCTOII_AMR_LAUNCHER` is set.

Build `check_fld_euler` as well to run the complete CTest filter
`FldEuler`. The library test compares stationary diffusion, a moving
thick pulse, a pressure tube and both signs of thermal exchange. It checks
a failed interval, a vetoed remap, gas subcycling, restart and continuation.
Multigroup checks include independent Planck quadrature, compression,
expansion and conservative transfers.
With `OCTOII_AMR_LAUNCHER` set, two HPX sites run the same checks and
write a checkpoint that a one-site test reads and independently evolves.
