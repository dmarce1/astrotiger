# GR radiation with HPX and CUDA

Use `octoII --run.problem=grrad` with any of the [31 modes](GRRAD.md).
The standalone `grrad` program is the serial reference.

| Selection | Execution |
| --- | --- |
| Default, `OCTOII_CUDA=0` or `auto` | CPU |
| Build with `-DOCTOII_CUDA=ON` and set `OCTOII_CUDA=1` | Require CUDA on each participating locality |
| `--amr.distributed=true` | Use all HPX localities, at least two, with the selected backend |
| `--output.enabled=true` | Write one ordered `grrad.csv` from the console locality |

For example, with HPX's MPI parcelport enabled, run on two localities using
the external launcher configured for your installation.

```sh
export OCTOII_CUDA=1
mpiexec -n 2 ./build/octoII --hpx:localities=2 --hpx:threads=1 \
    --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
    --run.problem=grrad --run.mode=groups_m3 --grid.cellsPerAxis=32 \
    --run.finalTime=0.05 --output.enabled=true
```

Choose the visible device for each process at launch. Multiple processes
can share one device. No GPU peer access is required. The application uses
only HPX for inter-locality communication. No process launcher or native
communicator appears in the solver. This division of work follows the
HPX and CUDA model used by [Diehl et al.](https://arxiv.org/abs/2107.10987).

## Layout and communication

The [execution API](../include/grrad_parallel.hpp) links through
`grrad_execution`. Either call `grrad::runParallel` once from the console
or run one matching sequence of `grrad::Parallel` operations per locality.
All sites must agree on mesh shape, orders, bands, solver controls and
timestep. The named HPX channels support one collective solve at a time.
Use disjoint input and output buffers. If a site fails a checked stage,
all participating sites must discard the trial state.

The uniform periodic grid is split into contiguous x slabs with at least
one cell per site. Lower ranks own any extra columns. The first local
column is `offset()` in global coordinates. Both cells and nodes use x
fastest. Each node stores all bands, each band all angular fields. Geometry
and prescribed media can be supplied once per locality when uniform.
The switch in the AMR options selects distribution. The GR radiation driver
has no mesh refinement, load balancing or distributed checkpoint format.

* Finite volume and nodal DG send endpoint states and normal fluxes over
  HPX channels. Two neighbors that are the same site share one message.
  The collective speed bound includes metric waves for dynamical gravity.
* Static diffusion uses preconditioned conjugate gradients. Setup exchanges
  coefficient traces. Each iteration exchanges only boundary search values
  and uses two reductions for norms and dot products, including error flags.
  This uses the local matrix and remote vector partition described in
  [Ginkgo's distributed solver guide](https://gko-project.org/user-guide/concepts/distributed/solvers-and-preconditioners.html).
  With `closedX=true` and `limited=false` a one-dimensional grid has closed ends.
* Packet migration sends six doubles per migrating photon via HPX, retaining
  the unwrapped position and weighted covariant momentum. In the single-ray
  trace every site gets the endpoint x in the existing success vote. They
  use the same periodic owner calculation as migration and skip its vote
  and all-to-all when the photon stays on its site. The homogeneous
  hybrid layer instead keeps histories local and rotates the single emitter.
  Replay requires the same number of sites because each has its own stream.
  Output and diagnostic totals use reductions. The pulse driver gathers
  final profile rows only when requested.

### Face channel lifetime

HPX 2 [keeps a channel for each sender and tag](https://github.com/TheHPXProject/hpx/blob/c8a2b59c1100ac975222927b2a85192f406e1ba2/libs/full/collectives/include/hpx/collectives/detail/channel_communicator.hpp#L48-L105).
Each locality alternates two tags on the shared face communicator. One site
uses no channels. Two sites exchange both faces in one message and retain
two entries per site. With three or more sites the senders distinguish the
directions, giving at most four entries per site.

Each exchange waits for all its sends and consumes both incoming traces.
Sending to a neighbor in round i+2 requires having received its round i+1
message. To send that message the neighbor had to consume round i from us.
This proves that the slot is empty even if a neighbor is delayed, including
back-to-back calls without a vote. Remote send completion alone would
not prove consumption. The slot belongs to the communicator, so creating
another driver or changing the trace length cannot restart the sequence.

The solvers also have the following existing drain points.

* The CPU and CUDA transport stages finish the exchange before the stencil
  vote. Coupled gas and optional metric exchanges finish before their
  respective gas and recovery votes.
* Diffusion finishes setup faces before the workspace vote. Each search
  exchanges its traces before the matrix-product vote, even when a CUDA
  search fails and supplies a placeholder. The final profile consumes
  both endpoint values before its output vote.
* A failed preparation vote skips the exchange everywhere. A failure after
  exchange discards trial results everywhere. The next collective attempt
  therefore uses the same slot on every site. This covers checked solver
  failures. Loss of a locality or a failed HPX transport is outside this
  retry protocol.

### Channel measurements

Against `9d1e138f` on Sagan, a one-worker-per-locality CPU probe ran 10,000
consecutive exchanges with a rotating delayed neighbor and distinct left
and right values. Each rank sent two doubles per round. At 10, 100, 1,000
and 10,000 rounds a private instrumented build counted actual HPX map
insertions under the sender lock and measured the change in jemalloc
thread allocated minus deallocated bytes across each insertion. Each new
key cost 496 bytes. The new counts were constant at all four observations.

| Sites | Entries per site at 10,000, before → after | Insertion bytes per site, before → after | Messages and payload sent per site |
| --- | ---: | ---: | ---: |
| 2 | 10,000 → 2 | 4,960,000 → 992 | 10,000 messages, 160,000 bytes |
| 3 | 20,000 → 4 | 9,920,000 → 1,984 | 20,000 messages, 160,000 bytes |

Insertion bytes exclude payloads and other runtime storage. Process-wide
jemalloc allocated bytes at 10,000 rounds ranged from 10.05 to 10.21 MB
across the two bounded runs. Traffic counts describe logical HPX sends
and exclude protocol overhead.

The 128-cell photon case to time 2 took 1,024 steps. At two sites it
performed 3 migrations and at three sites 5, down from 1,024 in both
cases. Each skipped migration saved one vote and one all-to-all. All
1,025 profile rows matched the original byte for byte. One two-site
Callgrind sample of the console process around the profile run counted
191.2 million instructions before and 74.2 million after, including
runtime activity and excluding the peer.

The face packet shares its vector across HPX's local copy out of the
channel. Serialization still writes just the vector. Once the receive
completes, the sole consumer moves the vector out. The two-site path
keeps one combined message. The larger ring still joins the two halves.

The shared packet removed 160,000 cumulative allocation bytes per site
at the receive copy in the 10,000-round probe. To include ownership costs
we also measured all allocations on the console worker during warm
exchanges. The table gives bytes allocated per exchange, rounded to
the nearest byte, with the bounded tags in both variants.

| Doubles per face | Exchanges | Two sites, vector → shared | Three sites, vector → shared |
| ---: | ---: | ---: | ---: |
| 1 | 256 | 6,756 → 6,755 | 14,255 → 14,271 |
| 4,096 | 64 | 138,036 → 72,516 | 243,994 → 178,490 |
| 65,536 | 16 | 2,104,218 → 1,055,599 | 3,684,628 → 2,636,014 |

These jemalloc worker counters include HPX and measure cumulative
allocation. The smallest three-site case cost 16 extra bytes per
exchange. At the larger widths the savings approached the size of the
two incoming faces. In a separate two-site Callgrind sample, console
instructions in those three batches changed from 24.0 to 23.3 million,
17.0 to 12.6 million and 27.7 to 25.7 million, respectively.

### Two-locality timing

On Sagan the two HPX localities had one worker each, pinned to CPUs 8
and 3 with both siblings reserved. After a warm-up, ten matched triples
alternated the execution order of the original, bounded and shared-buffer
variants. Each face measurement used the slower site's second pass.
The photon measurement averaged two warm runs without profile output.
Ratios are geometric means of paired times with 95% Student t intervals
on log ratios. A ratio below one favors the change.

| Work per pass | Bounded / original | Shared / bounded |
| --- | ---: | ---: |
| 1 double per face × 1,024 exchanges | 0.985 [0.938, 1.033] | 0.779 [0.712, 0.853] |
| 4,096 doubles × 256 | 0.999 [0.942, 1.059] | 0.782 [0.713, 0.857] |
| 65,536 doubles × 48 | 0.985 [0.900, 1.077] | 0.848 [0.770, 0.934] |
| 1,024 photon steps | 0.328 [0.321, 0.334] | 1.018 [0.979, 1.059] |
| Entire probe including launch | 0.855 [0.846, 0.865] | 0.959 [0.922, 0.997] |

The bounded variant includes the single-photon shortcut. Median photon
time fell from 46.28 to 15.25 ms. Tag reuse alone had no resolved effect
on face time. The shared buffer improved all three face intervals.
These are single-host results. Three-site tests covered correctness
and allocation behavior.

The comparison used GCC 15, `-O2 -DNDEBUG -fno-fast-math -ffp-contract=off`,
HPX 2.0.0 with jemalloc and the MPI parcelport, and APEX disabled at
runtime. The installed async headers include local fixes. The channel
server and queue headers matched HPX `c8a2b59c`. Stock async headers with
this APEX build failed to compile in `get_function_address`.

## Accelerator coverage

| Operation | Device work | Host work |
| --- | --- | --- |
| M0–M4, P0–P8, gray and grouped | M2–M4 entropy inversion, angular projection, P_N reconstruction, geometric and material sources, fluxes and stresses | Frame setup, packing and input checks |
| FV and DG | Spatial stencil, volume and face terms, frequency transfer and gas update stencil | Halo packing, wave bounds, primitive recovery, gas flux construction and FO-CCZ4 evolution |
| M1 gas and magnetic exchange | Implicit Newton solve, including primitive recovery | Validate and commit opposite increments |
| [Spectral exchange](GRRAD_SPECTRUM.md) | Frame transforms, angular Compton, free and bound pair reactions and lepton moment updates | Input validation, model constants and batch commit |
| [Diffusion](GRRAD_DIFFUSION.md) | Moving closure and resident Krylov vectors, matrix products, preconditioning and block reductions | Static coefficients, final block sums, convergence and timestep control |
| [Packets and MCFLD](GRRAD_DIFFUSION.md) | Geodesic stages, scattering and interface transfers | Metric callbacks, random stream, thermal emission, interface logic and deposits |

The host keeps the public physics types. CUDA receives plain arrays. Angular
work is tiled, and CG retains its work vectors for the solve. Other operations
can stage data through host memory between kernels. These paths provide
correctness comparisons without an assumption about speedup.

### CUDA entropy and spectral exchange

The CUDA transport step solves the M2–M4 photon entropy problem on the
device. The band reconstruction in the collision step uses a separate
angular inverse for M1–M4. It fits the photon law on both the lab and the
aberrated comoving sphere. The annihilation emissivity uses the comoving
half of this rule. The exact beam limit uses matching ordinates, since a
finite dual vector cannot represent a delta measure.

With full angular Comptonization, `exchangeSpectrum` and `spectrumRate`
keep the transformed radiation, material and abundance iterates on the
device for these models.

- Compton scattering, absorption and emission without pairs
- Thermal two-photon creation and annihilation
- Kinetic two-photon reactions on the supplied Lorentz-factor grid
- Spin-resolved positronium capture, cascades, decay and photoionization
  through the configured levels, including the relativistic model
- Resolved three-photon emission and isotropic or directional inverse reactions
- Kinetic Compton cooling, lepton angular injection and pitch-angle relaxation

The device computes the Klein–Nishina redistribution in both directions
for each ray pair. It projects the reciprocal rates onto thermal detailed
balance before applying stimulated scattering. Tiled histograms limit the
storage cost. Per-donor and per-moment sums have a fixed order, independent
of scheduling. A positive implicit count solve couples the radiation bands
to the lepton bins. The material update subtracts the radiation change and
tests the gas state for admissibility before accepting the step. Only
iteration status crosses the device boundary inside this solve. Errors
reject the batch before it can overwrite caller data.

The host supplies quadrature nodes, atomic constants and the normalized
ortho decay marginal. CUDA evaluates the finite-momentum projection,
collision integrals and transitions. Each donor deposits emission onto
the union of Doppler-shifted photon grids before projection onto lab
bands. Only counts enter the dense solve. The implicit angular update uses
the same donor rates, with isotropic injection from the rest bin. For
transported shells the gas recovery subtracts their lab four-momentum
and restores the updated contribution after convergence. The device never
retries a failed solve on the CPU.

[Periodic shell streaming](../include/grrad_cuda_lepton_stream.hpp) is a
separate Cartesian finite-volume step. Call
`grrad::gpu::streamLeptons<dimensions, rank>` once per free speed shell
with its own Courant number. The M1 step uses the analytic Levermore
pressure. M2–M4 use the CUDA angular inverse, retaining only the missing
highest-order flux components per donor. This interface handles one local
periodic grid. It does not exchange halos or advance the separate
multigroup DG integrator.

The implementation follows the discrete CPU operators. Related work
includes the conditioning analysis of [Alldredge et al.](https://arxiv.org/abs/1306.2881),
the thermal reciprocity relation of [Sarkar, Chluba and Lee, Eqs. 3–5](https://pure.manchester.ac.uk/ws/portalfiles/portal/157820433/stz2794.pdf#page=3)
and the kinetic pair equations of [Vurm and Poutanen](https://arxiv.org/abs/0807.2540).
[Prakapenia et al.](https://arxiv.org/abs/2010.14348) describe conservative
three-body collision integrals. The discrete operators here retain the
CPU model's low-energy cutoff, quadrature and open-tail treatment.

## Checking a build

With testing enabled, configure `OCTOII_AMR_LAUNCHER` to a two-process
launcher to register the distributed cases. Use the same processor binding
as the other HPX tests. CUDA cases require a visible device and skip when
none is available.

```sh
cmake --build build --target grrad grrad_tests grrad_parallel_tests
# In CUDA builds also build the device comparisons.
cmake --build build --target grrad_cuda_tests
ctest --test-dir build -R '^GrRad' --output-on-failure
```

The [parallel checks](../tests/grrad_parallel.cpp) exercise uneven slabs,
finite-volume gas and gravity, DG pressure and CFL, periodic and closed
diffusion, failure votes and [local collisions](../tests/grrad_parallel_spectrum.cpp).
Every profile is compared with a reference and repeated byte for byte.
Distributed MCFLD uses a CPU reference with the same site count. The
deterministic examples use the serial driver. The CUDA unit tests also
compare packet events and random state, angular quadratures, GRMHD exchange
and spectral rates against the host operators. The spectral tests cover
nonzero implicit steps, explicit rates, moving materials, conservation,
reaction thresholds and failed batches. The separate `Problems.GrRadOutput`
check verifies that a failed driver leaves the last complete profile intact.
