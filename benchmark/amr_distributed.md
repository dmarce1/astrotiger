# Distributed AMR with HPX

`--amr.distributed=true` uses two or more HPX localities. Select an existing
[patch problem](../README.md#patch-execution-and-physics) with positive
`--amr.levels` or `--amr.layout=octree`. Each solver retains its physics,
boundary conditions and integrator restrictions. Both synchronized steps
and 2:1 temporal subcycling are available.

| Physics | Work on remote localities | Work retained on locality zero |
| --- | --- | --- |
| 2D and 3D Euler, RK or ADER | Patch initialization, advances, tagging and remap, including rotating and expanding 3D grids | Layout decisions, ordered diagnostics and streamed I/O |
| SRHD with HLL or HLLC, Helmholtz EOS | Same as Euler with RK | Same as Euler |
| [Self-gravity](amr_gravity.md) | Gas patches and binding work on their owners, mass deposition, Poisson solve and force sampling on slabs | Layout decisions, force and torque correction, ordered diagnostics and streamed I/O |
| [Gas and dark matter](amr_gravity.md#gas-and-particle-batches) | Same as self-gravity, plus particle kicks, drift and migration on owned leaves | Layout decisions, joint force and torque correction, diagnostics and streamed I/O |
| [Radiation](amr_radiation.md) | Finite-volume moments on slab or cube patches | Regridding, diagnostics and leaf profiles |
| [MHD](amr_mhd_distributed.md) | RK or ADER interior terms for CT or GLM | Boundary predictors, shared faces, CT synchronization, limiting and I/O |

With an MPI-enabled HPX build, an example two-locality run is

```sh
mpiexec -n 2 ./build/octoII --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
  --run.problem=sod --grid.cellsPerAxis=64 --amr.levels=2 \
  --hydro.integrator=ader --amr.subcycle=true --amr.batchCycles=2 \
  --run.finalTime=0.005 --output.enabled=false
```

`--amr.parallel` controls patch tasks **within** each locality. Give each
locality enough CPUs for its HPX worker threads when combining the two
levels of parallelism. The [checkpoint comparison](check_hpx_patches.py)
checks all numeric checkpoint attributes and datasets against serial patch
execution. It compares radiation leaf profiles byte for byte, checks solver
diagnostics and work, and verifies nonzero remote work. Planar beams can
need zero halo traffic. A separate four-patch slab test checks exact halo
bytes and buffer counts. Add `--restart` for checkpoint continuations and
`--skip-helmholtz` if that optional EOS is disabled. Set the CMake cache
variable `OCTOII_AMR_LAUNCHER` to the two-locality launcher string to
enable the standard comparison in CTest.

```sh
(cd build && h5c++ -std=c++17 -O2 ../benchmark/compare_patch_fields.cpp -o compare_patch_fields)
python3 benchmark/check_hpx_patches.py ./build/octoII \
  --launcher 'mpiexec -n 2' --localities 2 --distributed-threads 1
```

## Ownership and synchronization

The [gas driver](../src/amr_gas.cpp) keeps each patch's gas and species
fields on its owner between intervals. Locality zero stores the layout,
its own patches and the boundary data needed for them. Like
[AMReX MultiFab](https://amrex-codes.github.io/amrex/tutorials_html/Base.html),
this separates the description of all boxes from the data on local boxes.
Radiation and MHD have separate drivers.

For hydro and radiation the [partitioner](../include/amr_partition.hpp)
maps patch centers to a common finest grid and computes Morton keys. It
cuts Morton ranges by cumulative work, following the locality principle
of [AMReX space-filling-curve load balancing](https://amrex-codes.github.io/amrex/docs_html/LoadBalancing.html).
Weights are patch cell counts, multiplied by $r^\ell$ for refinement ratio $r$ at level $\ell$
when subcycling. A patch cannot be split between ranks. A single large
patch can dominate a rank, and extra ranks remain idle if there are fewer
patches than localities.

For **subcycled 3D** work, the default `--amr.partition=level` maps
centers to the full range of the Morton coordinates, then cuts each
occupied level independently. This balances fine-only steps as well as
the steps that advance every level. With fewer patches than localities
on any occupied level the entire layout uses a single weighted cut.
Use `--amr.partition=domain` for this contiguous cut even with dense
levels, or `--amr.partition=morton` for the original unscaled ordering.
Synchronized runs and lower-dimensional layouts keep the original cut.
See the [HPX-only timing and rank profiles](amr_3d_sync.md) for the
24³ to 48³ comparisons and reproducible examples.

On a fresh start each HPX locality initializes its own gas patches.
At a regrid, owners exchange density and energy means at patch interfaces
and return distinct marked tiles. Locality zero sends a new layout only
if it changed. Owners reconstruct the partition and [transfer only the
required donor cells](../src/amr_gas_remap.ipp) to each peer. For gravity,
the old potential follows the donor, and new owners settle binding work.
Scalar diagnostics use patch order, including the Jeans and slab errors.

The console reads or writes one gas patch at a time, including its
composition. Restart can change the number of localities. Check
`console_owned_gas_cells` against `resident_gas_cells` for the final split.
`console_gas_io_peak` is the largest staged patch in cells. It stays zero
on a fresh run with output disabled. These counts exclude metadata,
halo buffers and temporary regrid data.

The [interval launcher](../include/amr_launch.hpp) remains available to C++
callers that explicitly supply a complete mesh and need the full result
back. Radiation also distributes fields at interval boundaries.

The [exchange plan](../include/amr_distribution.hpp) sorts and deduplicates
remote donor cells by patch and cell index for each peer. Every site derives
the same order from the layout, so stage messages carry only coefficients.
[HPX collectives](../src/amr_collectives.cpp) transpose peer buffers
with `all_to_all` and combine direction-dependent CFL rates and failure
flags with componentwise `all_reduce`. Each operation has its own persistent
communicator and increasing positive generation number across intervals.
[HPX requires matching collective calls](https://docs.hpx.dev/latest/html/libs/full/collectives/docs/index.html)
on every locality, including sites with no active patch. A rejected
hydro stage causes all sites to retry together. The RK exchange for the shared
Riemann problem follows both limiting and the owner’s realizability check.
The earlier RK snapshot stays available for temporal interpolation.

Distributed CPU hydro can overlap this second RK exchange with the
patch derivative, or the ADER predictor exchange with internal faces.
The default is overlap for RK with one HPX worker per locality. Use
`OCTOII_AMR_HYDRO_OVERLAP=1` to force overlap for either scheme or
`0` to wait immediately. See the [3D hydro timings](amr_hydro_overlap.md)
for checkpoint checks, trace counts and the one-locality comparison.

A radiation worker with a single HPX thread starts the halo exchange,
computes its owned patch interiors and waits for incoming states before
updating interfaces. Workers with multiple threads keep the earlier
wait because overlap showed mixed results. The exchange timer excludes
interior work. See the [paired radiation timings](amr_radiation_overlap.md)
for per-worker results, traffic counts and rollback tests.

For moving meshes, the [motion calculation](../include/amr_motion.hpp) uses
the original donor index and box for face velocities. A local index map
keeps the coordinates out of halo messages. Physical-clock rotation uses
the same stage rates on owned and ghost cells. The coarse provisional
flux uses the coarse rate at the fine face coordinates.

## Distributed CPU paths

Only a locality's current HPX pool can execute a patch phase. The
[patch scheduler](../src/amr_parallel.cpp) therefore reads the pool's
OS-thread count locally, including in the face solver. In distributed HPX,
the [runtime worker count](https://github.com/TheHPXProject/hpx/blob/2aa123f05abf77956eaf88fadbe004070b16373e/libs/full/runtime_distributed/src/runtime_distributed.cpp#L1570-L1575)
queries AGAS for the total across localities. Calling that function from
every phase adds remote requests and sizes the local task queue for the
whole job.

The driver uses HPX for every inter-locality transfer and reduction.
The optional MPI parcelport is internal to HPX. The [source check](../tests/check_hpx_only.cmake)
guards application, benchmark and test code against direct transport
dependencies. For hydro and radiation each owner packs only the active
coefficients from its sorted halo plan. HPX transposes the buffers and
the receiving site checks the number of values it consumed. Empty
localities participate in the same sequence. Self data stay local.
Numerical stage failures continue to use the coordinated retry protocol.

## Separating the costs

Set `OCTOII_AMR_PROFILE=1` for per-interval timing records on standard
error. [The profiler](../include/amr_profile.hpp) uses a steady clock on
the one driver task per locality. It records elapsed time, including
suspensions while waiting for peers. HPX can move this task between OS
threads. The rank times overlap and must not be added together.

- `amr_worker` reports the time from worker setup to completion, the setup
  and evolution intervals, and the calls and time spent exchanging buffers
  and reducing maxima. Evolution includes the initial failure agreement.
  Subtracting both collective times from evolution leaves packing of
  traces, physics, task scheduling and waits outside the explicit collectives.
- `amr_dispatch` reports the complete interval on locality zero, including
  layout partitioning, input packing, action execution and output unpacking.
  The execution time includes the console worker.

The timing harness turns the profiler off unless given `--profile` or
`--sync-trace`. The latter sets `OCTOII_AMR_PROFILE=sync` to log the
local patch and cell counts per level (`amr_level`) and entry and return
times for each maximum (`amr_maximum`). Pair the ranks with
[reduce_amr_sync.py](reduce_amr_sync.py) only when all processes share
one monotonic clock.

Use `--large` for the larger cases, `--volume` for 3D Sedov or select one
with `--case`. Add `--baseline PATH` to run both binaries in both configurations with the
same options. The harness rotates the order and requires matching work
and printed diagnostics before writing a sample.

The [earlier MrCharlie profile](amr_distributed_profile.md) archives
measurements of a retired transport.

## Traffic and tuning

The [driver](../src/hydro_run.cpp) ends an interval at the next scheduled
regrid, output, checkpoint or final time. `--amr.batchCycles=N` can impose
an earlier return after $N$ complete synchronization cycles. Zero, the
default, adds no cap. Compare 1, 2 and 0 on the same case and rank layout
to measure the cost of shorter batches. Frequent checkpoints
or regridding can already impose the shortest interval. MHD always returns
results at each stage, independently of this setting.

The reported counters sum logical payloads for evolution intervals and
gravity refreshes. They exclude startup, diagnostics, tagging, I/O and
remaps outside those intervals.

| Counter | Definition |
| --- | --- |
| `halo_buffers` | Nonempty directed buffers for stages, retries and Euler moment corrections. |
| `halo_bytes` | Total number of doubles in those buffers times `sizeof(double)`. |
| `transfer_buffers` | One request and one reply per remote site per hydro or radiation interval. MHD counts active stage batches and replies. |
| `transfer_bytes` | Hydro controls and diagnostics, plus layout descriptors on a gravity remap. Other solvers can also transfer fields or residuals. |
| `gravity_bytes`, `gravity_buffers` | Poisson transfers, patch and slab exchanges for deposition, force sampling, work, moments and regrids, plus particle migrations. |
| `poisson_bytes`, `poisson_buffers` | Subset for smoothing and restriction halos, level changes and ordered means and norms. |
| `poisson_cells`, `remote_poisson_cells` | Finest-grid cells per nonzero distributed solve, summed over all localities and over remote localities respectively. |
| `poisson_cycles` | Completed V-cycles summed over solves, counted once per cycle. |
| `remote_particle_steps` | Particle drifts on remote owners after accepted coarse steps. |
| `particle_migrations` | Particle moves between localities during accepted drifts. |
| `remote_cells` | MHD interior cells evaluated by remote workers across stages. |

Gas-only intervals send scalar controls and return the time, cycle count
and six work or traffic counters per remote site. Reacting owners also
return the source heat. Gravity replies with outgoing traffic carry four
extra counters. A layout change sends $(1+2D)P$ unsigned 16-bit topology
entries per remote owner for $P$ patches in $D$ dimensions. Mixed runs
also exchange [particle records](amr_gravity.md#gas-and-particle-batches)
between owners. Radiation requests still include the layout and the
fields to advance.

The accounting excludes local copies, maximum reductions, empty halo slots, HPX
serialization metadata, routing and transport overhead. An HPX collective
may relay data through its root. Physical bytes and network message counts
therefore require transport measurements.

Workers use the CPU and a fixed set of connected localities. One host can
test HPX serialization and process ownership. Inter-node scaling requires
separate measurements.

## Physics validation on MrCharlie

The historical measurements below predate persistent gas patch ownership.

See the [matched physics results](amr_distributed_physics.md) for the
checkpoint and restart tests, example timings and communication costs.

## Reproducing a comparison

Use [bench_distributed.py](bench_distributed.py) to compare the same total
worker count on one and two localities, with optional serial patch loops.
Bind each rank to its share of the same CPU set. The script rotates the
order of the configurations and checks every run against the first run's
work and diagnostics. `problem_seconds` spans `problems::run`, including
initialization, adaptation, transport, communication and diagnostics.
`process_seconds` also includes MPI and HPX startup and shutdown. Output
and checkpoint writes are disabled.

```sh
python3 benchmark/bench_distributed.py ./build/octoII --threads 4 --serial \
  --launcher 'mpiexec -n 2 --map-by slot:PE=2' --repeats 3 > timings.csv
```

## Earlier Euler measurements on MrCharlie

[Raw counts](amr_distributed.csv) and the [checkpoint matrix](hpx_checkpoints.csv)
come from commit `abb818d746d283be48f3d2a01404f2c6216a151d` with GCC 13.3,
Release, HPX MPI and Open MPI 4.1.6. Each locality ran in its own process
on the same host. The measurements exercise serialization, work ownership
and exchange. They do not measure inter-node bandwidth or scaling.

The payload comparison uses two ranks with two workers each on cores
18–19 and 20–21. The 32² octree Sod case used 160 blocks, one refinement,
seven coarse cycles, 14 fine ticks and 32,256 cell updates. Regridding
was checked after every third cycle. Both runs finished at 0.013 with
mass 0.5625 and energy 0.825 to the printed precision of the RK run.

| Integrator | Gather policy | Halo bytes | Halo buffers | Transfer bytes | Transfer buffers |
| --- | --- | ---: | ---: | ---: | ---: |
| RK | Every cycle | 4,999,680 | 196 | 4,328,226 | 14 |
| RK | At events | 4,999,680 | 196 | 1,854,954 | 6 |
| ADER | Every cycle | 1,720,320 | 56 | 4,328,226 | 14 |
| ADER | At events | 1,720,320 | 56 | 1,854,954 | 6 |

Waiting for regrid and final events removed four gather/redistribution
round trips. Logical transfers fell by 57% in both bytes and buffers.
Including halos, total payload fell by 26.5% for RK and 40.9% for ADER.
This reduction depends on the output, checkpoint and regrid intervals.

```sh
for method in rk ader
do
    for batch in 1 0
    do
        mpiexec -n 2 --map-by slot:PE=2 ./build/octoII \
          --hpx:localities=2 --hpx:threads=2 --hpx:use-process-mask \
          --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
          --amr.parallel=true --run.problem=sod --grid.cellsPerAxis=32 \
          --amr.levels=1 --amr.layout=octree --amr.subcycle=true \
          --run.finalTime=0.013 --output.enabled=false --amr.regridInterval=3 \
          --amr.batchCycles="$batch" --hydro.integrator="$method"
    done
done
```

The same binary passed all 211 focused CTests. With output enabled, all
35 four-worker cases, ten two-locality cases and four three-locality cases
matched the serial checkpoint data and attributes bit for bit. The three-rank
checks used two workers per rank, a gather after every cycle and two tests
each in 2D and 3D. The two-rank matrix used automatic event batching. The
seven-cycle RK and ADER cases checked the state at cycles four and seven,
so the matrix records 55 checkpoints across the 49 cases.
