# Distributed Euler patches with HPX

`--amr.distributed=true` places whole patches on HPX localities. It requires
at least two localities and a stationary, periodic, ideal-gas Euler mesh.
The driver supports 2D Sod, Sedov, blast, Kelvin–Helmholtz and Gresho, plus
3D Sod and Sedov. Both patch and octree layouts support RK and ADER, with
synchronized timesteps or 2:1 temporal subcycling. In 2D select positive
`--amr.levels` or the octree layout to enter the patch solver.

With an MPI-enabled HPX build, an example two-locality run is

```sh
mpiexec -n 2 ./build/astrotiger --hpx:localities=2 --hpx:threads=1 \
  --hpx:ini=hpx.parcel.mpi.enable=1 --amr.distributed=true \
  --run.problem=sod --grid.cellsPerAxis=64 --amr.levels=2 \
  --hydro.integrator=ader --amr.subcycle=true --amr.batchCycles=2 \
  --run.finalTime=0.005 --output.enabled=false
```

`--amr.parallel` controls patch tasks **within** each locality. Give each
MPI rank enough CPUs for its HPX worker threads when combining the two
levels of parallelism. The [checkpoint comparison](check_hpx_patches.py)
runs the 2D and 3D Euler cases with both integrators and both stepping
modes against single-locality serial patch execution. It checks all scalar
attributes and datasets and requires nonzero halo and patch traffic. Two
additional runs span multiple cycles, regrids and gathers. Set the CMake
cache variable `ASTROTIGER_AMR_LAUNCHER` to the launcher string to enable the
same comparisons in CTest.

```sh
(cd build && h5c++ -std=c++17 -O2 ../benchmark/compare_patch_fields.cpp -o compare_patch_fields)
python3 benchmark/check_hpx_patches.py ./build/astrotiger \
  --launcher 'mpiexec -n 2' --localities 2 --distributed-threads 1
```

## Ownership and synchronization

Locality zero holds the complete synchronized mesh for adaptation, output
and restart. At the start of each interval the [launcher](../src/amr_launch.cpp)
sorts patch centers in Morton order on the finest coordinate system. It
cuts contiguous ranges by cumulative work, following the locality principle
of [AMReX space-filling-curve load balancing](https://amrex-codes.github.io/amrex/docs_html/LoadBalancing.html).
Weights are patch cell counts, multiplied by $2^\ell$ for level $\ell$
when subcycling. A patch cannot be split between ranks. A single large
patch can dominate a rank, and extra ranks remain idle if there are fewer
patches than localities.

One [HPX action](https://docs.hpx.dev/latest/html/libs/full/actions_base/api/macros.html)
per remote locality carries the layout, ownership map, run controls and
that locality's modal coefficients. Each worker allocates full solution
storage for its own patches and compact boundary data for remote patches.
Following the buffer lifetime used by [AMReX communication routines](https://amrex-codes.github.io/amrex/doxygen/AMReX__FabArrayCommI_8H_source.html),
workers release incoming storage after unpacking. At the end of the interval
they detach the completed patch arrays and release solver scratch and
ghosts before packing one reply. The console checks that all replies agree
on time, cycle count and work, and verifies all payload lengths before
updating its synchronized mesh.

The [exchange plan](../include/amr_distribution.hpp) sorts and deduplicates
remote donor cells by patch and cell index for each peer. Every site derives
the same order from the layout, so stage messages carry only coefficients.
The [HPX collectives](../src/amr_collectives.cpp) transpose peer buffers
with `all_to_all` and combine direction-dependent CFL rates and failure
flags with componentwise `all_reduce`. Each operation has its own persistent
communicator and increasing positive generation number across intervals.
[HPX requires matching collective calls](https://docs.hpx.dev/latest/html/libs/full/collectives/docs/index.html)
on every locality, including sites with no active patch. A rejected solver
stage causes all sites to retry together.

## Traffic and tuning

The [driver](../src/hydro_run.cpp) ends an interval at the next scheduled
regrid, output, checkpoint or final time. `--amr.batchCycles=N` can impose
an earlier gather after $N$ complete synchronization cycles. Zero, the
default, adds no cap. Compare 1, 2 and 0 on the same case and rank layout
to measure the cost of more frequent redistribution. Frequent checkpoints
or regridding can already impose the shortest interval.

The reported counters sum logical payloads over the full run.

| Counter | Definition |
| --- | --- |
| `halo_buffers` | Nonempty directed peer buffers sent during stage exchanges, including retries. |
| `halo_bytes` | Total number of doubles in those buffers times `sizeof(double)`. |
| `transfer_buffers` | One request and one reply per remote site per interval, including idle sites. |
| `transfer_bytes` | Owned coefficients in both directions plus topology, run controls and result counters. |

For $P$ patches in $D$ dimensions, each remote request contains
$(2+2D)P$ topology integers, four control integers, two flags and two
times. Each reply adds one time, one cycle count and four `size_t` counters.
A remote site owning $K$ coefficients adds $2K$ doubles for the round trip.
The accounting excludes local copies, reductions, empty halo slots, HPX
serialization metadata, routing and transport overhead. An HPX collective
may relay data through its root. Physical bytes and network message counts
therefore require transport measurements.

The complete console mesh and per-site topology remain memory limits.
Ownership is fixed within an interval. Worker patch phases run on the CPU.
This path excludes rotation, cosmological expansion,
self-gravity, Helmholtz EOS, SRHD, MHD and radiation. It assumes a fixed
set of connected HPX localities throughout the run.

## MrCharlie measurements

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
        mpiexec -n 2 --map-by slot:PE=2 ./build/astrotiger \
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
