# Species correction halos on HPX

AstroTiger's limited DG transport uses a shared face transfer to recover
nonnegative species densities. Each donor sweep needs the upwind fractions.
The final correction uses outgoing budgets at the same interface endpoints.
Neither operation reads a corner or the far half of a fine restriction
volume. A step with an admissible unlimited update can skip both exchanges.

[AMReX FillBoundary](https://amrex-codes.github.io/amrex/doxygen/group__amrex__fabarray__communication.html)
offers a cross stencil that excludes corner cells. The AMReX revision in
Castro ([015c14b, FabArrayBase.cpp](https://github.com/AMReX-Codes/amrex/blob/015c14b65715b277fbc54706ebe7455b196d2254/Src/Base/AMReX_FabArrayBase.cpp#L837-L884))
intersects ghost regions with face slabs. AstroTiger already has the exact
interface endpoints in its exchange plan, including each fine cell touching
a coarse face. Marking this use per peer avoids constructing another halo plan.
A single cell can be a face donor to one peer and a corner donor to another.

A nonnegative patch ID and cell index each use 31 bits. Deduplication unions
the interface and mixed-level flags in the two spare key bits. The interface
flag fits the existing donor padding on x86-64. No indices or flags are sent.
The fraction and budget exchanges retain the original ghost slot numbering
and send all species for each selected cell in the same order. Hydro traces,
mixed predictors, entropy, radiation and potential transfers retain the full
stencil. The trouble, timestep and balance votes and HPX collective sequence
are unchanged, including for idle sites.

## Reproduction

Build a CPU Release configuration with HPX and the existing AMR launcher
configured. Launchers here only place processes. HPX handles all inter-site
communication. Each `pinN` is an absolute path to a launcher wrapper that
pins the process to one assigned CPU before executing its arguments.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_HELMHOLTZ=ON \
  -DASTROTIGER_AMR_LAUNCHER="mpiexec -n 2 --bind-to none $pin2"
cmake --build build --target amr_species_halos astrotiger compare_patch_fields
ctest --test-dir build -R '^AmrDistributed[.](HpxOnly|SpeciesHalos)$' --output-on-failure
python3 benchmark/check_species_hpx.py build/astrotiger \
  --launcher "mpiexec -n 2 --bind-to none $pin2" --localities 2
```

For the paired benchmark, vary `n` and use the corresponding pinning wrapper.
With zero cycles (the default) the executable checks exact values, mixed-use
flags, payload sizes and the number of nonempty buffers against the original
mesh. The small cases include a one-patch mesh, four periodic quadrants, a
refined octant and a full prediction exchange after the narrowed exchange.

```sh
mpiexec -n "$n" --bind-to none "$pinN" build/amr_species_halos \
  --hpx:localities="$n" --hpx:threads=1 --hpx:use-process-mask \
  --hpx:ini=hpx.parcel.mpi.enable=1 --width=32 --species=16 --cycles=24 --repeats=8
```

Each cycle packs and exchanges one fraction field and one budget field.
The probe uses four-cell octree blocks, a central refined cube and the
production subcycled level partition. It excludes the hydrodynamic solve,
species flux calculation, votes and partition setup. It warms both paths and
alternates their order in one process. Each sample uses the slowest locality's
wall time. Byte and nonempty buffer counts sum over senders. These counts
describe logical application data, excluding HPX protocol and transport
overhead. There are always two HPX exchanges per pair on multiple localities.
Use `--mode=full` and `--mode=interfaces` in separate processes for peak
resident memory and process instruction counters.

## MrCharlie checks, 26–27 December 2026

The control was `3039e8587e7d95f772d1c51dfd2570050b96b9b6`. The candidate
source tree was `98a609912bd68818f3d02bf8376046e1a85e475e`, changing only
the stencil, the species call, the focused executable and its registration.
The CPU Release builds used GCC 13, native instructions, HPX and Helmholtz
on the same host. The driver hashes (SHA-256) were
`b0f797d9128a044f6e8d4184cc26997e4361b28dcea3844e2d04779ed204c600` and
`0a8686e216d1bcccffd988d3657ecd03f3063ab57d3dce10e6c9343cc93b25fc`.
The focused executable hash was
`2eabcd143bd3be7ef9e00915eff7e2551a3e49bfc67d946e8757009220a64974`.

The HPX-only check and the focused tests passed on the applicable builds.
The two-site driver passed the 12 cases in `check_species_hpx.py`. Three and
four sites each passed `idle_owner`, `euler2_rk_subcycle`,
`euler2_ader_subcycle`, `euler3_rk_sync` and `euler3_ader_subcycle`, including
the cycle-two restarts and subsequent changes in layout. These comparisons
to the serial CPU use the script's tolerances. The independent full versus
interface comparisons below check the saved fields and attributes bitwise.

The probe's 32³ base grid had 16 species. One donor sweep and one budget
exchange gave these totals across senders.

| Localities | Full bytes | Interface bytes | Reduction | Full buffers | Interface buffers |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1,564,672 | 1,441,792 | 7.85% | 4 | 4 |
| 3 | 3,941,888 | 3,356,416 | 14.85% | 12 | 12 |
| 4 | 3,289,088 | 2,883,584 | 12.33% | 24 | 16 |

For the application runs use `--amr.parallel=true --amr.distributed=true
--amr.layout=octree --amr.levels=1 --amr.blockSize=4 --amr.subcycle=true
--output.enabled=true --output.interval=0` and one HPX thread per site.
Run each row for both `--hydro.integrator=rk` and `--hydro.integrator=ader`.
Sod used `--amr.threshold=0.001 --amr.regridInterval=4 --checkpoint.interval=2`.
Sedov used `--amr.regridInterval=0 --checkpoint.interval=1`.

| Problem | Width | Composition or species | Final time | Localities | Checkpoints compared |
| --- | ---: | --- | ---: | --- | ---: |
| sod | 28 | H,He,H2,HD | 0.014 | 2, 3, 4 | 18 |
| sedov_3d | 16 | 8 | 0.0001 | 2, 3, 4 | 6 |
| sod | 28 | 28 | 0.014 | 4 | 6 |
| sedov_3d | 16 | 16 | 0.0008 | 4 | 12 |

All 42 checkpoint pairs matched, covering 246,830,100 dataset bytes plus
attributes. Using h5py, check matching cycle names, dataset and attribute
keys, shapes, dtypes and bytes for every field including rank-three
`species_modes`. The C++ patch comparator at this revision accepts only
ranks one and two. For the last two rows `check_mixture` also passed for
all 36 individual checkpoints, including finite nonnegative species means,
mass per species and sums against every gas density mode. Expected masses
are 1/16 each in Sedov and 1/28 in the outer quarters and 1/224 in the
middle half for the 28 Sod stripes.

Only the six-step RK Sedov case changed total halo traffic. The reduction
was 802,816 bytes (0.277%) and 32 nonempty buffers (2.81%). Transfers of
the mesh and checkpoint state were unchanged. The same ADER run and the
other cases saw no halo savings. The narrowed payload is only relevant when
the correction runs and a peer has extra donors.

| Six-step 3D Sedov, 4 sites | Full halo bytes | Interface halo bytes | Full buffers | Interface buffers |
| --- | ---: | ---: | ---: | ---: |
| RK | 289,770,240 | 288,967,424 | 1,140 | 1,108 |
| ADER | 101,097,216 | 101,097,216 | 324 | 324 |

## Matched timing and resource counters

The exclusive run on MrCharlie on 27 December 2026 used physical cores
6, 7, 10 and 11 in that order, one thread per locality. The sibling threads
were reserved and left idle. The idle preflight reported 100% idle. During
the timed trials the activity outside these four cores measured 0.147 to
0.220 core equivalents across the host in four-second samples.

Each row used eight alternating full/interface pairs. Wall columns show the
median microseconds per pair of exchanges for each method. Speedup is the
median of the eight paired full/interface time ratios. Values above one
favor interfaces. The number of cycles per trial was 40 for four species,
24 for 32³ with 16 species and 8 for 48³ with 16 species.

| Base grid | Species | Sites | Full μs | Interface μs | Speedup | Faster trials | Full bytes | Interface bytes | Buffers |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32³ | 4 | 2 | 620.81 | 569.46 | 1.082× | 8/8 | 391168 | 360448 | 4 → 4 |
| 32³ | 4 | 3 | 1079.14 | 974.34 | 1.113× | 8/8 | 985472 | 839104 | 12 → 12 |
| 32³ | 4 | 4 | 865.41 | 762.77 | 1.134× | 8/8 | 822272 | 720896 | 24 → 16 |
| 32³ | 16 | 2 | 1423.05 | 1411.89 | 1.011× | 8/8 | 1564672 | 1441792 | 4 → 4 |
| 32³ | 16 | 3 | 2810.04 | 2461.13 | 1.137× | 8/8 | 3941888 | 3356416 | 12 → 12 |
| 32³ | 16 | 4 | 2055.78 | 1886.82 | 1.090× | 8/8 | 3289088 | 2883584 | 24 → 16 |
| 48³ | 16 | 2 | 3156.69 | 3194.08 | 0.992× | 2/8 | 3432448 | 3244032 | 4 → 4 |
| 48³ | 16 | 3 | 7420.78 | 6551.29 | 1.131× | 8/8 | 8596480 | 7647488 | 12 → 12 |
| 48³ | 16 | 4 | 4983.63 | 4584.10 | 1.083× | 8/8 | 7098368 | 6488064 | 24 → 16 |

The interface selection won 66 of 72 comparisons. For 48³ on two sites
the smaller payload coincided with a slight regression. The measured
paired slowdown was 0.85%. The full stencil remains the default and can be
selected at the call site. These timings isolate the exchange. No wall-time
speedup for the complete application or across physical nodes was measured.

A separate four-site 32³ run with 16 species and 120 cycles used fresh
processes, in full, interface, interface, full order. Each rank ran under
`perf stat -e instructions:u`. The totals include HPX startup, checks,
one warmup and shutdown. Full used 6,890,156,267 and 6,916,702,083 user
instructions summed across ranks. Interface used 6,267,306,592 and
6,294,592,989, down 9.02% on average. The maximum per-rank peak RSS was
54,144 KiB all four times. Sums of individual peaks were 215,700, 216,168,
216,180 and 216,576 KiB respectively. Peaks can occur at different times.
There is no measurable process memory saving here.

## Integrated CPU checks

The measurements above predate the strict floating-point policy, the hydro
source split and the latest species preparation callback. After the split,
the only solver call changed by this optimization is in
`src/amr_hydro_step.ipp` inside `advectSpecies`. To compare both payloads
in a matching driver, change `HaloStencil::interfaces` at that one call to
`HaloStencil::full` in the control build. Keep the preparation callback
and both votes identical.

On MrCharlie the integration preview `f1980df9` included the new chemistry,
radiation coupling, nuclear and hydro changes, plus the GR radiation preview.
The 921 source inputs matched their Git blobs. All 285 compile commands
passed the floating-point policy check. The HPX-only guard, the two-site
hydro overlap test, the focused checks on two to four sites and all 22
application cases listed above passed again.

Two independent four-locality runs per integrator of the six-step Sedov
problem produced 12 bitwise-identical checkpoint pairs (162,241,920 dataset
bytes plus attributes). Across 24 worker records per run, RK had 384
exchanges and 456 reductions. ADER had 144 and 264. Both RK runs sent
286,083,840 halo bytes in 1,044 nonempty buffers. Both ADER runs sent
101,097,216 bytes in 324 buffers. These are repeatability checks on the
integrated code. Only the earlier matched controls isolate the effect of
changing the stencil. All checks in this section used the CPU backend.
