# Sagan CPU study on the production solver

## Frozen comparison

All variants run the same executable as their control. The solver source is
[0f1b5a4f](https://github.com/dmarce1/octoII/tree/0f1b5a4f8d1979ded94f678a4d652e62bd8a2d6f).
The run predates the concurrent solver integrations. No benchmark runtime
helper is linked. No solver, launcher, stack size or default changed.

* Sagan has a Ryzen 9 3900X on one NUMA node. Each allocated primary
  excludes its SMT sibling. Use CPU only, nice 15, best-effort I/O
  priority 7, `HWLOC_COMPONENTS=linux,stop` and the environment in
  [the run instructions](README.md). The launcher restricts affinity,
  including helpers, so HPX inherits the assigned mask with
  `--hpx:use-process-mask --hpx:bind=none`.
* HPX [c8a2b59c](https://github.com/TheHPXProject/hpx/tree/c8a2b59c1100ac975222927b2a85192f406e1ba2)
  was built from a clean archive, shared Release, C++20, jemalloc,
  thread-local allocator caching and mmap stacks, distributed runtime,
  networking, multithreaded MPI parcelport and work requesting on.
  TCP, APEX, CUDA, stealing counts, idle rates, queue wait time and
  parcelport counters were off. `libhpx.so.2.0.0` SHA256 was
  `dae1fa61ff8e4def3d32f3499a388c7a236e26b5df292a3e42880cbec2f5b494`.
  Two existing installations had modified headers. Neither served
  as the control.
* GCC 15.2.0, Linux 7.0.0-56-generic, C++23, native CPU, CUDA and nuclear network off. Release
  used `-O3 -DNDEBUG -fno-fast-math -ffp-contract=off`. The solver
  SHA256 was
  `92d8dc3d7781b20e233274b2536ed2795b9865d674c6439b867dc4bbeb5f875e`.
  [main.cpp](https://github.com/dmarce1/octoII/blob/0f1b5a4f8d1979ded94f678a4d652e62bd8a2d6f/src/main.cpp)
  registers the stack trace handler on every locality, sets a 1 MiB
  small stack and enables the production floating-point traps for
  invalid operations, division by zero and overflow on the problem
  path. APEX was compiled out. The optional ADER timers are outside
  the RK path. The problem timer excludes HPX startup, options and
  shutdown.

## Queue settings

For the five [queue trials](README.md#comparisons) below use
`--workers 1 --width 12 --unbound` on CPU 3. Keep the default final
time 10⁻⁵. DG3 Sedov advanced one RK step, two fine steps, 34 patches,
2,176 cells and 2,688 cell updates. Mass was 1 and energy 1.00015 at
printed precision. Each of the five Release trials matched the control
bit for bit in all seven datasets (1,045,432 bytes) and scalar attributes
of the step 1 checkpoint. A fresh pair of configuration probes preceded
each independent measurement.

The table shows the median of three separate no-output runs in KiB, from
control to candidate. [Paired observations](pairs.csv) retain the order
of execution. The first and third pairs ran control first.

| Setting | CPU | Peak virtual | Resident high water | Peak sampled anonymous |
|---|---|---|---|---|
| cache1 | 3 | 258736 → 258736 | 85676 → 85404 | 38312 → 38356 |
| cache8 | 3 | 258736 → 258736 | 85588 → 83144 | 38344 → 37984 |
| delete | 3 | 258736 → 254624 | 85620 → 85556 | 38344 → 38360 |
| init0 | 3 | 258736 → 251804 | 86040 → 84852 | 38304 → 38252 |
| init1 | 3 | 258736 → 252700 | 84408 → 85100 | 38316 → 38252 |

With zero initial objects the process reserved 6,932 KiB less peak virtual
space. The median difference in sampled anonymous memory was only 52 KiB.
The 2,444 KiB lower resident median with cache eight also includes
file-backed pages. These brief runs do not measure steady-state retention,
allocator live bytes, allocation rates or long-lived bursts.

Hardware performance counters were inaccessible (`perf_event_paranoid=4`).
One Cachegrind pair for `init0` counted 1,243,879,726 → 1,244,357,739 guest
instructions, or 462,753 → 462,931 per cell update, including process
startup and shutdown. The difference was +0.038%. A single simulated pair
cannot establish a change in retired hardware instructions.

## Scheduling and parcel thresholds

The second group used one locality with two workers sharing CPUs 3 and
9. These are the allowed primary CPUs, with no individual HPX binding.
Use `--workers 2` and the same Sedov arguments. Only `static` adds
`--uniform`, giving 27 patches, 1,728 cell updates and seven datasets
totalling 830,196 bytes. All five variants reproduced their respective
control fields and attributes bit for bit. The work-requesting scheduler
increased median peak anonymous memory by 3,544 KiB. The three early
steal changes gave differences between −324 and +36 KiB. These runs
did not measure queue occupancy or identify steal opportunities.

For the two parcel threshold trials, use `--localities 2 --workers 1`
and the same refined input. The local launch used
`mpiexec --bind-to none --oversubscribe -n 2` with a site wrapper
pinning HPX locality 0 to CPU 9 and locality 1 to CPU 3, including
diagnostics. Launch helpers stayed on CPU 9. The HPX MPI parcelport
was the only enabled transport. The launcher used shared memory
(`OMPI_MCA_pml=ob1`, `OMPI_MCA_btl=self,vader`,
`OMPI_MCA_mtl=^ofi,psm,psm2`, `OMPI_MCA_mpi_yield_when_idle=1`).
Both 1,024 and 512 bytes matched 8,192 bit for bit. The solver reported
3,904,256 halo bytes in 30 buffers and 102 transfer bytes in two
buffers for every no-output run. These logical counts cannot show
changes in parcel packing, copies or physical message count.

As above, memory entries are three-run medians in KiB. Each copy
trial has two rows, one per process. Their peaks need not coincide.

| Setting | CPU | Peak virtual | Resident high water | Peak sampled anonymous |
|---|---|---|---|---|
| copy1024 | 3 | 327948 → 327948 | 92196 → 91528 | 40976 → 40800 |
| copy1024 | 9 | 330004 → 330004 | 91532 → 92164 | 40748 → 40628 |
| copy512 | 3 | 327948 → 327948 | 91880 → 91716 | 40952 → 40796 |
| copy512 | 9 | 331032 → 330004 | 92272 → 91560 | 40760 → 40604 |
| delay | 3+9 | 301272 → 299216 | 83892 → 83272 | 39520 → 39196 |
| pending | 3+9 | 302300 → 299216 | 83648 → 83636 | 39136 → 39124 |
| request | 3+9 | 305360 → 306904 | 83640 → 86868 | 39220 → 42764 |
| staged | 3+9 | 302300 → 302300 | 83568 → 83548 | 39136 → 39172 |
| static | 3+9 | 300220 → 304356 | 81276 → 81704 | 37336 → 37304 |

## Limits and decision

Keep the production settings. The experiment shows an address-space
reduction with lower initialization counts. It offers little evidence of
a lasting reduction in anonymous resident memory or work. The host
allocation excluded timing, so these runs do not estimate latency,
throughput, warm-step cost or speedup.

The Debug solver reservation failed the host idle check before launch.
The production checks used Release Sedov only. The FFT, timing and
worker profile modes remain untested with a live solver. External
binding and one NUMA node prevented a distinct compact versus scatter
comparison with the same physical cores. The network background cap
needs more than two workers per locality. LIFO was left out because
these runs supplied no evidence of nested-work contention. There
was no distributed FFT build, stack high-water measurement, allocator
retention trace or multi-node run.
