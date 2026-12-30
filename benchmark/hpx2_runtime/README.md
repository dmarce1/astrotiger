# HPX 2 CPU runtime screen

Run one setting at a time on the production `octoII` executable. Nothing in this
directory is invoked by CMake, CTest or the production launcher. A run only
sets options on its own child processes. The stock small stack stays at 1 MiB.
See [Sagan results and limitations](results.md) and [the pairs](pairs.csv).

## Build and run

Use Linux, Python 3.11 or later, a clean [HPX 2.0.0 release](https://github.com/TheHPXProject/hpx/tree/c8a2b59c1100ac975222927b2a85192f406e1ba2)
with shared libraries, networking and its MPI parcelport, and one machine.
Retain the CMake cache and compile database beside the executable. The
harness checks the advertised HPX commit, ten installed header blobs,
the mapped HPX library paths and the expanded startup settings. Those
checks catch known modified installations even when the version number
matches. They cannot certify the history of an arbitrary binary. Record
the exact solver revision when building.

Use a reserved CPU mask and the site's normal guards and time limits for
all commands. On Sagan keep both the build and TMPDIR under /var/tmp.
For example, from a clean solver revision in an allocated build window,

```sh
export TMPDIR=/var/tmp
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OCTOII_CUDA=0
rev=$(git rev-parse HEAD)
build=/var/tmp/octoII-runtime-release
cmake -S . -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHPX_DIR="$HPX_DIR" -DBUILD_TESTING=ON -DOCTOII_BUILD_MMS=OFF \
  -DOCTOII_WITH_APEX=OFF -DOCTOII_CUDA=OFF \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -fno-fast-math -ffp-contract=off"
cmake --build "$build" -j1 --target compare_patch_fields octoII
python3 -B benchmark/hpx2_runtime/test_screen.py
```

A check compares all AMR checkpoint datasets and scalar attributes bit for
bit with [compare_patch_fields](../compare_patch_fields.cpp). Use
`--compare PATH` if built separately. Repeat with a Debug solver before
timing. For the FFT case it compares the 17-digit CSV shards. Preflight
and timed runs have output disabled. The default mode is preflight.

```sh
screen=benchmark/hpx2_runtime/screen.py
python3 -B "$screen" "$build/octoII" init0 --revision "$rev" --workers 1 --unbound --mode check >check.json
python3 -B "$screen" "$build/octoII" init0 --revision "$rev" --workers 1 --unbound --mode memory --pairs 3 >memory.json
python3 -B "$screen" "$build/octoII" init0 --revision "$rev" --workers 1 --unbound --mode perf >instructions.json
```

Run timings in a separate quiet window. The launcher argument is split
without a shell. Supply an authorized, absolute launcher prefix that
places each locality on disjoint reserved CPUs, preserves the scratch
working directory and environment and leaves stdout untagged. Use
`--unbound` when the site enforces external pinning and disallows HPX
binding. The site owns the resource allocation throughout.

```sh
python3 -B "$screen" "$build/octoII" init0 --revision "$rev" --workers 1 --unbound --mode time >timing.json
python3 -B "$screen" "$build/octoII" copy1024 --revision "$rev" --workers 2 \
  --localities 2 --launcher "$TWO_SITE_LAUNCHER" --mode profile >profile.json
```

## Comparisons

The default problem is a short 24³ Sedov blast with 4³ blocks, DG3, RK,
one refinement level and subcycling. Use `--uniform` for a regular
level-zero mesh, and `--width` and `--final-time` to set the work.
`--fft` selects periodic 3D static FFT gravity, order 4. Multiple
localities then require `OCTOII_DISTRIBUTED_GRAVITY=ON` and HPXFFT.
Compare each configuration to its own control with identical locality
and worker counts. Useful single-host layouts include 1×1, 1×4, 2×2
and 4×1. Network progress needs a larger pool such as 2×4.

| Trial | Control → candidate | Interpretation |
|---|---|---|
| `init0`, `init1` | 10 → 0 or 1 | Objects initially created per queue |
| `cache8`, `cache1` | 1,000 → 8 or 1 | Idle objects retained per queue and stack category |
| `delete` | (10, 100) → (1, 1) | Minimum delete count and terminated limit together, cache unchanged |
| `background` | workers → 2 | Networked runs with >2 workers per locality and unrestricted parcelport progress |
| `request`, `static`, `lifo` | local priority FIFO → work requesting FIFO, static priority or local priority LIFO | Try irregular, regular and nested work respectively |
| `placement` | compact → scatter | Requires distinct worker assignments to the same physical cores |
| `pending`, `staged`, `delay` | 4 → 1, 10 → 1 or 30 → 1 | Independently lower the two early steal minima or the staged delay |
| `copy1024`, `copy512` | 8,192 → 1,024 or 512 bytes | HPX MPI parcelport threshold on each locality |

[HPX's scheduler guide](https://docs.hpx.dev/latest/html/manual/thread_scheduler_configuration.html)
describes queue memory and work stealing. Compare mixed patches and
uniform patches separately. HPX can redistribute tasks, while the
existing patch drain assigns work inside those tasks. The
[thread manager](https://github.com/TheHPXProject/hpx/blob/c8a2b59c/libs/core/threadmanager/src/threadmanager.cpp#L788-L808)
already restricts background workers without networking.
[HPX's receiver](https://github.com/TheHPXProject/hpx/blob/c8a2b59c/libs/full/parcelport_mpi/include/hpx/parcelport_mpi/receiver.hpp#L43-L68)
uses the threshold for header storage as well as chunk handling.
Avoid inferring wire bytes or message counts from logical halo counters.

## Reading a result

* Each side gets a fresh configuration probe before the paired runs.
  The program rejects unexpected settings, changed launch masks, disabled
  or ambiguous parcelports, missing work and changes in printed numerical
  diagnostics. Use an environment free of HPX overrides. The harness
  does not edit your configuration files.
* `time` alternates control first and candidate first, ten pairs by
  default. `problem_seconds` surrounds `problems::run`. Wall time includes
  process launch, HPX startup, options, the solver and shutdown. The
  difference contains all of those overheads outside the problem timer.
  Both are fresh-process measurements. A short single step gives little
  evidence about steady-state behavior.
* The summary uses the geometric mean of candidate/control times.
  At ten or more pairs it resamples whole pairs 10,000 times with a
  fixed seed for a percentile 95% interval. This estimates variation
  across launches of the same executable. [Kalibera and Jones](https://arxiv.org/abs/2007.10899)
  also discuss uncertainty across builds. Treat this as an exploratory
  screen. Recheck finalists on an independent run and target workload.
* `memory` samples each solver's Linux process status roughly every 5 ms,
  without the configuration dump. Values are KiB except for thread counts.
  VmPeak is virtual address space, VmHWM is resident high water, and
  RssAnon is sampled anonymous resident memory. The last sample may
  include teardown. Short peaks can be missed. Separate rank peaks
  need not coincide. The probes include extra diagnostic work, so use
  the dedicated memory rows for comparisons.
* `perf` reports whole-process user instructions. If access is restricted,
  `cachegrind` counts simulated guest instructions on supported CPUs.
  These measurements include startup and shutdown. Sedov divides by
  the observed cell updates. Neither mode supplies timing evidence.
* `profile` records the distributed solver's worker phases and matching
  maximum-call timestamps. On a common clock, compare arrival spread to
  the last completion minus the last arrival. The longest worker time
  includes waits. Summing overlapping phase times double counts work.
  [Diehl et al.](https://arxiv.org/abs/2210.06437) used separate APEX
  profiles to examine distributed HPX simulations. Keep APEX off for
  these timings. See also [OctoII's profiling guide](../../docs/apex.md).
