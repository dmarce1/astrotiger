# Double_Det cost and capacity

**Section C remains unresolved.** This independent reconstruction has no
validated stream impact or reaction front, no matched MrCharlie timings,
no held-out larger pilot and no production allocation. The restricted
detached restart is a synthetic coupling control. Artificial heating and
angular momentum drift remain open in the [stability study](merger_stability.md).
A negative or missing front must stay visible in the
[detonation study](detonation_convergence.md). No cost here licenses an inspiral.

The [end-to-end validation](supernova_validation.md) uses the same
fixture names and origin labels. On base `00154e70`, nine offline tests
passed, including synthetic missing-evidence and parity failures.
GCC 15 accepted all six CPU syntax checks of the instrumented merger,
distributed driver and hydro sources. Release used full storage and
screening off. Debug used compact storage and screening on. These checks
did not link, run the solver, compile CUDA, or validate native timings.
No new HPX actions were introduced.

## MrCharlie decision and pilot sequence

**Production feasibility remains unknown.** There are no matched MrCharlie
timings or larger validation runs in this record. Keep CPU calibration on MrCharlie. The current GPU allocation policy
restricts accelerator benchmarks to Queen Bee A100s. A separate A100 result
cannot establish MrCharlie speedup or VRAM use. An absent counter stays
unknown. Verification logs cannot substitute for timing rounds.

| Phase | Required input | Evidence available for cost |
|---|---|---|
| Detached | Identical cycle-1 restart and history for both arms | Synthetic MrCharlie and Sagan audits only |
| Stream impact | Synchronized mixed stream with orbit, composition and impact diagnostics | Missing |
| Hot front | Synchronized propagating burn with identified shock and fuel track | Missing |

1. In a coordinated whole-socket CPU window use the width-8 regression
   below on one HPX locality with 12 workers and two with six workers
   each. Use the same executable, allocation, physical cores, storage,
   screening, input and cadence.
   Take an untimed audit of each, then at least two independent pairs
   alternating the run order. Preserve the actual order and allocation.
   Use only the approved arms of the generated plan.
2. Prepare a separate width-16 **synthetic** control by changing only
   `width` in a private copy of the smoke configuration, generating its own
   cycle-1 restart and freezing the larger plan and forecast before any
   validation intervals. Both controls restrict a 64³ SCF solution. The
   10⁻⁸ s ceiling and checkpoint every cycle make them tests of coupling,
   scaling and the forecast procedure. They cannot calibrate a physical
   inspiral. A miss is a result to retain.
3. Repeat calibration and holdout separately for each physically validated
   phase with its actual step, regrid and output cadences. For a hot front,
   also review the independent crossing evidence. Report a seeded front
   separately. Stop before a larger pilot if the console floor alone
   exceeds the reserved RAM or if a smaller run violates its limits.

### Verification to date

On December 31, 2026, Python 3.12.3 passed all 12 synthetic tests using
the 9fa7660e source inputs and the measurement changes in `2b3e5cdd`. The
single process used core 14 with its sibling reserved. Fourteen private
inputs (142,287 bytes) matched their SHA-256 digests before and after
the run. These were Python and overlay text checks only.

The subsequent worker-count change passed the focused synthetic
`Scaling.test_paired` check on Sagan. It accepts 12 versus 6+6 with the
same binary and rejects 5+5, changed stop controls and a different binary
for the scaling comparison. No HPX workers were launched in this test.

#### Current synthetic controls

On the same date the updated harness passed 13 offline tests including
overlapping phase windows, missing samples and incorrect clock ranges.
These **untimed** CPU builds use the solver at `23437da3` and
a six-file, full-storage, screening-off overlay. All use HPX 2 with APEX,
James, Helmholtz and aprox13 with fast math disabled and FP contraction off.
The nuclear dependency revisions are AMReX `015c14b6` and Microphysics
`99b9b47c`. Build fingerprints below are SHA-256 prefixes.

| Host | Compiler and mode | Merger | Result |
|---|---|---|---|
| Sagan | GCC 15 Release, -O1 | `8963c027` | Single-worker audit passed |
| Sagan | GCC 15 Debug, -O0, ASan and UBSan linked | `ee9cec5b` | Built |
| MrCharlie | GCC 13.3 Release, -O2 | `2d6c1829` | Single-worker audit passed, `dwd_hot` built (`85694278`) |

MrCharlie verified 2,396 staged files against manifest `6249b57c` before
and after building from source. CMake 3.28.3 used disconnected dependencies
and the installed CPU HPX. That HPX installation has parcel counters
disabled, so only logical application traffic is available. The first
one-worker launch was stopped by the affinity guard. A worker used CPU 0
when only CPU 19 was reserved. No interval from that launch was accepted.
With `--hpx:use-process-mask --hpx:bind=compact --hpx:print-bind` the
guard verified CPU 19 for both the fresh seed and the restart. The
checkpoint digest starts with `3da22bf4` and the report with `0ea3e780`.
HPX ran with APEX disabled for both audits.

For Sagan, the observer also rejected earlier attempts on CPU 1 during
startup. The successful run used CPU 0 with its sibling reserved, one HPX
worker, `--hpx:use-process-mask --hpx:bind=none`, APEX off,
`HWLOC_COMPONENTS=linux,stop`, `UCX_VFS_ENABLE=n` and
`UCX_VFS_THREAD_AFFINITY=y`. The input was `smoke.ini`, cycle-1
checkpoint `9621e64c`. The audit recovered in a new directory, stopped
at cycle 5 and produced report `075d5ef0`.

On both hosts, all four intervals advanced
10⁻⁸ s each with 416 coarse and 768 fine cells, 1,952 subcycled updates
and a 16³ gravity grid. Cumulative nuclear heat on Sagan remained zero.

| Quantity | MrCharlie | Sagan |
|---|---:|---:|
| Console process high water through exit, bytes | 66,846,720 | 289,320,960 |
| Largest sampled console RSS within a James solve, bytes | 66,650,112 | 234,991,616 |
| Three checkpoint writes, cycles 3–5, total bytes | 5,165,928 | 5,165,928 |
| Tracer growth, cycles 3–5, bytes | 23,064 | 23,064 |
| CSV growth, cycles 3–5, bytes | 3,374 | 3,374 |
| Regrids, rollbacks and remote transfers | 0 | 0 |

These are independent synthetic checks with different builds and seeds.
Use the high-water values only for the corresponding executable and run.
The 5 ms observer used Linux `VmRSS`. Only one reading fell inside each
of the three post-warm-up solves. These samples cannot resolve a brief
peak. The final process high water includes audit output and shutdown.
No regrid or retry peak, scaling ratio, production rate or larger
prediction follows from this control.

### Console admission floor

For a disjoint histogram with N active cells, let W be the smallest
power of two with W³ ≥ N, as in
[`fieldWidth`](../include/amr_gravity.hpp). The
[fine right-hand side](../src/gravity.cpp) and
[potential interior](../src/gravity_boundary.hpp) alone require 16 W³
host bytes. For the [DWD state](../src/dwd_distributed.cpp) the
[worker dispatch](../include/amr_workers.hpp) fills **all** owner buffers
before the first dispatch, while the synchronized mesh is still live.
At revision `9fa7660e` the minimum host array payload for an input mesh
is therefore 1,440 N + 16 W³ bytes for one locality and 2,880 N + 16 W³
on the console for two. Recheck the packing and field implementation
after solver changes. Apply this OctoII accounting to either layout
when estimating the cost of representing it in OctoII.

| Hypothetical active cells | W | Fine field interior GiB | One locality GiB with margin | Two localities, console GiB with margin |
|---:|---:|---:|---:|---:|
| 2,097,152 | 128 | 0.03125 | 3.555 | 7.070 |
| 2,100,736 | 256 | 0.25 | 3.834 | 7.356 |
| 16,777,216 | 256 | 0.25 | 28.438 | 56.563 |
| 16,780,800 | 512 | 2 | 30.631 | 58.762 |

The increments of 3,584 illustrate one split of an 8³ block. The last
two columns include 25%. These are necessary array budgets only. They
omit the remote process, stages, species scratch, ghost cells, coarse
gravity grids, boundary work, checkpoint staging and overlap during mesh
replacement. A width change multiplies the fine field volume by eight.
Even when capacity permits a pilot, check whether the held-out field
width was represented during calibration.

## Existing evidence on Sagan

The distributed reactive team measured the width-8, depth-1 regression on
a Ryzen 3900X with one HPX worker per locality and **one shared RTX 3090**.
The stock CPU1 checkpoint after cycle 1 had 1,184 active cells, Poisson
width 16, 96 tracers and zero cumulative nuclear heat at 10⁻⁸ s. Each fresh
process recovered that same checkpoint and advanced one cycle. Elapsed
times include launch, guards, recovery, output, checkpoint and exit.
They cannot be divided by that tiny time increment to budget a merger.

At depth one the historical count fixes the disjoint histogram. Each
refined parent adds seven leaves, so (1,184 − 512) / 7 = 96 refined
parents imply 416 base cells and 768 level-one cells. This inference
uses the single refinement level only. A total count at greater depth
does not determine the level populations.

The historical seed checkpoint had SHA-256
`e61ca6172ec5a8a50a9ddc79fa2c6362ad341f68efb4a6ef620e8e75e28ca747`
and the tracer prefix had SHA-256
`077f48f6305140a4deccbf88c035cb25ba135fcfcbecf39f549e60f3b7567bb4`.
The historical base was `8b9e3a758aefacef16e3223d2cf95d7e79ce6710`.
The four joint arms used the owner's patch-set digest
`284166c62b3b70f6a83ba3f773c5768cd28a883dfc1a4b190ad99511f4186623`.
This predates integration at `63bcc7c3`. The single-GPU CUDA build also
served the joint CPU arms with CUDA disabled at runtime. Compiling CUDA
disables compact species scratch. Neither this comparison nor the earlier
[species contact](../benchmark/species_dg_storage/README.md) isolates
integrated storage and screening effects.

The offline replay verified both input digests. Excluding five warm-ups
leaves six balanced rounds. MAD below is the median absolute deviation
about each arm's median, without normal-distribution scaling. Peaks are
medians of sampled whole-run peaks across the arm's processes.

| Arm | Build and localities | Median s | Range s | MAD s | RSS MiB | VRAM MiB |
|---|---|---:|---|---:|---:|---:|
| A | Stock CPU 1 | 10.678 | 10.117–11.295 | 0.324 | 348.7 | 0 |
| B | Joint CPU 1 | 10.834 | 10.296–11.442 | 0.378 | 296.5 | 0 |
| C | Joint CPU 2 | 7.157 | 6.849–7.438 | 0.151 | 591.3 | 0 |
| D | Joint CUDA 1 | 5.905 | 5.650–6.204 | 0.107 | 452.1 | 1,740 |
| E | Joint CUDA 2 | 5.744 | 5.602–5.922 | 0.096 | 903.5 | 3,480 |

| Paired wall ratio | Median | Range | MAD |
|---|---:|---|---:|
| A/B | 0.98524 | 0.98165–0.99236 | 0.00310 |
| B/C | 1.51423 | 1.49064–1.53822 | 0.01485 |
| D/E | 1.01953 | 1.00865–1.06579 | 0.00854 |
| B/D | 1.83480 | 1.77170–1.89910 | 0.02187 |
| C/E | 1.25571 | 1.20423–1.26008 | 0.00379 |

Ratios are computed within each round before taking the median. B took
about 1.5% longer than A with a smaller sampled RSS. The owner observed
upward CPU drift across rounds. A second locality on the same GPU almost
doubled memory for a small wall-time gain. The separate owner-reported
untimed checks saw 17 halo packets per site, 2,816,896 logical halo bytes
and 56,832 field bytes. These counts omit other transfers. The historical
series provides no per-phase cost or multi-GPU scaling measurement.

## Design and limits

The [HPX DWD performance study](https://arxiv.org/abs/2102.00223) follows
changing refinement and worker load with application counters.
[Distributed APEX profiling](https://arxiv.org/abs/2210.06437) correlates
host work and device activity on separate systems.
[Extra-P](https://scalasca.org/extra-p/) models how measured region costs
change with machine and problem size. Here the independent
variable is accepted physical time in each DWD phase. Keep cost estimates
separate by hardware and phase. No published calibration was found for this
particular DG3, aprox13, James gravity and checkpoint combination.

[Mehta et al. §II.2](https://arxiv.org/html/2602.23414v1#S2.SS2) map an
AREPO snapshot to FLASH. The [OctoII driver](../src/dwd_merger.cpp)
initializes corotation and grows the mesh with a different tagger.

| Case | Box and base | Dense / convergence target (km) | Refinement policy |
|---|---|---|---|
| Mehta-like | 55,000 km, 128³ | 26.8555 / 13.4277 | Dense stellar blocks within 6,000 km above 10⁵ g/cm³ and blocks hotter than 10⁹ K to level 4. Central compression above 5×10⁷ or 6.4×10⁶ g/cm³ to level 5. |
| OctoII | 80,000 km, 128³ | 19.53125 / 9.765625 | Level 5 also protects cold helium above 100 g/cm³. L1 protection extends into the gap. Stream helium, hot fuel, the temperature and convergence criteria can reach level 6. |

The current driver requires a box of at least 60,000 km and separation
below half its length. Its 28,800 km initial separation violates the latter
in the FLASH box. A Mehta-like comparison needs independently mapped data
and the correct tags. Changing only the level cap cannot provide it.
Do not retain shell or stream refinement without checking the associated
observables. Compare actual **disjoint** leaf counts by level, including
zero counts through the cap, with `capacity.py hierarchy layouts.json`.
The input maps `mehta_like` and `octoII` to their respective measured
histograms. The tool checks integer octet collapse and total box volume. A histogram
cannot detect spatial overlaps that cancel missing volume. Retain the
original layout for that check. If a histogram is unavailable,
omit that entry and report the missing measurement. The DG state alone
takes 18 × 10 × 8 = 1,440 bytes per active cell on the console. The base
128³ alone needs 2.8125 GiB, or 3.515625 GiB with 25% margin. This lower
bound excludes stages, gravity, network scratch, tracers, transfer buffers
and regrid overlap. Do not infer a size or time ratio from spacing alone.

## Reproduction

Use a clean checkout at the frozen commit, installed HPX, James, Helmholtz and pinned aprox13
dependencies as for [Double_Det](../DWD_MERGER.md). Run the offline tests
from the repository root. No Python packages are required.

```sh
export TMPDIR=/var/tmp
bench=$PWD/benchmark/merger_scaling
python3 -B "$bench/test_scaling.py"
python3 -B tests/check_source_size.py
python3 -B "$bench/history.py" "$archive/timing_v2/runs"
```

The last command requires the original private sample and peak JSON files.
It checks both full hashes, warm-up membership, elapsed times, complete
rounds and deterministic within-arm tracer and budget hashes. It does not
read solver output directories.

### Prepare a benchmark build

Use separate disposable exports of the **same** revision. The overlay
generator refuses an existing destination, a destination inside the checkout,
or ambiguous source matches. Apply its six files solely to an isolated
scratch export. It changes the default DG screening template argument and
the species scratch decision, retaining all 13 species and all ten modes.
It adds conditional endpoint audits and per-interval telemetry. There are
no new HPX actions or transfers. All builds need the same flags and libraries
aside from the requested backend. After obtaining a build slot, choose an empty
`work` directory under `/var/tmp` on Sagan. Run the following for each build.

```sh
backend=cpu storage=full screen=off
tag=${backend}_${storage}_${screen}
src=$work/src_$tag
mkdir "$src"
git archive HEAD | tar -x -C "$src"
python3 -B "$bench/instrument.py" "$work/overlay_$tag" --screen "$screen" \
  --storage "$storage" > "$work/overlay_$tag.json"
cp -R "$work/overlay_$tag"/. "$src"/
cuda=OFF
if [ "$backend" = cuda ]; then cuda=ON; fi
cmake -S "$src" -B "$work/$tag" -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -fno-fast-math -ffp-contract=off" \
  -DOCTOII_BUILD_MMS=OFF -DBUILD_TESTING=ON -DOCTOII_HELMHOLTZ=ON \
  -DOCTOII_JAMES=ON -DOCTOII_NUCLEAR_NETWORK=aprox13 \
  -DOCTOII_CUDA="$cuda" -DOCTOII_WITH_APEX=ON
cmake --build "$work/$tag" -j1 --target dwd_merger dwd_hot
```

Repeat for both screening settings with CPU full, CPU compact and CUDA
full. Archive source and dependency revisions, build flags, overlay hashes,
executable hashes and launch bindings. Use Debug and Release controls.
Run the existing [owner/retry checks](distributed_reactive_gpu.md#verification)
before collecting timing data. Require successful rollback, a clean direct
step, matching synchronized histories and the remote APEX label. The small
reacting jump and moving contact are component tests only.

### Generate bounded recipes

For an approved detached coupling run, start with one cycle of
[smoke.ini](../benchmark/dwd_merger/smoke.ini) on CPU1 full screening off.
Preserve the seed unchanged. The following commands create a seed only in
a cleared solver window. A measured mixed stream or hot front must come
from a synchronized archived state with matching profiles and histories.

```sh
cfg=$PWD/benchmark/dwd_merger/smoke.ini
seed=$work/step1
OCTOII_CUDA=0 APEX_DISABLE=1 "$work/cpu_full_off/dwd_merger" \
  --hpx:threads=1 --hpx:use-process-mask --hpx:bind=compact --hpx:print-bind \
  --run.configFile="$cfg" --dwd.directory="$seed" --dwd.steps=1
cat > "$work/fixture.json" <<EOF
{"source_revision":"$(git rev-parse HEAD)", "machine":"$machine",
 "allocation":"$allocation", "fixture_id":"detached", "origin":"synthetic",
 "warmup":1, "intervals":4, "threads_per_site":1, "stop_s":1e-7}
EOF
python3 -B "$bench/plan.py" "$work/fixture.json" "$cfg" "$seed" "$work" \
  "$work/audit" --audit > "$work/audit.json"
python3 -B "$bench/plan.py" "$work/fixture.json" "$cfg" "$seed" "$work" \
  "$work/round1" > "$work/round1.json"
```

Set `machine` and `allocation` to the actual system and reserved layout.
Use `fixture_id` values `detached`, `mixed_stream`, `hot_front` and
`origin` values `synthetic`, `seeded`, `unseeded` as agreed with validation.
Archive density and temperature ranges, reaction controls, composition,
spin, separation and driving history for each fixture. Keep the stated
independent reconstruction separate from any recovered original inputs.
Never label a seeded jump or a composition contact as an observed merger phase.

Each JSON array contains ten recipes, with full storage on CPU and CUDA
at one and two HPX localities, plus CPU1 compact, each with cold screening
off and on. The planner never launches a job. A missing executable yields
no executable hash and the manifest cannot be reduced. In the assigned
window pass each recipe's `argv` and `environment` to the site supervisor
with the corresponding HPX launcher, affinity, device binding and parcelport.
Start from a clean environment without `OCTOII_MERGER_AUDIT` or test
overrides. Save the nested `manifest` and combined stdout/stderr separately.
Validate exit status and hashes. Preserve failures. Avoid interleaving
partial lines from HPX owners. Keep the untimed replay and unique round
directories separate. Rotate or reverse execution order between repetitions.

```sh
python3 -B "$bench/measure.py" "$manifest" "$cfg" "$seed" "$run" "$log" > "$report"
python3 -B "$bench/parity.py" "$reference_report" "$audit_report" "$reference_dir" "$audit_dir"
python3 -B "$bench/crossings.py" "$pair_audit_report" "$pair_audit_dir" --track "$track"
```

Keep the raw output and its report together. Check that each diagnostic
replay reproduces the corresponding timing run's accepted history before
using its parity verdict. Require the input config and seed hashes as well
as the actual executable to match the recipe. Restart recovery expects an
intact, published prefix. Preserve interrupted directories separately.

Run parity on all audit arms against CPU1 full screening off. It checks
the prefix, accepted diagnostics including He and C/O peak coordinates,
tracer samples, cell-mean gas energy, recovered pressure and partial
densities with the existing scaled tolerance 2×10⁻¹⁰. Normalize signed
residuals by the full budget. Compare endpoint layout and reconstructed
shock vetoes exactly. The audit costs 160 bytes per cell per endpoint
plus two-owner maps. It does not record each internal source mask. Keep
the existing hot-jump checks for actual masked device work. For two sites
the reducer also requires the remote action label
`octoII.actions.dwd_reactive_interval.us`. Capture the complete executing
locality's APEX output. Supply a consistently identified front in box-centered
cm as `cycle,x_cm,y_cm,z_cm`, including the seed. Omitting the track leaves
the front result unknown. Locate both endpoints in the same starting
partition. Check a nonzero crossing count separately for each required
track. Tracer sampling itself remains on the console.

### Whole-socket CPU comparison

After correctness and input acceptance, generate separate plans for the
two arms. The recipe example above uses one worker for a small check.
For the whole-socket comparison set `threads_per_site` to 12 for
`cpu_full_off_1` and 6 for `cpu_full_off_2`. Use the same allocation ID
and distinct output directories. Keep all other controls identical.
Repeat for the untimed audits. The reducer allows a change in threads
per locality only if total worker count and allocation are unchanged.
It still accepts the historical fixed-threads-per-locality protocol,
which changes the number of workers. Check `workers` in the paired report.

On the current MrCharlie layout reserve socket 0 as a single team, with
a shared global benchmark lock and exclusive locks on 0–11 and 24–35.
The console process mask is 0–11 for the one-locality arm. Use 0–5 on
the console and 6–11 on the second locality in the paired arm. Keep
siblings unused. Do not reserve socket 1 for the timing. The generated recipes use
`--hpx:bind=compact`, `--hpx:print-bind` and `--hpx:use-process-mask`
as described in the [HPX launch manual](https://docs.hpx.dev/latest/html/manual/launching_and_configuring_hpx_applications.html).
Pass disjoint physical core masks to the processes before HPX starts.
Compact placement depends on the process mask to exclude SMT siblings.
In a separate startup check on MrCharlie, the worker used logical PU 38,
OS CPU 19, with a single successful affinity change to CPU 19. Avoid
assuming that `--hpx:bind=none` preserves the inherited mask.
Archive the actual arguments and per-locality binding output. Cross-check
each live HPX worker's CPU affinity against its assigned physical CPU.
Reject missing, duplicate, overlapping or off-mask workers. A recipe's
requested thread count cannot establish actual placement.

### Read the results

Use the measured sum of wall seconds divided by the **sum of accepted
seconds** after warm-up. The interval spread describes individual intervals
and includes evolving physical work. For mesh levels ℓ with nonzero counts nℓ, let m be the coarsest occupied
level. The [subcycling loop](../src/amr_hydro.cpp) counts ∑ nℓ 2^(ℓ−m)
updates on the **input** layout. The reducer checks each measured step
against the previous endpoint and requires a synthetic label below base
width 64. The solver clock starts before
advance, including subcycling, both reacting halves, gravity and failed
attempts. It ends after any checkpoint. Separate timers cover adaptation,
orbit and diagnostics, tracer and CSV reporting, and checkpointing.
They exclude initial restart and the benchmark's post-interval output.
Regrid counts require an actual layout change. Read the per-step leaf
histogram and Poisson width at the endpoint. Owner cells describe the input
mesh. `burn_points` counts points submitted to the source including cold
screens and discarded trials, excluding masked cells. It does not count
internal network iterations. Reject CPU replay, wrong storage activation,
missing CUDA hydro, source or console Poisson work, and unexpected owner
counts. Cross-check kernel execution and per-process device use externally.

Logical bytes and packets combine the existing halo, distributed gravity
and owner dispatch/reply counters. They exclude HPX framing and uncounted
collectives. Record HPX parcel counters separately for transport totals.
Owner elapsed max/mean includes synchronization stalls. Read it alongside
cell imbalance. CSV, tracer growth and checkpoint sizes are file payload,
excluding recovery copies and filesystem overhead. Linux RSS is a process
high-water mark. The console value just after an actual regrid bounds the
peak **through** regrid, including earlier work. It cannot isolate a
regrid-only maximum. Sample every PID and GPU through exit to catch late
peaks and retain attribution and sampling cadence.

### Bind external observations and compare rounds

Pass `--observer path.json` to `measure.py` for separately supervised runs.
The following fabricated example illustrates the earlier log format
without phase markers. The log digest must equal the SHA-256
of the exact file supplied to the reducer. Keep the original process records
and independently check their bindings, sample coverage and clock alignment.
Use one row per locality in site order. For CUDA add `device` (a physical
identifier unique across hosts) and the PID-attributed peak `device_bytes`
to each row.

```json
{
  "log_sha256": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
  "period_ms": 10,
  "processes": [
    {"site": 0, "host": "node0", "pid": 101, "exit": 0, "through_exit": true,
     "rss_bytes": 900000000, "gravity_rss_bytes": 850000000, "regrid_rss_bytes": 880000000},
    {"site": 1, "host": "node0", "pid": 102, "exit": 0, "through_exit": true,
     "rss_bytes": 700000000}
  ],
  "hpx": {"cycles": [2, 6], "parcelport": "tcp",
          "sent": [{"bytes": [100, 2100], "messages": [1, 8], "parcels": [1, 12]},
                   {"bytes": [200, 2500], "messages": [2, 9], "parcels": [3, 13]}]}
}
```

Use the final process high water in bytes through exit for `rss_bytes`.
Linux [getrusage](https://man7.org/linux/man-pages/man2/getrusage.2.html)
reports a cumulative maximum in KiB. Do not assign a cumulative high water to
individual phases. For historical logs without phase markers, report a
phase peak only with independent timing alignment and sampling evidence.

### Sample console memory during field solves and regrids

[APEX with HPX](https://docs.hpx.dev/branches/master/html/manual/profiling_and_tracing.html)
combines task timers and performance counters. For this small overlay, the
synchronous console records Linux
[`CLOCK_MONOTONIC`](https://man7.org/linux/man-pages/man2/clock_gettime.2.html)
nanoseconds around each `gravity::Solver::solve(density)` and actual
`field.regrid(next)`. The first covers the James solve, excluding density
projection and force interpolation. A regrid can contain its own solve.
These windows overlap and must not be added to the top-level phase times.
A retry can add further solves. The console writes markers after stopping
its interval timer. The clock reads and window bookkeeping are inside it.
Keep the same observer and instrument settings for all compared arms.

For new logs, omit the two phase peaks in the observer JSON. To measure
them, supply `--observer observer.json --rss-samples console.csv`, with
`samples_sha256` set to the exact CSV file digest in the JSON. A same-host
supervisor should bracket each instantaneous RSS observation of the
console PID with that clock in the same time namespace. Write the following
header and one row per reading in time order. The example is synthetic.

```csv
pid,begin_ns,end_ns,rss_bytes
101,145380000000,145380150000,810000000
```

Use the `Rss` field of `/proc/PID/smaps_rollup` in KiB converted to bytes
for an accurate reading when its scan cost is acceptable.
[Linux documents the accuracy limits](https://man7.org/linux/man-pages/man5/proc_pid_statm.5.html)
of the cheaper `VmRSS` and `statm` estimates. Record the source and cadence.
The reducer excludes warm-up and readings crossing a window boundary.
It retains sample counts and maxima per call in `observer.events`. A
phase maximum stays unknown if even one call has no qualifying sample.
The observed maximum can still miss a brief peak. The end-of-process peak
on every locality remains a separate requirement.

The optional HPX records are per-site cumulative sent counters immediately
after warm-up and after the last measured cycle. In the example the measured
cycles are 3 through 6. Use [HPX parcel counters, tables 38, 42 and 43](https://docs.hpx.dev/latest/singlehtml/index.html)
for data bytes, parcels and messages on the active parcelport. Preserve
counter units and avoid double-counting receives. Omit `hpx` if counters
are unavailable or a job-wide sample includes setup. Application payloads
remain available in `logical_by_source`. Compare gravity, dispatch and
halo bytes and packets separately.

```sh
python3 -B "$bench/pilot.py" "$cpu_audit" "$pair_audit" "$cpu_dir" "$pair_dir" \
  "$cpu_round1" "$pair_round1" "$cpu_round2" "$pair_round2" > paired.json
```

Supply reports in pairs, baseline first regardless of execution order.
The reference is CPU1 full screening off. Use `--baseline AUDIT DIRECTORY`
to compare another audited baseline, for example CUDA1 against CUDA2 on
eligible hardware. Both arms must pass parity with the reference. Each
timing must reproduce its own audit's appended binary and tracer histories
byte for byte, level counts, accepted steps and retries. The comparison
reports the ratio of wall seconds per physical second within each round,
its median, range and unscaled MAD. These describe repeat variation.
The phase with the largest median contribution identifies where to look
first. Advance includes hydro, burning, gravity and communication. Separate
profiling is needed to attribute a bottleneck within it. Observer maxima
are reported only when available across all repetitions for that arm.

### Check capacity and test a forecast

```sh
python3 -B "$bench/capacity.py" resources run.json allocation.json
python3 -B "$bench/capacity.py" forecast target.json repeat1.json repeat2.json > prediction.json
sha256sum prediction.json
# Only after the prediction is archived, unblind the larger pilot.
python3 -B "$bench/capacity.py" verify prediction.json larger.json
```

For `resources`, name each physical host and device once per assigned site.
For example, a hypothetical single-host allocation with two localities
sharing one device could use the following file. All numbers here are
examples in bytes.

```json
{"machine":"example", "allocation":"pair",
 "host_by_site":["node0","node0"], "device_by_site":["gpu0","gpu0"],
 "limits_bytes":{"host/node0":34359738368,"device/gpu0":8589934592,"disk":1099511627776},
 "retained_bytes":10000000, "planned_history_bytes":800000000000}
```

Use the observer-bound report above. The reducer checks placement and
sums peaks sharing a host or device conservatively. A missing full-run
observer, gravity observation, actual regrid and its associated peak,
rollback, checkpoint or required device measurement leaves fit unknown
unless already over budget. Supply total expected history growth including
warm-up (CSV plus 8 + 80 N bytes per tracer frame for N tracers), already retained
input/output including seeds, and capacity for the live checkpoint and
its replacement. Add any other retained files to the budget separately.
Apply 25% above each requirement, rounded up.
A fit describes only the observed workload and the stated history plan.
Check separately that the provided limits leave system and observer headroom.

Use independent repetitions with the same inputs and allocation. Supply
a predeclared workload envelope from the proposed larger layout, cadence
and subcycling. The following illustrative scenario uses only the
width-16 synthetic seed at cycle 1. Assume its initial mixed-level work
per coarse step changes by up to 10%, the 10⁻⁸ s cap remains binding
and additional imbalance costs at most 20%. These assumptions are
unvalidated. The peak threshold is the unrefined base count, already
larger than the width-8 training layout. Freeze the intended arm's
nested timing `manifest` as `holdout` before running `forecast`.

```sh
python3 -B - "$larger_seed" <<'PY' > target.json
import csv
import json
from pathlib import Path
import sys

plan = json.loads(Path("larger-plan.json").read_text())
holdout = next(r["manifest"] for r in plan if r["name"] == "cpu_full_off_1")
with (Path(sys.argv[1])/"binary.csv").open() as f:
    for last in csv.DictReader(f):
        pass
parents, rem = divmod(int(last["cells"])-16**3, 7)
if rem or not 0 < parents < 16**3 or int(last["cycle"]) != 1 or int(last["level"]) != 1:
    raise ValueError("Expected a mixed depth-one seed")
updates = (16**3-parents + 2*8*parents)/1e-8
print(json.dumps(dict(peak_cells=16**3, updates_per_physical_s=[.9*updates, 1.1*updates],
                      imbalance_factor=1.2, holdout=holdout)))
PY
```

Use a complete plan containing the executable digest. Verification checks
hardware and allocation, threads per site, binary identity, fixture and
origin, controls, warm-up, configuration and restart hashes. Inspect both
`in_range` for wall cost and `workload_in_range` for the assumed work,
along with `new_poisson_width` for a change of peak gravity resolution.
A time hit with a missed workload does not validate the forecast model.

For a phase let W be total wall seconds, T accepted simulated seconds
and U accepted subcycled cell updates. Report the observed W/T distribution.
The forecast multiplies the smallest and largest observed W/U by the
low and high U/T scenarios respectively, then multiplies the upper estimate
by the imbalance factor. Growth and imbalance assumptions must be documented
before unblinding. Retry and I/O time already contribute to W. This
scenario range is not a confidence interval. A change in Poisson width,
burn fraction, retry frequency or checkpoint cost can invalidate a linear
model. Compare predicted and actual rates, work, tagging and peaks on the
larger pilot, retain misses and recalibrate on a new training set if
necessary. Never transfer Sagan calibration to MrCharlie. Multiply by
independently measured physical phase durations only after validating the
range on the intended system.
