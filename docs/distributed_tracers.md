# Distributed Type Ia tracers

Use [DistributedTracers](../include/distributed_tracers.hpp) inside an HPX
owner driver. The [reacting adapter](../include/distributed_tracers_hydro.hpp)
accepts the same cell means and cgs conventions as the
[local recorder](../SUPERNOVA.md). It requires isolated gravity at the
accepted time, stationary nonrotating coordinates, a matching species map
and a global patch index on each locality. Pass `keepIndex=true` to the
partitioned `HydroImpl` constructor. Only the owner supplies each patch's
gas, species and specific potential.

This is a library and a controlled CPU test. The existing DWD driver has
its own local recorder. Switching that driver to resident tracer ownership
requires the synchronized owner mesh and gravity on all localities and the
six tracer checkpoint fields below in its hydro checkpoint.

## Owner contract

Enter each collective on all owners in order, including owners with no
particles or patches. Use one driver at a time, like the AMR collectives.
Every owner opens the same path on a coherent shared filesystem supporting
disjoint positional writes. A fresh file is created exclusively. Supply
a stable configuration ID tied to the physics, seed selection and run
manifest. Record the original units in that manifest.

```cpp
#include "distributed_tracers_hydro.hpp"

supernova::DistributedTracers history(path, originalUnits, configuration);
double const omittedGrams = supernova::seedLeaves(history, mesh, densityCut);
supernova::captureHydro(history, mesh, field, codeTime);
```

Seed before burning. Each selected cell contributes one tracer at its
center with weight ρΔx³. A prefix sum in global patch order accounts for
the cut. Initial mass fractions use nuclear network order, even when
transport slots are permuted. For a different sampling distribution use
`history.seed(globalCount, generate, localReserve)`. The generator receives
an emitter taking zero-based ID, position in cm, positive mass in g and
normalized native mass fractions. Emit increasing IDs on each site. The
union must cover [0, globalCount) exactly. A duplicate replacing a lost
ID fails even if the count matches.

Call `captureHydro(history, mesh, field, codeTime, accepted, growth)` once
per synchronized endpoint. The five-argument form accepts a Boolean
veto decision or an integer growth count as in the serial adapter.
A veto by any owner leaves the previous state
and file intact. Never enter with a mix of coarse and fine times. For finer
sampling supply more **accepted, synchronized** states. The recorder cannot
recover a peak from a coarse interval, save an asynchronous subcycle as a
global endpoint or infer a burn profile from interpolated endpoints.

For an interval Δt in seconds the old velocity predicts x* = x + vΔt.
Move the ID, x and v to the owner of x*. Evaluate v* at the new endpoint
there. Correct to x' = x + (v + v*)Δt/2 and transfer ID and x' to its
owner. Sample the new velocity, density, Helmholtz temperature, specific
internal energy and full specific potential at x'. Both locations must
be inside the half-open physical box. Leaving it stops the writer, even
for a predictor that might have returned. There is no wrap, extrapolation,
loss of ID or fabricated outflow sample.

## Remap and restart

At fixed physical time, call `history.redistribute(owner)` with a callable
taking a cgs `supernova::Vector const &` and returning the new zero-based
HPX owner. Reject positions outside the new domain in that callable.
`history.local()` exposes immutable particles with fields `id`, `x` and `v`.
Rebinning preserves all three and writes no frame. The next capture can
also route directly using the new hierarchy. After a centered dyadic
enlargement pass the total number of doublings since seeding as `growth`
(0–15). Update the mesh length and burn time unit accordingly. The
original header stays fixed. Physical density and velocity units must
remain unchanged. The remap owner is responsible for conservative gas
transfer and recomputing gravity before the next endpoint.

After a successful sample call `history.checkpoint(hydroSeconds)`.
All sites verify the file length and clock, flush the file, and check
ID coverage. Save the returned `supernova::TracerCheckpoint` fields
`count`, `frames`, `bytes`, `checksum`, `configuration` as unsigned 64-bit
integers and `seconds` as binary64 alongside the corresponding hydro state.
Publish the pair only after both succeed. Do not convert the checksum
through a double.

```cpp
supernova::DistributedTracers history(path, originalUnits, configuration,
    savedTracerCheckpoint, hydroSeconds);
history.redistribute(owner);
```

Restart verifies network, units, configuration, clocks, exact size and
the checksum of the full prefix before appending. Each site reads a
disjoint ID interval, so changing the number of localities is allowed.
After a failed capture discard the writer. If the file extends past a
published checkpoint, retain the original, copy exactly the checkpoint's
byte prefix into a fresh directory and verify that copy on restart.
Never append to an unverified partial frame. A failed HPX runtime or
allocation failure requires restarting the job.

## Layout and costs

The [replay reader](../tools/supernova/ejecta.py) sees the unmodified
little-endian O2TRAC01 stream. For K isotopes and N particles the header
is 8(6 + K) bytes, seeds cost 8(1 + K)N and each frame costs 8 + 80N.
Only 56 bytes of persistent trajectory state are needed per particle
before vector capacity. Contiguous ID runs use bounded buffers of at most
64 KiB per writer. Interleaved owners can fragment the writes, down to
one row per call in the worst case. No output frame passes through a
console gather. The metadata gather at seeding carries one count per
owned patch plus two scalars per site, and returns offsets in the same
shape.

Migration sends 56 bytes per predictor or rebin transfer and 32 bytes
per corrected transfer. Empty exchanges are skipped when all particles
stay local. ID audits use 16-byte run descriptors split at validation
stripe boundaries. `traffic()` counts nonempty remote application buffers
and payload bytes, exchange and vote calls, writes and bytes written.
Control reductions, HPX envelopes, runtime traffic and filesystem traffic
are distinct from these payload counters. HPX may route all-to-all data
through its collective root. Measure on the target fabric and filesystem
before extrapolating costs.

## Build and verify

Configure the normal OctoII tree with HPX networking and APEX, the pinned
Microphysics dependencies and the optional module. Set the two-locality
launcher for the installed HPX parcelport. The test requires Python with
NumPy and SciPy and the pinned Microphysics sn160 inputs. Repeat for
Debug and Release.

```sh
export TMPDIR=/var/tmp
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
cmake -S . -B "$build" -DBUILD_TESTING=ON -DOCTOII_BUILD_MMS=OFF \
  -DCMAKE_BUILD_TYPE="$mode" -DOCTOII_NUCLEAR_NETWORK=aprox13 \
  -DOCTOII_HELMHOLTZ=ON -DOCTOII_WITH_APEX=ON \
  -DCMAKE_PROJECT_octoII_INCLUDE="$PWD/cmake/distributed_tracers.cmake" \
  -DOCTOII_AMR_LAUNCHER="$launcher"
cmake --build "$build" -j1 --target check_distributed_tracers
ctest --test-dir "$build" -R '^Tracers[.]' --output-on-failure
```

The fixture compares native binary histories to the serial recorder,
checks a one-site prefix on two owners, crosses a mixed coarse/fine
layout, reverses the species permutation and exercises owner veto,
escape, clock mismatch, duplicate/lost IDs and damaged prefixes. It
samples prescribed thermal and velocity fields. Its potential is
prescribed. The growth control exercises coordinate conversion and
preservation of the old prefix, without solving an expansion problem.

## Controlled CPU results

On Sagan, GCC 15.2 with strict floating point, Release (`-O2 -DNDEBUG`)
and Debug (`-O0`, ASan and UBSan) both passed the one- and two-locality
checks. Each locality had one HPX worker. Both processes shared a single
CPU for correctness testing. With APEX on, the remote-only
`octoII.actions.check_distributed_tracers.us` label appeared once in
each two-locality run. With APEX off, the output histories were identical.

The first two-locality Debug launch failed in both processes with an ASan
fault at PC 0xc before tracer output. Open MPI 5.0.10 reported its memory
patcher installed. Following the [Open MPI sanitizer guidance](https://github.com/open-mpi/ompi/wiki/Issues-Snapshot-2026-10-08),
the distributed Debug test sets `OMPI_MCA_memory=^patcher`. The same
binaries passed with that control. Release also passed with default
settings. Leak detection was off during HPX sanitizer checks.

The nine-frame history was 3,552 bytes for four tracers and 13 isotopes.
The serial recorder, uninterrupted owners and resumed owners produced
identical bytes, including a one-to-two locality restart. The prescribed
compression reached 5.5×10⁹ K at 0.625 s. Taking every second sample
missed the peak and gave 10⁸ K. Default fixed-electron-fraction sn160
replay of one mesh trajectory conserved the sum of mass fractions
within 10⁻⁹. This checks file interoperability. It cannot establish
reaction yields or resolution requirements for a merger.

The separate migration case seeded 8,192 equal-weight tracers with
13 species and wrote five endpoints. The table sums application counters
across localities unless marked per locality. Endpoint counters exclude
seeding and the final checkpoint audit.

| Quantity | One locality | Two localities |
| --- | ---: | ---: |
| Final particle vector capacity, bytes | 458,752 | 573,440 |
| Tracers transferred | 0 | 2,048 |
| Nonempty remote payloads | 0 | 4 |
| Remote payload bytes | 0 | 114,688 |
| Exchanges per locality | 0 | 4 |
| Votes per locality | 0 | 23 |
| Endpoint write calls | 60 | 61 |
| Endpoint bytes | 3,276,840 | 3,276,840 |
| Complete file bytes | 4,194,496 | 4,194,496 |

Capacity includes retained space on the sending owner. The largest
two-owner particle allocation was 344,064 bytes on the receiver.
Peak sampled RSS of the entire test process group was 1,563,095,040
bytes across the paired Debug and Release checks, including HPX,
sanitizers and Python. This was an untimed single-host check. It does
not measure filesystem throughput, physical packets, inter-node scaling,
GPU execution or a live DWD run.

## Precedents

[AMReX §8.3](https://journals.sagepub.com/doi/10.1177/10943420211022811)
reassigns particles after motion and layout changes.
[Seitenzahl et al.](https://arxiv.org/abs/1005.5071) varied tracer
resolution and mass distribution separately from mesh resolution.
[Thakur et al.](https://arxiv.org/abs/cs/0310029) studied coalescing
noncontiguous I/O. Here each owner coalesces adjacent local IDs without
redistributing complete output rows.
[SIMULATeQCD](https://github.com/LatticeQCD/SIMULATeQCD/blob/main/docs_src/04_codeBase/configurationIO.md)
combines per-site CRCs with position-dependent rotations. Here each
record's CRC32 is rotated by its starting word offset modulo 29 and 31
and combined by XOR across owners. This detects accidental corruption
and is not an authentication mechanism.
