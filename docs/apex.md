# Solver and I/O profiling with APEX

Use an [HPX build with APEX enabled](https://uo-oaciss.github.io/apex/quickstarthpx/)
(`HPX_WITH_APEX=ON`). Select that installation with `HPX_DIR`. HPX starts and
stops APEX and records scheduled tasks. OctoII adds an HPX task name and
wall-clock counters for CPU-side phases. The approach follows the
[Octo-Tiger study by Diehl et al., p. 5](https://arxiv.org/pdf/2210.06437#page=5).
GPU profiling incurred substantial overhead in that study. Leave CUPTI
disabled when measuring the CPU phases.

## Quick start

From the source directory, choose a separate build directory. On Sagan
keep the build and compiler temporaries under `/var/tmp` and use the
assigned CPU allocation.

```sh
export TMPDIR=/var/tmp
build=/var/tmp/octoII-apex
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR" \
    -DOCTOII_WITH_APEX=ON -DBUILD_TESTING=ON
cmake --build "$build" --target check_amr_apex hpx_patches
ctest --test-dir "$build" -R '^Amr\.Apex$' --output-on-failure
APEX_DISABLE=0 APEX_SCREEN_OUTPUT=1 APEX_ENABLE_CUDA=0 OCTOII_CUDA=0 \
    "$build/check_amr_apex" --hpx:threads=1 --hpx:use-process-mask
```

Use the same environment variables on the production executable.
`APEX_CSV_OUTPUT=1` requests a CSV profile. Keep screen output off when
another tool parses solver stdout. For a two-locality check, configure
`OCTOII_AMR_LAUNCHER` with the normal two-process HPX launcher and run
`ctest --test-dir "$build" -R '^AmrDistributed\.Apex$' --output-on-failure`.
The tests compare owned RK and ADER coefficient fingerprints, radiation
moments, particle states, step sizes, binding energy, residual and gravity
traffic with profiling disabled and enabled. The single-locality test also
advances coupled M1 and standalone dark matter, round-trips gas and particle
checkpoints, and checks that Silo output is nonempty. The two-locality case
exercises particle migration and a remote HPX action.

## APEX CSV shutdown with floating-point traps

HPX 2.0 builds that fetch [APEX `hpx_v1.11.0`](https://github.com/STEllAR-GROUP/apex/tree/hpx_v1.11.0)
can raise `SIGFPE` in [the flat CSV writer](https://github.com/STEllAR-GROUP/apex/blob/hpx_v1.11.0/src/apex/profile_reducer.cpp#L453-L477)
during finalization. A [yield](https://github.com/STEllAR-GROUP/apex/blob/hpx_v1.11.0/src/apex/profiler_listener.cpp#L2006-L2009)
records time but no completed call. Both the mean and variance divide by
the number of calls. A reset also leaves the minimum at the largest finite
`double`, outside the range of `llround`.

[The dependency patch](../tools/apex/zero_call_csv.patch) keeps the CSV
schema and actual call and yield counts. A row with no completed calls has
zero mean and standard deviation. A timer that has only yielded keeps its
measured extrema and elapsed time. With no stops, the minimum is zero.
Other rows use the original arithmetic. This fix belongs in `libhpx_apex`.
Rebuilding OctoII alone leaves the faulty code in place.

For a private HPX build with the matching fetched APEX source, set
`HPX_BUILD` to the HPX build directory and run from the OctoII checkout.
Use the original HPX configuration and a private build tree. The checksum
checks that the original reducer matches the tested source.

```sh
set -eu
export TMPDIR=/var/tmp
apex_src="$HPX_BUILD/_deps/apex-src"
reducer="$apex_src/src/apex/profile_reducer.cpp"
printf '%s  %s\n' 7ac7984a5588b966c3bf1a7ddd0ec2f47996a71aa234a6004002ee47590ba6d9 "$reducer" | sha256sum -c -
git -C "$apex_src" apply "$PWD/tools/apex/zero_call_csv.patch"
cmake --build "$HPX_BUILD" --target apex --parallel 1
```

Keep the patched source when reconfiguring HPX. For a fresh build, point
`FETCHCONTENT_SOURCE_DIR_APEX` at the patched checkout and enable
`HPX_WITH_APEX` and `HPX_WITH_FETCH_APEX`.

### Standalone backend check on Linux

Set `HPX_PREFIX` to the matching HPX installation and `APEX_LIB` to the
directory containing the rebuilt `libhpx_apex.so.2` and its target.
Use the same library search path on every locality in a solver run.

```sh
export TMPDIR=/var/tmp
export LD_LIBRARY_PATH="$APEX_LIB:$HPX_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
work=$(mktemp -d "$TMPDIR/octoII_csv.XXXXXXXX")
g++ -std=c++20 -O2 -UNDEBUG -fno-fast-math -ffp-contract=off \
    -I"$HPX_PREFIX/include" tests/check_apex_csv.cpp -L"$HPX_PREFIX/lib" \
    -Wl,-rpath,"$HPX_PREFIX/lib" -lhpx_apex -pthread -o "$work/check_apex_csv"
python3 tests/check_apex_csv.py "$work/check_apex_csv"
```

The check requires successful shutdown with CSV and screen output enabled,
the solver's invalid, divide-by-zero and overflow traps still enabled, and
the expected CSV statistics for a yielded timer, a reset counter and two
ordinary samples. It runs directly against the backend without a solver or
distributed launcher.

On MrCharlie, a yield-only reproducer with the original HPX 2.0.0 library
raised `FPE_FLTDIV` at `reduce_flat_profiles + 0x2bd` and exited 136.
Recompiling just the patched reducer with the original Release flags and
relinking the other 30 objects produced a private library with the same
dependencies, SONAME and 2,779 exported symbol names and types. With that
library the strict backend check exited 0. The CSV retained the single yield
and its duration. Samples 2 and 6 gave mean 4 and standard deviation 2.
This result covers the backend. Check the loaded library on each locality
and compare solver outputs separately for distributed runs.

## Reading the results

Counter names have the form `octoII.<phase>.us`. The first table lists
phases under `octoII.amr`. A sample is one elapsed
interval in microseconds on the calling locality, including scheduling
delays and time suspended. The timestamp travels with the HPX task.
Inclusive counters overlap, so adding them double-counts work.

| Phase | Measured interval |
| --- | --- |
| `hydro.advance` | Complete hydro advance including retries |
| `hydro.cfl` | Local snapshot and speed estimates before the global vote |
| `hydro.limit` | Limiting, including WENO reconstruction when selected |
| `hydro.rk.stage`, `hydro.rk.derivative`, `hydro.rk.faces` | One RK stage and its derivative and interface passes |
| `hydro.rk.combine`, `hydro.endpoint` | Combining RK increments and finalizing a substep for either integrator |
| `hydro.ader.predict`, `hydro.ader.faces` | ADER predictor phase and interface flux and lift pass |
| `gravity.field` | Field update including force corrections |
| `gravity.deposit`, `gravity.interpolate` | Projection onto the gravity mesh and gathering gas forces |
| `gravity.solve`, `gravity.multigrid` | Local field solver and slab multigrid solver, respectively |
| `gravity.pack`, `gravity.unpack` | Distributed slab queries and force replies |
| `halo.pack`, `halo.transfer`, `halo.unpack` | Building, exchanging and consuming selected halo buffers |
| `exchange.post`, `exchange.interior`, `exchange.wait` | Posting all-to-all, running overlapped work and finishing the future |
| `maximum` | Componentwise all-reduce through completion |
| `radiation.advance`, `radiation.interior`, `radiation.faces`, `radiation.source` | Adaptive moment transport, owned interiors, interface fluxes and scattering with state checks |
| `radiation.coupled`, `radiation.exchange` | Full local gas and M1 step and each nonzero implicit exchange |
| `radiation.volume`, `radiation.volume_interior`, `radiation.volume_faces`, `radiation.volume_source` | Cartesian moment trial, interiors, interfaces and boundary or material update including checks |
| `radiation.moments`, `radiation.diffusion` | Owner-local slab moment and diffusion steps |
| `particles.route`, `particles.receive`, `particles.reduce`, `particles.kick` | Preparing migration, consuming arrivals, reducing forces and drift work, and final kick |
| `particles.pack`, `particles.deposit`, `particles.sample`, `particles.unpack` | Slab queries, mass deposition, force sampling and consuming replies |

The following phases use the `octoII` prefix directly. I/O timers include
validation and any work required to publish the file in the measured call.

| Phase | Measured interval |
| --- | --- |
| `radiation.scattering`, `radiation.gray`, `radiation.multigroup` | DG scattering, gray gas exchange and multigroup steps. Scattering includes the slab moment solvers |
| `particles.advance`, `particles.solve`, `particles.pairs` | Standalone evolution step, field update and optional short-range pair correction |
| `particles.deposit`, `particles.balance`, `particles.drift`, `particles.kick` | Local density assignment, force balance, kick-drift and final kick. The fused balance includes the kick |
| `io.grid.read`, `io.grid.write`, `io.grid.silo` | Uniform DG checkpoint transfer and Silo grid output |
| `io.amr.read`, `io.amr.write`, `io.amr.silo` | AMR checkpoint load, save and Silo output |
| `io.coupled.read`, `io.coupled.write` | Joint gas and radiation restart or save |
| `io.particles.read`, `io.particles.write`, `io.particles.publish` | One particle block read or append, and final close and publication |
| `actions.check_amr_apex` | APEX test worker on the executing locality |

With overlap enabled, the derivative or predictor can defer interior work
to `exchange.interior`. The entire callback lies inside `halo.transfer`.
Only the wait remaining after that work contributes to `exchange.wait`,
including resumption and return handling. Single-site collectives bypass
communication. The existing `OCTOII_AMR_PROFILE` summary remains independent.

`octoII.amr.patch_worker` identifies each additional HPX task draining
the patch queue. The caller also drains work inside the enclosing phase.
No extra HPX tasks, transfers, reductions or barriers are added for profiling.

Use a stable [HPX action name](https://docs.hpx.dev/branches/master/html/manual/profiling_and_tracing.html#naming-your-tasks)
visible in APEX. If the registered name is insufficient, place
`OCTOII_APEX_SCOPE(actionTime, "actions.example")` in the action body
and verify the resulting counter. Keep file paths and particle identifiers
out of the label. Preserve action registration names and wire formats.

For overhead comparisons, use identical HPX builds, flags, problem sizes
and worker placements. Compare a default build (`OCTOII_WITH_APEX=OFF`)
with the opt-in build under `APEX_DISABLE=1`, then enable APEX and rerun.
The default build omits the OctoII instrumentation. HPX's own profiling
still depends on its build and runtime settings.
