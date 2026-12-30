# AMR profiling with APEX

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
The tests compare fingerprints of every owned RK and ADER coefficient,
step sizes, binding energy, residual and gravity traffic reported by the
same executable with profiling disabled and enabled.

## Reading the results

The APEX counter name is `octoII.amr.<phase>.us`. A sample is one elapsed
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

With overlap enabled, the derivative or predictor can defer interior work
to `exchange.interior`. The entire callback lies inside `halo.transfer`.
Only the wait remaining after that work contributes to `exchange.wait`,
including resumption and return handling. Single-site collectives bypass
communication. The existing `OCTOII_AMR_PROFILE` summary remains independent.

`octoII.amr.patch_worker` identifies each additional HPX task draining
the patch queue. The caller also drains work inside the enclosing phase.
No extra HPX tasks, transfers, reductions or barriers are added for profiling.

For overhead comparisons, use identical HPX builds, flags, problem sizes
and worker placements. Compare a default build (`OCTOII_WITH_APEX=OFF`)
with the opt-in build under `APEX_DISABLE=1`, then enable APEX and rerun.
The default build omits the OctoII instrumentation. HPX's own profiling
still depends on its build and runtime settings.
