# OctoII performance

We write **high-performance computing** code. Performance is a primary design
requirement. Minimize memory use, memory traffic and instruction count in every
change. Give memory a slight priority when they conflict. Minimize both bytes
and messages between localities. Benchmark tradeoffs on the target workload.

## Physical constants

All physical constants must originate in [PhysicalConstants](include/physical_constants.hpp),
including constants used by CPU and CUDA kernels, scripts, benchmarks, tests
and language bindings. Do not hardcode copies, rounded approximations or
alternate-unit values. Convert from the shared CGS definition and request the
working precision after any constant derivation. Keep intentional simulation
unit choices, numerical parameters, calibrated fits and published tables
separate from the constants used to interpret them.

Store each new independent value once as `static constexpr long double` with
an `L` suffix, all published digits, and an inline citation giving the
authoritative edition, URL or DOI, CGS units (Gaussian for electromagnetism)
and exact or measured status. Derive other constants at compile time in
`long double` and document the equation. Update the
[reference table](docs/physical_constants.md) and regenerate the Python and
Fortran bindings directly from C++ using `tools/generate_physical_constants.py`.
Run `python3 -B tests/check_physical_constants.py` and the
`Physics.ConstantBindings` CTest. A deliberate independent reference assertion
belongs in the dedicated physical constants verification test with its source.

## Numerical diagnostics

- Assume ordinary numerical calculations operate on finite values. Keep
  exhaustive per-value, per-node and per-cell finiteness and sanity checks
  for debugging. Under `NDEBUG`, compile out redundant checks **and** all
  diagnostic-only work, including extra passes, reductions, temporary storage
  and formatting. Do not replace them with equivalent runtime checks.
- Validate external inputs at the boundary. Avoid rechecking invariant
  parameters inside kernels. Keep checks that affect the algorithm, including
  admissibility, limiting, fallback, convergence, retry and recovery. Preserve
  intentional NaN and infinity sentinels, protocol checks and checkpoint
  validation.
- Verify debug diagnostics and optimized numerical results. For performance
  changes, compare before and after on the same hardware and workload with
  matching build settings.

## Distributed computing

Use HPX for all communication between localities. This is a permanent project
requirement for production code, tests, benchmarks and utilities.

- Never call MPI directly. Do not include MPI headers, access a native MPI
  communicator, link an MPI library directly, or add an optional direct MPI path.
  This also applies to CUDA transfers and third-party integrations.
- Use HPX actions, channels or collectives for transfers and reductions. HPX
  may use its MPI parcelport internally. Keep transport details inside HPX.
- Remove direct MPI usage encountered in existing code. Check integration
  changes and build settings for regressions before merging.
- If a distributed FFT is required, use the existing HPX 2 FFTW3 project.
  Local FFTW3 transforms do not require a distributed implementation.

## HPX action annotations

Every HPX action must have a stable, descriptive APEX annotation on the
locality that executes it. Use the registered HPX action name when APEX
reports it directly. Otherwise annotate the action body explicitly. Apply
this rule to production code, tests, benchmarks and utilities.

Keep labels independent of runtime IDs, filenames and problem sizes.
Preserve existing wire names and avoid extra tasks or messages for profiling.
Verify new or changed action labels with APEX enabled, including a remote
invocation for distributed actions.

## Source transfers to MrCharlie

The user authorizes all OctoII conversations to transfer project source
from Sagan to the user's account on MrCharlie whenever needed. This standing
authorization includes private and unpublished source, tests, build files
and source dependencies. No separate user confirmation is needed for each
transfer. Coordinate transfers with the active MrCharlie timing windows.

## Source file length

Keep every file under `src/` and `include/` at or below 999 physical lines.
Blank lines, comments and a final line without a newline all count.

Run `python3 tests/check_source_size.py` to check the working tree, including
new files. Add `--ref HEAD` to audit a commit or `--changed-since main` to
check just the paths changed from local main. The same limit applies to all
files.

## Completing OctoII tasks

Until the user changes this instruction, all OctoII conversations and
agents must follow these steps for every current and future task that changes
the repository.

1. Commit only the completed work on your branch. Reconcile with the latest
   `main` and verify the combined changes.
2. Coordinate with the other owners. Under `/tmp/octoII_main_merge.lock`,
   merge your verified branch into local `main` and immediately fast-forward
   your branch to the resulting `main` commit.
3. Push both `main` and your branch to `origin` on GitHub. For example, run
   `git push --atomic origin main <branch>` with your actual branch name.
   Verify that both remote branches contain the merged commit and report
   the result in the shared handoff.

If a push is rejected, preserve the other work, reconcile and retest as
needed, then retry. Never force-push. Report any remaining blocker. A task
with no repository changes needs no empty commit.
