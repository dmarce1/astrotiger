# OctoII performance

We write **high-performance computing** code. Performance is a primary design
requirement. Minimize memory use, memory traffic and instruction count in every
change. Give memory a slight priority when they conflict. Minimize both bytes
and messages between localities. Benchmark tradeoffs on the target workload.

## No Fortran

Never use Fortran in OctoII. Do not write, import, generate, compile, link
or run Fortran code, or require a Fortran compiler. This rule covers the
solver, dependencies, tools, tests, benchmarks and reference calculations.
Keep legacy Fortran paths disabled. Use C++ or CUDA C++ for replacements.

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
[reference table](docs/physical_constants.md) and regenerate only the Python
bindings from C++. The current `tools/generate_physical_constants.py` also
writes Fortran bindings, so separate the Python output before regenerating.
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

## C++ and CUDA header names

Use `.hpp` for first-party headers that GCC can parse with the supported
include paths, compile definitions, and generated inputs. This applies to
host-callable CUDA runtime wrappers and headers with guarded device code.
Use `.cuh` for headers that require the CUDA compiler. Keep `.ipp` and `.inc`
for textual fragments included in a surrounding implementation or data
initializer. Preserve upstream filenames where required by their consumers,
using a build-directory copy when an upstream include needs a different
name for a first-party header.

## Source file length

Keep every file under `src/` and `include/` at or below 999 physical lines.
Blank lines, comments and a final line without a newline all count.

Run `python3 tests/check_source_size.py` to check the working tree, including
new files. Add `--ref HEAD` to audit a commit or `--changed-since main` to
check just the paths changed from local main. The same limit applies to all
files.

## OctoII coordination

Follow the [coordination policy](docs/coordination.md) for model and effort
selection, assignments, direct wakes, file handoffs, scheduling, evidence and
incremental integration. Always choose the most advanced available version
within the selected model family. Master always uses the newest Astra at Ultra.
Only three worker settings require prior user approval through a clickable
question. They are Astra Ultra, Astra Max and Sol Ultra. Master may choose
all other supported settings, including Sol Max, Terra Max and Ultra, and
Luna Max and Ultra.

## Completing OctoII tasks

Apply this rule to every OctoII chat, including master, on every prompt.

1. Before ending a prompt that changes repository files, check ownership,
   the assigned branch and the diff. Stage only your own changes by explicit
   path or hunk, including new project files. Make small, coherent commits.
   Push your assigned branch to the matching branch on `origin` before
   replying. Do this even if the larger task is unfinished. Mark incomplete
   work as such and keep it on its feature branch. Preserve pinned experiments.
2. Verify the local, remote-tracking and live GitHub commits agree. Include
   the branch, commit, paths, checks and remaining limitations in your
   handoff. Report a blocker promptly if a safe push is impossible. Keep
   handoffs, private data, logs, build output and unrelated changes out of
   Git. Read-only prompts require no empty commit or redundant push.
3. Integrate each independently ready change as it clears review. Do not
   wait for the full project or campaign. Master coordinates integration.
   Reconcile with current `main`, verify the combined change and check scope
   and branch tips again under `/tmp/octoII_main_merge.lock`. Serialize Git
   updates with this lock. Keep builds and tests outside the lock.
4. Merge the verified branch into local `main` and immediately fast-forward
   its worktree to the resulting `main` commit. Push both together with
   `git push --atomic origin main <branch>`. Verify both local, tracking
   and live GitHub heads against the merge commit and record the result.
   For a change made directly on assigned `main`, push and verify `main`.

If a push is rejected, preserve the other work, reconcile and retest as
needed, then retry. Never force-push. Report any remaining blocker.
