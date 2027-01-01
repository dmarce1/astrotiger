# Fatal signal diagnostics

The `octoII` executable installs a process-wide handler on every HPX locality
in both debug and optimized builds. On SIGABRT, SIGSEGV, SIGBUS, SIGFPE or
SIGILL it writes the hostname, PID, locality and signal to standard error,
then attempts to print up to 64 frames of the faulting thread. It restores
the default action and raises the original signal again, preserving the
termination status and the operating system's core dump policy.

The implementation comes from [OctoTiger's stack trace module](https://github.com/STEllAR-GROUP/octotiger/blob/c80b396b0ff6062d2cfc9dafed943cd21777f113/src/stack_trace.cpp).
A single owner in [main.cpp](../../src/main.cpp) installs the handler during
HPX startup, including on workers that never enter `hpx_main`. It restores
previous signal actions after HPX stops unless another subsystem has replaced
them.

Both `octoII` and `dwd_merger` register an HPX thread-start callback before
initialization on every locality. It chains the previous callback and enables
invalid-operation, divide-by-zero and overflow traps on each worker OS thread
where hardware traps are supported. Synchronous option parsing saves and masks
the floating-point environment, then restores it before any HPX wait.
Standalone programs can link `octoII_stacktrace`, include `stack_trace.hpp`
and call `install()` on an `octoII::debug::stacktrace_handler` that lives
for the duration of the program.

Use `RelWithDebInfo` or `Debug` for file names and line numbers. CMake looks
for libbacktrace in installed packages and GCC's implicit search paths.
Set `-DLibbacktrace_ROOT=/path/to/prefix` to select a separate installation.

[Boost.Stacktrace can allocate or deadlock in a signal handler](https://www.boost.org/latest/doc/html/stacktrace/theoretical_async_signal_safety.html).
The handler writes the cached process identity and signal before attempting
symbolization. On entry to a fatal signal handler, a five-second alarm
bounds the attempt, including writes to blocked stderr. If the alarm fires,
the process raises the original fatal signal. A damaged process may still
produce an incomplete trace. Reporting
makes no HPX calls and does not collect traces from other threads or localities.

## Verification

From a configured build with `BUILD_TESTING=ON`, run

```sh
cmake --build build --target stacktrace_fixture stacktrace_hpx_fixture stacktrace_worker_traps
ctest --test-dir build -R '^Stacktrace\.' --output-on-failure
```

The standalone fixture checks ownership, repeated installation, restoration
and preservation of unrelated or subsequently replaced handlers. Python
subprocess tests disable core dumps, raise each fatal signal on a thread
and verify source locations and signal termination. The HPX fixture links
the application's actual entry point and floating-point controls with a
small test problem. It checks clean shutdown and a divide-by-zero trap.
The worker trap fixture checks exception-mask restoration after a parsing
error and binds a separate probe to each of two HPX workers. It checks the
previous trap mask and reports a skip if hardware trapping is unavailable.
HPX builds with TCP support also exercise two loopback localities, including
a worker crash while only the console runs `hpx_main`.
