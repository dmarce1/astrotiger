# OctoII CPU tests

[OctoII tests](https://github.com/dmarce1/octoII/actions/workflows/tests.yml)
runs on pushes to `main` and pull requests targeting `main`. Use **Run workflow**
to test a selected branch. A new pull request revision cancels its previous
run. On `main`, the active run can finish while the newest revision waits.

The [workflow](../workflows/tests.yml) checks source length and launcher logic,
then builds the repository root in Release mode with GCC 13 on Ubuntu 26.04.
It caches [HPX 2.0.0](build_hpx.sh) and builds the project's pinned GoogleTest
with GCC 13 to avoid a C++ runtime mismatch with Ubuntu's prebuilt library.
The build links `grrad_tests` first to catch test framework errors early.
CTest runs serially without filters,
including the FFTW3 tests and the two-locality HPX TCP stacktrace checks.
The job fails if no tests are found. See the **Run the full CPU suite** log
and the **ctest-results** artifact for the JUnit report and CTest logs.

This covers every test registered by the default CPU configuration. Tests
that require extra CMake options, such as CUDA, an external locality launcher
or a nuclear reaction network, need separate builds.

To repeat the suite with the project dependencies installed and HPX on
the CMake search path, run from the repository root.

```sh
export TMPDIR=/var/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
build=$(mktemp -d "$TMPDIR/octoii-tests.XXXXXXXX")
cmake -S . -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DCMAKE_DISABLE_FIND_PACKAGE_GTest=ON
cmake --build "$build" --parallel 2
ctest --test-dir "$build" --parallel 1 --output-on-failure --no-tests=error
```
