# OctoII CPU tests

[OctoII tests](https://github.com/dmarce1/octoII/actions/workflows/tests.yml)
runs on pushes to `main` and pull requests targeting `main`. Use **Run workflow**
to test a selected branch. A new pull request revision cancels its previous
run. On `main`, the active run can finish while the newest revision waits.

The [workflow](../workflows/tests.yml) checks source length, launcher logic and duplicate physical constants,
then builds [HPX 2.0.0](build_hpx.sh) and OctoII with GCC 15 on Ubuntu 26.04.
The job caches HPX by compiler and links `compare_patch_fields` and `grrad_tests`
first to check compatibility with Ubuntu's HDF5 and GoogleTest libraries.
CTest runs the full Release suite without filters, including the generated
physical constants binding check, the FFTW3 tests
and the two-locality HPX TCP stacktrace checks.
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
cmake -S . -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$build" --parallel 2
ctest --test-dir "$build" --parallel 1 --output-on-failure --no-tests=error
```
