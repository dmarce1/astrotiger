# astrotiger

Build with GCC 13 or newer, CMake, HPX and HDF5 (C and C++). Set `HPX_DIR` to
the directory containing `HPXConfig.cmake` if HPX is outside the CMake search path.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
ctest --test-dir build -R '^Dg/' --output-on-failure
```

The build generates the DG kernels in the build tree. The tests check orders 1–4
in one, two and three dimensions using independent Legendre polynomials and
Gauss nodes, including mixed modes, weak derivatives, face traces, lifts and
constant flux cancellation. The subgrid tests also exercise HPX boundary
exchanges, limiting and Runge–Kutta stepping.

CTest uses an installed GoogleTest package or downloads the pinned release.
For an offline build, set `FETCHCONTENT_SOURCE_DIR_GOOGLETEST` to a GoogleTest
source checkout. Use `-DBUILD_TESTING=OFF` to skip the test dependency or
`-DCMAKE_BUILD_TYPE=Debug` for AddressSanitizer and UndefinedBehaviorSanitizer
on the test executables. CTest turns off APEX profiling during tests.
