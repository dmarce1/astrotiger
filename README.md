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

## DG operators

The generated header `dg_transforms.hpp` provides five operators for dimensions
`D = 1…3` and orders `N = 1…4`. The modal basis consists of products of Legendre
polynomials with total degree less than `N`. Each operator takes a `std::array`
and returns a `std::array`. Choose `float` or `double` for one cell, or
`std::experimental::native_simd<float>` or `std::experimental::native_simd<double>`
for one cell per SIMD lane.

| Call | Input | Output |
| --- | --- | --- |
| `dgAnalyze<T,D,N>(values)` | Gauss–Legendre nodal values | Mass-normalized modal projection |
| `dgSynthesize<T,D,N>(modes)` | Volume modes | Values at the Gauss–Legendre nodes |
| `dgAnalyzeDerivative<T,D,N>(axis, values)` | Nodal values | Mass-normalized weak derivative terms |
| `dgTrace<T,D,N>(face, modes)` | Volume modes | Face modes |
| `dgTraceInverse<T,D,N>(face, modes)` | Face modes | Volume lift, the mass-weighted adjoint of the trace |

The array lengths are `kSquareSize<D,N>` for nodes, `kTriangleSize<D,N>` for
volume modes, and `kTriangleSize<D-1,N>` for face modes. Faces `2*axis` and
`2*axis+1` are the negative and positive sides. Analysis and synthesis also
accept `D = 0` as an identity for a point face.

The weak derivative acts on the test function. Its compact result has
`kTriangleSize<D,N-1>` entries and is empty at order 1. To recover the test mode
for entry `j`, take `flatToTriangular<D,N-1>(j)` and increment the power on
`axis`. Use `triangularToFlat<D,N>` for the corresponding volume index.

Analysis and weak derivatives pair Gauss nodes at `-x` and `+x` along each
axis. When a line needs both parities, the first pass reads the original input
and computes the difference `r - l` and the sum `fma(2, l, r - l)`. Later
passes overwrite the two work slots in place.

Synthesis splits the modes by degree along the active axis. For four modes
the paired output slots hold the even and odd contributions `E` and `O`.
The kernel computes `E - O` and then `fma(2, O, E - O)` in place. With just
one odd term, the kernel fuses that term into `E + O` and recovers its partner
with `fma(2, E, -(E + O))`. The reconstructed result can round differently
from a direct sum or difference. Center nodes use only even modes.

## SIMD in the Euler solver

Each field and mode has a contiguous `std::valarray` of cells. The subgrid
uses these arrays for storage and `std::gslice` transfers. Each SIMD lane
processes one cell or face, as in [Kronbichler and Kormann, pp. 9–10](https://arxiv.org/pdf/1711.03590#page=9).
`cell_simd::forEach` runs the same kernel with a one-lane SIMD type for any
remainder. Stencils stop at slab boundaries so a load cannot cross a ghost
layer. The initial-condition callback still receives one position at a time.

The solver computes nodal values, characteristic slopes, positivity limits,
Euler fluxes and DG contributions within each pack. It keeps a single modal
flux per interface for both neighboring cells. A Runge–Kutta increment
buffer holds the directional limiter sums until the flux update overwrites
them. HLLC uses the same sign-bit decisions for scalars and packs, including
a contact speed of negative zero.

## Full-step benchmark

```sh
cmake --build build --target subgrid_benchmark
APEX_DISABLE=1 ./build/subgrid_benchmark --hpx:threads=1 --dump=step.bin
```

Use a Release build. The benchmark resets a periodic 64×64, order-3 HLLC Sod
problem before each sample. It reports the median of seven timed steps after
one warmup. Each step includes the CFL reduction, all three Runge–Kutta
stages, boundary exchanges and limiting. Initialization, the initial limiter
and file output are outside the timer. The optional `--dump` writes the final
interior state as native doubles in field, mode, cell order (4 × 6 × 4096).

## DG benchmark

```sh
cmake --build build --target dg_benchmark
./build/dg_benchmark                    # 2D, order 3, all four types
./build/dg_benchmark 3 4 double         # one cell per call
./build/dg_benchmark 3 4 simd_float     # one native SIMD pack per call
```

Use a Release build. The arguments are dimension, order and type. The type
can be `float`, `double`, `simd_float`, `simd_double`, or `all` (default).
The benchmark initializes inputs once, doubles the iteration count until a
warmup takes at least 5 ms, then reports the median of seven samples in CSV.
The `lanes` column gives the number of cells per call. Timings cover the DG
kernel and its result, excluding subgrid packing. The index column gives
the axis or face, or `-1` when neither applies. Order 1 skips the empty derivative.

On a machine supporting both instruction sets, use separate GCC builds to
compare AVX2 and AVX-512. The default `-march=native` can prefer narrower
instructions even when AVX-512 is available.

```sh
cmake -S . -B build_avx2 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-mno-avx512f
cmake --build build_avx2 --target dg_benchmark
./build_avx2/dg_benchmark 3 4 simd_double
cmake -S . -B build_avx512 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-mprefer-vector-width=512
cmake --build build_avx512 --target dg_benchmark
./build_avx512/dg_benchmark 3 4 simd_double
```
