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
and returns a `std::array`. Choose `T = double` for one cell or
`T = std::valarray<double>` for a batch of cells.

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

Analysis and weak derivatives pair the Gauss nodes at `-x` and `+x` along
one axis at a time. When several modes share a sum or difference, the generated
code computes it once. The first pass preserves the input. Later passes update
the work buffer in place with `r = r - l` followed by `l = fma(2, l, r)`.
The reconstructed sum can round differently from a direct addition.

Synthesis splits the modal coefficients by degree along each axis. For four
modes the two output slots at `-x` and `+x` hold the even and odd contributions
`E` and `O`. The kernel forms `E - O` and then `fma(2, O, E - O)` in place.
For three modes it computes `E` once and fuses the linear term into both
outputs with opposite signs. A center node needs only the even contribution.

With `<experimental/simd>`, the parity kernels process batches of float or
double cells in SIMD packs to avoid a full array for each intermediate.

## DG benchmark

```sh
cmake --build build --target dg_benchmark
./build/dg_benchmark             # 2D, order 3, 4096 cells per valarray
./build/dg_benchmark 3 4 0       # 3D, order 4, scalar double
./build/dg_benchmark 2 3 256     # 2D, order 3, 256 cells per valarray
```

Use a Release build. The optional arguments are dimension, order and batch size.
The benchmark uses HPX's allocator target when available. It initializes the
inputs once, doubles the iteration count until a warmup takes at least 5 ms,
then reports the median of seven samples in CSV. Times include creation and
destruction of returned arrays and temporary storage. The index column gives
the axis or face, or `-1` when neither applies. Order 1 skips the empty derivative.

On a machine supporting both instruction sets, use separate GCC builds to
compare AVX2 and AVX-512. The default `-march=native` can prefer narrower
instructions even when AVX-512 is available.

```sh
cmake -S . -B build_avx2 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-mno-avx512f
cmake --build build_avx2 --target dg_benchmark
./build_avx2/dg_benchmark 3 4 4096
cmake -S . -B build_avx512 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-mprefer-vector-width=512
cmake --build build_avx512 --target dg_benchmark
./build_avx512/dg_benchmark 3 4 4096
```
