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

## Euler interface flux

The Sod driver and subgrid benchmark use `EulerStateHLLC` with the
[Einfeldt bounds (equations 24–25)](https://www.clawpack.org/riemann_book/html/Euler_approximate.html#HLLE-Solver).
For the normal velocity `u` and sound speed `a`, the bounds are
`min(uL - aL, uRoe - aRoe)` and `max(uR + aR, uRoe + aRoe)`.
The Roe sound speed includes the velocity jump in every direction.

If both waves move to the same side, the solver returns the upwind physical
flux. Otherwise, it uses HLLE with those same bounds when the contact is
degenerate, lies outside the open wave interval, or has a nonpositive or
nonfinite HLLC pressure estimate. This estimate is the auxiliary pressure
in the flux. It can be negative even when the conserved state has positive
internal energy. Each SIMD lane makes its own choice. The fallback assumes
physical input states and the DG positivity limiter still applies.

## Box traversal

`box.hpp` adapts [astrolib's Box](https://github.com/dmarce1/astrolib/blob/83ba31c46c63c754df45bac99ab05184bcbbadcc/math/Box.hpp)
for row-major storage. For `Box<D, T>`, the coordinate
type defaults to `std::ptrdiff_t`. Each axis includes `lowerBound(d)` and
excludes `upperBound(d)`. Use `span(d)` for one extent, `span()` for all extents,
`volume()` for the product and `contains(point)` for membership. A zero or
negative extent gives an empty box. A zero-dimensional box contains one point.

```cpp
constexpr Box<2> kCells{{-1, 3}, {2, 18}};
static_assert(kCells.volume() == 45);
static_assert(kCells.strides() == Box<2>::Point{15, 1});

std::array<double, kCells.volume()> data{};
forEach(kCells, [&](auto const& i) { data[kCells.flatten(i)] = 1.0; });
forEachSimd<double>(kCells, [&]<typename V>(auto const& i) {
    auto* p = data.data() + kCells.flatten(i);
    if constexpr (std::is_same_v<V, double>) {
        *p *= 2.0;
    } else {
        constexpr auto kAlignment = std::experimental::element_aligned;
        V const x(p, kAlignment);
        (x * 2.0).copy_to(p, kAlignment);
    }
});
```

To visit a sub-box using its parent’s strides, call `forEach(inner, ...)`
and use `outer.flatten(i)` inside the callback.
`box.copyWithReversedAxes(first, last, output)` copies the row-major input to a
separate buffer with the first axis varying fastest.
HDF5 output uses this ordering for cell data. Both HDF5 and XMF label the
modes of each field by consecutive integers starting at zero.

`forEach` varies the last axis fastest. `revForEach` visits the points in reverse.
`forEach(a, b, body)` pairs corresponding points of equal-shaped boxes.
`forEachSimd<8>` calls `body.template operator()<width>(i)` with the first
coordinate of each pack. Each 15-cell row above uses widths 8, 4, 2 and 1.
With `<experimental/simd>`, `forEachSimd<double>` starts at the native width,
selects narrower SIMD types for the remainder and uses `double` for one cell.

Build `box_benchmark` with `cmake --build build --target box_benchmark` and run
`./build/box_benchmark` in Release mode. It checks the output of each kernel
and reports median time per cell over seven samples. The compiler can
auto-vectorize both the scalar loop and the scalar cleanup in the comparison.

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
`kTriangleSize<D,N-1>` entries and is empty at order 1. Codegen enumerates the
powers in increasing total degree, breaking ties lexicographically. For a
lower mode `j` with powers `p`, `DgModeTable<T,D,N>::pairs[axis][j]` gives the
volume index `high` of `p + e_axis` and the limiter factor
`slopeFactor = 1 / (2 * p[axis] + 1)`. The table’s `directionCount[high]`
counts the nonzero powers of that volume mode for the limiter average.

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
uses `std::gslice` for ghost layers and coordinate planes. It copies the
interior into each padded grid in contiguous blocks, using the padded
axis and its stride to determine the block length and spacing.

Each SIMD lane processes one cell or face, as in
[Kronbichler and Kormann, pp. 9–10](https://arxiv.org/pdf/1711.03590#page=9).
The solver calls `forEachSimd` on the interior box and each axis’s interface
box. It restarts at native width on each row, using smaller packs and a
plain scalar for any remaining single cell. For a width of 63 and an
eight-lane native type, the row ends with packs of 4 and 2 and one scalar.
Face `i` separates cells `i - e_d` and `i` along axis `d`. Both cells are
addressable in the box padded by one ghost layer on each side of that axis.
The initial-condition callback still receives one position at a time.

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
