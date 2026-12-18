# astrotiger

Build with GCC 13 or newer, CMake, HPX and HDF5 (C and C++). Set `HPX_DIR` to
the directory containing `HPXConfig.cmake` if HPX is outside the CMake search path.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
ctest --test-dir build -R '^Dg' --output-on-failure
```

The build generates the DG kernels in the build tree. The tests check orders 1–4
in one, two and three dimensions using independent Legendre polynomials and
Gauss nodes, including mixed modes, weak derivatives, face traces, lifts,
constant flux cancellation, basis conversions and Lobatto face indexing.
The subgrid tests also exercise HPX boundary exchanges, limiting and
Runge–Kutta stepping.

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

The generated header `dg_transforms.hpp` provides operators for dimensions
`D = 1…3` and orders `N = 1…4`. The modal basis consists of products of Legendre
polynomials with total degree less than `N`. Inputs and outputs use
`std::array`. Choose `float` or `double` for one cell, or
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

The `InPlace` calls take a mutable `std::array` and return a reference to
that same array. Bind the result with `auto&` or `auto const&` to avoid copying
the whole array. The compact representation starts at index zero and uses
the same graded order as the value-returning calls.

| Call | Array length | Result |
| --- | --- | --- |
| `dgAnalyzeInPlace<T,D,N>(data)` | `kSquareSize<D,N>` | First `kTriangleSize<D,N>` volume modes |
| `dgAnalyzeDerivativeInPlace<T,D,N>(axis, data)` | `kSquareSize<D,N>` | First `kTriangleSize<D,N-1>` lower modes, none at order 1 |
| `dgSynthesizeInPlace<T,D,N>(data)` | `kSquareSize<D,N>` | All entries become nodal values |
| `dgTraceInPlace<T,D,N>(face, data)` | `kTriangleSize<D,N>` | First `kTriangleSize<D-1,N>` face modes |
| `dgTraceInverseInPlace<T,D,N>(face, data)` | `kTriangleSize<D,N>` | All entries become volume modes |

After a contraction only the indicated prefix contains results. The array
size stays the same. Before expansion only the input prefix needs initialization.
For example, this projects the nodal data onto the total-degree basis and
evaluates the projection on the original grid.

```cpp
std::array<double, kSquareSize<3, 4>> data{};
data[0] = 1.0;
auto const& modes = dgAnalyzeInPlace<double, 3, 4>(data);  // First 20 of 64 entries
double const mean = modes[0];
dgSynthesizeInPlace<double, 3, 4>(data);  // Overwrites the modes
```

For Gauss–Legendre, the generator places even modes at the low end of each
line and odd modes at the high end. Analysis folds each reflected Gauss pair using `r - l`
and `fma(2, l, r - l)`. Each parity block has at most two rows. Saving one
result until the second dot product finishes preserves the FMA order without
factoring the block. Synthesis combines the even and odd contributions
from the center out so a single odd mode survives to its last use. With one
odd term the kernel fuses it into `E + O` and recovers the other node with
`fma(2, E, -(E + O))`. This reconstruction can round differently from a
direct difference.

The volume kernels read one line before overwriting it, as in
[Kronbichler and Kormann, §3.1](https://arxiv.org/pdf/1711.03590#page=11).
In 3D the two inner passes run together on each plane up through order 3.
Order-3 analysis and weak derivatives process the two outer planes before
the center. Three intermediate values per plane stay in local variables
because their slots lie outside the retained modes. A compiler barrier on
the array limits how many results GCC keeps live across planes.

At order 4 each inner pass gets its own loop so the compiler can reuse
weights across planes. During order-4 synthesis in 3D, modes constant along the first
axis are stored once in the last plane and consumed there last.

The first axis reads or writes graded order directly. The generator orders
the lines to avoid overwriting unread inputs and saves individual values
to break cycles. Trace writes in ascending mode order and lift in descending
order. The value-returning analysis and derivative calls still need a
node-sized workspace to preserve their inputs.

### Basis changes

| Call | Input | Output |
| --- | --- | --- |
| `dgLegendreToBernstein<T,D,N>(modes)` | Volume modes | Tensor Bernstein control net |
| `dgBernsteinToLegendre<T,D,N>(net)` | Tensor Bernstein control net | Volume modes |
| `dgLegendreToTaylor<T,D,N>(modes)` | Volume modes | Taylor coefficients |
| `dgTaylorToLegendre<T,D,N>(coefficients)` | Taylor coefficients | Volume modes |

Append `InPlace` to the function name to transform the same array and return it
by reference. Both in-place Bernstein directions use `kSquareSize<D,N>` slots.
The Legendre coefficients occupy the first `kTriangleSize<D,N>` slots.
Taylor uses only `kTriangleSize<D,N>` slots in both directions.

The Bernstein basis uses degree `N-1` in each coordinate, with
`t = (x + 1) / 2` on the reference cell. Control points run in tensor order,
last axis fastest. A Legendre polynomial round-trips through this net. For
an arbitrary net, the inverse returns the L² projection onto total degree
less than `N`. In 3D at order 4 this retains 20 of the 64 tensor modes.
Codegen forms the [Legendre–Bernstein matrices](https://doi.org/10.1016/S0377-0427(00)00376-9)
once per generated transform and uses [reflection symmetry](https://doi.org/10.1016/j.amc.2007.09.050)
to split each line into even and odd parts.

Taylor uses the same graded indices as Legendre. The coefficient of
`x^α` is the derivative at the reference-cell center divided by `α!`.
Codegen expands the [Legendre recurrence](https://dlmf.nist.gov/18.9#i)
and emits just the nonzero terms. Lower degrees consume higher ones
before overwriting them. At orders 1 and 2 the conversion is the identity.

### Gauss–Lobatto volume and faces

Pass `Quadrature::gaussLobatto` as a fourth template argument to
`dgAnalyze`, `dgSynthesize`, `dgAnalyzeDerivative`, their in-place forms,
or `getQuadraturePoint`. The default remains `Quadrature::gaussLegendre`.
For either rule, `kNodeSize<D,N,rule>` gives the nodal buffer length.
Gauss–Legendre has `N` nodes per axis. Gauss–Lobatto has `N+1`, including
both endpoints, giving the same [degree of exactness](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Schaal_et_al_2015.pdf#page=21)
of `2*N-1`. The modal and weak derivative prefixes keep their original sizes.

One synthesis fills the cell and all faces. Use
`dgLobattoFaceIndex<D,N>(face, j)` to read the `j`th tangential point directly
in that array. Tangential axes keep their original order. Edges and corners
share storage across faces. For 3D order 4, the 125 volume entries already
include all six sets of 25 face values.

```cpp
constexpr auto kRule = Quadrature::gaussLobatto;
std::array<double, kNodeSize<3, 4, kRule>> data{};
data[0] = 1.0;  // Set the constant Legendre coefficient.
auto const& nodes = dgSynthesizeInPlace<double, 3, 4, kRule>(data);
double const plusX = nodes[dgLobattoFaceIndex<3, 4>(1, 12)];
```

Read face values before reusing the array for analysis. The generator
uses signed sums for the endpoint factors `P_k(±1)`. On the five-node rule
it evaluates the center node before overwriting its even inputs. In 3D the two
inner passes use separate loops at widths four and five, reusing weights
across planes. Modal trace and lift are independent of quadrature.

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
Euler fluxes and DG contributions within each pack. Outside the limiter,
it loads modal data one field at a time. Traces go directly into the face
node array, where synthesis expands them in place. The Riemann flux
overwrites each consumed left face state. Analysis then projects those
fluxes in place. Both neighboring cells share the resulting modal flux.
The volume flux array doubles as the weak derivative workspace. A Runge–Kutta
increment buffer holds the directional limiter sums until the flux update
overwrites them. HLLC uses the same sign-bit decisions for scalars and packs, including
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
./build/dg_benchmark 3 4 simd_double in_place
```

Use a Release build. The arguments are dimension, order and type. The type
can be `float`, `double`, `simd_float`, `simd_double`, or `all` (default).
The benchmark initializes inputs once, doubles the iteration count until a
warmup takes at least 5 ms, then reports the median of seven samples in CSV.
The `lanes` column gives the number of cells per call. Timings cover the DG
kernel and its result, excluding subgrid packing. The index column gives
the axis or face, or `-1` when neither applies. Order 1 skips the empty derivative.

Append `in_place` to time the reference-returning operators. The benchmark
refills eight independent arrays outside each timed batch. The reported
time includes one pair of clock reads per eight calls, which can be
significant for small orders. The default measures value-returning operators
with a single input reused across calls.

Append `new` to run the Bernstein, Taylor and Gauss–Lobatto operators.
The [reference timings](benchmark/results/dg_transforms_3900x.csv) cover
all dimensions, orders, types, derivative axes and both calling conventions.
The value-only `dgSynthesizeLobattoSeparateFaces` comparison computes the
volume and also materializes every face using trace and lower-dimensional
synthesis. Compare it with `dgSynthesizeLobatto`, which computes the same
points once and leaves them in the volume array. Neither timing includes
a subsequent flux calculation.

The 2026-12-18 run used one AMD Ryzen 9 3900X core (logical CPU 11),
GCC 15.2, Release `-O3 -DNDEBUG -march=native`, and AVX2. The table gives
median **ns per cell** in 3D with four double-precision cells per pack.
The first six time columns use the in-place calls. The final two use the
value-returning calls to compare a single Lobatto synthesis with a volume
synthesis plus six separate face evaluations. Timing and call overhead
dominate the identity transforms at low orders.

| Order | Legendre → Bernstein | Bernstein → Legendre | Legendre → Taylor | Taylor → Legendre | Lobatto analysis | Lobatto synthesis | Single call | Separate faces |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.737 | 0.733 | 0.727 | 0.740 | 1.266 | 1.262 | 0.503 | 2.765 |
| 2 | 1.540 | 1.987 | 0.927 | 0.924 | 3.653 | 2.563 | 2.577 | 9.104 |
| 3 | 4.377 | 4.606 | 1.611 | 1.242 | 9.395 | 9.161 | 9.836 | 42.325 |
| 4 | 12.111 | 12.555 | 2.012 | 1.979 | 20.349 | 20.033 | 20.056 | 70.672 |

Reproduce the sweep on a single CPU by adjusting the CPU number as needed.

```sh
for d in 1 2 3; do
    for n in 1 2 3 4; do
        taskset -c 11 ./build/dg_benchmark "$d" "$n" all new
        taskset -c 11 ./build/dg_benchmark "$d" "$n" all in_place new
    done
done | awk 'NR == 1 || !/^dimensions,/' > dg_transforms.csv
```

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
