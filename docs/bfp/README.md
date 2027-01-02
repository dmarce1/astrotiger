# bfp

Header-only C++17 block floating point for CPUs and CUDA. A `bfp::block<N>` holds
**N signed 32-bit mantissas and one signed 16-bit exponent**. Lane `i` represents
`mantissa[i] * 2^exponent`. Any positive compile-time width that fits in memory
is allowed. The default is 32.

The [double-unpack benchmark](unpack/README.md) compares processing
one and two blocks per iteration. At width 32 on MrCharlie, unrolling
reduced time per value by 17.10% against the current assembly loop and
9.35% against intrinsics. This experiment is opt-in.

The [three-way AVX-512 benchmark](optimized_assembly/README.md)
compares the optimized assembly backend with the original assembly and
Intel intrinsics on MrCharlie. Across eight widths and ten arithmetic
operations the optimized backend took 15.28% less time than the original
assembly and 10.45% less than intrinsics by geometric mean. The assembly
path remains opt-in. The [earlier comparison](assembly/README.md)
also includes native floats and doubles.

The [inlining benchmark](inline/README.md) compares the hybrid
with inlined SIMD reductions against float, double and the frozen hybrid
at `2d4d9bd`. Across eight widths and ten arithmetic operations, hybrid
speedups over that baseline were 1.12× on AVX2, 1.30× on 256-bit AVX-512VL
and 1.20× on AVX-512. Width-100 AVX-512 block multiplication went from
25.3% slower in the [previous comparison](direct/README.md) to 4.0%
faster in the [three rotated rounds](inline/README.md#width-100-block-multiplication).

The [earlier 1,024-value MrCharlie benchmark](l1/README.md) compares all three BFP
policies with float and double. Each build ran first, second and third once.
The [nine raw CSVs](l1/runs/) give three-run medians for
[AVX2](l1/avx2.csv), [256-bit AVX-512VL](l1/vl.csv) and
[AVX-512](l1/avx512.csv). The [4,096-value study](hybrid.md)
covers the same 112 width and operation pairs per format and build.
The [earlier three-way comparison](formats.md) also covers CUDA
on MrCharlie and Queen Bee.

```cpp
#include <array>

#include <bfp/bfp.hpp>

int main() {
    std::array<double, 3> a{1.0, -2.5, 0.125};
    bfp::block<3> x(a);
    x *= 2;
    x /= 0.5f;
    auto y = 0.25 * x;
    auto floats = y.to_array<float>();
    auto doubles = static_cast<std::array<double, 3>>(y);
    return floats[1] == -2.5f && doubles == a ? 0 : 1;
}
```

Use `block<N>::load(ptr)` and `x.store(ptr)` for contiguous arrays of N floats
or doubles. Both directions accept unaligned data. Blocks of equal width support
elementwise `+`, `-`, `*`, `/` and compound assignments. Multiplication accepts
a scalar on either side. Division accepts a scalar denominator. Scalars may be
float, double or integral. Arithmetic normalizes each result separately.

## CPU arithmetic policies

| Type | Block `+`, `-`, `*` | Block `/` and scalar `*`, `/` |
| --- | --- | --- |
| `bfp::block<N>` (default) | Binary64 | Binary64 |
| `bfp::integer_block<N>` | Integer | Integer |
| `bfp::hybrid_block<N>` | Integer | Binary64 |

Use `bfp::hybrid_block<N>` for the split measured in the
[five-way MrCharlie comparison](l1/README.md). Operators select kernels
at compile time and keep the same mantissas and exponent in memory. A block
multiplier and a scalar of the same value can give different results near a
rounding boundary. Use the integer policy when exact rounding matters for
every arithmetic operation on represented inputs.

The integer and hybrid policies require compiler support for unsigned 128-bit
integers. Their integer kernels use AVX-512F and VL where available, with
AVX-512CD for integer block division. Other CPUs use integer loops.
Conversion to and from floating-point arrays stays unchanged.
Recompile consumers after upgrading because the block template now has a
defaulted backend parameter.

The [earlier integer experiment](integer.md) explains the arithmetic
and the cost of normalization and exact division.

### Choosing a hybrid implementation

- `bfp::hybrid_block<N>` keeps the original C++ implementation, including
  Intel intrinsics on supported x86 targets.
- `bfp::asm_hybrid_block<N>` uses [GNU inline assembly](../../include/bfp/asm_wide.hpp)
  in AT&T syntax on x86-64 with AVX-512F, VL, DQ and BW enabled. Width 1
  uses C++ hybrid operations. Widths 2 and 3 use assembly for float
  conversions and scalar scaling. Widths 4–128 use the full assembly
  backend with up to 16 ZMM registers for widened mantissas. Larger
  widths, other targets and 256-bit builds use the fallback below.
  The dedicated benchmark requires full-width AVX-512.
- `bfp::simd_hybrid_block<N>` selects the [portable SIMD implementation](../../include/bfp/simd_vectors.hpp)
  when built with `-DBFP_EXPERIMENTAL_SIMD` (CMake option
  `-DBFP_EXPERIMENTAL_SIMD=ON`) and a standard library providing
  [`<experimental/simd>`](https://gcc.gnu.org/onlinedocs/gcc-13.3.0/libstdc%2B%2B/api/a01637.html).
  It uses native vectors with scalar tails. This is also the assembly
  fallback when enabled. Otherwise these aliases fall back to the
  original C++ hybrid, or to `bfp::block<N>` when the hybrid is unavailable.

Selection is compile-time. Build for the target CPU and keep flags consistent
across translation units. The booleans `bfp::avx512_asm_available` and
`bfp::experimental_simd_available` describe the build. The assembly flag
does not check the block width or the running CPU.

### Writing into an existing block

The hybrid kernels can write the rounded mantissas directly to the destination.
Use the assignment methods when you already have output storage. For example,
with `bfp::hybrid_block<64>` inputs `a` and `b` and destination `out`,

```cpp
out.assign_product(a, 1.625f);
out.assign_sum(a, b);
out.assign_difference(a, b);
out.assign_product(a, b);
out.assign_quotient(a, b);
```

`out.assign(ptr)` packs an array of floats or doubles. Scalar multipliers and
divisors can be integers, floats or doubles. The destination may be either
input, including both at once. Compound assignments use these same methods.
Invalid inputs or exponent overflow leave the destination unchanged.
Value-returning expressions still work, though assigning their result to an
existing object can require a temporary.

The SIMD reductions use up to four independent maxima. The widened intermediate
lanes in block arithmetic are still needed until the shared shift is known.
The block size, exponent range and rounding rules are unchanged.

## Numerical behavior

- The largest absolute mantissa normally lies in [2³⁰, 2³¹ − 1]. The sign range
  is symmetric. Quantization rounds to nearest, ties to even, including the
  carry into the next exponent. Zero blocks use exponent zero.
- A single large lane sets the precision for the whole block. Values at or
  below half a quantization step can become zero. For example, packing
  `{1.0, 0x1p-32}` gives `{1.0, 0.0}`.
- The default policy uses binary64 intermediates and separate integer exponent
  arithmetic. Scalar division takes one reciprocal of a normalized fraction
  before multiplying the lanes. Large integers first convert to binary64.
  Rounding near an exact halfway case can therefore differ from exact rational
  arithmetic. Keep IEEE default rounding and gradual underflow enabled.
  Avoid fast-math options.
- The exponent can exceed the range of a double. At the lower exponent limit
  mantissas round gradually toward zero. At the upper limit an unrepresentable
  result throws `std::overflow_error`. A nonfinite input or zero denominator
  throws `std::domain_error`. Converting back to float or double can overflow
  to infinity or underflow to zero.
- The host object owns its storage. On the tested x86-64 ABI its size is
  `4*N + 4` bytes including two bytes of padding. Binary block operations can
  use N temporary 64-bit values. For very large N allow sufficient stack space.
  Treat the public fields as the normalized representation when setting them
  directly.

## CPU build and measurements

Add OctoII’s `include/` directory to the include path and use `<bfp/bfp.hpp>`.
CMake consumers can include [`cmake/bfp.cmake`](../../cmake/bfp.cmake) and
link the interface target `bfp`. SIMD selection is at compile time. AVX2 and AVX-512 builds use packed conversions and integer peak reduction.
Other targets use portable loops. Compile for the CPU where the binary will run.
Run the commands below from the OctoII repository root.

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoii_bfp.XXXXXXXX)
cmake -S benchmark/bfp -B "$build" -DCMAKE_BUILD_TYPE=Release -DBFP_NATIVE=ON
cmake --build "$build"
ctest --test-dir "$build" --output-on-failure
"$build/bfp_bench"
# Five-way comparison on hosts with unsigned 128-bit integer support
"$build/bfp_integer_bench"
```

For the optional four-format benchmark, see the [baseline extraction and
reproduction instructions](direct/README.md#reproduction).

The CPU benchmarks use the largest number of complete blocks that fits
in 1,024 values. Native arrays have the same length. This limits two
double inputs and one output to 24 KiB. Every data array starts on a
4 KiB boundary. Run
`"$build/bfp_integer_bench" --check-layout` to verify the buffers without timing.
The timers run the same calibrated batch for at least 6 ms before recording
each sample. To combine repeated five-way runs, use
`python3 benchmark/bfp/median.py cpu1.csv cpu2.csv cpu3.csv > median.csv`.

On an AVX-512F+VL host, add `-DBFP_AVX512VL256=ON` to the native CMake
build above for 256-bit kernels. The option also sets the compiler's vector
width preference. For header-only use, define `BFP_AVX512VL256` consistently
across translation units and use the [matching compiler flags](hybrid.md#reproduction).

Use `-DBFP_SCALAR=ON` to disable explicit SIMD and GCC/Clang vectorization.
For a three-way comparison on an AVX-512 machine with GCC, run
`bash benchmark/bfp/compare.sh` from the project root. See [measurements](results.md)
for flags, sample sizes and timings.

## CUDA

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoii_bfp_cuda.XXXXXXXX)
cmake -S benchmark/bfp -B "$build" -DCMAKE_BUILD_TYPE=Release -DBFP_CUDA=ON \
    -DCMAKE_CUDA_ARCHITECTURES=80
cmake --build "$build" --target bfp_cuda
"$build/bfp_cuda"
"$build/bfp_cuda" --bench
```

Set the architecture for the target GPU. Include `<bfp/cuda.cuh>` in a CUDA
translation unit. In `bfp::gpu::view<N>{mantissas, exponents}` both pointers
are device pointers. The buffers hold `count*N` consecutive int32 values
in block order and `count` int16 exponents. This layout uses exactly
`4*N + 2` bytes per block, without per-block padding.

The asynchronous functions below return `cudaError_t` and accept an optional
stream as the last argument. Supply disjoint input and output buffers.
Initialize one device `unsigned` status word to zero before a batch. After
synchronizing, check its bit flags `bfp::gpu::domain` and
`bfp::gpu::overflow`. Each invalid output block is zeroed.
See the [CUDA test and benchmark](../../tests/bfp/device.cu) for a complete example.

```cpp
// input and output point to count*N device floats or doubles.
// a and b are distinct bfp::gpu::view<N> objects with separate storage.
bfp::gpu::pack(input, a, count, status);
bfp::gpu::multiply(a, 3, b, count, status);
bfp::gpu::divide(b, 0.75, a, count, status);
bfp::gpu::unpack(a, output, count);
```

For elementwise block operations use `add(a,b,out,count,status)`, `subtract`,
`multiply` or `divide` in the same namespace. Small widths use subgroups
of a warp. Wider blocks stripe consecutive chunks across 32 threads.
The reduction operates on the required integer shifts, using hardware
warp maxima on SM 8.0+ and shuffle reductions on earlier targets.

## Prior work

[XMOS XMath](https://www.xmos.com/documentation/XM-015059-UG/pdf/lib_xcore_math_v3.0.0.pdf#page=5)
uses shared exponents and vector processing of signed 32-bit mantissas.
[Kohl, McCormick and Tamstorf](https://arxiv.org/abs/2307.00124) examine
intermediate precision, normalization and recomputation in BFP algorithms.
[NVIDIA's programming guide](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html)
describes warp reductions and shuffle semantics. These references informed
the design. The 32/16 representation and the API here are specific to this library.
