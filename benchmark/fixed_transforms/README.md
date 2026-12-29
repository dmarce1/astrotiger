# Reusing products and flux rows in lepton transport

The local Optimizations project (valarray revision `bf4e858`) shares inputs
across fixed linear operators. Its DG experiments also show how summing
even and odd modes separately changes rounding and can overflow. Here two
kinds of reuse preserve the order of each sum.

## Opposite face lifts

Both contributions use the same projected face polynomial. Mode k has
lift weight `(k + 1/2) P_k(s)` at endpoint s. By [DLMF Table 18.6.1](https://dlmf.nist.gov/18.6#T1),
`P_k(-s) = (-1)^k P_k(s)`. Compute the outgoing product once and negate
it for incoming odd modes. Keep the Courant multiplication afterwards.
Update the donor first, including when it is its own neighbor.
The existing graded line map supplies the offsets. Choosing the axis
outside the sign loop makes the Lobatto face stride constant.

[Kronbichler and Kormann, §3.3, equation (8)](https://arxiv.org/pdf/1711.03590#page=13)
use symmetry for small DG matrices. Here each volume mode takes only one
face coefficient. The sign identity for rounded products assumes
round-to-nearest. The comparison uses finite input and disables implicit
multiply-add contraction.

## Repeated angular components

In `m2Flux`, `m3Flux` and `m4Flux`, permutations of one tensor component
give the same value. For example, the y flux of the x dipole and the x
flux of the y dipole both use the same pressure entry. Following the
compact storage principle of [Schatz et al.](https://arxiv.org/abs/1301.7744),
one row holds all quadrature points of each distinct component. The
compile-time map uses the Cartesian powers after appending the directional
index. Store the first permutation and let the other consumers read its row.

| Rank | 2D before | 2D after | 3D before | 3D after |
|---|---:|---:|---:|---:|
| M1 | 8 | 8 | 12 | 12 |
| M2 | 18 | 14 | 27 | 18 |
| M3 | 32 | 23 | 48 | 30 |
| M4 | 50 | 34 | 75 | 45 |

The M1 pressure calculation can round permutations differently. M1 and
1D keep every row. One row uses `8 * (order + 1)^dimensions` bytes.
For 3D M4 order 4, the flux array shrinks from 75,000 to 45,000 bytes.
This counts only that array. Compiler spills, call frames and solution
storage also contribute to total stack use.

## Reproduction

Use a C++23 compiler on a reserved CPU from the repository root.
The baseline uses the original header, changing only the class name.
The two versions share closure objects and transport compiler flags.

```bash
export TMPDIR=/var/tmp
out=$(mktemp -d "$TMPDIR/octoii_lifts.XXXXXXXX")
git show 38b8665a2ef19a27798c10a933fd385580f522b6:include/lepton_dg.hpp |
    sed 's/StreamingDG/ReferenceDG/g' > "$out/reference.hpp"
flags=(-std=c++23 -march=native -DNDEBUG -fno-fast-math -ffp-contract=off
       -ffunction-sections -fdata-sections -Iinclude -Iinclude/third_party -Isrc -I"$out")
for src in m2_closure m3_closure m3_slab m4_closure m4_slab; do
    g++ "${flags[@]}" -O1 -DOCTOII_M2_LATITUDES=64 -DOCTOII_M3_LATITUDES=64 \
        -DOCTOII_M4_LATITUDES=64 -c "src/$src.cpp" -o "$out/$src.o"
done
g++ "${flags[@]}" -O3 -fstack-usage -Wl,--gc-sections \
    benchmark/fixed_transforms/lepton.cpp "$out"/*.o -o "$out/transport"
"$out/transport"
"$out/transport" --time > "$out/timing.csv"
```

The driver checks both face orientations on every axis against two public
`dgLift` calls, including unit columns, signed zeros, subnormals, large
values, random inputs and exact aliasing. It compares every flux lookup
with the original functions using independent tensor entries. The full
step test compares every returned field and mode on periodic meshes at
widths one, two and the benchmark width, with one, two and three substeps
in sequence. Width two exercises the limiter. Seed 42 fixes the inputs.

Timing covers a call to `StreamingDG::advance` with one SSPRK(3,3) substep
including all three stages, limiting, closures and final admissibility.
Every timed run is compared bitwise with the first reference result.
Validation, allocation and resets are outside the timer. Execution
order alternates for two warmup pairs and 16 recorded pairs. M1 uses small
random perturbations. Higher ranks use an x-directed pencil with spatially
varying density and analytic boundary closure. General entropy inversions
can change the fraction of time spent on transport.

## MrCharlie results, December 29, 2026

On an Intel Xeon Gold 5118 with GCC 13.3, strict comparison passed for
9,528 paired lifts, 2,268 flux entries and 153 paired advances. Two
LeptonTransport tests extracted from `tests/test_pairs.cpp` passed as
well, covering periodic refinement, controls and conservation.

Timing used one pinned thread with its sibling reserved on a shared host.
The two time columns report medians in nanoseconds per cell per advance.
Speedup is the median of the paired old/new ratios. Wins count pairs in
which the new code took less time. Small differences can reflect noise.
The last two columns give GCC `-fstack-usage` bounds in bytes for `modal`
alone. They exclude callees and grid storage.

| Moments | D | DG order | Old ns | New ns | Speedup | Wins | Old frame B | New frame B |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M1 | 1 | 2 | 472.7 | 473.1 | 0.999× | 6/16 | 256 | 256 |
| M1 | 1 | 3 | 708.8 | 718.8 | 0.985× | 1/16 | 448 | 448 |
| M1 | 1 | 4 | 925.6 | 923.8 | 1.002× | 10/16 | 512 | 512 |
| M1 | 2 | 2 | 2,411.8 | 1,825.0 | 1.320× | 16/16 | 1248 | 1232 |
| M1 | 2 | 3 | 4,742.4 | 3,529.1 | 1.343× | 16/16 | 2080 | 2016 |
| M1 | 2 | 4 | 6,744.5 | 6,148.8 | 1.102× | 16/16 | 3072 | 3072 |
| M1 | 3 | 2 | 8,549.4 | 5,140.3 | 1.663× | 16/16 | 4096 | 4064 |
| M1 | 3 | 3 | 19,481.4 | 14,918.7 | 1.306× | 16/16 | 9216 | 9312 |
| M1 | 3 | 4 | 36,762.3 | 32,676.3 | 1.124× | 16/16 | 18048 | 17760 |
| M2 | 2 | 2 | 7,991.4 | 7,172.1 | 1.114× | 16/16 | 2592 | 2272 |
| M2 | 3 | 2 | 28,252.6 | 21,436.4 | 1.319× | 16/16 | 8576 | 6624 |
| M3 | 2 | 2 | 14,055.1 | 12,619.2 | 1.110× | 16/16 | 4256 | 3552 |
| M3 | 3 | 2 | 50,365.7 | 37,587.4 | 1.338× | 16/16 | 14784 | 10848 |
| M4 | 2 | 2 | 13,848.3 | 11,391.9 | 1.216× | 16/16 | 6400 | 5216 |
| M4 | 3 | 2 | 55,257.0 | 36,250.4 | 1.525× | 16/16 | 22784 | 16288 |
| M4 | 3 | 3 | 163,875.5 | 114,594.9 | 1.430× | 16/16 | 52640 | 37376 |
| M4 | 3 | 4 | 246,012.9 | 206,837.5 | 1.188× | 16/16 | 102176 | 71968 |

All 224 multidimensional pairs improved. Median paired speedups ranged
from 1.10× to 1.34× in 2D and from 1.12× to 1.66× in 3D. The 1D cases
were close to even, with order 3 about 1.5% slower. The largest modal
frame fell by 30,208 bytes. Only the 3D M1 order 3 frame grew, by 96 bytes.
These are transport timings for the stated inputs, with no distributed
driver or communication in the measurement.
