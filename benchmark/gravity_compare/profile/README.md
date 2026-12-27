# MrCharlie FMM profile

**The cost is in the repeated multipole-to-local (M2L) contractions.**
At 64³ the periodic wave spent 92.8% of its solve in M2L and the isolated
sphere spent 90.0%. The periodic root Ewald contraction took 3.34 µs.
The high periodic cost comes from how many boxes interact and how much
arithmetic we do for each pair.

[Profile output](mrcharlie.txt) · [Original comparison](../README.md) · [Solver](../../../src/gravity_fmm.cpp)

## Where the time goes

The host was shared on December 26, 2026. The single-threaded run used
MrCharlie CPU 18 with sibling 42 reserved, GCC 13.3, double precision,
`-O3 -DNDEBUG -march=native` and the same eleven production inputs as
the quiet run. These are single diagnostic observations. Use the
[earlier quiet runs](../summary.csv) for absolute performance and
repeat paired measurements in a quiet window before adopting a change.

| Boundary | Grid | Active M2Ls | M2L share | Leaf share | µs per active M2L |
| --- | ---: | ---: | ---: | ---: | ---: |
| periodic | 16³ | 4,160 | 55.3% | 37.9% | 2.74 |
| isolated | 16³ | 3,984 | 68.5% | 22.1% | 3.07 |
| periodic | 32³ | 337,472 | 92.5% | 6.6% | 2.75 |
| isolated | 32³ | 72,624 | 85.8% | 10.9% | 2.81 |
| periodic | 64³ | 3,003,968 | 92.8% | 6.4% | 2.78 |
| isolated | 64³ | 787,440 | 90.0% | 8.1% | 2.81 |

The cost per active translation is similar for both boundaries on the
large grids. A centered sphere leaves many source boxes empty. The wave
fills the cube, and each target interacts with sources across the periodic
faces. At 64³ the wave has 3.8× as many active translations.

Independent instruction-pointer sampling of the **unmodified solver**
put 7,931 of 9,081 periodic samples (87.3%) and 2,097 of 2,470 isolated
samples (84.9%) on [lines 178, 179 and 181](../../../src/gravity_fmm.cpp#L178-L181).
These lines advance the source loop, fetch a 16-bit Green index and
accumulate a short row. Inlining attributes some samples to the caller
in the function histogram. The source locations include all uses of
`contract`, including local shifts. The phase timers measure M2L separately.

The production row lengths range from 1 to 13. They are shortest for
low target ranks, which have the most source terms. For example, the
scalar output accumulates 170 terms in input order. In the separately
emitted 3D contraction functions the static disassembly contains 18 scalar,
16 two-lane and 45 four-lane FMA instructions, with no eight-lane FMA
there. The hot instruction list also shows indexed loads and scalar FMAs.
Static counts do not weight instructions by how often they execute.

## What the two prototypes show

M2L milliseconds from the same instrumented traversal are below.
Both experiments batch eight sibling targets. The second also generates
constant Green and moment indices. Occupancy counts active source lanes
in nonempty SIMD batches. Scalar exterior work is included in the time.

| Boundary | Grid | Occupancy | Original | Siblings | Siblings + fixed slots |
| --- | ---: | ---: | ---: | ---: | ---: |
| periodic | 16³ | 100.0% | 11.38 | 3.47 | 2.66 |
| isolated | 16³ | 13.0% | 12.23 | 14.79 | 14.09 |
| periodic | 32³ | 100.0% | 929.04 | 265.42 | 200.67 |
| isolated | 32³ | 21.0% | 204.43 | 252.30 | 210.07 |
| periodic | 64³ | 100.0% | 8362.60 | 2391.86 | 1838.22 |
| isolated | 64³ | 32.6% | 2210.67 | 1941.36 | 1522.79 |

All six fields per variant had **zero maximum absolute potential
difference** from the unmodified solver, including ghosts. All levels
preserved the number of active translations. The relative L₂ errors for
both fields agree with the previous comparison within the reporting
tolerance. These checks cover the two analytic sources only.

* **Periodic.** All lanes are useful. The generated kernel emits 5,794
  eight-lane FMAs and increases executable text by 53,092 bytes over
  the indexed sibling build. At 64³ the observed total solve times were
  9.01, 3.10 and 2.57 seconds respectively. Leaf evaluation takes 25%
  of the last run. The indexed sibling symbol filter found no separate
  FMA sites, so its static instruction mix is undetermined.
* **Isolated.** At 64³ only 723,536 of 2,217,856 SIMD lanes carry active
  sources. Another 63,904 translations use the exterior fallback. Total
  solve times were 2.46, 2.25 and 1.83 seconds. At both smaller widths
  the original loop finished first. Dense sibling packets need a sparse
  alternative before general use.

**Recommendation.** Keep the tabulated Green tensors. Test the generated
sibling path first for dense periodic levels. For sparse targets, compare
a fallback based on the number of live lanes with CosmicTiger's strategy
of packing active sources. Validate the switching rule on asymmetric
sources and check reciprocity before changing production.

The bigger opportunity is reducing work at matched force accuracy.
Sweep expansion degree and opening distance together while using the
same truncation for both directions of every pair. Degree eight would
require 1,464 products per M2L versus 5,794 at degree twelve. Its error
is unmeasured here. Also consider combining repeated periodic offsets
at eight boxes per axis. There are only 57 distinct near parents after
wrapping, giving $57 \times 8 - 93 = 363$ distinct far sources. That
could eliminate 147,456 contractions at this level, 44% of all M2Ls
on 32³ but just 4.9% on 64³. This would require more kernel storage.

## Why there is so much work

Each 3D box stores 170 moments. There are $a_r=2r+1+[r=2]$ independent
coefficients of rank $r$ including the full Hessian and
$C(r)=(r+1)^2+[r\ge 2]$ through rank $r$. For a degree-12 scalar
potential the [inner loop](../../../src/gravity_fmm.cpp#L167-L186) visits

$$
\sum_{r=0}^{12} a_r C(12-r) = 5{,}794
$$

products to accumulate each M2L. The count includes the degree-12 source
term for the potential. That term preserves the symmetry used by the
energy update. Changing the gradient order does not change this cost.

There are 93 lattice offsets with squared length below 9. The
[translation list](../../../src/gravity_fmm.cpp#L367-L435) has
$8 \times 93 - 93 = 651$ far offsets per target before folding or skipping
inactive sources. A leaf has only 64 cells. In the dense case it spends
3,771,894 products on translations and up to 380,928 on direct pairs.

| Boxes per axis | Dense periodic targets | Translations per target | Total |
| ---: | ---: | ---: | ---: |
| 2 | 8 | 8 | 64 |
| 4 | 64 | 64 | 4,096 |
| 8 | 512 | 651 | 333,312 |
| 16 | 4,096 | 651 | 2,666,496 |

At 16³ cells both levels fold equivalent periodic images. At 32³ the new
leaf level uses the full list. Calls rise from 4,160 to 337,472, **81×**
for 8× as many cells. At 64³ the full solve uses 3,003,968 non-root M2Ls,
or **17,404,990,592 multiply-adds**. The leaf level alone accounts for 89%
of those translations. Periodic Ewald adds a single root contraction.

For scale, the [Xeon Gold 5118](https://www.intel.com/content/www/us/en/products/sku/120473/intel-xeon-gold-5118-processor-16-5m-cache-2-30-ghz/specifications.html)
has one AVX-512 FMA unit and a maximum turbo frequency of 3.20 GHz.
An optimistic model with one [eight-double FMA](https://www.intel.com/content/www/us/en/developer/articles/technical/intel-avx-512-instructions.html)
per cycle at that clock gives 680 ms just for this arithmetic. It ignores
memory access, indexing, dependencies and any frequency reduction. The
[quiet-run multigrid median](../summary.csv) was 80.8 ms for the entire
64³ periodic solve. Compiling the same products into wider instructions
cannot close the gap.

## What transfers from CosmicTiger

I inspected the Cartesian CPU path at CosmicTiger `62522bf3d`.

* `cosmictiger/gravity/gravity_cpu.hpp`, lines 38–114, packs independent
  source boxes into SIMD lanes, zero-pads, accumulates the locals and
  reduces once per target. The [sibling experiment](siblings.inc) instead
  assigns one target child to each lane. The existing reflections give
  all eight lanes the same Green tensor. This preserves each target's
  source order and avoids horizontal reductions. Empty lanes carry zero
  mass. Partial exterior parents keep the original loop.
* `tools/generate_fmm.py`, lines 339–521, shares Cartesian contractions,
  factors signs and parity, and tries different Horner orders. Its
  single-use products can be fused into accumulations. AstroTiger already
  tabulates the geometry. Recomputing unit vectors, radii and angular
  polynomials per translation would give up that advantage.
* `tools/cartesian/ewald.py`, lines 136–178, generates a contraction with
  supplied Green derivatives. This is the closer match. The
  [fixed-slot generator](prepare.py) emits the exact 5,794 products with
  constant offsets in groups of eight outputs. It uses AstroTiger's own
  indices, signs and divided powers.
* CosmicTiger's `docs/generated_fmm.md` specifies degrees 2–8 with
  default 6 and source degree one lower. It places the extra quadratic
  coefficient last. AstroTiger retains source degree 12 and stores that
  coefficient within rank two. Importing the generated kernels verbatim
  would change the operator. The periodic root must retain the trace
  required by the uniform background.

[Dehnen](https://link.springer.com/article/10.1186/s40668-014-0001-7)
batches independent cell interactions across SIMD lanes.
[Blocking M2L translations](https://www.sciencedirect.com/science/article/pii/S0010465516000278)
uses reflection symmetry and groups targets to reuse operators.
[Coles and Bieri](https://arxiv.org/abs/1811.06332) use symbolic algebra
and code generation to simplify the Cartesian operators. Here the
fixed-slot experiment isolates constant indexing and unrolling. It leaves
the algebraic product count unchanged.

## Reproduction and interpretation

The instrumentation patches the original scalar M2L loop. Use the profiled
revision for these historical measurements. The [optimized solver](../tuned/README.md)
has separate timing and verification scripts. Run on a reserved Linux x86-64
CPU with GCC, GNU binutils, Python 3, pkg-config and FFTW3 development files.
From the repository root run

```bash
mkdir -p build/gravity_profile/history
git archive 27c15fb -- src include benchmark/gravity_compare | tar -x -C build/gravity_profile/history
taskset -c 18 bash build/gravity_profile/history/benchmark/gravity_compare/profile/run.sh build/gravity_profile
```

The [driver](measure.cpp) uses the same fourth-order periodic wave and
isolated sphere as the [comparison](../README.md). It warms each solver
once and profiles one more solve. The unmodified build uses a 1 ms
process CPU timer on 64³. The [report](report.py) maps instruction
pointers to inlined frames and assembly. A sampled instruction identifies
the location of the interrupted code. It cannot establish a cache-miss
rate, an instruction count or a particular hardware stall.

The remaining builds use a separate, instrumented copy. One measures
the original traversal. Two AVX-512 experiments measure sibling batches,
first using indexed rows and then constant indices. Timers wrap groups
of translations and include packing, signs and traversal within those
groups. The leaf timer covers direct pairs, local evaluation and stores.
The local shift timer includes child coordinate preparation in the
sibling variants. Expansion, recursion outside these regions, source
scaling, the final gauge, ghost copies and timing overhead can remain
outside the named phases.

The output records the following fields after version, record type,
boundary and grid width.

| Record | Values |
| --- | --- |
| `level` | Boxes per axis, active M2Ls, SIMD batches, occupied lanes, M2L ms |
| `phase` | Solve, upward, root Ewald, local shifts, M2L and leaf ms |
| `check` | Relative L₂ errors for potential and acceleration, maximum absolute potential difference from production including ghosts |

Active M2Ls include scalar fallback. Occupancy divides occupied lanes by
eight times the number of SIMD batches. The scripts compare the errors
with the [quiet run](../summary.csv) and check interaction counts at
each level. The generated sources and field snapshots stay in the scratch
directory. The solver and its build configuration are unchanged.
