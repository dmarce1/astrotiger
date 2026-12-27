# FLASH and Athena++ CPU trials

The reference is OctoII `f023d6e2491dadbfcc2ca0150a19a0768345c25c`. Both executables
run OctoII. Each case exercises one of the two changed paths.

## Uniform constrained transport

[Stone et al. (2020)](https://arxiv.org/abs/2005.06651) describe the
Athena++ MHD algorithms. The [Athena++ HLLD implementation](https://github.com/PrincetonUniversity/athena/blob/5756e631ad52016aa6b8a27995c7cd955963a145/src/hydro/rsolvers/mhd/hlld.cpp#L112-L120)
computes the side speeds once, then [exports fluxes, electric fields and CT weights](https://github.com/PrincetonUniversity/athena/blob/5756e631ad52016aa6b8a27995c7cd955963a145/src/hydro/rsolvers/mhd/hlld.cpp#L380-L388)
from the same face solve. Using the existing face calculation for the
timestep is our adaptation. [PLUTO's HLLD reference](https://plutocode.ph.unito.it/Doxygen/API-Reference_Guide/_m_h_d_2hlld_8c.html)
also describes returning the maximum speed for this purpose.

On interior and periodic faces, `ConstrainedGrid::advance` calls
`MHDState::ctFlux`. This forms both gas pressures and both unclipped wave
pairs, updates the CFL maximum in the original order and passes the
same inputs to `fanFlux`. The ordinary Riemann entry point retains its
GLM correction and uses the same fan routine. The order of operations
for supersonic fans, intermediate states and fallback to HLL is unchanged.
At a tube outlet the physical flux comes from the boundary, so both
CFL traces still need separate evaluation.

Each non-outlet face avoids two pressure and wave-pair evaluations
(four square roots on the ordinary path). A periodic cube visits
`3 N³` such faces per step, an open tube `3 N³ − N²`. This only affects
the uniform finite-volume cases in [volume MHD](../volume_mhd.md).
It is independent of the patch solver, AMR and CUDA CFL reductions.

## Multipole boundary conditions

The [FLASH guide, equations 8.59–8.66](https://flash.rochester.edu/site/flashcode/user_support/flash_ug_devel/node64.html)
gives separate diagonal and higher-degree recurrences. [Couch, Graziani
and Flocke (2013)](https://arxiv.org/abs/1307.3135) discuss gravity
accuracy and expansion centers. The implementation inspected is the
public descendant [Flash-X, Cartesian moments](https://github.com/RIKEN-RCCS/Flash-X/blob/941fdba11ba45bc6597ed264161d462f041a08d4/source/Grid/GridSolvers/Multipole_new/gr_mpoleMomBins3Dcartesian.F90#L254-L287).
It initializes the diagonal and first off-diagonal before starting
the degree loop. We keep OctoII's coordinates, normalization, complex
phase, source accumulation order and degree cutoff.

For a ghost target, the normalized coordinates are bounded since
the normal coordinate is at least half a box length from the center.
For each order `m`, emit the diagonal directly and seed the degree
loop at `m + 1`. This removes `L` divisions by a runtime one for a
degree-`L` traversal. Sources keep their original single accumulation
site and retain the nonfinite check on user-supplied quadrature.
This uses no reciprocal approximations or new FMA contractions and
preserves summation order. This concerns the exterior expansion of the
multigrid solver, separate from the [tree FMM](../gravity_fmm.md).

## Matched measurements

Use `--time` only on an allocated idle physical core, pin both
executables to the same logical CPU and leave its sibling idle.
Alternate process order AB / BA. Each invocation emits the case,
number of calls, total nanoseconds and a hexadecimal check value.
Require equal counts and check values across all repetitions.
The table reports median milliseconds per call and the median of
baseline time divided by trial time within pairs. A ratio above 1
favors the change. Ratios of separate medians can differ.

The MHD cases take five complete steps of a 20³ Orszag–Tang vortex
or Brio–Wu tube. Initialization and validation of the final mesh
are outside the clock. Boundary cases include source moments and
two ghost layers on a 32³ cube, or 33³ with every 31st cell nonzero
for the sparse case. `poisson8` times two fourth-order multigrid
solves at degree 8 on 32³, excluding solver construction. Each
binary runs the same cases in the same order.

The [exclusive run](pairs.csv) used MrCharlie CPU 9 on December 27, 2026,
with CPU 33 idle. Preflight showed 0.19% busy across the host and
0% on both siblings. The binaries were checked against their hashes
before and after the measurements. All 160 pairs had equal check
values. The strict reference and revised binaries were built from
the original comparison tree above, before the subsequent FFT merge.

| Case | Baseline ms | Trial ms | Paired ratio | Faster pairs |
|---|---:|---:|---:|---:|
| `ot_hll` | 4.419 | 3.532 | 1.257× | 20/20 |
| `ot_hlld` | 5.344 | 4.525 | 1.179× | 20/20 |
| `brio_hlld` | 5.271 | 4.497 | 1.167× | 20/20 |
| `dense4` | 0.996 | 0.950 | 1.043× | 19/20 |
| `dense8` | 2.798 | 2.716 | 1.031× | 20/20 |
| `sparse8` | 1.351 | 1.243 | 1.087× | 19/20 |
| `dense16` | 9.528 | 9.350 | 1.020× | 18/20 |
| `poisson8` | 10.560 | 10.445 | 1.011× | 16/20 |

The CT change won all 60 pairs and the target-only recurrence won
76 of 80 boundary pairs. The full solve gain was small and less
consistent. These are single-core results for the listed inputs.
They do not quantify a GPU, distributed or end-to-end application gain.

## Trials discarded

The [first shared run](pilot.csv) used a callback inside the Riemann
solver and peeled the harmonic diagonal for both sources and targets.
On CPU 17, sibling 41, preflight busy percentages were 2.0%, 1.0% and
64.9% for the host overall. Across 20 alternating pairs the three
volume cases showed median ratios of 1.226, 1.144 and 1.125.
Dense degrees 8 and 16 lost 20/20 pairs, ratios 0.850 and 0.814.
The full solve lost 18/20 (0.964). Sparse degree 8 gained 14/20
(1.042) and dense degree 4 gained 12/20 (1.007). The broad peel
also increased the compiler's stack estimate for `add` by 16 B.

The initial callback passed strict checks. Keeping the callback
and restricting the peel to targets exposed a difference with
[GCC's default contraction](https://gcc.gnu.org/onlinedocs/gcc-13.3.0/gcc/Optimize-Options.html#index-ffp-contract).
Both binaries were individually repeatable. Timesteps matched, and
the largest absolute discrepancy among MHD outputs was 8.88e-16.
The first difference appeared at byte 231465 in Ryu–Jones.
We discarded the callback. Passing the side quantities into the
shared fan routine restored exact agreement with the same flags.

## Validation and reproduction

Use the [same driver](probe.cpp) for both source trees. From the repository
root, with `base` and `trial` pointing at the two source directories,
set `out` to a fresh scratch directory. The baseline only needs the
library sources and headers.

```bash
set -eu
: "${out:?Choose a scratch directory}"
mkdir -p "$out"
for variant in base trial; do
    tree=${!variant}
    g++ -std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off \
        -Wall -Wno-comma-subscript -pthread -fstack-usage -MMD \
        -I"$tree/include" -I"$tree/src" benchmark/flash_athena/probe.cpp \
        "$tree"/src/{gravity_multipole,gravity,gravity_fmm}.cpp -o "$out/$variant"
    "$out/$variant" --check > "$out/$variant.data"
    "$out/$variant" --check | cmp - "$out/$variant.data"
done
cmp "$out/base.data" "$out/trial.data"
```

On MrCharlie (GCC 13.3.0, CPU 9), the control and revised output were each
27,678,056 bytes and matched byte for byte on two runs each. Strict SHA-256 was
`e489cbfe94a701cbcbf18b45b328f8c0e60619bc59dff60d879de4707b79d08a`.
The GCC release-default comparison omitting the two FP options also
matched within its pair on both runs, with SHA-256
`a6584fe1c0e23fbe0c43a2c292574f3b5bffa1f3cd80961a9f8e36d172a381e2`.
Both strict builds also passed 40 focused GoogleTests. These comprised
the initial 13 state and Riemann tests in `tests/test_mhd.cpp`,
four uniform tests in `tests/test_volume_mhd.cpp`, and both
`tests/test_gravity.cpp` and `tests/test_hermite_multipole.cpp`
without James screening. The two MHD sets were extracted into
standalone translation units without changing the test bodies.

* All seven uniform shock problems at width 8 use both HLL and HLLD.
  A zero remaining interval exhausts the retry loop. Five subsequent
  updates include a shortened last step. Compare all nine cell fields,
  timestep, totals, expected boundary balance and maximum divergence
  after each step. There is no injected positive-step retry.
* Compare full padded boundary arrays for widths 5, 9 and 16 with
  degrees 0, 1, 2, 4, 8 and 16. This covers scalar tails, zero blocks,
  signed point coordinates, negative weights, mixed derivatives up to
  (3,3,3) and a nonfinite-moment rejection. The full solve compares
  cycle counts, relative residuals, outside flags, potential rows
  and accelerations. All timed inputs also run in check mode.

Neither change allocates grids or introduces communication. GCC's
per-function stack estimates in bytes were 1360 → 1040 for
`ConstrainedGrid::advance`, 704 → 640 for `fillGhosts`, 256 → 256
for `gridMoments` and 96 → 96 for scalar `MultipoleMoments::add`.
The driver text size went from 851,511 to 846,031 bytes with the same
data and BSS sizes. These are static estimates. No process RSS or
retired instruction counters were measured.

## Integration check

Rebuilt the strict comparison on `0b38089` after FFT gravity landed.
Both the reference and trial repeated the original 27,678,056-byte
strict output. The reference passed 40 tests. The trial passed 41,
including the new regression for unclipped bounds, incoming speed,
fallback, supersonic flow and contact flux. The probe and tests
were checked again with the MHD restart header from `3ea2cbb` used at
integration. All 41 tests passed and the output remained identical.
