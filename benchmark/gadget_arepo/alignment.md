# Restoring cloud-in-cell performance on partially aligned particles

**Keep the specialized gather with both inlining hints.** For order two
and one centered coordinate, the final version took 39–41% less time
than the previous optimization on MrCharlie. It also beat the original
control. The table gives median ns per gather from the final run.

| Compiler mode | Aligned axis | Original L | Previous B | Final I |
| --- | --- | ---: | ---: | ---: |
| native | x | 43.37 | 60.31 | 36.43 |
| native | y | 42.97 | 60.80 | 36.25 |
| native | z | 42.94 | 62.84 | 37.11 |
| strict | x | 46.21 | 61.97 | 37.83 |
| strict | y | 46.22 | 62.83 | 38.57 |
| strict | z | 46.21 | 64.31 | 39.35 |

Every aligned or mixed case beat both L and B in all eight rounds across
three gradient orders and both compiler modes. The six-step runs used
random initial positions. They took 19–20% less time than L for 8,192
particles and 7–9% less for 32,768. The coupled chemical and thermal
update retained a 5–6% reduction. There is no full-step measurement for
particles constrained to a plane.

Some small regressions remain. Against B, native random order-two gathers
took 0.9% longer in the median paired comparison, losing all eight rounds.
Native one-plane deposition took 1.8% longer and strict rates at
3,000–12,000 K took 1.9% longer. Against L, native random gathers took
1–4% longer and native one-plane deposition took 8% longer. The deposition
and chemistry sources were unchanged from B. The comparison measures
the linked executables and does not identify the cause of those shifts.

## What changed

For a partially aligned cloud, the old checked loop called the general
`Solver::acceleration` at each nonzero corner. Each call went through
the solver options and stencil selection. One aligned coordinate meant four such
calls. The loop for eight nonzero corners selected the stencil once.

The local three-dimensional solver now selects the gradient order once
for both loops. A positive minimum weight keeps the original unconditional
eight samples. Otherwise the existing checked gather skips zero products
before calling the same specialized sampler. This still covers products
rounded to zero. Hermite, two-dimensional and wide-precision cases keep
their respective fallbacks. No new contraction, reassociation or change
in reduction order is required.

[Beck et al., §4.1 and Fig. 5](https://arxiv.org/pdf/1810.03949#page=8)
describe a related approach in Smilei, masking inactive interpolation
points for particles sharing mesh indices. I found no direct precedent
for this particular scalar CIC dispatch. It combines OctoII’s existing
zero-weight check with its order-specific force stencil. There is no
particle sorting or force buffer.

## Why a second trial was needed

The [first comparison](alignment_first.csv) restored one-axis performance
but revealed a second problem. The wide-precision correction in R already
slowed dense order-four native gathers from 68.0 to 86.4 ns relative to
B. T still took 85.8 ns, raising the 32,768-particle step from 9.05 to
10.65 ms. In the [final comparison](alignment.csv), moving the exceptional
path into a separate function alone (C) still cost 86.5 ns per dense
order-four gather. Inlining the sampler and the centered force (I)
reduced that to 67.4 ns and brought the step back to 9.00 ms.

[Pettis and Hansen, §5](https://pages.cs.wisc.edu/~fischer/cs701.f05/code.positioning.pdf)
describe splitting infrequent code away from frequently executed blocks.
Here the [GCC function attributes](https://gcc.gnu.org/onlinedocs/gcc/Common-Attributes.html)
keep the long-double gather out of line. GCC 13.3 still emitted calls
to the corner sampler when only the centered force was forced inline.
The intermediate variant passed the checks but was omitted from timing.
With both hints, the disassembly of the interpolation function and its
non-cold local helpers went from 41 static call sites to nine, matching
B's count. These counts include fallback code. Dynamic instruction counts
were unavailable. The inlining result is compiler dependent.

## Builds and controls

All builds use the [same driver](probe.cpp) and the compiler flags
from the [original reproduction instructions](README.md#reproduction).
Use `--check --axes` and `--time --axes` for the extended cases. The
driver starts each distribution from the same seeded particles. The
original suffixes `0`, `1` and `3` denote random positions, x aligned
with a cell center and all three coordinates aligned. The other letters
identify centered axes, for example `xz`. The mixed distribution cycles
through all eight alignment masks in particle order.

* **L** is the original control `c44ab59`.
* **B** is the previous optimization `fb000c9` with force reuse, the
  chemistry guards and the reported slowdown.
* **R** adds the wide-precision correction in `faf0294`, with the same
  compiled inputs as `f502fd3`.
* **T** adds the per-particle dispatch to R. Only `src/gravity.cpp`
  changed in the solver.
* **C** moves the wide gather out of line in T.
* **I** is the retained version, C with both explicit inlining hints.
  To reproduce C, drop both `[[gnu::always_inline]]` attributes and
  the explicit `inline` on `centeredAcceleration`. To reproduce T, use
  R's nested wide calculation and select the checked sparse sampler
  inside the per-order gather.

## Numerical checks

On MrCharlie, the R build passed 63 tests and T passed 64 in **each**
compiler mode. The added regression checks 64 combinations of ordinary
and endpoint weights, negative zero and underflow at each of orders 2,
4 and 6, including periodic seams. It compares with separate calls to
the general force routine. The other tests include the large-force
cancellation and zero-weight seam cases.

All versions reproduced the previous 28,480,848-byte check data
and the extended 32,019,936-byte data exactly within each mode, including
a repeat run. The extended SHA-256 values were

| Mode | Check data |
| --- | --- |
| Native | `878ebe92d026044e1934bbb493989f0167cc1a52196c9bfac0026967fd51b6f4` |
| Strict | `1a424772a3581b16c8706726428ad70ca17d0e0c98528a099fbc834814820132` |

C, I and the intermediate inlining check each passed all 64 tests twice
in both modes. Peak child RSS for the original check stayed at 11,520 KiB
for every build. GCC's interpolation frame estimate was 160 bytes in B
and I, 288 in R and T, and 128 in C. Peak stack use can differ.
Relative to R, I adds 2,256 bytes of executable text in each mode.
Data and BSS stayed fixed. The patch adds no allocations, particle
storage, messages or network bytes.

## Timing protocol

Both comparisons ran on the same Xeon Gold 5118 on December 27, 2026
with CPU 8 pinned and sibling 32 reserved. The global timing lock and
both CPU locks were held. L and B used the same binaries in both runs.
Each round runs all four builds, native then strict per build. Each
build occupies each position twice in eight rounds. Check counts and
hexadecimal signatures matched in all 72 cases per build per round.
The CSV files record elapsed ns and calls for each build. The first
file uses `ref` and `trial` for R and T. The second uses `cold` and
`sample` for C and I. The timer and workloads are described in the
[earlier study](README.md#revised-results).

| Comparison | CST | Busy before, host / 8 / 32 | Busy during, host / 8 / 32 |
| --- | --- | --- | --- |
| First | 18:02:53–18:04:09 | 0.12% / 0% / 1% | 2.29% / 99.87% / 0.05% |
| Final | 18:26:45–18:28:01 | 0.15% / 0% / 0% | 2.32% / 99.85% / 0.05% |

The table gives median ns per call for I, median paired ratios and
wins out of eight against B. A ratio above one favors I. Compute
ratios within a round before taking the median.

| Case | Native ns | L / final | B / final | Wins vs B | Strict ns | L / final | B / final | Wins vs B |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| slab32 | 19.26 | 1.001 | 0.998 | 3/8 | 21.57 | 0.997 | 0.995 | 3/8 |
| slab7 | 19.73 | 0.963 | 1.003 | 5/8 | 21.66 | 1.002 | 0.999 | 3/8 |
| slab1 | 18.39 | 0.925 | 0.982 | 1/8 | 19.29 | 1.019 | 1.028 | 8/8 |
| force2_0 | 45.06 | 0.958 | 0.991 | 0/8 | 46.87 | 0.991 | 1.011 | 5/8 |
| force2_1 | 36.43 | 1.184 | 1.649 | 8/8 | 37.83 | 1.221 | 1.631 | 8/8 |
| force2_3 | 24.95 | 1.717 | 1.267 | 8/8 | 26.43 | 1.748 | 1.232 | 8/8 |
| force2_y | 36.25 | 1.181 | 1.690 | 8/8 | 38.57 | 1.198 | 1.627 | 8/8 |
| force2_z | 37.11 | 1.140 | 1.683 | 8/8 | 39.35 | 1.172 | 1.652 | 8/8 |
| force2_xy | 28.57 | 1.494 | 1.485 | 8/8 | 30.17 | 1.531 | 1.457 | 8/8 |
| force2_xz | 29.02 | 1.473 | 1.447 | 8/8 | 30.59 | 1.509 | 1.459 | 8/8 |
| force2_yz | 28.81 | 1.483 | 1.472 | 8/8 | 30.39 | 1.522 | 1.472 | 8/8 |
| force2_mix | 33.32 | 1.285 | 1.472 | 8/8 | 35.11 | 1.317 | 1.455 | 8/8 |
| force4_0 | 67.37 | 0.988 | 1.015 | 6/8 | 77.06 | 1.024 | 1.042 | 6/8 |
| force4_1 | 50.05 | 1.329 | 1.515 | 8/8 | 53.44 | 1.479 | 1.452 | 8/8 |
| force4_3 | 32.36 | 2.069 | 1.133 | 8/8 | 33.52 | 2.357 | 1.111 | 8/8 |
| force4_y | 51.86 | 1.294 | 1.529 | 8/8 | 53.80 | 1.467 | 1.488 | 8/8 |
| force4_z | 51.26 | 1.298 | 1.548 | 8/8 | 54.12 | 1.467 | 1.463 | 8/8 |
| force4_xy | 37.17 | 1.800 | 1.361 | 8/8 | 39.33 | 2.004 | 1.324 | 8/8 |
| force4_xz | 37.13 | 1.805 | 1.369 | 8/8 | 39.41 | 2.004 | 1.330 | 8/8 |
| force4_yz | 37.86 | 1.753 | 1.351 | 8/8 | 39.69 | 1.963 | 1.330 | 8/8 |
| force4_mix | 45.16 | 1.478 | 1.352 | 8/8 | 48.72 | 1.617 | 1.295 | 8/8 |
| force6_0 | 90.72 | 0.976 | 1.000 | 4/8 | 97.01 | 0.994 | 1.001 | 4/8 |
| force6_1 | 64.97 | 1.365 | 1.365 | 8/8 | 69.63 | 1.392 | 1.284 | 8/8 |
| force6_3 | 36.42 | 2.449 | 1.127 | 8/8 | 39.19 | 2.469 | 1.049 | 8/8 |
| force6_y | 63.53 | 1.403 | 1.415 | 8/8 | 69.69 | 1.399 | 1.293 | 8/8 |
| force6_z | 64.20 | 1.385 | 1.398 | 8/8 | 70.53 | 1.376 | 1.288 | 8/8 |
| force6_xy | 44.30 | 2.006 | 1.278 | 8/8 | 48.76 | 1.981 | 1.196 | 8/8 |
| force6_xz | 45.04 | 1.980 | 1.271 | 8/8 | 49.11 | 1.969 | 1.181 | 8/8 |
| force6_yz | 45.47 | 1.951 | 1.253 | 8/8 | 50.67 | 1.890 | 1.162 | 8/8 |
| force6_mix | 56.45 | 1.577 | 1.270 | 8/8 | 61.64 | 1.566 | 1.187 | 8/8 |
| step8192 | 2283782 | 1.241 | 0.999 | 4/8 | 2525633 | 1.252 | 1.025 | 6/8 |
| step32768 | 9002123 | 1.078 | 1.009 | 7/8 | 10170174 | 1.094 | 1.020 | 7/8 |
| rates10 | 806.51 | 1.048 | 1.007 | 6/8 | 809.00 | 1.057 | 0.991 | 3/8 |
| rates3000 | 1165.13 | 1.109 | 0.997 | 3/8 | 1171.50 | 1.115 | 0.981 | 2/8 |
| rates1000000 | 736.42 | 0.995 | 1.003 | 5/8 | 736.29 | 0.998 | 1.001 | 4/8 |
| thermal | 616650 | 1.065 | 1.004 | 6/8 | 621917 | 1.059 | 1.002 | 4/8 |

### Executable SHA-256 values

All were verified before and after timing.

| Build | Native | Strict |
| --- | --- | --- |
| L | `28d424a05e0733623b4c9322af6beab852db468587f2b21e258a2b66e708dda5` | `fafd35c7b4595e6c8e0e072d4a9121c0657ea1020400081c0ff5d514c2a71ab6` |
| B | `53b4b8e7b4169ce7b37c7d803b8b84a28ef13c68b6c883bae3f5e4e384c25ca8` | `54fe9daf0af70d47165ef62a639de5e16a0c4742948fa2a8a2f6e53e87cc9dd4` |
| R | `6621df38869c37e85e31b3a2c0df1e61a62b514f36e6c820ab0e16647ca012db` | `0fdb5f03a77ffb96520de4c476e9f4ff580f9d248037a61e8ffbee83c288bc91` |
| T | `81caad6d880a0bc52f5ca227ba0ca7b3c0c3a8e2df087fb1907278013499a9fe` | `4fb69e5543b7c66a6061011de7972b1fa2adf05f542d709e6e25bfcd9683877a` |
| C | `f0bfcc2c3f4884febfe970acff4ae831a36c4a24c0bd862b165c3bb0ad1afb75` | `74585143c2d6d1a45f01620800d91ed72d0436b66f2d1fd93f280f80859d6796` |
| I | `abc011315fb70fe7ca7a4de7ef7b8950e930d775887e78bc9b17281094f271f7` | `546ac14edfa49b7c057349c4bdac30cc031c3dac3269f26fc47d4b1aef75089c` |
