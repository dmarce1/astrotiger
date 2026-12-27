# Where the optimized FMM spends its work

This study predates the [distance-dependent implementation](../../optimized/README.md).
For the archived results, use the profile and source at `4a55dfd`. The
current scripts also recognize the newer fixed-order solver kernels.

At 64³ the tuned periodic wave needs **17.405 billion coefficient products**
in its multipole-to-local translations (M2L) and **1.560 billion direct
source–target cell pairs** per solve. The Ewald lattice sum is tabulated
during setup. Each solve applies the resulting root tensor once.

These profiles use one CPU on a **shared MrCharlie**, with its SMT sibling
reserved. The only elapsed-time comparisons below come from the earlier
[quiet six-round trials](../results.csv). At matched fourth-order multigrid
(MG4) error limits the median solve times, without the acceleration pass, were

| 64³ problem | FMM | MG4 | MG4 with James | FMM / MG4 |
| --- | ---: | ---: | ---: | ---: |
| Periodic wave | 1,542 ms | 83.6 ms | — | 18.5× |
| Isolated sphere | 328 ms | 65.2 ms | 158 ms | 5.04× |

These ratios use separate solve medians. The [prior report](../README.md)
gives paired ratios including acceleration, 17.7× and 4.78× (2.06× vs
James). The diagnostic profiles cover the public solve after warm-up.
They exclude setup, acceleration and error checks. All cases here are 3D.

## Why periodic looks especially expensive

Changing only the boundary increases translations by 38% and direct pairs
by 5.5% on the dense input. Much of the difference in the original problems
comes from **density support and the settings needed to meet both error
limits**. The isolated sphere has many empty boxes, and its tuned leaves
are twice as wide. The dense periodic problem has a full source tree.

| 64³ case | Degree / squared separation / leaf | Translations | Useful M2L products | Direct pairs |
| --- | ---: | ---: | ---: | ---: |
| Periodic wave | 12 / 9 / 4 | 3,003,968 | 17.405 G | 1.560 G |
| Same input, isolated (`dense64`) | 12 / 9 / 4 | 2,183,816 | 12.653 G | 1.479 G |
| Isolated sphere (`sphere64`) | 12 / 9 / 4 | 787,440 | 4.562 G | 0.344 G |
| Isolated sphere, tuned | 14 / 5 / 8 | 40,848 | 0.408 G | 0.978 G |

The boundary control uses the same input samples. Only the periodic solver
projects out the mean. Both have nonzero sources in every leaf. The isolated
wave has no periodic analytic reference, so it is a work control only.
Isolated counts include exterior targets for ghosts, including cell work
discarded at the end of a partly valid leaf. The step from the third row to
the fourth trades 19.3× fewer translations for 2.84× as many direct pairs.

At squared separation 9 the near list contains 93 offsets. Each unfolded
target has 8 × 93 − 93 = 651 far interactions, plus 93 × 4³ direct sources
per target cell. The folded levels with two and four boxes per axis account
for just 4,160 translations. The eight- and sixteen-wide levels contribute
333,312 and 2,666,496. The last alone accounts for 88.8% of translations.
Reducing offsets modulo eight gives 363 distinct sources per target instead
of 651. Folding that level too would remove 147,456 translations (4.91%).
All 651 offsets are distinct modulo sixteen.

The degree-12 Cartesian basis keeps 170 coefficients. Only pairs whose ranks
sum to at most 12 contribute, giving 5,794 products per M2L. All 375,496
periodic packets used **eight of eight** AVX-512 lanes. The isolated tuned
case had 35,608 active lanes in 6,394 packets plus 5,240 scalar translations.
With padding the equivalent work rises from 408 to 563 million products.
The code also pays for compaction, packing, signs and reductions.

By comparison, the periodic MG4 solve took 11 cycles of the [multigrid
solver](../../../../src/gravity.cpp). Two pre- and two post-sweeps per
level, then 16 sweeps on 2³, give 13,183,104 smoothing point updates.
Only the finest level needs the fourth-order stencil. These updates omit
transfers, residuals and ghost handling. A stencil update, a coefficient
product and a direct pair have different costs.


## Where the cycles go

Median share of thread CPU time from three instrumented solves, in percent.
The last column is from the strict build. Other columns use the original
tuned build. The balance covers upward pass, local shifts, gauge, setup of
the right-hand side, normalization, traversal and measurement overhead.

| Problem | M2L | Direct | Local evaluation | Strict M2L |
| --- | ---: | ---: | ---: | ---: |
| Periodic 32³ | 45.8 | 45.9 | 4.0 | 56.8 |
| Isolated 32³ | 13.7 | 54.4 | 25.5 | 17.2 |
| Periodic 64³ | 71.2 | 21.9 | 3.2 | 84.0 |
| Isolated 64³ | 22.6 | 44.3 | 27.8 | 32.4 |

For periodic 64³ the root correction was below 0.001% in both builds.
The finest M2L level alone took 63.2% in the tuned build. Even removing
all M2L at zero cost implies a ceiling around 3.5× on that solve if the
other costs remain fixed. A twofold M2L speedup would yield about 1.55×
overall. For the isolated sphere the zero-cost ceiling is only 1.29×.

**Compiler effect.** With automatic contraction off, the named degree-12
`rows` symbols have zero AVX-512 FMAs, 4,701 vector multiplies and 4,701
adds. The earlier binary has 4,701 FMAs. Static stack references based on
`%rsp` rise from zero to 4,728. This suggests register pressure. The
counts cover only those symbols and exclude separately emitted helpers.
They are neither dynamic instruction counts nor measurements of memory
traffic. Independently, the fraction of sampled PCs in named `rows`
increased from 44% to 58% of the periodic solve. The rest of M2L includes
packing, signs, dispatch and compiler-generated helpers. Preserve strict
flags and test deliberate FMA in the row kernels, checking the generated
code, repeatability and accuracy. A new quiet trial is required for a
performance claim about the strict build.


## Which changes should we test next?

1. **Vary M2L degree with separation.** [Wang, §3](https://doi.org/10.1016/j.jcp.2004.04.003)
   selects treecode expansion orders by distance relative to box size.
   [Dehnen, §§4–6](https://arxiv.org/abs/1405.2255) estimates errors from
   cell interactions for gravity. Here the ordinary periodic levels were
   probed with a common cutoff on the sum of source and target ranks.
   Keep the root, both folded levels, upward and downward shifts and
   direct stencil fixed. No change to the production solver.
2. **Also attack the direct sum.** At leaf width four the innermost loop
   covers only four doubles. Test two rows per vector with the same source
   order, accounting for shuffles or extra weight storage. At width eight
   test blocking the target values to keep them in registers. On the sphere,
   accelerate the final local dot products too, and count valid ghost
   cells before spending work on partial exterior leaves. Keep the order of
   sums and check both norms and every ghost. These are unmeasured ideas.
3. **If the goal is a fast uniform periodic gravity solver**, benchmark a
   scalar FFT of the discrete problem. This is a separate method. It would
   avoid both the M2L and direct sums. See the numerical control below.

### Distance-dependent order

[All twelve probes](strict/orders.csv) passed on **one** 64³ wave in the
strict build. The diagnostic zeros Green derivatives above the chosen rank
in a scratch copy. It still executes the full kernel. Distances below are
squared distances in box units. The work estimates include the two folded
levels and exclude the single root translation.

| Degrees by increasing distance | Start of each lower degree | Projected products | Potential L₂ | Acceleration L₂ |
| --- | --- | ---: | ---: | ---: |
| 12 | — | 17.405 G | 2.40e−7 | 9.85e−7 |
| 12, 10 | 11 | 9.964 G | 2.40e−7 | 9.81e−7 |
| 12, 10, 8 | 11, 18 | 6.676 G | 2.40e−7 | 9.97e−7 |
| 12, 10, 8, 6 | 11, 18, 29 | 5.958 G | 2.62e−7 | 1.35e−6 |
| MG4 limits | — | — | 1.03e−6 | 2.06e−6 |

Start with **12/10/8**. Dropping to six buys only another four percentage
points of the original products, with less force margin. The 12/10/8
schedule should use preselected row kernels per offset, preserving the
degree-12 layout, eight active lanes and original summation order. Test
different wave vectors, concentrated and signed sources, reciprocity and
other grid sizes before adopting any cutoff. Uniformly lowering degree
to ten at the same opening and leaf size already fails both limits on this
wave in the [previous sweep](../screen.csv).


### Periodic FFT control

[SailFFish](https://arxiv.org/pdf/2301.01145#page=6) distinguishes spectral
and finite-difference symbols. [Gholami et al.](https://arxiv.org/pdf/1408.6497#page=3)
found FFT especially competitive on uniform grids in a different comparison.
Here [periodic.cpp](periodic.cpp) solves the *same fourth-order discrete*
Poisson equation as MG4. For each axis let $u_i=\sin^2(\pi k_i/N)$.
Multiply nonzero density modes by

$$
-4\pi G h^2 / \sum_i 4u_i(1+u_i/3).
$$

Remove the zero mode, normalize the inverse transform and apply the MG4
centered derivative. On the wave and a seeded random density at 32³ and
64³, maximum relative L₂ disagreement with MG4 was 1.98e−10 in potential
and 8.27e−11 in acceleration. The largest relative discrete residual was
3.31e−14 (rounded up). The [FFT results](strict/fft.csv) use zeros as
placeholders for wave errors on random inputs. Plan FLOPs are FFTW estimates
for transforms alone. The test covers local transforms only and supplies
no speed measurements.

If we need to **keep the FMM interaction list**, a higher-risk experiment is
[Nitadori's cyclic multipole convolution](https://arxiv.org/pdf/1409.5981#page=4)
on the parent lattice. For source child $b$, target child $c$ and parent
displacement $R$, accumulate the signed Green tensor at $2R+c-b$ only for
$|R|^2<s$ and $|2R+c-b|^2\ge s$. Fold aliases before transforming. The
finest 16³ level would require 64 child combinations at 320 complex modes
on 8³ parents, or 20,480 complex contractions plus many transforms.
Caching even 14 symmetry classes of full tensors at 455 complex doubles
per mode costs 31 MiB, exceeding the previous 18.5 MiB process peak on
its own. I found no exact precedent for this child-by-child adaptation.
It remains untested.

## Reproduction and interpretation

Run on Linux x86-64 with a reserved CPU, GCC, binutils, Python 3, FFTW3
and pkg-config. The archived runs used CPU 17 of a Xeon Gold 5118 with
GCC 13.3.0, AVX-512 and FFTW 3.3.10. [Tuned](tuned/phases.csv) uses
`dadb1da`, reproducing the prior timing executable SHA-256
`fbd1efb17fbb66c664d0585b69592b7b27bb5de168ff5abeb820e7af7c9be05e`.
[Strict](strict/phases.csv) uses inputs from `d4fd188`, including
`-fno-fast-math -ffp-contract=off`. Only the build script differs.
Use the revision adding this report to replay the historical profiles.
In a clean scratch checkout of that revision, run

```bash
p=benchmark/gravity_compare/tuned/profile
taskset -c 17 bash "$p/run.sh" build/profile_strict
taskset -c 17 bash "$p/orders.sh" build/profile_strict
# To reproduce the previous flags, use a separate copy of this scratch tree.
git show dadb1da:benchmark/gravity_compare/build.sh > "$p/../../build.sh"
taskset -c 17 bash "$p/run.sh" build/profile_tuned
```

* [measure.cpp](measure.cpp) samples the unmodified solver using a 1 ms
  process CPU timer and a preallocated PC buffer. Four solves at 32³, two
  at 64³ and twelve for each MG variant follow a warm-up.
  [Samples](strict/samples.csv) are binned by enclosing symbol. Inlining
  hides phases and the bucket `other` includes unrecognized helpers.
  [Assembly](strict/assembly.csv) counts static instructions in the
  named M2L row functions in that executable.
* [instrument.py](instrument.py) marks a separate scratch copy with phase
  clocks and counters. [report.py](report.py) checks all three sets of
  counts, independent dense traversal formulas, [level totals](strict/levels.csv)
  and the original error norms. Each phase uses its own median. All
  measured potential values, including three ghost layers, matched the
  uninstrumented solver exactly in [both](tuned/checks.csv)
  [builds](strict/checks.csv) within each configuration.
* [orders.py](orders.py) changes only the scratch source for the
  distance probe. In its table 99 disables a cutoff and degree columns
  count displacements per target. The reference run reproduces the strict
  solver's two errors. These scripts intentionally stop if source markers
  change, so recheck them when editing the traversal.
