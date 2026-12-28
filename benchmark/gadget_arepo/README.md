# GADGET-4 and AREPO trials

[Follow-up measurements](alignment.md) show how the order-specific gather
removed the partial-alignment slowdown and preserved the full-step gains.

Keep the serial force reuse, guard zero-weight neighbors in cloud-in-cell
(CIC) interpolation and skip fully replaced molecular fits. Drop the
four-corner slab grouping. These choices favor the complete particle
advance and coupled thermal solve, while fixing a nonfinite force at an
exact cell center.

## Revised results

In [eight alternating pairs](pairs.csv), complete six-step runs on a 32³
mesh took **17–18% less time** at 8,192 particles and **about 6% less**
at 32,768 particles. The coupled chemical and thermal update took 5%
less time in both modes. Molecular coefficients over 3,000–12,000 K
were 1.11–1.12× faster. The high-temperature control was nearly flat.

There is a cost for partial support. At order two with exactly one axis
aligned, a gather took about 40% longer, losing all eight pairs in both
modes. The checked path makes separate calls to the general acceleration
routine. Order four took 13–16% longer in that case. Random
gathers ranged from nearly unchanged to 2.6% slower. Exact-center
gathers were 1.35–2.25× faster. The full-step measurements use random
initial positions. They do not establish a speedup for a sheet of
particles constrained to a mesh plane.

The revised run was on MrCharlie CPU 0, with sibling 24 reserved and idle,
on December 27, 2026 at 16:41:20–16:41:53 CST. It held the global and
both CPU locks. Preflight busy was 0.35% host-wide, 2.02% on CPU 0 and
0% on CPU 24. During measurement these were 2.30%, 99.75% and 0.06%.
All four executable hashes were checked before and after timing. All
counts and signatures agreed within each mode across both trials.

Each row gives median nanoseconds per call before and after, the median
paired ratio (control time / trial time), and the number of faster trials.
A ratio above one favors the trial. Medians of times and ratios are taken
separately. The raw data includes matched counts and signatures.

* `forceP_A` measures 131,072 CIC gathers in an order P periodic FFT field
  on a 32³ mesh. A is the number of coordinates on mesh centers. Zero gives
  random clouds, one gives a four-corner support, three gives a cell center.
* `stepN` measures six complete order-four FFT leapfrog steps on 32³ with
  N particles. Setup and the initial solve precede the timer.
* `slabN` measures deposition per routed particle for N of 32 planes,
  including the final checksum. This is a local control in the revised run.
* `ratesT` measures 16,384 modern-network evaluations over [T, 4T) K.
  `thermal` measures a coupled advance per cell for 1,024 cells from
  200 to 5,950 K for 10⁶ s.

| Case | Native ns before → after | Ratio | Wins | Strict ns before → after | Ratio | Wins |
|---|---:|---:|---:|---:|---:|---:|
| slab32 | 19.27 → 19.27 | 1.003 | 4/8 | 21.70 → 21.49 | 1.012 | 7/8 |
| slab7 | 19.13 → 19.13 | 1.002 | 4/8 | 21.56 → 21.57 | 0.995 | 3/8 |
| slab1 | 16.85 → 17.00 | 0.992 | 3/8 | 19.81 → 19.71 | 0.999 | 4/8 |
| force2_0 | 44.18 → 44.07 | 1.003 | 5/8 | 46.78 → 47.44 | 0.980 | 1/8 |
| force2_1 | 43.92 → 61.74 | 0.715 | 0/8 | 46.13 → 64.17 | 0.714 | 0/8 |
| force2_3 | 43.38 → 32.30 | 1.350 | 8/8 | 45.81 → 33.42 | 1.365 | 8/8 |
| force4_0 | 66.38 → 67.42 | 0.984 | 0/8 | 69.84 → 72.33 | 0.974 | 1/8 |
| force4_1 | 66.46 → 77.11 | 0.863 | 0/8 | 69.76 → 78.88 | 0.884 | 0/8 |
| force4_3 | 65.70 → 37.24 | 1.759 | 8/8 | 69.24 → 38.40 | 1.799 | 8/8 |
| force6_0 | 88.29 → 88.28 | 0.990 | 3/8 | 95.25 → 96.35 | 0.994 | 0/8 |
| force6_1 | 87.43 → 90.30 | 0.974 | 0/8 | 95.17 → 90.92 | 1.046 | 8/8 |
| force6_3 | 86.92 → 41.37 | 2.114 | 8/8 | 94.54 → 42.16 | 2.249 | 8/8 |
| step8192 | 2754437 → 2280611 | 1.211 | 8/8 | 2918213 → 2384753 | 1.226 | 8/8 |
| step32768 | 9452924 → 8890988 | 1.062 | 8/8 | 10056129 → 9409264 | 1.063 | 7/8 |
| rates10 | 854.42 → 805.56 | 1.061 | 7/8 | 855.66 → 811.08 | 1.055 | 8/8 |
| rates3000 | 1297.23 → 1157.90 | 1.119 | 8/8 | 1294.32 → 1161.71 | 1.114 | 8/8 |
| rates1000000 | 735.01 → 733.71 | 1.002 | 5/8 | 732.73 → 735.92 | 0.995 | 2/8 |
| thermal | 658948 → 622544 | 1.058 | 8/8 | 662275 → 626920 | 1.054 | 8/8 |

## First trial

[Eight alternating pairs](first_pairs.csv) on CPU 9 ran on December 27,
2026 at 14:12:52–14:13:25 CST. Whole-host preflight busy was 0.17% and
both CPU 9 and its sibling 33 were idle. During the run host busy was
2.32%, CPU 9 was 99.75% busy and CPU 33 was 0.06% busy. This trial
included the same force storage and molecular guards as the revised trial.
It checked slab ownership once for each four-corner plane and branched
on every corner weight in all gathers.

The slab change lost all eight native pairs with one and seven planes.
Checking every weight helped aligned clouds but slowed every random force
case. At 32,768 particles the combined change was slower in all eight pairs
in each mode. The revised trial removes the slab change and separates the
dense and sparse gather paths.

| Case | Native ns before → after | Ratio | Wins | Strict ns before → after | Ratio | Wins |
|---|---:|---:|---:|---:|---:|---:|
| slab32 | 19.26 → 19.36 | 0.995 | 1/8 | 21.48 → 21.70 | 0.994 | 2/8 |
| slab7 | 19.05 → 19.70 | 0.968 | 0/8 | 21.65 → 21.93 | 0.986 | 1/8 |
| slab1 | 16.93 → 17.59 | 0.958 | 0/8 | 19.68 → 19.26 | 1.023 | 7/8 |
| force2_0 | 45.41 → 49.56 | 0.917 | 0/8 | 48.73 → 55.64 | 0.879 | 0/8 |
| force2_1 | 45.26 → 35.84 | 1.230 | 8/8 | 48.08 → 38.67 | 1.234 | 8/8 |
| force2_3 | 44.74 → 27.05 | 1.634 | 8/8 | 47.93 → 28.39 | 1.685 | 8/8 |
| force4_0 | 68.61 → 93.99 | 0.707 | 0/8 | 81.21 → 95.61 | 0.847 | 0/8 |
| force4_1 | 68.57 → 59.03 | 1.129 | 8/8 | 81.21 → 60.80 | 1.349 | 8/8 |
| force4_3 | 69.12 → 31.95 | 2.109 | 8/8 | 80.79 → 33.84 | 2.392 | 8/8 |
| force6_0 | 90.84 → 119.09 | 0.759 | 0/8 | 98.50 → 128.24 | 0.768 | 0/8 |
| force6_1 | 90.83 → 72.18 | 1.249 | 8/8 | 98.38 → 76.89 | 1.279 | 8/8 |
| force6_3 | 90.44 → 35.46 | 2.552 | 8/8 | 97.93 → 38.28 | 2.556 | 8/8 |
| step8192 | 2822216 → 2684786 | 1.052 | 7/8 | 3157122 → 2780385 | 1.137 | 8/8 |
| step32768 | 9666159 → 11174840 | 0.863 | 0/8 | 11045072 → 11691203 | 0.949 | 0/8 |
| rates10 | 856.48 → 808.56 | 1.061 | 8/8 | 856.32 → 810.40 | 1.055 | 8/8 |
| rates3000 | 1305.17 → 1160.09 | 1.123 | 8/8 | 1312.13 → 1160.10 | 1.127 | 8/8 |
| rates1000000 | 735.97 → 739.00 | 0.997 | 3/8 | 733.73 → 735.22 | 0.997 | 3/8 |
| thermal | 660016 → 616273 | 1.070 | 8/8 | 662861 → 624830 | 1.059 | 8/8 |

## What the source comparison showed

* [Springel et al. (2021), §6.4 and Fig. 32](https://arxiv.org/pdf/2010.03567#page=48)
  describe GADGET-4's slab and column decompositions. Its [periodic deposit at
  f761d8e, lines 829–849](https://github.com/weiguangcui/Gadget4/blob/f761d8e7addb1d5ddb507cb90cf818cca1b8ea74/src/pm/pm_periodic.cc#L829-L849)
  makes one ownership decision for four writes. The [mesh readout](https://wwwmpa.mpa-garching.mpg.de/gadget4/doxygen/pm__periodic_8cc_source.html#l01773)
  stores a force used by the [kick](https://wwwmpa.mpa-garching.mpg.de/gadget4/doxygen/kicks_8cc_source.html#l00065).
  [AREPO at 2607745, pm_periodic.c 1600–1610](https://github.com/rainerweinberger/arepo/blob/2607745e9f79602c4b8b1ff78080405a14b1e444/src/gravity/pm/pm_periodic.c#L1600-L1610)
  reuses the force grid as transform workspace.
* [Weinberger et al. (2020), §6.1](https://arxiv.org/pdf/1909.04667#page=13)
  describe AREPO's iterative cooling step. Its [cooling.c 643–657](https://github.com/rainerweinberger/arepo/blob/2607745e9f79602c4b8b1ff78080405a14b1e444/src/cooling/cooling.c#L643-L657)
  guards temperature-dependent rates and [shares coefficients](https://github.com/rainerweinberger/arepo/blob/2607745e9f79602c4b8b1ff78080405a14b1e444/src/cooling/cooling.c#L533-L541).
  [Smith et al. (2017)](https://arxiv.org/abs/1610.09591) and the
  [Grackle reaction list](https://grackle.readthedocs.io/en/latest/Network.html)
  give context for the molecular fits.
* For the second trial, [Beck et al. (2019)](https://www.sciencedirect.com/science/article/pii/S0010465519301481)
  give a precedent for selecting particle operators according to local density.
  Here the choice depends on one particle's interpolation weights. I found no
  exact precedent for this guard, for borrowing the solved scalar right-hand
  side for part of the particle list, or for these particular blend intervals.

## How the changes work

The [earlier CIC study](../ramses_enzo/README.md) already shares the
cloud-in-cell corner order and specializes the finite differences. For a
nonnegative cloud the smallest corner weight is the product of the three
axis minima. The solver computes this product in the same order as the
weights, so a rounded zero is covered. A positive minimum allows the
ordinary eight-corner loop. Otherwise the checked gather skips zero weights
before sampling. Deposition still visits all local corners because even a
zero-weight corner can matter for the peak over pre-existing gas.

In serial `Evolution::solve`, the balance pass and final kick use the same
raw forces. After the solve, reacquire `scalarSource()`. Only the potential
is needed for interpolation. Store three doubles per particle in this idle
space for the first `min(N, floor(n³/3))` particles. After determining the
correction, use those forces and regather the tail in order. No cached
value is used across public calls. The caller can still change its particles
between calls. The gas and distributed callers retain independent gathers.

The modern Abel network skips up to eight older fits exactly where the
replacement has unit weight. `src/abel_internal.hpp` shares the boundaries
in kelvins between the original coefficients and the blend code. Transition
bands still evaluate both fits. The original network retains all its fits.
There is no approximate cutoff or new table. Existing Horner FMAs and
reduction order are unchanged. Dropping calls can affect underflow flags or
`errno` for discarded intermediate values.

## Validation

The first control was `fbe360820847ad357b3369391e4c1760767d057c`. The
second used the binding energy and cosmology fixes from
`c44ab599917d62b03eb57687cb5acb8aa52fd9c8`. The compiled inputs and build
settings matched `715b974` at the second run. All 63 original input files
were checked against Git blob IDs. The frozen trial was rechecked after
the binding energy and clock changes. Files affected by the revisions were
recompiled using compiler dependency lists.

Both modes ran the [same driver](probe.cpp) on MrCharlie with GCC 13.3.0,
local FFTW 3.3.10 and an Intel Xeon Gold 5118. Within each mode all controls
and revisions matched the repeated 28,480,848-byte output exactly. Compare
results within one compiler mode. The two modes differ from each other.

| Mode | SHA-256 of binary check data |
| --- | --- |
| Native | `ae1c9365056be07083c92ef4fc0346a46b0e1dc942a6f366b93868fbb8967a6d` |
| Strict | `a576a795e68a6b49cc38b2acc562638a8c301015eddbd790804fc1396b65a861` |

The check data contains slab densities and checksums including the peak, force samples, six
expanding-universe steps with particle positions, momenta, masses, clocks,
residuals and energies, as well as original and modern reaction coefficients,
shielding, individual heat terms and coupled thermal steps. It covers 4,097
log-spaced temperatures from 1 to 10⁸ K and five probes per join (the join,
its floating-point neighbors and ±1%) at five neutral densities.

The GoogleTest suites used `test_dark_matter`, `test_gravity_fft`, `test_abel`,
`test_abel_rates`, `test_abel_modern` and `test_abel_cooling`. The first
strict control passed 59 tests and failed both new tests that require skipping
zero weights. For the 8³ periodic sinusoid with length 4, order 2 and
G = 2.8 × 10³⁰⁷, the old gather at (3.75, .25, .25) raised FE_INVALID and
returned NaN. The corrected gather returns the finite direct x force
1.4260282901033822 × 10³⁰⁸ without FE_INVALID or FE_OVERFLOW. A nonzero
weight multiplying a raw force beyond double range is a separate case.

The first trial passed 61 tests in both modes, then 62 with the added
binding-energy regression. The revised trial passed **61/61** in both modes
after removing the discarded deposit experiment and its dedicated test.
Checks include periodic seams, conservative kicks, restart, chemistry rollback
and a comparison against separate balance and kick calls at initialization
and over three limited steps. This covers 169, 170, 171 and 510 particles on
8³ multigrid and 171 particles on FMM and sixth-order FFT.

### Resource cost

Peak child RSS from `getrusage` was 11,520 KiB in both modes, for the control
and the revised driver. No hardware counters were collected. At 3,500 K
the eight exclusions avoid five `pow` and five `exp` evaluations in the
source. At 32³ the two step populations reuse 8,192 and 10,922 force triples,
respectively. Each hit saves one of three gathers per step at a cost of
writing and reading 24 bytes of existing storage. No new heap allocation,
persistent particle fields or messages are required. Network traffic is
unchanged by construction. These are single-process measurements.

GCC estimated 176 → 160 bytes of stack for interpolation and 832 → 864
for the balance helper. The new private balance-and-kick function uses
1,016 bytes while `Evolution::solve` fell from 1,016 to 128. The previous
208-byte finish function became an 8-byte wrapper with a 240-byte helper.
The two rate frames remained at 256 bytes apiece. These frame sizes do
not measure peak stack use. The revised executable's text grew by 2,434
bytes native and 2,370 strict. Data and BSS sizes stayed constant.

### Reproduction

From each checkout, set `driver` to the absolute path of this same
`probe.cpp`. Use separate empty output directories for each build.
The chemistry translation unit uses the bundled periodic table.

```bash
sources=(gravity gravity_fft gravity_fmm gravity_multipole constants cosmology
         dark_matter chemistry abel abel_cooling abel_modern abel_rates)
for mode in strict native; do
    mkdir -p "$mode"
    (
        cd "$mode"
        extra=()
        if [[ $mode == strict ]]; then extra=(-fno-fast-math -ffp-contract=off); fi
        for unit in probe "${sources[@]}"; do
            path=../src/$unit.cpp
            if [[ $unit == probe ]]; then path="$driver"; fi
            g++ -std=c++23 -O3 -DNDEBUG -march=native -fstack-usage -pthread -MMD \
                -Wno-comma-subscript -fmax-errors=3 -I../include -I../src \
                -I../include/third_party -DOCTOII_GRAVITY_FFTW "${extra[@]}" -c "$path"
        done
        g++ -pthread -o probe probe.o "${sources[@]/%/.o}" -lfftw3
        ./probe --check > data
        ./probe --check | cmp - data
    )
done
```

Compare each mode's control and trial `data` with `cmp`. Use `--time`
for the paired run. The output fields are case, call count, elapsed
nanoseconds and a hexadecimal floating-point signature. The timer is
`std::chrono::steady_clock`. Alternate control-first and trial-first,
check signatures and counts before accepting a pair, and compute the median
of each pair's control time divided by its trial time.

| Revised comparison executable | SHA-256 |
| --- | --- |
| Native control | `cf8ed7668a6392d8e38c5372c99475f4aa6b6f0ba912963e17ae6a661c3ee075` |
| Strict control | `2838c78460420c1e1eceade534e1b2c40e16f362d25de0ae85c87cd704dfeaa5` |
| Native trial | `f5c2fa59559e8699e647d33b0158f7c3fa14fe2d8af786e2db2103f482bf44fd` |
| Strict trial | `39f6ec6f22857a24c91b6530864bc0f9842160f4a43f5b23adfb3c916058bb3a` |
