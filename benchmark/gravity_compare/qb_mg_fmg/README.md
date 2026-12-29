# Faster distributed gravity on Queen Bee 4

**For repeated solves on the two measured sources, FFT4 remains the
fastest and most accurate option.** With multigrid, use 64 HPX
localities × 4 workers on 256³ and 32 × 4 on 128³. Enable full multigrid
(FMG) to reduce the number of fine V-cycles. These are CPU results on
four nodes with a periodic wave and an isolated compact sphere.

On 256³ and 256 physical cores, the combined changes reduced periodic
solve time from 89.70 to **62.11 ms** and isolated time from 131.20 to
**91.30 ms**. That saves 30.8% and 30.4% respectively. On the same
layout FFT4 took **13.96 and 47.30 ms**. Including force readout, FMG
took 65.29 and 95.43 ms compared with 26.32 and 56.32 ms for FFT4.

![Strong scaling of multigrid and FFT on two meshes](scaling.svg)

## Scaling and cost of each change

Warm solve times in milliseconds. Each column adds one change to the
preceding MG configuration. **Halo** rewrites paired packing and replay.
**Prefix** adds early residual rejection. **FMG** also changes the
initial guess. **FFT4** is the HPX FFT solver with fourth-order centered
forces. Speedup divides original MG time by FMG time. HPX layouts give
localities × workers. Each row compares the same physical cores and
partition request for all methods.

### 256³

| Boundary | Cores | HPX layout | Original MG | Halo | Prefix | FMG | FFT4 | MG speedup | FMG / FFT4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| periodic | 32 | 32 × 1 | 219.83 | 216.10 | 199.23 | 162.49 | 23.00 | 1.35× | 7.07× |
| periodic | 64 | 32 × 2 | 194.90 | 191.10 | 169.13 | 138.68 | 19.01 | 1.41× | 7.29× |
| periodic | 64 | 64 × 1 | 233.09 | 228.19 | 219.41 | 175.65 | 21.58 | 1.33× | 8.14× |
| periodic | 128 | 32 × 4 | 122.94 | 113.83 | 95.61 | 81.77 | 15.03 | 1.50× | 5.44× |
| periodic | 128 | 64 × 2 | 122.45 | 121.23 | 107.20 | 89.50 | 16.67 | 1.37× | 5.37× |
| periodic | 128 | 128 × 1 | 175.44 | 170.58 | 166.12 | 136.93 | 22.51 | 1.28× | 6.08× |
| periodic | 256 | 64 × 4 | 89.70 | 81.51 | 71.88 | 62.11 | 13.96 | 1.44× | 4.45× |
| periodic | 256 | 128 × 2 | 105.14 | 104.43 | 103.28 | 86.74 | 20.87 | 1.21× | 4.16× |
| isolated | 32 | 32 × 1 | 341.09 | 336.81 | 297.74 | 248.17 | 127.01 | 1.37× | 1.95× |
| isolated | 64 | 32 × 2 | 291.78 | 286.44 | 251.42 | 205.49 | 101.38 | 1.42× | 2.03× |
| isolated | 64 | 64 × 1 | 336.05 | 333.91 | 315.32 | 256.26 | 97.60 | 1.31× | 2.63× |
| isolated | 128 | 32 × 4 | 192.09 | 179.03 | 135.07 | 120.41 | 69.76 | 1.60× | 1.73× |
| isolated | 128 | 64 × 2 | 183.08 | 175.99 | 151.78 | 132.84 | 62.74 | 1.38× | 2.12× |
| isolated | 128 | 128 × 1 | 242.70 | 241.23 | 234.21 | 192.96 | 64.66 | 1.26× | 2.98× |
| isolated | 256 | 64 × 4 | 131.20 | 131.28 | 102.93 | 91.30 | 47.30 | 1.44× | 1.93× |
| isolated | 256 | 128 × 2 | 159.10 | 143.02 | 144.71 | 114.49 | 47.08 | 1.39× | 2.43× |

Going from 32 to 256 cores on the plotted layouts speeds up FMG **2.62×
periodic and 2.72× isolated**. FFT4 gains 1.65× and 2.69×. Splitting a
256³ grid into 128 two-plane slabs at 256 cores costs FMG 40% periodic
and 25% isolated relative to 64 four-plane slabs. FFT4's isolated
times are within 1% between those two layouts.

### 128³

| Boundary | Cores | HPX layout | Original MG | Halo | Prefix | FMG | FFT4 | MG speedup | FMG / FFT4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| periodic | 32 | 16 × 2 | 38.78 | 36.23 | 31.53 | 30.01 | 3.26 | 1.29× | 9.20× |
| periodic | 64 | 32 × 2 | 36.53 | 31.94 | 27.46 | 23.89 | 3.82 | 1.53× | 6.25× |
| periodic | 128 | 32 × 4 | 28.88 | 27.43 | 26.46 | 23.51 | 3.86 | 1.23× | 6.09× |
| periodic | 256 | 64 × 4 | 37.94 | 33.77 | 33.22 | 30.45 | 6.45 | 1.25× | 4.72× |
| isolated | 32 | 16 × 2 | 55.24 | 49.82 | 41.70 | 38.03 | 16.57 | 1.45× | 2.29× |
| isolated | 64 | 32 × 2 | 40.35 | 38.04 | 34.73 | 33.88 | 12.86 | 1.19× | 2.63× |
| isolated | 128 | 32 × 4 | 37.45 | 35.12 | 30.34 | 28.18 | 9.71 | 1.33× | 2.90× |
| isolated | 256 | 64 × 4 | 39.30 | 36.12 | 33.76 | 31.11 | 9.76 | 1.26× | 3.19× |

At 128³, going from 128 to 256 cores **increased** FMG times by
30% periodic and 10% isolated. The two-plane-per-owner layout at
64 × 4 immediately loses half its active owners on the first descent.
Periodic FFT4 was fastest here at 32 cores. Isolated FFT4 was fastest
at 128 cores, effectively tied with 256.

### Robustness across method orders

Median time saved and number of wins across 24 paired comparisons per
boundary, covering 12 layouts and two launch orders.

| Change | Periodic | Wins | Isolated | Wins |
|---|---:|---:|---:|---:|
| Halo vs original | 3.2% | 21 | 5.2% | 22 |
| Prefix vs halo | 7.8% | 23 | 11.9% | 22 |
| FMG vs prefix | 16.4% | 21 | 12.6% | 24 |
| Halo + prefix vs original | 12.4% | 23 | 14.6% | 24 |
| All three vs original | 25.4% | 24 | 26.9% | 24 |

Small differences are uncertain. For instance, the isolated 256³
halo-only solve at 64 × 4 measured 140.59 and 121.98 ms compared
with original times of 132.31 and 130.09 ms. The mean was effectively
unchanged. FMG took 93.83 and 88.77 ms on those two passes.

## Accuracy and communication

Relative L2 error against the analytic solutions. The comparison fixes
the grid and source. Discretization errors differ between the two
methods. The isolated FFT uses zero padding and a free-space kernel.
MG uses multipole degree 4 on isolated boundaries. The reported FMG
residual is the largest over the tested layouts.

| Grid | Boundary | MG force | FFT4 force | MG potential | FFT4 potential | FMG residual | Fine cycles before → after |
|---|---|---:|---:|---:|---:|---:|---:|
| 128³ | periodic | 2.01e−4 | 1.93e−7 | 2.01e−4 | 3.02e−16 | 4.60e−12 | 13 → 10 |
| 128³ | isolated | 4.13e−4 | 2.01e−6 | 7.95e−5 | 1.28e−13 | 3.76e−12 | 18 → 15 |
| 256³ | periodic | 5.02e−5 | 1.21e−8 | 5.02e−5 | 3.25e−16 | 9.95e−12 | 12 → 9 |
| 256³ | isolated | 1.03e−4 | 1.26e−7 | 1.99e−5 | 1.15e−14 | 5.49e−12 | 18 → 14 |

The original, halo and prefix solves matched in field fingerprint,
residual, cycles, bytes and packets at every fixed partition. FMG changes
the floating-point solution. Its force and potential error norms differed
from the original MG norms by at most 2.26e−12 in absolute value.
All MG results satisfied the original 1e−11 relative residual target.

Explicit HPX packet counts and logical payload per 256³ solve at 64 × 4.
Counts include same-node sends. They exclude transport overhead, implicit
collectives and the verification exchange.

| Boundary | Original, halo, prefix | FMG | FFT4 |
|---|---:|---:|---:|
| periodic | 15,651 / 2.736 GB | 13,569 / 2.168 GB | 8,192 / 0.401 GB |
| isolated | 14,967 / 3.345 GB | 12,735 / 2.674 GB | 8,130 / 1.326 GB |

FMG saves 13.3% and 14.9% of the packets and 20.7% and 20.1% of
the payload, including the initialization. It uses the existing
hierarchy and transfer workspace. The isolated startup also retains
one moment packet and coarse transverse face storage.

## Timing method

Each binary first runs and discards a complete warmup method on each
boundary to control the [first-method effect](../qb_mg_worker_profile/README.md#timing-controls).
Each measured solver starts with a new instance, one cold solve and
three warm solves. Each call reloads the source and initializes its
own solution. The tables average two medians of the slowest locality's
warm solve time. The second pass reverses layout order, binary order,
and the candidate method order. The isolated case follows the periodic
case in both passes. Measurements exclude setup, acceleration readout
and validation unless specified.

Setup matters for one-off solves. At 256³ and 64 × 4 isolated,
constructor and first solve averaged 1.63 and 95.27 ms for FMG,
compared with 186.51 and 50.36 ms for FFT4. These are separate maxima
with only two cold observations. Reusing the FFT plan and kernel
amortizes this setup cost.

## Running the solver

The existing solver selection is unchanged. On locality zero set the following
before the first solve to reproduce the periodic study. For the isolated
sphere change `OCTOII_POISSON_SMOOTH` to `one`.

```sh
export OCTOII_POISSON_REDUCTION=tree
export OCTOII_POISSON_PLACEMENT=spaced
export OCTOII_POISSON_COARSE=16
export OCTOII_POISSON_HALO=paired
export OCTOII_POISSON_SMOOTH=fine
export OCTOII_POISSON_NORM=prefix
export OCTOII_POISSON_START=fmg
```

The new defaults for adaptive CPU multigrid are `prefix` and `zero`. Set
`OCTOII_POISSON_NORM=full` for an unabridged local scan on every cycle.
Use `OCTOII_POISSON_START=zero` for the original initialization and
iteration history. The settings travel in the existing configuration vote.
Fixed symmetric cycles and the CUDA path ignore both settings.

### Rejecting cycles early

Each 2 × 2 × 2 block contributes nonnegative squared defects to the local
norm. After eight transverse rows of a plane pair, a locality whose
partial square root already exceeds the global limit can vote for
another cycle. This applies the [partial distance principle](https://www.mdpi.com/2227-7390/12/23/3787)
to the existing maximum vote. No cycle decision is skipped. The strict
comparison uses the original square root and tolerance to preserve
rounding at the cutoff. Every possible success finishes the ordered
scan and the configured global reduction. Input validation precedes the
solve. A bad value generated in a skipped suffix may be detected later.
The last permitted cycle always evaluates the full residual.

### Paired halos

Both half-planes of red values use indexed writes into a sized packet.
The receiver computes the black ghost directly from the incoming red
rows, the local inner plane and the cached source. Each row restores
its own red values in the same pass. Two adjacent rows never consume
one another's writes. Both faces share a joined HPX row dispatch on
large grids. The color schedule, arithmetic grouping, boundary
reflections and packet layout are unchanged. This follows the
phase-specific approach of [Basu et al.](https://people.csail.mit.edu/skamil/wosc/papers/wosc13-basu.pdf)
and the [HPGMG work on packing per neighbor](https://amirkamil.com/papers/pgas15.pdf).

### Full multigrid initialization

Following [Tomida and Stone, §2.3 and Algorithm 2](https://arxiv.org/pdf/2302.13903),
restrict the physical source down to 2³, solve there, and interpolate
upward with a V-cycle on each newly reached level. The first finest
V-cycle counts as cycle one. The timings, bytes and packets include the
full descent, all coarse cycles and the ascent. The cycle count refers
to finest-grid cycles only.

The RHS includes the square of the cell width. Restriction therefore
multiplies each sum over eight children by 4/8. For isolated gravity,
the startup solves reuse the finest multipoles, compensating for the
1/width normalization at each halving. They evaluate new physical face
values at the appropriate ghost coordinates. Each grid reverts to the
usual homogeneous correction conditions before reuse. This trial uses
the existing trilinear weights and one coarse ghost layer. For initial
interpolation at a transverse physical edge, linear extrapolation
supplies missing values without another transfer. The fine solve keeps
its original faces, gauge policy and stopping test.

## Validation and reproduction

Queen Bee 4 job 1301316 built the reference from OctoII `34b385fb`.
Job 1301341 checked the new CPU solver with 1, 3, 6 and 4 localities,
respectively using 1, 2, 1 and 4 HPX workers. [Checks](checks.hpp) cover
widths 2–32, empty and uneven slabs, asymmetric sources, repeated and
zero inputs, nonfinite source rejection, and ordered and tree reductions.
The same job compared control and candidate at widths 64 and 128.
Separate targeted checks in job 1301358 covered the CPU-only compilation
path, equality at the tolerance, a nonfinite suffix, invalid settings
with a valid retry, and fixed symmetric cycles on 3 and 5 localities.

On the P3M preview `d3306015`, job 1301365 repeated the strict CPU checks.
All 64³ and 128³ field fingerprints, errors, cycles and traffic matched
the measurement build for both solvers.

Job 1301345 ran on qbd010–013, each with two Intel Xeon Platinum 8358 CPUs,
using one hardware thread per physical core.
GCC 13.2, HPX 2, HPX FFT `b65d666e`, FFTW 3.3.11 with AVX2, and the HPX
MPI parcelport via the Open MPI 5.0.11 launcher. All seven benchmark
and solver translation units used `-O3 -march=native -fno-fast-math -ffp-contract=off`.
HPX carries all interlocality data. The launch masks were checked for
worker count, unique CPU assignments and even placement over four nodes.

Use the [Queen Bee build environment](../qb_multigrid/README.md#reproduction).
From this directory set `build` to an absolute scratch build path,
then build the comparison and control. Both executables use the same
generated driver, supporting objects, HPX and FFT libraries. The control
build takes the six original Poisson files. Use one BLAS/OpenMP thread.
Run the measurements in a four-node allocation with 64 physical cores
per node.

```sh
mkdir -p "$build/base"
git -C ../../.. archive 34b385fb -- src/amr_poisson.cpp 'src/amr_poisson_*.ipp' |
    tar xf - -C "$build/base"
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -Dreference="$build/base/src" \
    -DENABLE_AVX=ON -DENABLE_AVX2=ON -DENABLE_SSE2=ON
cmake --build "$build" --parallel 6 --target compare control
bash measure.sh "$build" raw
python3 summarize.py raw
```

For the small correctness suite, set `MG_CHECK=1` and run `compare` with
the same HPX launch options as [measure.sh](measure.sh), then unset it
before measurements. [samples.csv](samples.csv) includes the first
discarded method (`warmup`), separate setup and cold times, all warm
samples, time including acceleration readout, errors and explicit traffic.
