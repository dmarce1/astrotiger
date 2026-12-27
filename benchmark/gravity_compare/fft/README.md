# FFT gravity on periodic and isolated meshes

These are **exploratory shared-host measurements**. The comparison uses
smooth analytic sources and a single CPU on MrCharlie. The smaller
isolated timing margin is particularly sensitive to competing memory traffic.

**Use FFT6 for repeated smooth periodic solves on one locality.** On the
64³ wave it took 13.47 ms for potential and accelerations, compared with
152.39 ms for fourth-order multigrid (MG4). The median paired speedup
was 11.1×. The periodic solver needs no padding or kernel construction.

**Reuse matters for isolated gravity.** At 64³ the padded solve took
113.16 ms versus 126.89 ms for MG4 and 360.64 ms for James4. FFT6 was
faster than MG4 in all eight pairs, with a median paired time ratio of
0.904. The observed time ranges overlap (107–128 and 122–138 ms).
FFT6 used 37.1 MiB peak RSS versus 11.0 MiB for MG4. Its setup took
149.43 ms versus 5.35 ms. Modeling total time as setup plus the number of
solves times the warm median gives a crossover near **11 solves**.
For a single isolated solve at this resolution, MG4 is the better choice.
At 256² isolated, the corresponding estimate is 10 solves against FMM.
These estimates use one setup sample and exclude any extra cold-start effects.

**Accuracy criterion.** On every 3D grid FFT6 met or improved on the
fourth-order multigrid error for both potential and vector acceleration.
For isolated gravity, each norm had to meet the tighter of the multipole
and James bounds. FFT4 missed the force bound on all eight 3D grids.
At 64³ isolated, its relative force error was 3.20e-5 versus 2.28e-5 for
MG4 and 6.28e-7 for FFT6. The periodic potential was accurate to roundoff.
OctoII's multigrid solver is 3D. In 2D, FFT6 beat the default FMM on both
error norms and warm time at every tested size.

**Conditions.** The measurements ran on MrCharlie on December 27,
2026, 08:49:21–08:49:56 CST. One process was pinned to CPU 17 on an Intel
Xeon Gold 5118. CPU 17 and sibling 41 were 98.3% and 94.9% idle at preflight.
During measurement the sibling was 3.4% busy and the other logical CPUs
including the sibling averaged 66.7% busy. The host was running unrelated
work. The results compare these specific workloads under that load.

The [build](build.sh) used GCC 13.3.0, FFTW 3.3.10, `-O3 -march=native`,
`-fno-fast-math` and `-ffp-contract=off`. Accuracy screening and timing
used the same frozen binary, SHA-256
`8ac5b057138d41c97a46c1b67ec1907fa47eeb7a9d0087ae2d6d6b33326cd489`.
The tested inputs at `aebf8ef` and the renamed tree at `6dd11af` agree
byte for byte after project-name substitutions. For an exact source
comparison use the latter revision. All 832 samples from 104 configurations
passed the checksum replay.

## Warm solve plus force on MrCharlie

All times are milliseconds. Each method column gives the median of the
eight warm totals. FFT6 setup is separate. Errors are relative $L^2$.

### 3D periodic

| Width | FFT6 | FMM | MG4 | FFT6 setup | FFT6 φ error | FFT6 g error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.0320 | 0.0925 | 0.862 | 0.307 | 4.32e-16 | 1.49e-3 |
| 16 | 0.239 | 2.32 | 3.29 | 0.251 | 2.87e-16 | 2.54e-5 |
| 32 | 1.76 | 100 | 20.4 | 0.724 | 2.86e-16 | 4.06e-7 |
| 64 | 13.5 | 1201 | 152 | 5.12 | 2.59e-16 | 6.38e-9 |

### 3D isolated

| Width | FFT6 | FMM | MG4 | James4 | FFT6 setup | FFT6 φ error | FFT6 g error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.116 | 0.861 | 0.568 | 3.42 | 3.76 | 3.33e-4 | 4.91e-2 |
| 16 | 1.93 | 4.15 | 2.28 | 13.5 | 3.51 | 2.37e-6 | 1.82e-3 |
| 32 | 12.9 | 31.8 | 15.6 | 64.9 | 27.1 | 8.49e-9 | 3.72e-5 |
| 64 | 113 | 305 | 127 | 361 | 149 | 3.31e-11 | 6.28e-7 |

### 2D periodic

| Width | FFT6 | FMM | FFT6 setup | FFT6 φ error | FFT6 g error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.00360 | 0.00853 | 0.0267 | 3.20e-16 | 1.49e-3 |
| 16 | 0.0207 | 0.0846 | 0.0501 | 3.21e-16 | 2.54e-5 |
| 32 | 0.0493 | 1.27 | 0.0734 | 2.24e-16 | 4.06e-7 |
| 64 | 0.207 | 5.82 | 0.145 | 2.45e-16 | 6.38e-9 |
| 128 | 0.887 | 24.2 | 0.447 | 3.01e-16 | 9.99e-11 |
| 256 | 2.99 | 97.8 | 1.26 | 3.61e-16 | 1.56e-12 |

### 2D isolated

| Width | FFT6 | FMM | FFT6 setup | FFT6 φ error | FFT6 g error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.00614 | 0.0149 | 2.43 | 2.09e-4 | 2.92e-2 |
| 16 | 0.0539 | 0.105 | 1.57 | 8.19e-7 | 1.05e-3 |
| 32 | 0.197 | 0.641 | 6.48 | 6.01e-9 | 2.11e-5 |
| 64 | 0.572 | 2.76 | 39.7 | 3.93e-11 | 3.55e-7 |
| 128 | 2.54 | 11.7 | 239 | 2.31e-13 | 5.65e-9 |
| 256 | 9.82 | 46.8 | 349 | 1.16e-15 | 8.88e-11 |

## Cost breakdown on the largest grids

Setup includes plan and kernel construction. The solve and force columns
are individual medians in milliseconds. Peak RSS is in MiB.

| Grid and boundary | Method | Setup | Solve | Force | Peak RSS | φ error | g error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64³ periodic | fft6 | 5.12 | 7.93 | 5.44 | 14.7 | 2.59e-16 | 6.38e-9 |
| 64³ periodic | fmm | 29.3 | 1195 | 5.54 | 18.5 | 2.62e-7 | 1.35e-6 |
| 64³ periodic | mg4 | 5.84 | 148 | 4.88 | 11.1 | 1.03e-6 | 2.06e-6 |
| 64³ isolated | fft6 | 149 | 108 | 5.42 | 37.1 | 3.31e-11 | 6.28e-7 |
| 64³ isolated | fmm | 35.7 | 299 | 5.71 | 14.4 | 1.90e-7 | 1.59e-5 |
| 64³ isolated | mg4 | 5.35 | 121 | 5.21 | 11.0 | 1.63e-6 | 2.28e-5 |
| 64³ isolated | james4 | 23.3 | 356 | 4.81 | 13.8 | 1.64e-6 | 2.28e-5 |
| 256² periodic | fft6 | 1.26 | 1.56 | 1.43 | 8.2 | 3.61e-16 | 1.56e-12 |
| 256² periodic | fmm | 2.15 | 96.6 | 1.23 | 6.3 | 1.92e-8 | 1.27e-7 |
| 256² isolated | fft6 | 349 | 8.40 | 1.41 | 10.6 | 1.16e-15 | 8.88e-11 |
| 256² isolated | fmm | 1.92 | 45.5 | 1.24 | 6.2 | 2.06e-9 | 8.56e-8 |

## What the FFT solves

Use `--run.problem=gravity --gravity.solver=fft --grid.order=6` with
`--run.mode=periodic`, `multipole` or `james`. The latter two labels select
the same isolated convolution. Add `--gravity.dimensions=2` for a square.
The [solver](../../../src/gravity_fft.cpp) uses local double-precision
FFTW3 on one CPU. Multigrid remains the default.

For a box of length $L$ with $n$ cells per side, write $h=L/n$.
The solver works in cell units and restores $G h^2$ and the density scale
after inversion. It computes acceleration from the potential with centered
differences of order 2, 4 or 6, including at the domain edges.

**Periodic.** Subtract the density mean, transform the original grid,
set the potential DC coefficient to zero and multiply every other mode by
$-n^2/(\pi n^D \lVert j\rVert^2)$, where $j$ is the signed frequency index in $D$
dimensions. This is the continuum Poisson symbol with FFTW's inverse
normalization included. The force stencil governs the error on a resolved
sinusoid. Multigrid inverts a finite-difference Laplacian, so compare both
methods to the analytic solution.

**Isolated.** Follow [Vico, Greengard and Ferrando, Tables 1–2](https://arxiv.org/pdf/1604.03155#page=5)
to truncate the Green's function beyond the largest required displacement
and precompute a smaller convolution. Use even symmetry as in
[Mayani et al., §2.4](https://arxiv.org/pdf/2405.02603#page=6).
For $g$ ghost layers, round $n-1+g$ up to the next integer $p$ with prime
factors at most 7, allowing equality. The padded solve width is $m=2p$.
The cutoff $R=15m/16$ exceeds $\sqrt{D}p$ and lies inside the half-width
of the setup transform. The source can reach a corner without wrapping
into a ghost cell on the far side.

Shift the truncated potential to be continuous at the cutoff. This is
related to [shifted Coulomb cutoffs](https://doi.org/10.1063/1.2206581).
For $q=\pi \lVert j\rVert/m$, the multipliers of the shifted kernels are

| Dimension | Kernel inside $R$ | Nonzero frequency | Zero frequency |
|---|---|---|---|
| 2 | $2\log(r/R)$ | $4\pi[J_0(qR)-1]/q^2$ | $-\pi R^2$ |
| 3 | $-1/r+1/R$ | $4\pi[\sin(qR)/(qR)-1]/q^2$ | $-2\pi R^2/3$ |

1. Apply a [type-I cosine transform](https://www.fftw.org/fftw3_doc/1d-Real_002deven-DFTs-_0028DCTs_0029.html)
   of width $m+1$ to represent a width-$2m$ inverse DFT. Keep offsets
   $0$ through $p$ along each axis.
2. Scale by $1/[(2m)^D m^D]$ and apply a second cosine transform of
   width $p+1$. Restore the constant by adding $2\log(R/n)$ in 2D or
   $-1/R$ in 3D to the normalized DC coefficient. This preserves net mass,
   the logarithmic reference at $r=n$ in 2D and the reference at infinity
   in 3D. No cell is assigned an arbitrary self-potential.
3. Reuse the setup buffer for in-place real FFTs of the zero-padded
   density. Multiply by the cached spectrum, invert and extract the
   physical cells and ghosts. Reuse the solver to amortize construction.

Isolated FFT storage beyond the shared mesh and plans is $(m+1)^D$
workspace doubles and $(p+1)^D$ multiplier doubles. Periodic FFT uses
$n^{D-1}(n+2)$ workspace doubles and computes multipliers on demand.
FFTW [planning and destruction](https://www.fftw.org/fftw3_doc/Thread-safety.html)
are serialized between James and FFT gravity solvers.

## How to reproduce

From the repository root, with GCC, FFTW3, pkg-config and Python 3,
use an allocated idle physical core. Set `cpu` to its logical CPU number.
Keep the sibling idle. The benchmark runs one local process at a time.

```sh
export TMPDIR=/var/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=benchmark/gravity_compare/fft
b=$(mktemp -d "$TMPDIR/gravity_fft.XXXXXXXX")
taskset -c "$cpu" bash "$d/build.sh" "$b"
taskset -c "$cpu" python3 -B "$d/study.py" check "$b" > "$b/screen.csv"
taskset -c "$cpu" python3 -B "$d/study.py" time "$b" > "$b/timed.csv"
python3 -B "$d/study.py" report "$b" > "$b/results.csv"
```

The [driver](compare.cpp) uses the [analytic wave, sphere and disk](../../../include/gravity_problem.hpp)
at cell centers with $L=2$, $G=1$, $M=0.75$. The wave is a diagonal
cosine with amplitude half the mean. The isolated density is proportional
to $(1-r^2/a^2)^6$ inside $a=3L/8$ and zero outside. Potential errors
include the absolute offset. Acceleration errors combine all components.
Both are relative $L^2$ norms over the full interior. Smooth source
accuracy does not predict accuracy for sharp interfaces or particle noise.

MG2 and MG4 use the indicated order and a relative residual tolerance of
$10^{-10}$. Isolated MG uses the default degree-four multipole boundary
or James screening with the same tolerance. FMM uses the [earlier calibrated
3D settings](../optimized/README.md) for each grid and boundary, and the default degree-12 tree
with fourth-order forces in 2D. The FFT suffix is the force order.

[screen.csv](screen.csv) contains separate fresh-process checks and
Linux peak resident memory, including code, inputs, plans and solver.
[timed.csv](timed.csv) contains eight rotating rounds per case. Setup
is one constructor measurement per method and mesh, repeated in each
row. Methods in a timing process can share FFTW planning state. One
untimed warm-up solve precedes the rounds. Small grids use batches of
up to 16 solves. Each timed solve starts from the same density, then
a separate pass evaluates acceleration and accumulates its squared norm.
Analytic checks run outside these timers.

[results.csv](results.csv) reports medians and the observed range for
solve plus force. Separate medians need not sum to the median total.
The `over_*` columns are medians of within-round time ratios, with
smaller than one indicating a faster solve. The report checks the first
round's errors and every round's checksum against the screen for each
method. Regenerate it from the committed data with
`python3 -B "$d/study.py" report "$d" | cmp - "$d/results.csv"`.
