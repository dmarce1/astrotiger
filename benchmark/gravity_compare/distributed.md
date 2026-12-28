# Distributed FFT gravity

Enable `OCTOII_DISTRIBUTED_GRAVITY=ON` as in [the build instructions](../../README.md#fourier-gravity).
The HPX 2 FFTW3 submodule supplies both local FFTW and collective transforms.
All ranks enter solver construction and every solve in the same order.

## Mesh ownership

The input and the potential use balanced, consecutive x slabs with the
remainder assigned to low locality IDs. In 2D the last index is y. In 3D
it is z. The reusable physical source contains no ghosts. The potential
includes half the gradient order in x ghosts. Periodic transverse indices
wrap locally. Isolated transverse ghosts are part of the convolution.

The forward transform takes real slabs to complex y slabs. Following
[FFTW's transposed layout](https://github.com/FFTW/fftw3/blob/master/doc/mpi.texi),
the inverse consumes those y slabs directly. This needs two distributed
transposes per solve. Periodic mode subtracts the global mean twice with
long-double accumulation and sets only the zero-frequency potential to zero.
The continuum multiplier differs from the discrete multigrid operator.

For free space the solver uses [Vico, Greengard and Ferrando](https://arxiv.org/pdf/1604.03155#page=5)
and the real cosine construction of [Mayani et al.](https://arxiv.org/pdf/2405.02603#page=6).
See [the local kernel](fft/README.md) for the normalization and cutoff.
Both DCT-I passes are collective. The mesh width m for convolution includes
room for the requested ghosts. Crop the first transposed DCT from m+1
samples per axis to r=m/2+1, then retain the second spectrum on the owners
of the corresponding y modes. In 3D, each owned y frequency needs only
r² real weights. The setup redistributes retained rows, with no full-grid
gather. The isolated DC multiplier includes the potential reference.
On subsequent solves the physical owners transform their own density.
The [pruned hpxfft plan](https://github.com/dmarce1/hpxfft/blob/b65d666ee6cf7cbab2a0ff4461d8f7f667e0fbbd/hpx/fftw3-hpx-pruned.hpp) shifts
the source by g cells on every axis for a force stencil of radius g.
Only physical rows enter the first real FFT. The first transpose sends
n source planes, then each frequency owner inserts the missing zeros
before transforming x. The inverse crops to n + 2g planes before the
return transpose. This leaves the cell-to-cell separation in the Green
function unchanged and includes all exterior force samples.

Each field transfer uses a solver-specific HPX channel. The source and
destination derive the same plane order from the slab geometry. A tag
separates consecutive exchanges. No receiver requests, plane indices or
padding planes cross the network. The per-solve counters report uncompressed
data bytes and logical peer blocks, independent of the number of strips
the hpxfft transport uses to carry them.

The [packet sweep and new scaling results](pruned.md) compare this version
with the fully padded baseline below. The original [profile](profile.md)
separates the channel-only experiment from the effect of pruning.

## Reproduction

Use one physical core per locality. Provide the CPU numbers for the machine.
The launcher below uses Open MPI to start HPX processes. Only HPX communicates
between processes. A zero repetition count disables the timers for validation.

```sh
FFT_N=64 FFT_REPS=3 bash benchmark/gravity_compare/launch_distributed.sh \
    ./build-fft/gravity_scaling 0 1 2 3
```

The benchmark uses the [same wave, disk and sphere](../../include/gravity_problem.hpp)
at fixed box length 2, mass 0.75 and G=1. The compact source has radius
0.375 box lengths. A synchronization follows density generation. The timer
includes the solve, communication, ghost updates and evaluation of all force
components. Each sample is the slowest locality's elapsed time. Setup covers
the constructor. The first solve is separate because multigrid allocates
levels lazily. Warm time is the median of subsequent samples. HPX startup,
writing files, density generation and analytic error evaluation are excluded.
Relative L2 errors use all cells and force components, accumulated in long
double. Double precision with strict compiler arithmetic is used throughout.

Distributed 3D multigrid supports periodic and multipole boundaries at order
two with a relative residual target of 1e-11. Use `FFT_ISOLATED=1` for the
[isolated multigrid and FFT comparison](isolated.md). The original sweep
below retains the single-locality multigrid control for isolated gravity.
There is no 2D multigrid solver here. The fourth-order FFT
rows change the force stencil and required padding only. Compare force
errors as well as times because an equal stencil order does not imply
equal errors on the two potential operators.

## Correctness checks

Run `gravity_distributed_tests --sites=2` under a two-locality HPX launcher.
The test compares the potential, slab ghosts and acceleration against local
FFTW for all three boundary labels and all supported orders. It also checks
exact reuse on a fixed partition and a finite potential whose intermediate
scale exceeds double precision. The linked application check exercises CSV
slabs, standalone particles, solver identity at restart, AMR gas, the
multigrid control and a mixed gas and particle restart.

```sh
python3 benchmark/gravity_compare/check_distributed.py ./build-fft/octoII \
    --launcher "mpiexec -n 2"
```

The scaling launcher uses Open MPI 4 multi-program syntax for explicit CPU
placement on MrCharlie. The application check accepts a single-program
launcher with site-specific binding supplied by the operator.

## Original fully padded MrCharlie comparison, 2026-12-27

[All 87 measurements](distributed.csv) come from one exclusive run on one
Xeon Gold 5118 host. Each HPX locality ran one worker on a distinct physical
core, starting at CPU 6 and ending at most at CPU 13. The tables show
milliseconds for the median of three warm solves, speedup from one to eight
localities, and the largest relative L2 error across the tested partitions.
The solver suffix denotes gradient order. A dash indicates an unsupported
comparison. These timings measure within-node scaling only.

* At 128³ periodic, fourth-order FFT took 33.8 ms at eight localities,
  9.15 times faster than distributed multigrid with lower force error.
  Second-order FFT was faster still, but its force error was twice that of
  multigrid. At 32³ the fourth-order FFT ran fastest with four localities.
* At 128³ isolated, fourth-order FFT improved from 979 to 236 ms. Serial
  multigrid took 505 ms and beat fourth-order FFT on one core at all
  three sizes. The padded transforms dominated the isolated solve and
  redistribution grew from 31.7 to 62.5 ms. Include the initial kernel
  setup when estimating the cost of a short run.
* Small 2D meshes seldom benefited from extra localities. At 128² the
  fastest counts were two for periodic and four for isolated gravity.

The final table separates setup, first use and warm performance. FFT
redistribution includes packing, scaling and field transfers. Transform
time includes the spectral multiply and HPX FFT's internal transposes.
Stage maxima can occur on different localities and each column uses its
own median. The columns need not sum to the total.

The frozen build used the gravity solver and driver merged in `0a14145`
on baseline `eb2f096`, before subsequent force range checks. HPX FFTW3
was at `f562349fa230`. GCC 13.3 used `-O3 -march=native -fno-fast-math
-ffp-contract=off`. Open MPI 4.1.6 launched the HPX localities.
The SHA-256 digest of `gravity_scaling` was
`2d3ace3b34d29063c1654f1d375ccbbeda4f53014929676e0a15fd78bdab92f2`.

### 32 cells per axis

| Mesh | Solver | 1 | 2 | 4 | 8 | 1 to 8 | Potential error | Force error |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Periodic 2D | FFT 2 | 0.0607 | 0.174 | 0.31 | 0.666 | 0.09× | 2.27e-16 | 0.00641 |
| Isolated 2D | FFT 2 | 0.0824 | 0.177 | 0.283 | 0.579 | 0.14× | 6.01e-09 | 0.00802 |
| Periodic 3D | FFT 2 | 1.21 | 0.993 | 0.756 | 1.11 | 1.09× | 2.79e-16 | 0.00641 |
| Periodic 3D | FFT 4 | 2.71 | 1.64 | 1.16 | 1.33 | 2.03× | 2.79e-16 | 4.93e-05 |
| Periodic 3D | MG 2 | 9.91 | 17.6 | 21.5 | 41 | 0.24× | 0.00322 | 0.00321 |
| Isolated 3D | FFT 2 | 4.95 | 3.24 | 2.56 | 2 | 2.48× | 8.49e-09 | 0.0116 |
| Isolated 3D | FFT 4 | 9.96 | 6.16 | 4.5 | 3.12 | 3.19× | 8.49e-09 | 0.000497 |
| Isolated 3D | MG 2 | 5.3 | — | — | — | — | 0.00128 | 0.00661 |

### 64 cells per axis

| Mesh | Solver | 1 | 2 | 4 | 8 | 1 to 8 | Potential error | Force error |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Periodic 2D | FFT 2 | 0.248 | 0.338 | 0.392 | 0.774 | 0.32× | 2.42e-16 | 0.00161 |
| Isolated 2D | FFT 2 | 0.375 | 0.356 | 0.51 | 0.816 | 0.46× | 3.93e-11 | 0.00202 |
| Periodic 3D | FFT 2 | 10.7 | 6.33 | 3.99 | 3.1 | 3.46× | 2.6e-16 | 0.00161 |
| Periodic 3D | FFT 4 | 21.4 | 12 | 6.98 | 5.14 | 4.17× | 2.6e-16 | 3.09e-06 |
| Periodic 3D | MG 2 | 73.5 | 90.7 | 69.2 | 78.8 | 0.93× | 0.000804 | 0.000803 |
| Isolated 3D | FFT 2 | 58.4 | 39.6 | 30.6 | 14.8 | 3.94× | 3.31e-11 | 0.00291 |
| Isolated 3D | FFT 4 | 103 | 67.6 | 45.1 | 23.6 | 4.37× | 3.31e-11 | 3.2e-05 |
| Isolated 3D | MG 2 | 45.3 | — | — | — | — | 0.000318 | 0.00165 |

### 128 cells per axis

| Mesh | Solver | 1 | 2 | 4 | 8 | 1 to 8 | Potential error | Force error |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Periodic 2D | FFT 2 | 0.742 | 0.581 | 0.643 | 0.872 | 0.85× | 3.82e-16 | 0.000402 |
| Isolated 2D | FFT 2 | 1.72 | 1.19 | 1.06 | 1.23 | 1.40× | 2.31e-13 | 0.000505 |
| Periodic 3D | FFT 2 | 107 | 64.9 | 36.9 | 20.5 | 5.23× | 3.41e-16 | 0.000402 |
| Periodic 3D | FFT 4 | 203 | 116 | 63 | 33.8 | 6.01× | 3.41e-16 | 1.93e-07 |
| Periodic 3D | MG 2 | 704 | 737 | 447 | 309 | 2.28× | 0.000201 | 0.000201 |
| Isolated 3D | FFT 2 | 627 | 411 | 310 | 173 | 3.63× | 1.28e-13 | 0.000728 |
| Isolated 3D | FFT 4 | 979 | 611 | 428 | 236 | 4.14× | 1.28e-13 | 2.01e-06 |
| Isolated 3D | MG 2 | 505 | — | — | — | — | 7.95e-05 | 0.000413 |

### Cost breakdown at 128³

| Boundary | Solver | Sites | Setup | First solve | Warm solve | Redistribution | Transforms |
|---|---|---:|---:|---:|---:|---:|---:|
| periodic | FFT 4 | 1 | 23 | 219 | 203 | 5.93 | 53.5 |
| periodic | FFT 4 | 8 | 7.81 | 37.3 | 33.8 | 3.82 | 9.35 |
| periodic | MG 2 | 1 | 4.8 | 717 | 704 | — | — |
| periodic | MG 2 | 8 | 3.23 | 306 | 309 | — | — |
| isolated | FFT 4 | 1 | 1.21e+03 | 982 | 979 | 31.7 | 858 |
| isolated | FFT 4 | 8 | 313 | 254 | 236 | 62.5 | 201 |
| isolated | MG 2 | 1 | 7.7 | 505 | 505 | — | — |
