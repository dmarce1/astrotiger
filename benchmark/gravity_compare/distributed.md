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
On subsequent solves HPX transfers just the physical density planes for
padding and returns the physical potential with the needed ghosts.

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

The distributed multigrid implementation supports the 3D periodic case
at order two and converges to a relative residual of 1e-11. For isolated
3D the comparison uses single-locality multigrid with degree-four exterior
multipoles. There is no 2D multigrid solver here. The fourth-order FFT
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
